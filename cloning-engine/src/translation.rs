//! Layer 5: Standard genetic code translation, premature-stop check,
//! and Synonymous Codon Rescue (optimizing peptide linker/insert codons to eliminate
//! internal repeats, off-site plasmid homology, boundary palindromes, and high overlap Tm).

#![forbid(unsafe_code)]

use crate::base::{format_strand, parse_strand, revcomp, Base};
use crate::thermo::{tm_sl98, PcrConditions};

/// Translates a 0-based coding DNA slice (length multiple of 3) to 1-letter amino acids (`*` = Stop).
pub fn translate(seq: &[Base]) -> Result<String, String> {
    if seq.len() % 3 != 0 {
        return Err(format!(
            "coding sequence length {} is not divisible by 3 (frameshift)",
            seq.len()
        ));
    }
    let mut out = String::with_capacity(seq.len() / 3);
    for chunk in seq.chunks_exact(3) {
        let codon = [chunk[0].to_char(), chunk[1].to_char(), chunk[2].to_char()];
        let aa = match codon {
            ['T', 'T', 'T'] | ['T', 'T', 'C'] => 'F',
            ['T', 'T', 'A'] | ['T', 'T', 'G'] | ['C', 'T', _] => 'L',
            ['A', 'T', 'T'] | ['A', 'T', 'C'] | ['A', 'T', 'A'] => 'I',
            ['A', 'T', 'G'] => 'M',
            ['G', 'T', _] => 'V',
            ['T', 'C', _] | ['A', 'G', 'T'] | ['A', 'G', 'C'] => 'S',
            ['C', 'C', _] => 'P',
            ['A', 'C', _] => 'T',
            ['G', 'C', _] => 'A',
            ['T', 'A', 'T'] | ['T', 'A', 'C'] => 'Y',
            ['T', 'A', 'A'] | ['T', 'A', 'G'] | ['T', 'G', 'A'] => '*',
            ['C', 'A', 'T'] | ['C', 'A', 'C'] => 'H',
            ['C', 'A', 'A'] | ['C', 'A', 'G'] => 'Q',
            ['A', 'A', 'T'] | ['A', 'A', 'C'] => 'N',
            ['A', 'A', 'A'] | ['A', 'A', 'G'] => 'K',
            ['G', 'A', 'T'] | ['G', 'A', 'C'] => 'D',
            ['G', 'A', 'A'] | ['G', 'A', 'G'] => 'E',
            ['T', 'G', 'T'] | ['T', 'G', 'C'] => 'C',
            ['T', 'G', 'G'] => 'W',
            ['C', 'G', _] | ['A', 'G', 'A'] | ['A', 'G', 'G'] => 'R',
            ['G', 'G', _] => 'G',
            _ => return Err(format!("ambiguous codon: {}{}{}", codon[0], codon[1], codon[2])),
        };
        out.push(aa);
    }
    Ok(out)
}

pub fn has_premature_stop(seq: &[Base]) -> Result<bool, String> {
    let prot = translate(seq)?;
    if prot.is_empty() {
        return Ok(false);
    }
    Ok(prot[..prot.len() - 1].contains('*'))
}

fn synonymous_codons(aa: char) -> &'static [&'static str] {
    match aa {
        'G' => &["GGT", "GGC", "GGA", "GGG"],
        'S' => &["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"],
        'A' => &["GCT", "GCC", "GCA", "GCG"],
        'L' => &["CTG", "CTC", "CTT", "CTA", "TTG", "TTA"],
        'V' => &["GTG", "GTC", "GTT", "GTA"],
        'P' => &["CCG", "CCC", "CCT", "CCA"],
        'T' => &["ACC", "ACG", "ACT", "ACA"],
        'R' => &["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"],
        'E' => &["GAA", "GAG"],
        'D' => &["GAT", "GAC"],
        'K' => &["AAA", "AAG"],
        'N' => &["AAT", "AAC"],
        'Q' => &["CAG", "CAA"],
        'H' => &["CAT", "CAC"],
        'F' => &["TTT", "TTC"],
        'Y' => &["TAT", "TAC"],
        'C' => &["TGC", "TGT"],
        'I' => &["ATC", "ATT", "ATA"],
        'M' => &["ATG"],
        'W' => &["TGG"],
        _ => &[],
    }
}

#[derive(Clone, Debug)]
pub struct CodonRescueResult {
    pub original_dna: String,
    pub rescued_dna: String,
    pub amino_acids: String,
    pub max_internal_repeat_bp: usize,
    pub max_plasmid_homology_bp: usize,
    pub best_overlap_tm_c: f64,
    pub boundary_palindrome_eliminated: bool,
}

fn internal_repeat_stats(seq: &[Base]) -> (usize, usize) {
    let n = seq.len();
    let mut max_rep = 0usize;
    let mut count_ge6 = 0usize;
    if n < 6 {
        return (0, 0);
    }
    for i in 0..=(n - 6) {
        for j in (i + 1)..=(n - 6) {
            if seq[i..i + 6] == seq[j..j + 6] {
                let mut k = 6;
                while j + k < n && seq[i + k] == seq[j + k] {
                    k += 1;
                }
                count_ge6 += k - 5;
                if k > max_rep {
                    max_rep = k;
                }
            }
        }
    }
    (max_rep, count_ge6)
}

fn max_boundary_palindrome(seq: &[Base], left_ctx: &[Base], right_ctx: &[Base]) -> usize {
    let mut joined = Vec::with_capacity(left_ctx.len() + seq.len() + right_ctx.len());
    joined.extend_from_slice(left_ctx);
    joined.extend_from_slice(seq);
    joined.extend_from_slice(right_ctx);
    let mut best = 0usize;
    for k in [6usize, 8, 10] {
        if joined.len() < k {
            continue;
        }
        for i in 0..=(joined.len() - k) {
            let touches_left = i < left_ctx.len() && i + k > left_ctx.len();
            let touches_right =
                i < left_ctx.len() + seq.len() && i + k > left_ctx.len() + seq.len();
            if !(touches_left || touches_right) {
                continue;
            }
            let w = &joined[i..i + k];
            if w == revcomp(w).as_slice() && k > best {
                best = k;
            }
        }
    }
    best
}

/// Deterministic **Synonymous Codon Rescue** optimizer:
/// Preserves the exact amino-acid sequence while rewriting codons using smooth multi-hit scoring:
/// 1. Eliminates internal repeats (`GGTGGCGGA` 9-bp slippage)
/// 2. Eliminates ≥10 bp homology against existing plasmid repeats (e.g. existing GS-linker)
/// 3. Eliminates 8-bp boundary palindromes (e.g. `TCCATGGA` / NcoI)
/// 4. Avoids `GGGG` runs and creates a low-Tm interior 15-bp overlap!
pub fn rescue_codons_for_insert(
    original_insert: &[Base],
    plasmid: &[Base],
    left_flank_6bp: &[Base],
    right_flank_6bp: &[Base],
    cond: &PcrConditions,
) -> Result<CodonRescueResult, String> {
    let aa_str = translate(original_insert)?;
    let aas: Vec<char> = aa_str.chars().collect();
    let idx = crate::specificity::TemplateIndex::new(plasmid, crate::base::Topology::Circular);

    let mut cur: Vec<Base> = Vec::with_capacity(original_insert.len());
    for (pos, &aa) in aas.iter().enumerate() {
        let choices = synonymous_codons(aa);
        if choices.is_empty() {
            cur.extend_from_slice(&original_insert[pos * 3..pos * 3 + 3]);
        } else {
            let pick = match aa {
                'G' => ["GGA", "GGT", "GGC"][pos % 3],
                'S' => ["TCA", "AGT", "TCT", "AGC"][pos % 4],
                _ => choices[pos % choices.len()],
            };
            cur.extend_from_slice(&parse_strand(pick)?);
        }
    }

    let score = |cand: &[Base]| -> f64 {
        let (int_rep, int_cnt) = internal_repeat_stats(cand);
        let homop = crate::base::max_homopolymer(cand);
        let pal = max_boundary_palindrome(cand, left_flank_6bp, right_flank_6bp);
        let (plas_max, plas_hits) = idx.count_plasmid_8mer_overlaps(cand);
        let mut min_ov_tm = 99.0f64;
        if cand.len() >= 15 {
            for a in (cand.len() / 4)..=(cand.len() - 15).min(cand.len() * 3 / 4) {
                if let Ok(t) = tm_sl98(&cand[a..a + 15], cond) {
                    if t < min_ov_tm {
                        min_ov_tm = t;
                    }
                }
            }
        }
        (int_rep as f64) * 20.0
            + (int_cnt as f64) * 6.0
            + (plas_max as f64) * 25.0
            + (plas_hits as f64) * 8.0
            + if homop >= 4 { (homop as f64) * 40.0 } else { 0.0 }
            + if pal >= 8 { 80.0 } else if pal >= 6 { 15.0 } else { 0.0 }
            + min_ov_tm
    };

    // Coordinate descent (single-codon + adjacent-pair polish) over 5 deterministic passes
    let mut cur_score = score(&cur);
    for _pass in 0..5 {
        let mut improved = false;
        for pos in 0..aas.len() {
            let choices = synonymous_codons(aas[pos]);
            if choices.len() <= 1 {
                continue;
            }
            let mut best_codon = cur[pos * 3..pos * 3 + 3].to_vec();
            let mut best_s = cur_score;
            for &cstr in choices {
                let c = parse_strand(cstr)?;
                let mut trial = cur.clone();
                trial[pos * 3..pos * 3 + 3].copy_from_slice(&c);
                let s = score(&trial);
                if s + 1e-6 < best_s {
                    best_s = s;
                    best_codon = c;
                    improved = true;
                }
            }
            cur[pos * 3..pos * 3 + 3].copy_from_slice(&best_codon);
            cur_score = best_s;
        }
        if !improved {
            break;
        }
    }

    assert_eq!(translate(&cur)?, aa_str);
    let mut best_ov_tm = 99.0f64;
    if cur.len() >= 15 {
        for a in (cur.len() / 4)..=(cur.len() - 15).min(cur.len() * 3 / 4) {
            if let Ok(t) = tm_sl98(&cur[a..a + 15], cond) {
                if t < best_ov_tm {
                    best_ov_tm = t;
                }
            }
        }
    }
    let (max_int, _) = internal_repeat_stats(&cur);
    let (max_plas, _) = idx.count_plasmid_8mer_overlaps(&cur);

    Ok(CodonRescueResult {
        original_dna: format_strand(original_insert),
        rescued_dna: format_strand(&cur),
        amino_acids: aa_str,
        max_internal_repeat_bp: max_int,
        max_plasmid_homology_bp: max_plas,
        best_overlap_tm_c: best_ov_tm,
        boundary_palindrome_eliminated: max_boundary_palindrome(
            &cur,
            left_flank_6bp,
            right_flank_6bp,
        ) < 8,
    })
}
