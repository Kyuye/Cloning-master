//! Standard genetic code translation.
//!
//! Needed by Gate 3, which compares translated protein sequence in addition to
//! nucleotide identity so a frameshift or premature stop is caught even when
//! the caller only asked about protein-level equivalence.

use crate::Nuc;

/// Amino acid single-letter code, `*` for stop, `X` when the codon contains an
/// ambiguous base that does not resolve to one amino acid.
pub type Aa = u8;

pub const STOP: Aa = b'*';
pub const UNKNOWN: Aa = b'X';

/// Translates one codon under the standard genetic code.
///
/// Ambiguous codons are resolved only when every base combination they denote
/// gives the same amino acid (so `CTN` is Leu and `TTR` is Leu), otherwise `X`.
/// Guessing a specific residue here would let an ambiguous input silently pass
/// a protein-identity check.
pub fn translate_codon(codon: &[Nuc]) -> Aa {
    if codon.len() != 3 {
        return UNKNOWN;
    }
    let mut seen: Option<Aa> = None;
    // Expand each ambiguity code over the bases it denotes.
    for b0 in expand(codon[0]) {
        for b1 in expand(codon[1]) {
            for b2 in expand(codon[2]) {
                let aa = lookup(b0, b1, b2);
                match seen {
                    None => seen = Some(aa),
                    Some(prev) if prev == aa => {}
                    Some(_) => return UNKNOWN,
                }
            }
        }
    }
    seen.unwrap_or(UNKNOWN)
}

fn expand(n: Nuc) -> impl Iterator<Item = u8> {
    let bits = n.bits();
    (0u8..4).filter(move |i| bits & (1 << i) != 0)
}

/// Indices are the bit positions from `Nuc`: 0=A, 1=C, 2=G, 3=T.
fn lookup(b0: u8, b1: u8, b2: u8) -> Aa {
    const TABLE: [u8; 64] = *b"KNKNTTTTRSRSIIMI\
                               QHQHPPPPRRRRLLLL\
                               EDEDAAAAGGGGVVVV\
                               *Y*YSSSS*CWCLFLF";
    TABLE[(b0 as usize) * 16 + (b1 as usize) * 4 + (b2 as usize)]
}

/// Translates `bases` from its first position. A trailing partial codon is
/// dropped; callers that care about frame should check `len % 3` themselves.
pub fn translate(bases: &[Nuc]) -> Vec<Aa> {
    bases.chunks_exact(3).map(translate_codon).collect()
}

/// Translates and stops at the first stop codon, excluding the stop itself.
pub fn translate_to_stop(bases: &[Nuc]) -> Vec<Aa> {
    let mut out = Vec::new();
    for c in bases.chunks_exact(3) {
        let aa = translate_codon(c);
        if aa == STOP {
            break;
        }
        out.push(aa);
    }
    out
}

pub fn to_string(aas: &[Aa]) -> String {
    aas.iter().map(|a| *a as char).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Dna, Topology};

    fn codon(s: &str) -> Vec<Nuc> {
        Dna::parse(s, Topology::Linear).unwrap().bases().to_vec()
    }

    fn tr(s: &str) -> String {
        to_string(&translate(&codon(s)))
    }

    /// Anchors against the standard code, including both start and all stops.
    #[test]
    fn translates_known_codons() {
        assert_eq!(tr("ATG"), "M");
        assert_eq!(tr("TGG"), "W");
        assert_eq!(tr("TAA"), "*");
        assert_eq!(tr("TAG"), "*");
        assert_eq!(tr("TGA"), "*");
        assert_eq!(tr("GGCGCCGTG"), "GAV");
        assert_eq!(tr("AAAAACAAGAAT"), "KNKN");
    }

    /// Every one of the 64 codons must be covered by the table, and the counts
    /// of each residue must match the standard code's degeneracy.
    #[test]
    fn covers_all_64_codons_with_correct_degeneracy() {
        let bases = ["A", "C", "G", "T"];
        let mut counts = std::collections::BTreeMap::new();
        for a in bases {
            for b in bases {
                for c in bases {
                    let aa = translate_codon(&codon(&format!("{a}{b}{c}")));
                    assert_ne!(aa, UNKNOWN, "{a}{b}{c} unmapped");
                    *counts.entry(aa).or_insert(0) += 1;
                }
            }
        }
        assert_eq!(counts.values().sum::<i32>(), 64);
        assert_eq!(counts[&b'L'], 6);
        assert_eq!(counts[&b'R'], 6);
        assert_eq!(counts[&b'S'], 6);
        assert_eq!(counts[&b'M'], 1);
        assert_eq!(counts[&b'W'], 1);
        assert_eq!(counts[&STOP], 3);
    }

    /// An ambiguous codon resolves only when the ambiguity is synonymous.
    #[test]
    fn ambiguous_codons_resolve_only_when_unambiguous_in_protein() {
        assert_eq!(tr("CTN"), "L"); // all four CTx are Leu
        assert_eq!(tr("TTR"), "L"); // TTA and TTG are both Leu
        assert_eq!(tr("ATN"), "X"); // Ile/Ile/Met/Ile -- not synonymous
        assert_eq!(tr("NNN"), "X");
        assert_eq!(tr("TAR"), "*"); // TAA and TAG are both stop
    }

    #[test]
    fn partial_trailing_codon_is_dropped() {
        assert_eq!(tr("ATGGC"), "M");
        assert_eq!(tr("AT"), "");
    }

    #[test]
    fn translation_stops_at_first_stop_codon() {
        let s = to_string(&translate_to_stop(&codon("ATGGCGTAAATGGCG")));
        assert_eq!(s, "MA");
    }
}
