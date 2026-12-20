//! Open reading frame detection, used by Gate 1 and Gate 3 to tell whether an
//! edit preserved frame or introduced a premature stop (PRD T24).

use crate::translate::{self, STOP};
use crate::{Dna, Strand, Topology};

#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Orf {
    /// 0-based half-open on the plus strand. For a minus-strand ORF the range
    /// still describes plus-strand coordinates; the protein is read from the
    /// reverse complement.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    pub protein: Vec<u8>,
    /// False when the reading frame runs off the end of a linear molecule
    /// without reaching a stop codon.
    pub has_stop: bool,
}

impl Orf {
    pub fn nt_len(&self) -> usize {
        self.end.saturating_sub(self.start)
    }

    pub fn protein_string(&self) -> String {
        translate::to_string(&self.protein)
    }
}

/// Finds ORFs starting at ATG and ending at an in-frame stop, on both strands.
///
/// `min_aa` filters out the many short incidental frames; 50 is a reasonable
/// default for plasmid annotation. For circular molecules reading frames may
/// cross the origin, so the search extends one full turn past the end.
pub fn find_orfs(dna: &Dna, min_aa: usize) -> Vec<Orf> {
    let mut out = Vec::new();
    collect(dna, Strand::Plus, min_aa, &mut out);

    // The minus strand is scanned on the reverse complement, then coordinates
    // are mapped back so every ORF is reported in plus-strand space.
    let rc = dna.reverse_complement();
    let mut minus = Vec::new();
    collect(&rc, Strand::Minus, min_aa, &mut minus);
    let n = dna.len();
    for mut o in minus {
        let (s, e) = (n.saturating_sub(o.end), n.saturating_sub(o.start));
        o.start = s;
        o.end = e;
        out.push(o);
    }
    out.sort_by_key(|o| (o.start, o.end));
    out
}

fn collect(dna: &Dna, strand: Strand, min_aa: usize, out: &mut Vec<Orf>) {
    let n = dna.len();
    if n < 3 {
        return;
    }
    let circular = dna.topology() == Topology::Circular;
    for start in 0..n {
        // A start codon may itself wrap the origin of a circular molecule.
        let Some(first) = dna.slice(start, 3) else {
            continue;
        };
        if translate::translate_codon(&first) != b'M' {
            continue;
        }
        let mut protein = Vec::new();
        let mut pos = start;
        let mut has_stop = false;
        // Cap the walk so a circular molecule with no in-frame stop terminates
        // after one full turn instead of looping forever.
        let limit = if circular { start + n } else { n };
        while pos + 3 <= limit {
            let Some(c) = dna.slice(pos, 3) else { break };
            let aa = translate::translate_codon(&c);
            if aa == STOP {
                has_stop = true;
                pos += 3;
                break;
            }
            protein.push(aa);
            pos += 3;
        }
        if protein.len() >= min_aa {
            out.push(Orf {
                start,
                end: pos,
                strand,
                protein,
                has_stop,
            });
        }
    }
}

/// Whether `bases` is a whole number of codons. A protected CDS whose length
/// stops being a multiple of three has been frameshifted.
pub fn is_in_frame(len: usize) -> bool {
    len % 3 == 0
}

/// Whether translating `bases` hits a stop before its final codon.
pub fn has_premature_stop(bases: &[crate::Nuc]) -> bool {
    let aas = translate::translate(bases);
    if aas.is_empty() {
        return false;
    }
    aas[..aas.len() - 1].contains(&STOP)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(s: &str) -> Dna {
        Dna::parse(s, Topology::Linear).unwrap()
    }

    #[test]
    fn finds_a_simple_orf_on_the_plus_strand() {
        // ATG + 3 codons + TAA
        let d = dna("TTTATGGCTGCAGCCTAATTT");
        let orfs = find_orfs(&d, 3);
        let found = orfs
            .iter()
            .find(|o| o.strand == Strand::Plus && o.start == 3)
            .expect("plus-strand ORF at 3");
        assert_eq!(found.protein_string(), "MAAA");
        assert!(found.has_stop);
        assert_eq!(found.end, 18);
    }

    /// A minus-strand ORF must be reported in plus-strand coordinates so that
    /// it can be compared against features and edit intervals directly.
    #[test]
    fn finds_minus_strand_orf_in_plus_strand_coordinates() {
        let plus = "TTTATGGCTGCAGCCTAATTT";
        let d = dna(plus).reverse_complement();
        let orfs = find_orfs(&d, 3);
        let m = orfs
            .iter()
            .find(|o| o.strand == Strand::Minus)
            .expect("minus-strand ORF");
        assert_eq!(m.protein_string(), "MAAA");
        // Same span as the plus-strand case, mirrored by the revcomp.
        assert_eq!((m.start, m.end), (d.len() - 18, d.len() - 3));
    }

    #[test]
    fn short_incidental_frames_are_filtered_out() {
        let d = dna("ATGGCCTAA");
        assert!(!find_orfs(&d, 50).iter().any(|o| o.strand == Strand::Plus));
        assert!(find_orfs(&d, 2).iter().any(|o| o.strand == Strand::Plus));
    }

    /// A circular molecule may carry an ORF across its origin; the search must
    /// find it and must still terminate when no stop codon exists.
    #[test]
    fn circular_orf_crosses_the_origin_and_search_terminates() {
        // Stop codon placed at the start, ORF body at the end, so the frame
        // runs off the end and wraps to reach it.
        let d = Dna::parse("TAATTTATGGCTGCAGCC", Topology::Circular).unwrap();
        let orfs = find_orfs(&d, 3);
        let wrapped = orfs
            .iter()
            .find(|o| o.strand == Strand::Plus && o.start == 6)
            .expect("origin-crossing ORF");
        assert_eq!(wrapped.protein_string(), "MAAA");
        assert!(wrapped.has_stop);

        // No stop anywhere: must not hang, and must be marked as unterminated.
        let no_stop = Dna::parse("ATGGCCGCAGCT", Topology::Circular).unwrap();
        let found = find_orfs(&no_stop, 2);
        assert!(found.iter().all(|o| !o.has_stop));
    }

    #[test]
    fn frame_and_premature_stop_checks() {
        assert!(is_in_frame(300));
        assert!(!is_in_frame(301));
        assert!(!has_premature_stop(dna("ATGGCCTAA").bases()));
        assert!(has_premature_stop(dna("ATGTAAGCC").bases()));
        assert!(!has_premature_stop(dna("ATGGCC").bases()));
    }
}
