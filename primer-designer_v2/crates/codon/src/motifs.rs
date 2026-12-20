//! The sequence features a recoding can accidentally create or destroy.
//!
//! PRD section 7.7 lists what codon diversification has to account for:
//! amino acid equality, regulatory motifs, splice motifs, restriction sites,
//! RNA elements and codon usage. Amino acid equality is an invariant enforced
//! elsewhere; the rest are *findings*, and this module finds them so a variant
//! can be compared with what it replaced.
//!
//! The lists here are deliberately short and named. A long list of motifs
//! scraped from somewhere would give a false impression of coverage: what
//! matters is that every motif reported is one the researcher can check, and
//! that the report says plainly that the list is not exhaustive. A recoding
//! that destroys a regulatory element nobody listed is still a recoding that
//! destroyed it, so [`DISCLAIMER`] travels with every evaluation.
//!
//! The splice motifs are an approximation and are labelled as one. Real splice
//! site prediction is a scoring problem over position weight matrices, not a
//! string search, and pretending otherwise would be worse than saying so.

use dna_core::Nuc;

/// What every evaluation carries, because the motif lists are not exhaustive.
pub const DISCLAIMER: &str = "The motif, enzyme and splice lists are short and \
    named, not exhaustive: a recoding that destroys an element absent from them \
    is still a recoding that destroyed it. Splice motifs in particular are \
    matched as consensus strings, which is an approximation of a scoring \
    problem.";

/// One recognised thing, with where it sits.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Hit {
    pub name: &'static str,
    pub kind: Kind,
    /// 0-based, on the molecule searched.
    pub start: usize,
    pub len: usize,
    /// True when the match is on the reverse strand.
    pub reverse: bool,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    RestrictionSite,
    Regulatory,
    SpliceSignal,
}

impl Kind {
    pub fn as_str(self) -> &'static str {
        match self {
            Kind::RestrictionSite => "RESTRICTION_SITE",
            Kind::Regulatory => "REGULATORY",
            Kind::SpliceSignal => "SPLICE_SIGNAL",
        }
    }
}

/// A pattern to look for, as IUPAC text.
struct Pattern {
    name: &'static str,
    kind: Kind,
    /// IUPAC, so `GGTRAGT` matches GGTAAGT and GGTGAGT.
    sequence: &'static str,
}

/// Common cloning enzymes.
///
/// Chosen as the ones a recoding is most likely to be *asked* to remove, or to
/// create by accident in a plasmid someone is about to cut. Both strands are
/// searched, so the non-palindromic ones are covered without listing their
/// complements.
const ENZYMES: &[Pattern] = &[
    Pattern { name: "EcoRI", kind: Kind::RestrictionSite, sequence: "GAATTC" },
    Pattern { name: "BamHI", kind: Kind::RestrictionSite, sequence: "GGATCC" },
    Pattern { name: "HindIII", kind: Kind::RestrictionSite, sequence: "AAGCTT" },
    Pattern { name: "XhoI", kind: Kind::RestrictionSite, sequence: "CTCGAG" },
    Pattern { name: "SalI", kind: Kind::RestrictionSite, sequence: "GTCGAC" },
    Pattern { name: "KpnI", kind: Kind::RestrictionSite, sequence: "GGTACC" },
    Pattern { name: "SacI", kind: Kind::RestrictionSite, sequence: "GAGCTC" },
    Pattern { name: "XbaI", kind: Kind::RestrictionSite, sequence: "TCTAGA" },
    Pattern { name: "SpeI", kind: Kind::RestrictionSite, sequence: "ACTAGT" },
    Pattern { name: "NcoI", kind: Kind::RestrictionSite, sequence: "CCATGG" },
    Pattern { name: "NdeI", kind: Kind::RestrictionSite, sequence: "CATATG" },
    Pattern { name: "BglII", kind: Kind::RestrictionSite, sequence: "AGATCT" },
    Pattern { name: "PstI", kind: Kind::RestrictionSite, sequence: "CTGCAG" },
    Pattern { name: "EcoRV", kind: Kind::RestrictionSite, sequence: "GATATC" },
    Pattern { name: "HpaI", kind: Kind::RestrictionSite, sequence: "GTTAAC" },
    Pattern { name: "SmaI", kind: Kind::RestrictionSite, sequence: "CCCGGG" },
    Pattern { name: "ApaI", kind: Kind::RestrictionSite, sequence: "GGGCCC" },
    Pattern { name: "NotI", kind: Kind::RestrictionSite, sequence: "GCGGCCGC" },
    Pattern { name: "AscI", kind: Kind::RestrictionSite, sequence: "GGCGCGCC" },
    Pattern { name: "PacI", kind: Kind::RestrictionSite, sequence: "TTAATTAA" },
    // Type IIS, the Golden Gate enzymes: a new site inside an insert is the
    // classic way an assembly goes wrong.
    Pattern { name: "BsaI", kind: Kind::RestrictionSite, sequence: "GGTCTC" },
    Pattern { name: "BsmBI", kind: Kind::RestrictionSite, sequence: "CGTCTC" },
    Pattern { name: "BbsI", kind: Kind::RestrictionSite, sequence: "GAAGAC" },
    Pattern { name: "SapI", kind: Kind::RestrictionSite, sequence: "GCTCTTC" },
];

/// Regulatory elements a synonymous change can create or destroy.
const REGULATORY: &[Pattern] = &[
    Pattern { name: "TATA box", kind: Kind::Regulatory, sequence: "TATAAA" },
    Pattern { name: "polyadenylation signal", kind: Kind::Regulatory, sequence: "AATAAA" },
    Pattern { name: "E. coli -10 (Pribnow)", kind: Kind::Regulatory, sequence: "TATAAT" },
    Pattern { name: "E. coli -35", kind: Kind::Regulatory, sequence: "TTGACA" },
    Pattern { name: "Shine-Dalgarno", kind: Kind::Regulatory, sequence: "AGGAGG" },
    Pattern { name: "Kozak core", kind: Kind::Regulatory, sequence: "GCCACC" },
];

/// Splice consensus strings. An approximation, and labelled as one.
const SPLICE: &[Pattern] = &[
    Pattern { name: "5' splice donor consensus", kind: Kind::SpliceSignal, sequence: "AGGTRAGT" },
    Pattern { name: "3' splice acceptor consensus", kind: Kind::SpliceSignal, sequence: "YYYYNCAGG" },
    Pattern { name: "branch point consensus", kind: Kind::SpliceSignal, sequence: "CTRAY" },
];

fn parse_iupac(text: &str) -> Vec<Nuc> {
    text.bytes().filter_map(Nuc::from_ascii).collect()
}

/// Whether `window` satisfies `pattern`, where the pattern's ambiguity codes
/// denote the bases allowed at that position.
///
/// The direction matters and is easy to get backwards. `Nuc::could_equal` is
/// symmetric, which is wrong here: a pattern `R` (A or G) is satisfied by a
/// sequence `A`, but a pattern `A` is *not* satisfied by a sequence `R`,
/// because an ambiguous base in the molecule is not evidence of a match. So
/// the test is that the sequence base's bits are a subset of the pattern's.
fn matches(window: &[Nuc], pattern: &[Nuc]) -> bool {
    window.len() == pattern.len()
        && window
            .iter()
            .zip(pattern.iter())
            .all(|(base, allowed)| base.bits() & !allowed.bits() == 0 && base.bits() != 0)
}

fn revcomp(bases: &[Nuc]) -> Vec<Nuc> {
    bases.iter().rev().map(|b| b.complement()).collect()
}

fn scan_one(bases: &[Nuc], pattern: &Pattern, out: &mut Vec<Hit>) {
    let needle = parse_iupac(pattern.sequence);
    if needle.is_empty() || bases.len() < needle.len() {
        return;
    }
    let reverse_needle = revcomp(&needle);
    let palindromic = reverse_needle == needle;
    for start in 0..=bases.len() - needle.len() {
        let window = &bases[start..start + needle.len()];
        if matches(window, &needle) {
            out.push(Hit {
                name: pattern.name,
                kind: pattern.kind,
                start,
                len: needle.len(),
                reverse: false,
            });
        } else if !palindromic && matches(window, &reverse_needle) {
            out.push(Hit {
                name: pattern.name,
                kind: pattern.kind,
                start,
                len: needle.len(),
                reverse: true,
            });
        }
    }
}

/// Every hit in `bases`, sorted by position then name.
pub fn scan(bases: &[Nuc]) -> Vec<Hit> {
    let mut out = Vec::new();
    for group in [ENZYMES, REGULATORY, SPLICE] {
        for pattern in group {
            scan_one(bases, pattern, &mut out);
        }
    }
    out.sort_by(|a, b| a.start.cmp(&b.start).then(a.name.cmp(b.name)));
    out
}

/// Looks up an enzyme's recognition sequence by name, case-insensitively.
pub fn enzyme(name: &str) -> Option<(&'static str, Vec<Nuc>)> {
    ENZYMES
        .iter()
        .find(|e| e.name.eq_ignore_ascii_case(name.trim()))
        .map(|e| (e.name, parse_iupac(e.sequence)))
}

/// Every enzyme name the engine knows, so a UI need not hard-code them.
pub fn enzyme_names() -> Vec<&'static str> {
    ENZYMES.iter().map(|e| e.name).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use dna_core::{Dna, Topology};

    fn bases(text: &str) -> Vec<Nuc> {
        Dna::parse(text, Topology::Linear).unwrap().bases().to_vec()
    }

    #[test]
    fn a_palindromic_site_is_found_once_not_twice() {
        // GAATTC is its own reverse complement.
        let found = scan(&bases("AAAAGAATTCAAAA"));
        let eco: Vec<&Hit> = found.iter().filter(|h| h.name == "EcoRI").collect();
        assert_eq!(eco.len(), 1, "a palindrome is one site: {eco:?}");
        assert_eq!(eco[0].start, 4);
        assert!(!eco[0].reverse);
    }

    /// A non-palindromic site has to be found on either strand: a BsaI site
    /// pointing the other way cuts just the same.
    #[test]
    fn a_non_palindromic_site_is_found_on_both_strands() {
        let forward = scan(&bases("AAAAGGTCTCAAAA"));
        let bsa: Vec<&Hit> = forward.iter().filter(|h| h.name == "BsaI").collect();
        assert_eq!(bsa.len(), 1);
        assert!(!bsa[0].reverse);

        // GAGACC is the reverse complement of GGTCTC.
        let reverse = scan(&bases("AAAAGAGACCAAAA"));
        let bsa: Vec<&Hit> = reverse.iter().filter(|h| h.name == "BsaI").collect();
        assert_eq!(bsa.len(), 1, "the site on the other strand still cuts");
        assert!(bsa[0].reverse);
    }

    /// An ambiguity code in the *pattern* widens what matches; an ambiguity
    /// code in the *molecule* is not evidence of a match. Getting this
    /// backwards would report a site wherever an N appeared.
    #[test]
    fn ambiguity_widens_the_pattern_but_not_the_molecule() {
        // The donor consensus AGGTRAGT allows A or G at position 5.
        assert!(scan(&bases("TTAGGTAAGTTT"))
            .iter()
            .any(|h| h.name == "5' splice donor consensus"));
        assert!(scan(&bases("TTAGGTGAGTTT"))
            .iter()
            .any(|h| h.name == "5' splice donor consensus"));
        // But a T there does not.
        assert!(!scan(&bases("TTAGGTTAGTTT"))
            .iter()
            .any(|h| h.name == "5' splice donor consensus"));

        // A run of N must not match anything: an unknown base is not a site.
        let ns = scan(&bases(&"N".repeat(40)));
        assert!(ns.is_empty(), "N is not evidence of a site: {ns:?}");

        // Nor does a partially ambiguous window satisfy an exact pattern.
        assert!(!scan(&bases("AAAAGAANTCAAAA"))
            .iter()
            .any(|h| h.name == "EcoRI"));
    }

    #[test]
    fn regulatory_and_splice_motifs_are_found_and_named() {
        let found = scan(&bases("GGGTATAAAGGGAATAAAGGGAGGAGGGGG"));
        let names: Vec<&str> = found.iter().map(|h| h.name).collect();
        assert!(names.contains(&"TATA box"), "{names:?}");
        assert!(names.contains(&"polyadenylation signal"), "{names:?}");
        assert!(names.contains(&"Shine-Dalgarno"), "{names:?}");
        for h in &found {
            assert!(matches!(
                h.kind,
                Kind::Regulatory | Kind::RestrictionSite | Kind::SpliceSignal
            ));
        }
    }

    #[test]
    fn a_sequence_with_nothing_in_it_reports_nothing() {
        // A homopolymer cannot contain any of the listed motifs.
        assert!(scan(&bases(&"A".repeat(60))).is_empty());
    }

    #[test]
    fn enzymes_are_looked_up_by_name_and_listed() {
        let (name, site) = enzyme("ecori").expect("case-insensitive lookup");
        assert_eq!(name, "EcoRI");
        assert_eq!(site, bases("GAATTC"));
        assert!(enzyme("NotAnEnzyme").is_none());
        let all = enzyme_names();
        assert!(all.len() >= 20);
        assert!(all.contains(&"BsmBI"));
        // No duplicates, or a removal request would be ambiguous.
        let mut sorted = all.clone();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(sorted.len(), all.len());
    }

    #[test]
    fn hits_come_back_in_position_order() {
        let found = scan(&bases("GAATTCAAAAGGATCCAAAAAAGCTT"));
        let positions: Vec<usize> = found.iter().map(|h| h.start).collect();
        let mut sorted = positions.clone();
        sorted.sort_unstable();
        assert_eq!(positions, sorted);
    }
}
