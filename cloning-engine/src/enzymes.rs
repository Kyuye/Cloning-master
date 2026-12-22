//! Layer 1 & Layer 3: Restriction enzymes (NEB Type IIP / Type IIS / DpnI),
//! circular digestion, `DsFragment` ligation compatibility (5'-P, sticky/blunt,
//! directional uniqueness), and diagnostic RFLP gel distinguishability.

#![forbid(unsafe_code)]

use crate::base::{circular_slice, parse_strand, revcomp, Base};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EndKind {
    Blunt,
    Overhang5(Vec<Base>),
    Overhang3(Vec<Base>),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Terminus {
    pub kind: EndKind,
    pub has_5p: bool,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Enzyme {
    pub name: &'static str,
    pub site: &'static str,
    /// Top-strand cut offset from recognition site start.
    pub top_cut: isize,
    /// Bottom-strand cut offset from recognition site start.
    pub bot_cut: isize,
    /// Recommended extra 5' clamp bases when placing this site on a PCR primer (NEB chart).
    pub primer_clamp_bp: usize,
    pub is_type_iis: bool,
}

pub fn neb_standard_enzymes() -> Vec<Enzyme> {
    vec![
        Enzyme { name: "EcoRI",  site: "GAATTC", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "BamHI",  site: "GGATCC", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "HindIII",site: "AAGCTT", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "XhoI",   site: "CTCGAG", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "NotI",   site: "GCGGCCGC", top_cut: 2, bot_cut: 6, primer_clamp_bp: 8, is_type_iis: false },
        Enzyme { name: "SacI",   site: "GAGCTC", top_cut: 5, bot_cut: 1, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "NcoI",   site: "CCATGG", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "XbaI",   site: "TCTAGA", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "NheI",   site: "GCTAGC", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "KpnI",   site: "GGTACC", top_cut: 5, bot_cut: 1, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "SalI",   site: "GTCGAC", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "SpeI",   site: "ACTAGT", top_cut: 1, bot_cut: 5, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "PstI",   site: "CTGCAG", top_cut: 5, bot_cut: 1, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "EcoRV",  site: "GATATC", top_cut: 3, bot_cut: 3, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "SmaI",   site: "CCCGGG", top_cut: 3, bot_cut: 3, primer_clamp_bp: 6, is_type_iis: false },
        Enzyme { name: "BsaI",   site: "GGTCTC", top_cut: 7, bot_cut: 11, primer_clamp_bp: 6, is_type_iis: true },
        Enzyme { name: "BsmBI",  site: "CGTCTC", top_cut: 7, bot_cut: 11, primer_clamp_bp: 6, is_type_iis: true },
        Enzyme { name: "BbsI",   site: "GAAGAC", top_cut: 8, bot_cut: 12, primer_clamp_bp: 6, is_type_iis: true },
    ]
}

pub fn find_enzyme(name: &str) -> Option<Enzyme> {
    neb_standard_enzymes()
        .into_iter()
        .find(|e| e.name.eq_ignore_ascii_case(name))
}

/// Finds all 0-based circular recognition site positions (top strand; for non-palindromic
/// Type IIS enzymes also scans the reverse-complement recognition motif).
pub fn find_circular_sites(seq: &[Base], enzyme: &Enzyme) -> Vec<usize> {
    let site = parse_strand(enzyme.site).expect("valid static enzyme site");
    let rsite = revcomp(&site);
    let n = seq.len();
    let k = site.len();
    if n == 0 || k == 0 {
        return Vec::new();
    }
    let mut hits = Vec::new();
    for i in 0..n {
        let w = circular_slice(seq, i, k);
        if w == site || (!enzyme.is_type_iis && w == rsite) || (enzyme.is_type_iis && w == rsite) {
            hits.push(i);
        }
    }
    hits
}

/// Counts `GATC` (Dam methylation / DpnI) sites on a circular plasmid.
pub fn count_circular_gatc(seq: &[Base]) -> usize {
    let gatc = [Base::G, Base::A, Base::T, Base::C];
    let n = seq.len();
    if n < 4 {
        return 0;
    }
    (0..n)
        .filter(|&i| circular_slice(seq, i, 4).as_slice() == gatc)
        .count()
}

/// Computes sorted agarose-gel fragment sizes (bp) when digesting a circular plasmid with `enzyme`.
pub fn circular_digest_bands(seq: &[Base], enzyme: &Enzyme) -> Vec<usize> {
    let n = seq.len();
    let mut cuts: Vec<usize> = find_circular_sites(seq, enzyme)
        .into_iter()
        .map(|pos| ((pos as isize + enzyme.top_cut).rem_euclid(n as isize)) as usize)
        .collect();
    cuts.sort_unstable();
    cuts.dedup();
    if cuts.is_empty() {
        return vec![n];
    }
    if cuts.len() == 1 {
        return vec![n];
    }
    let mut bands = Vec::with_capacity(cuts.len());
    for i in 0..cuts.len() {
        let next = if i + 1 < cuts.len() {
            cuts[i + 1]
        } else {
            cuts[0] + n
        };
        bands.push(next - cuts[i]);
    }
    bands.sort_unstable();
    bands
}

/// Exact `profilesDistinguishable` matching `lean/CloningSpec/MasterGate.lean` (Deep Axiom 4).
pub fn profiles_distinguishable(b1: &[usize], b2: &[usize], min_diff_bp: usize) -> bool {
    if b1.len() != b2.len() {
        return true;
    }
    b1.iter()
        .zip(b2.iter())
        .any(|(&x, &y)| x.abs_diff(y) >= min_diff_bp)
}

/// Finds the cleanest diagnostic single-enzyme RFLP distinguishing `source` from `target`.
#[derive(Clone, Debug)]
pub struct DiagnosticRflp {
    pub enzyme_name: &'static str,
    pub source_bands: Vec<usize>,
    pub target_bands: Vec<usize>,
}

pub fn find_diagnostic_rflp(
    source: &[Base],
    target: &[Base],
    min_diff_bp: usize,
) -> Option<DiagnosticRflp> {
    for enz in neb_standard_enzymes() {
        if enz.is_type_iis {
            continue;
        }
        let b_src = circular_digest_bands(source, &enz);
        let b_tgt = circular_digest_bands(target, &enz);
        // Prefer band-count shift (e.g. SacI 2 bands -> 1 band) or big band delta.
        if b_src.len() != b_tgt.len()
            && b_src.len() <= 4
            && b_tgt.len() <= 4
            && profiles_distinguishable(&b_src, &b_tgt, min_diff_bp)
        {
            return Some(DiagnosticRflp {
                enzyme_name: enz.name,
                source_bands: b_src,
                target_bands: b_tgt,
            });
        }
    }
    for enz in neb_standard_enzymes() {
        if enz.is_type_iis {
            continue;
        }
        let b_src = circular_digest_bands(source, &enz);
        let b_tgt = circular_digest_bands(target, &enz);
        if b_src.len() <= 5
            && b_tgt.len() <= 5
            && profiles_distinguishable(&b_src, &b_tgt, min_diff_bp)
        {
            return Some(DiagnosticRflp {
                enzyme_name: enz.name,
                source_bands: b_src,
                target_bands: b_tgt,
            });
        }
    }
    None
}

/// Exact T4 ligation compatibility between right terminus of fragment A and left terminus of B,
/// matching `endsCompatible` in `lean/CloningSpec/T4Cloning.lean` (including 5'-P check!).
pub fn ends_compatible(right_a: &Terminus, left_b: &Terminus) -> bool {
    if !right_a.has_5p && !left_b.has_5p {
        return false;
    }
    match (&right_a.kind, &left_b.kind) {
        (EndKind::Blunt, EndKind::Blunt) => true,
        (EndKind::Overhang5(a), EndKind::Overhang5(b)) => a == b,
        (EndKind::Overhang3(a), EndKind::Overhang3(b)) => a == b,
        _ => false,
    }
}

/// Returns the sticky/blunt `EndKind` produced by digesting with a Type IIP enzyme.
pub fn type_iip_end_kind(enzyme: &Enzyme) -> EndKind {
    let site = parse_strand(enzyme.site).expect("valid site");
    if enzyme.top_cut == enzyme.bot_cut {
        EndKind::Blunt
    } else if enzyme.top_cut < enzyme.bot_cut {
        EndKind::Overhang5(site[enzyme.top_cut as usize..enzyme.bot_cut as usize].to_vec())
    } else {
        EndKind::Overhang3(site[enzyme.bot_cut as usize..enzyme.top_cut as usize].to_vec())
    }
}
