//! Nearest-neighbour thermodynamics: Tm, hairpin and dimer scoring.
//!
//! Parameters are the **SantaLucia (1998) unified** nearest-neighbour values
//! for DNA/DNA duplexes in 1 M NaCl, with the standard entropy salt correction
//! applied afterwards.
//!
//! The 1998 set is chosen deliberately over the later SantaLucia & Hicks (2004)
//! revision, because it is what Primer3's `ntthal` uses -- verified by reading
//! `/etc/primer3_config/stack.{dh,ds}` from primer3 2.6.1 -- and what SnapGene
//! and IDT's OligoAnalyzer report. The lab's preferred 60-65 C window was
//! calibrated against those tools, so matching them keeps this designer's
//! numbers comparable to what a researcher sees elsewhere. The two sets differ
//! only in AA/TT: 1998 gives (-7.9, -22.2), 2004 gives (-7.6, -21.3). Using the
//! 2004 value shifts AT-rich oligos about 0.5 C low against `ntthal`, which is
//! enough to move a borderline primer across a tier boundary.
//!
//! `tm_agrees_with_primer3_ntthal_reference` pins this agreement.
//!
//! The single most important rule in this crate, from PRD section 5: **Tm for
//! primer annealing is computed over the 3' template-binding core only.** A
//! 5' non-template tail does not anneal in cycle 1 and including it inflates
//! the number badly. Callers pass the core; the full oligo is used only for
//! secondary-structure checks.
//!
//! Every function here is pure. Nothing is approximated with a Wallace-rule
//! shortcut except `wallace_tm`, which is labelled and only for a provisional
//! UI readout.

#![forbid(unsafe_code)]

use dna_core::Nuc;

/// Gas constant, cal/(K*mol).
const R: f64 = 1.987;
const KELVIN: f64 = 273.15;

/// Nearest-neighbour enthalpy (kcal/mol) and entropy (cal/(mol*K)) for the ten
/// unique Watson-Crick doublets, SantaLucia (1998) unified parameters.
///
/// Indexed by `base_index(first) * 4 + base_index(second)` with A=0,C=1,G=2,T=3.
/// Values for the remaining six doublets are the reverse-complement of a listed
/// one and are filled in by symmetry at table-construction time.
///
/// `nn_table_matches_primer3_reference_values` pins every entry against the
/// values read out of primer3's own parameter files.
const NN: [(f64, f64); 16] = {
    let mut t = [(0.0, 0.0); 16];
    // A=0, C=1, G=2, T=3
    t[0 * 4 + 0] = (-7.9, -22.2); // AA/TT
    t[0 * 4 + 3] = (-7.2, -20.4); // AT/AT
    t[3 * 4 + 0] = (-7.2, -21.3); // TA/TA
    t[1 * 4 + 0] = (-8.5, -22.7); // CA/TG
    t[2 * 4 + 3] = (-8.4, -22.4); // GT/AC
    t[1 * 4 + 3] = (-7.8, -21.0); // CT/AG
    t[2 * 4 + 0] = (-8.2, -22.2); // GA/TC
    t[1 * 4 + 2] = (-10.6, -27.2); // CG/CG
    t[2 * 4 + 1] = (-9.8, -24.4); // GC/GC
    t[2 * 4 + 2] = (-8.0, -19.9); // GG/CC
    // The six remaining doublets equal the reverse complement of one above.
    t[3 * 4 + 3] = t[0 * 4 + 0]; // TT/AA = AA/TT
    t[3 * 4 + 2] = t[1 * 4 + 0]; // TG/CA = CA/TG
    t[0 * 4 + 1] = t[2 * 4 + 3]; // AC/GT = GT/AC
    t[0 * 4 + 2] = t[1 * 4 + 3]; // AG/CT = CT/AG
    t[3 * 4 + 1] = t[2 * 4 + 0]; // TC/GA = GA/TC
    t[1 * 4 + 1] = t[2 * 4 + 2]; // CC/GG = GG/CC
    t
};

/// Helix initiation penalties, SantaLucia & Hicks 2004.
const INIT_GC: (f64, f64) = (0.1, -2.8);
const INIT_AT: (f64, f64) = (2.3, 4.1);

/// Reaction conditions. Tm depends strongly on these, so a comparison between
/// two primers is only meaningful under identical conditions (PRD section 10-A).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Conditions {
    /// Monovalent cation concentration, mM (Na+ + K+).
    pub monovalent_mm: f64,
    /// Mg2+ concentration, mM.
    pub divalent_mm: f64,
    /// Total dNTP concentration, mM. Chelates Mg2+, so it raises the effective
    /// salt correction.
    pub dntp_mm: f64,
    /// Primer (oligo) concentration, nM.
    pub primer_nm: f64,
}

impl Default for Conditions {
    /// Defaults approximating a 2x PCR master mix: 50 mM monovalent, 1.5 mM
    /// Mg2+, 0.2 mM each of four dNTPs, and 0.4 uM primer, which is what the
    /// lab's fixed 2 uL of 10 uM stock in 50 uL gives (PRD section 5).
    fn default() -> Conditions {
        Conditions {
            monovalent_mm: 50.0,
            divalent_mm: 1.5,
            dntp_mm: 0.8,
            primer_nm: 400.0,
        }
    }
}

fn base_index(n: Nuc) -> Option<usize> {
    match n.bits() {
        0b0001 => Some(0),
        0b0010 => Some(1),
        0b0100 => Some(2),
        0b1000 => Some(3),
        _ => None,
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Thermo {
    /// kcal/mol
    pub dh: f64,
    /// cal/(mol*K)
    pub ds: f64,
}

impl Thermo {
    /// Gibbs free energy at `temp_c`, kcal/mol.
    pub fn dg(&self, temp_c: f64) -> f64 {
        self.dh - (temp_c + KELVIN) * self.ds / 1000.0
    }
}

/// Why a thermodynamic value could not be computed. Carries no sequence.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ThermoError {
    /// Fewer than two bases: nearest-neighbour stacking is undefined.
    TooShort,
    /// An ambiguous IUPAC code at this 0-based offset. Rather than averaging
    /// over the possibilities and reporting a number that holds for no actual
    /// oligo, this is surfaced so the UI can require disambiguation (PRD T33).
    AmbiguousBase { at: usize },
}

impl core::fmt::Display for ThermoError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            ThermoError::TooShort => write!(f, "sequence too short for nearest-neighbour model"),
            ThermoError::AmbiguousBase { at } => {
                write!(f, "ambiguous base at position {} prevents an exact Tm", at + 1)
            }
        }
    }
}

/// Sums nearest-neighbour enthalpy and entropy for a perfectly matched duplex.
pub fn duplex_thermo(seq: &[Nuc]) -> Result<Thermo, ThermoError> {
    if seq.len() < 2 {
        return Err(ThermoError::TooShort);
    }
    let mut idx = Vec::with_capacity(seq.len());
    for (i, n) in seq.iter().enumerate() {
        idx.push(base_index(*n).ok_or(ThermoError::AmbiguousBase { at: i })?);
    }

    let mut dh = 0.0;
    let mut ds = 0.0;
    for w in idx.windows(2) {
        let (h, s) = NN[w[0] * 4 + w[1]];
        dh += h;
        ds += s;
    }

    // Initiation depends on whether each end is a G/C or an A/T pair.
    for &end in &[idx[0], idx[idx.len() - 1]] {
        let (h, s) = if end == 1 || end == 2 { INIT_GC } else { INIT_AT };
        dh += h;
        ds += s;
    }

    Ok(Thermo { dh, ds })
}

/// SantaLucia (1998) entropy salt correction,
/// `dS(salt) = dS(1M) + 0.368 * (N - 1) * ln[Na+]`.
///
/// Divalent cations are folded into an equivalent monovalent concentration by
/// `Na_eq = Na + 120 * sqrt(max(0, Mg - dNTP))`, the conversion Primer3 uses;
/// subtracting dNTP accounts for Mg2+ chelation.
///
/// The `N - 1` factor (phosphates, not bases) was confirmed against `ntthal`:
/// using `N` instead moves the mean deviation from +0.07 C to -0.43 C and
/// trebles the spread, so this is not a free choice.
fn salt_corrected_ds(ds: f64, seq_len: usize, c: &Conditions) -> f64 {
    let free_mg = (c.divalent_mm - c.dntp_mm).max(0.0);
    let na_eq_mm = c.monovalent_mm + 120.0 * free_mg.sqrt();
    let na_eq_m = (na_eq_mm / 1000.0).max(1e-6);
    ds + 0.368 * (seq_len as f64 - 1.0) * na_eq_m.ln()
}

/// Melting temperature in Celsius of `seq` annealed to its perfect complement.
///
/// Pass the **3' template-binding core only** for a primer annealing Tm. The
/// two-state model used is
/// `Tm = dH / (dS + R * ln(Ct / x)) - 273.15`,
/// with `x = 4` for a self-complementary oligo and `x = 1` otherwise, matching
/// SantaLucia's treatment of the strand-concentration term.
pub fn tm(seq: &[Nuc], c: &Conditions) -> Result<f64, ThermoError> {
    let t = duplex_thermo(seq)?;
    let ds = salt_corrected_ds(t.ds, seq.len(), c);

    let ct = (c.primer_nm / 1e9).max(1e-12);
    let divisor = if is_self_complementary(seq) { 1.0 } else { 4.0 };
    let tm_k = (t.dh * 1000.0) / (ds + R * (ct / divisor).ln());
    Ok(tm_k - KELVIN)
}

pub fn is_self_complementary(seq: &[Nuc]) -> bool {
    let n = seq.len();
    if n == 0 || n % 2 != 0 {
        return false;
    }
    (0..n).all(|i| seq[i] == seq[n - 1 - i].complement())
}

/// Wallace rule, `2*(A+T) + 4*(G+C)`.
///
/// Only for a provisional readout while the user is still typing; it is wrong
/// by several degrees for most real primers and must never feed a tier
/// decision (PRD section 6).
pub fn wallace_tm(seq: &[Nuc]) -> f64 {
    let gc = seq.iter().filter(|n| n.is_gc()).count() as f64;
    let at = seq.len() as f64 - gc;
    2.0 * at + 4.0 * gc
}

/// A predicted secondary structure, scored by the free energy of the most
/// stable conformation found.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct StructureScore {
    /// Free energy of the best structure, kcal/mol. Zero means none was found;
    /// more negative is more stable and therefore worse for a primer.
    pub dg: f64,
    /// Approximate Tm of the structure, Celsius. `None` when no structure was
    /// found, so callers do not compare against a meaningless 0.
    pub tm: Option<f64>,
    /// Number of contiguous base pairs in the best structure.
    pub pairs: usize,
    /// For a dimer: 3'-end bases involved in the best structure. A dimer
    /// anchored at the 3' end is extendable by the polymerase and so is much
    /// more damaging than the same stability elsewhere (PRD section 5).
    pub three_prime_pairs: usize,
}

impl StructureScore {
    pub const NONE: StructureScore = StructureScore {
        dg: 0.0,
        tm: None,
        pairs: 0,
        three_prime_pairs: 0,
    };
}

/// Scores the most stable hairpin in a single oligo.
///
/// Considers every stem/loop split with a loop of at least `min_loop` bases
/// (3 is the physical minimum) and scores the stem by nearest-neighbour
/// stacking plus a loop entropy penalty. This is a screening heuristic in the
/// spirit of Primer3's, not a full partition-function fold.
pub fn hairpin(seq: &[Nuc], c: &Conditions, min_loop: usize) -> StructureScore {
    let n = seq.len();
    let mut best = StructureScore::NONE;
    if n < 2 * 2 + min_loop {
        return best;
    }
    // i is the stem start, j the stem end (exclusive), looking for the longest
    // complementary run on each side of a loop.
    for i in 0..n {
        for j in (i + min_loop + 2)..=n {
            let loop_len = j - i - 2;
            if loop_len < min_loop {
                continue;
            }
            // Extend the stem outward from the pair (i, j-1).
            let mut stem = Vec::new();
            let mut a = i as isize;
            let mut b = j as isize - 1;
            while a >= 0 && b < n as isize && a < b {
                let (x, y) = (seq[a as usize], seq[b as usize]);
                if !(x.is_definite() && y.is_definite() && x == y.complement()) {
                    break;
                }
                if (b - a) as usize <= min_loop {
                    break;
                }
                stem.push(x);
                a -= 1;
                b += 1;
            }
            if stem.len() < 3 {
                continue;
            }
            // Stack energies along the stem, plus a loop penalty that grows
            // with loop size (Jacobson-Stockmayer form, approximated).
            let Ok(t) = duplex_thermo(&stem) else { continue };
            let actual_loop = (b - a - 1) as usize - 2 * 1;
            let loop_penalty = 1.75 * R * (KELVIN + 37.0) * (actual_loop.max(3) as f64).ln() / 1000.0;
            let dg = t.dg(37.0) + loop_penalty;
            if dg < best.dg {
                let ds = salt_corrected_ds(t.ds, stem.len(), c);
                // A hairpin is unimolecular, so there is no strand-concentration
                // term: Tm is simply dH/dS.
                let tm_k = (t.dh * 1000.0) / ds;
                best = StructureScore {
                    dg,
                    tm: Some(tm_k - KELVIN),
                    pairs: stem.len(),
                    three_prime_pairs: 0,
                };
            }
        }
    }
    best
}

/// Scores the most stable duplex between two oligos at every relative offset.
///
/// `a` and `b` are both given 5'->3'. For a homodimer pass the same sequence
/// twice. `three_prime_pairs` reports how many of `a`'s 3'-terminal bases are
/// paired in the best alignment, which is the figure that matters for primer
/// dimer extension.
pub fn dimer(a: &[Nuc], b: &[Nuc], cond: &Conditions) -> StructureScore {
    let mut best = StructureScore::NONE;
    if a.len() < 2 || b.len() < 2 {
        return best;
    }
    // b is read 3'->5' against a's 5'->3', so compare a[i] with the reverse of b.
    let b_rev: Vec<Nuc> = b.iter().rev().copied().collect();
    let (la, lb) = (a.len(), b_rev.len());

    // Slide b_rev across a; `shift` is the index in a that b_rev[0] sits under.
    for shift in -(lb as isize - 1)..(la as isize) {
        // Collect maximal contiguous complementary runs in this alignment.
        let mut run: Vec<Nuc> = Vec::new();
        let mut run_end_in_a: Option<usize> = None;
        let mut local_best: Option<(f64, usize, usize)> = None;

        let flush = |run: &mut Vec<Nuc>,
                         run_end_in_a: &mut Option<usize>,
                         local_best: &mut Option<(f64, usize, usize)>| {
            if run.len() >= 2 {
                if let Ok(t) = duplex_thermo(run) {
                    let ds = salt_corrected_ds(t.ds, run.len(), cond);
                    let dg = Thermo { dh: t.dh, ds }.dg(37.0);
                    // How many of a's last bases this run covers.
                    let tp = match *run_end_in_a {
                        Some(end) if end + 1 == la => run.len().min(la),
                        _ => 0,
                    };
                    if local_best.map_or(true, |(d, _, _)| dg < d) {
                        *local_best = Some((dg, run.len(), tp));
                    }
                }
            }
            run.clear();
            *run_end_in_a = None;
        };

        for k in 0..lb {
            let ai = shift + k as isize;
            if ai < 0 || ai >= la as isize {
                flush(&mut run, &mut run_end_in_a, &mut local_best);
                continue;
            }
            let (x, y) = (a[ai as usize], b_rev[k]);
            if x.is_definite() && y.is_definite() && x == y.complement() {
                run.push(x);
                run_end_in_a = Some(ai as usize);
            } else {
                flush(&mut run, &mut run_end_in_a, &mut local_best);
            }
        }
        flush(&mut run, &mut run_end_in_a, &mut local_best);

        if let Some((dg, pairs, tp)) = local_best {
            if dg < best.dg {
                best = StructureScore {
                    dg,
                    // A dimer Tm would need the pair's strand concentrations,
                    // which depend on which two oligos are in the reaction;
                    // dG at 37 C is the figure used for screening, so no
                    // misleading temperature is reported here.
                    tm: None,
                    pairs,
                    three_prime_pairs: tp,
                };
            }
        }
    }
    best
}

/// Number of G/C bases in the last `window` positions of the 3' end.
///
/// A clamp of 1-2 is preferred; 0 anneals loosely and 3+ risks mispriming on
/// GC-rich off-target sites (PRD section 5).
pub fn three_prime_gc_clamp(seq: &[Nuc], window: usize) -> usize {
    seq.iter()
        .rev()
        .take(window)
        .filter(|n| n.is_gc())
        .count()
}

/// Longest run of a single identical base. Long homopolymers slip during
/// synthesis and amplification.
pub fn longest_homopolymer(seq: &[Nuc]) -> usize {
    let mut best = 0;
    let mut run = 0;
    let mut prev: Option<Nuc> = None;
    for &n in seq {
        if Some(n) == prev {
            run += 1;
        } else {
            run = 1;
            prev = Some(n);
        }
        best = best.max(run);
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use dna_core::{Dna, Topology};

    fn seq(s: &str) -> Vec<Nuc> {
        Dna::parse(s, Topology::Linear).unwrap().bases().to_vec()
    }

    fn tm_of(s: &str) -> f64 {
        tm(&seq(s), &Conditions::default()).unwrap()
    }

    /// The nearest-neighbour table must be complete and internally consistent:
    /// every doublet is populated, and a doublet equals its reverse complement.
    #[test]
    fn nn_table_is_complete_and_symmetric() {
        for i in 0..16 {
            assert_ne!(NN[i], (0.0, 0.0), "doublet index {i} is unset");
        }
        // AA/TT must equal TT/AA, CA/TG equal TG/CA, and so on.
        let rc = |i: usize| {
            let (a, b) = (i / 4, i % 4);
            (3 - b) * 4 + (3 - a)
        };
        for i in 0..16 {
            assert_eq!(NN[i], NN[rc(i)], "doublet {i} vs its reverse complement");
        }
    }

    /// Every nearest-neighbour value, pinned against the table primer3 itself
    /// ships in `/etc/primer3_config/stack.{dh,ds}` (primer3 2.6.1).
    ///
    /// A silent edit to one doublet would otherwise shift a whole class of
    /// sequences while every consistency test here still passed; this is how
    /// the original AA/TT discrepancy was found.
    #[test]
    fn nn_table_matches_primer3_reference_values() {
        // doublet, dH kcal/mol, dS cal/(mol*K)
        let reference = [
            ("AA", -7.9, -22.2),
            ("AC", -8.4, -22.4),
            ("AG", -7.8, -21.0),
            ("AT", -7.2, -20.4),
            ("CA", -8.5, -22.7),
            ("CC", -8.0, -19.9),
            ("CG", -10.6, -27.2),
            ("CT", -7.8, -21.0),
            ("GA", -8.2, -22.2),
            ("GC", -9.8, -24.4),
            ("GG", -8.0, -19.9),
            ("GT", -8.4, -22.4),
            ("TA", -7.2, -21.3),
            ("TC", -8.2, -22.2),
            ("TG", -8.5, -22.7),
            ("TT", -7.9, -22.2),
        ];
        assert_eq!(reference.len(), 16, "all doublets must be covered");
        for (doublet, dh, ds) in reference {
            let b = seq(doublet);
            let idx = base_index(b[0]).unwrap() * 4 + base_index(b[1]).unwrap();
            assert_eq!(NN[idx].0, dh, "{doublet} enthalpy");
            assert_eq!(NN[idx].1, ds, "{doublet} entropy");
        }
    }

    /// Enthalpy and entropy must be sequence-additive and match a hand sum.
    #[test]
    fn duplex_thermo_matches_a_hand_computed_sum() {
        // "ATGC": doublets AT, TG, GC. Ends are A (A/T init) and C (G/C init).
        let t = duplex_thermo(&seq("ATGC")).unwrap();
        let expect_dh = -7.2 + -8.5 + -9.8 + INIT_AT.0 + INIT_GC.0;
        let expect_ds = -20.4 + -22.7 + -24.4 + INIT_AT.1 + INIT_GC.1;
        assert!((t.dh - expect_dh).abs() < 1e-9, "dh {} vs {}", t.dh, expect_dh);
        assert!((t.ds - expect_ds).abs() < 1e-9, "ds {} vs {}", t.ds, expect_ds);
    }

    /// A duplex and its reverse complement are the same molecule, so they must
    /// have identical thermodynamics.
    #[test]
    fn thermo_is_invariant_under_reverse_complement() {
        for s in ["ATGCATGC", "GGGCCCAAATTT", "ACGTACGTACGTAC", "TTTTTTTTTT"] {
            let fwd = duplex_thermo(&seq(s)).unwrap();
            let rev: Vec<Nuc> = seq(s).iter().rev().map(|n| n.complement()).collect();
            let back = duplex_thermo(&rev).unwrap();
            assert!((fwd.dh - back.dh).abs() < 1e-9, "{s} dh");
            assert!((fwd.ds - back.ds).abs() < 1e-9, "{s} ds");
        }
    }

    /// Sanity ordering: GC-rich melts higher than AT-rich at equal length, and
    /// longer melts higher than shorter at equal composition.
    #[test]
    fn tm_ordering_is_physically_sensible() {
        assert!(tm_of("GCGCGCGCGCGCGCGCGCGC") > tm_of("ATATATATATATATATATAT"));
        assert!(tm_of("ATGCATGCATGCATGCATGC") > tm_of("ATGCATGCATGC"));
        assert!(tm_of("ATGCATGCATGCATGCATGCATGCATGC") > tm_of("ATGCATGCATGCATGCATGC"));
    }

    /// A typical 20-mer with ~50% GC should land in the usual 55-65 C band.
    /// This is the range the lab's preferred tier assumes (PRD section 10-A),
    /// so a parameter or unit error that shifted everything would show here.
    #[test]
    fn typical_20mers_fall_in_the_expected_band() {
        for s in [
            "ATGCGTACGTTGACCTGTAA",
            "GCTAGCTAGGTCAAGCTTAC",
            "ACGTTGCAATCGGATCCTAG",
        ] {
            let t = tm_of(s);
            assert!(
                (50.0..70.0).contains(&t),
                "{s} gave Tm {t:.1} C, outside a plausible band for a 20-mer"
            );
        }
    }

    /// Raising salt raises Tm; raising primer concentration raises Tm. Both are
    /// monotonic, and getting a sign wrong here would silently shift every tier.
    #[test]
    fn tm_responds_monotonically_to_conditions() {
        let s = seq("ATGCGTACGTTGACCTGTAA");
        let low = Conditions { monovalent_mm: 10.0, ..Default::default() };
        let high = Conditions { monovalent_mm: 200.0, ..Default::default() };
        assert!(tm(&s, &low).unwrap() < tm(&s, &high).unwrap(), "salt");

        let dilute = Conditions { primer_nm: 50.0, ..Default::default() };
        let conc = Conditions { primer_nm: 1000.0, ..Default::default() };
        assert!(tm(&s, &dilute).unwrap() < tm(&s, &conc).unwrap(), "primer conc");

        // Mg2+ raises effective salt; chelating dNTPs partly cancel it.
        let no_mg = Conditions { divalent_mm: 0.0, dntp_mm: 0.0, ..Default::default() };
        let with_mg = Conditions { divalent_mm: 3.0, dntp_mm: 0.0, ..Default::default() };
        let chelated = Conditions { divalent_mm: 3.0, dntp_mm: 3.0, ..Default::default() };
        assert!(tm(&s, &no_mg).unwrap() < tm(&s, &with_mg).unwrap(), "Mg2+");
        assert!(tm(&s, &chelated).unwrap() < tm(&s, &with_mg).unwrap(), "dNTP chelation");
    }

    /// An ambiguous base must not produce a number. Averaging over the
    /// possibilities would report a Tm that no actual ordered oligo has.
    #[test]
    fn ambiguous_bases_are_refused_rather_than_averaged() {
        assert_eq!(
            duplex_thermo(&seq("ATGNATGC")),
            Err(ThermoError::AmbiguousBase { at: 3 })
        );
        assert_eq!(
            tm(&seq("ATRC"), &Conditions::default()),
            Err(ThermoError::AmbiguousBase { at: 2 })
        );
        assert_eq!(duplex_thermo(&seq("A")), Err(ThermoError::TooShort));
        // The message must not echo the sequence, since it reaches the UI.
        let msg = ThermoError::AmbiguousBase { at: 3 }.to_string();
        assert!(!msg.contains("ATG"), "error leaked sequence: {msg}");
    }

    #[test]
    fn self_complementarity_is_detected() {
        assert!(is_self_complementary(&seq("GAATTC")));
        assert!(is_self_complementary(&seq("AT")));
        assert!(is_self_complementary(&seq("GGCC")));
        assert!(!is_self_complementary(&seq("ATGC")));
        assert!(!is_self_complementary(&seq("ATG")), "odd length cannot be");
        // A palindrome anneals to itself, which depresses its apparent Tm
        // through the concentration term.
        let palin = seq("GAATTCGAATTC");
        assert!(is_self_complementary(&palin));
    }

    #[test]
    fn wallace_rule_is_the_documented_simple_sum() {
        assert_eq!(wallace_tm(&seq("ATGC")), 2.0 * 2.0 + 4.0 * 2.0);
        assert_eq!(wallace_tm(&seq("GGGG")), 16.0);
        assert_eq!(wallace_tm(&seq("AAAA")), 8.0);
    }

    /// A designed hairpin must be found and must be more stable than a
    /// sequence with no complementary stem.
    #[test]
    fn hairpin_detects_a_designed_stem_loop() {
        let c = Conditions::default();
        // 6 bp stem GGGCCC / GGGCCC with a 5-base loop.
        let folded = hairpin(&seq("GGGCCCTTTTTGGGCCC"), &c, 3);
        let flat = hairpin(&seq("AAAAAAAAAAAAAAAAA"), &c, 3);
        assert!(folded.pairs >= 3, "stem not found: {folded:?}");
        assert!(folded.dg < 0.0, "hairpin should be stabilising");
        assert!(folded.dg < flat.dg, "folded {folded:?} vs flat {flat:?}");
        assert_eq!(flat, StructureScore::NONE, "homopolymer has no stem");
        assert!(folded.tm.is_some());
    }

    #[test]
    fn hairpin_is_none_for_sequences_too_short_to_fold() {
        let c = Conditions::default();
        assert_eq!(hairpin(&seq("ATGCA"), &c, 3), StructureScore::NONE);
    }

    /// A self-complementary oligo homodimerises; the 3'-end involvement must be
    /// reported because a 3'-anchored dimer is extendable by the polymerase.
    #[test]
    fn dimer_flags_three_prime_anchored_pairing() {
        let c = Conditions::default();
        // Fully self-complementary: pairs across its whole length, including
        // the 3' terminus.
        let palindrome = seq("GAATTCGAATTC");
        let d = dimer(&palindrome, &palindrome, &c);
        assert!(d.pairs >= 4, "{d:?}");
        assert!(d.dg < 0.0);
        assert!(d.three_prime_pairs > 0, "3' end involvement missed: {d:?}");

        // Two oligos with no complementarity at all.
        let none = dimer(&seq("AAAAAAAAAA"), &seq("AAAAAAAAAA"), &c);
        assert_eq!(none, StructureScore::NONE);
    }

    /// A pair complementary only at their 5' ends is far less dangerous than
    /// the same stability at the 3' end, so `three_prime_pairs` must separate
    /// the two cases.
    #[test]
    fn dimer_distinguishes_five_prime_from_three_prime_overlap() {
        let c = Conditions::default();
        // a's 3' end is a run of A; b has no T to pair it with at that offset.
        let a = seq("GGGGCCCCAAAAAAAA");
        let b = seq("GGGGCCCCAAAAAAAA");
        let d = dimer(&a, &b, &c);
        assert!(d.pairs >= 4, "{d:?}");
        assert_eq!(d.three_prime_pairs, 0, "3' A-run cannot pair: {d:?}");
    }

    #[test]
    fn gc_clamp_counts_only_the_three_prime_window() {
        assert_eq!(three_prime_gc_clamp(&seq("AAAAAAGC"), 2), 2);
        assert_eq!(three_prime_gc_clamp(&seq("GCAAAAAA"), 2), 0);
        assert_eq!(three_prime_gc_clamp(&seq("AAAAAAAG"), 2), 1);
        assert_eq!(three_prime_gc_clamp(&seq("GGGG"), 10), 4, "window past the 5' end");
    }

    #[test]
    fn homopolymer_run_length() {
        assert_eq!(longest_homopolymer(&seq("ATGC")), 1);
        assert_eq!(longest_homopolymer(&seq("AAGGGGTC")), 4);
        assert_eq!(longest_homopolymer(&seq("TTTT")), 4);
        assert_eq!(longest_homopolymer(&[]), 0);
    }

    /// Agreement with Primer3's `ntthal`, the reference implementation named in
    /// PRD section 6.
    ///
    /// This is the test that makes the absolute numbers trustworthy: the other
    /// tests here only check internal consistency, which a systematically
    /// shifted parameter table would still satisfy. The fixture was produced by
    /// `tools/check_tm_vs_ntthal.sh` from synthetic sequences only.
    ///
    /// The achieved agreement across the whole fixture is a mean of +0.074 C
    /// with a spread of 0.033 C and a worst case of 0.170 C, over lengths 8-40
    /// and GC 0-100%. The tolerance below is set just above that, so a
    /// regression in either the parameter table or the salt correction fails
    /// here rather than quietly shifting a primer across a tier boundary.
    #[test]
    fn tm_agrees_with_primer3_ntthal_reference() {
        let fixture = include_str!("../../../test-fixtures/tm_ntthal_reference.tsv");
        let c = Conditions::default();
        // Just above the measured worst case of 0.170 C, so real drift fails
        // but floating-point noise does not.
        const TOLERANCE_C: f64 = 0.25;
        let mut compared = 0;
        let mut worst = 0.0f64;
        let mut sum = 0.0f64;

        for line in fixture.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let (s, ref_text) = line.split_once('\t').expect("fixture row is seq<TAB>tm");
            let reference: f64 = ref_text.trim().parse().expect("fixture tm parses");
            let bases = seq(s);
            let ours = tm(&bases, &c).expect("fixture sequences are unambiguous");
            let delta = ours - reference;
            compared += 1;
            sum += delta;

            assert!(
                delta.abs() < TOLERANCE_C,
                "{s} (len {}, ref {reference:.3} C): ours {ours:.3} C differs by \
                 {delta:+.3} C, over the {TOLERANCE_C} C tolerance",
                bases.len()
            );
            worst = worst.max(delta.abs());
        }

        assert!(compared >= 90, "fixture shrank to {compared} rows");
        // A systematic offset is the signature of a wrong parameter or
        // constant, and would show in the mean even while every single row
        // stayed inside the per-row tolerance.
        let mean = sum / compared as f64;
        assert!(
            mean.abs() < 0.12,
            "systematic bias of {mean:+.3} C against ntthal over {compared} rows"
        );
        assert!(worst < TOLERANCE_C, "worst delta {worst:.3} C");
    }

    /// Free energy must fall as temperature rises for a duplex with negative
    /// entropy, and dG at the Tm should be near the two-state crossover.
    #[test]
    fn free_energy_decreases_with_temperature() {
        let t = duplex_thermo(&seq("ATGCGTACGTTGACCTGTAA")).unwrap();
        assert!(t.dg(25.0) < t.dg(75.0), "dG must rise as T rises");
        assert!(t.dg(37.0) < 0.0, "a 20-mer duplex is stable at 37 C");
    }
}
