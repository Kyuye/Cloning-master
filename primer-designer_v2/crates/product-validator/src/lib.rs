//! Gate 3 — independent target reconstruction.
//!
//! The third gate exists because two agreeing implementations are worth far
//! more than one implementation run twice. PRD section 9 says it outright:
//! do not call the same function three times.
//!
//! This crate therefore **cannot** reach Gate 2's simulator — `reaction-sim`
//! is deliberately absent from its dependencies, so the independence is
//! enforced by the build rather than by discipline. The two gates also work in
//! opposite directions:
//!
//! * Gate 2 runs **forwards**: given primers and a template, what comes out?
//! * Gate 3 runs **backwards**: given the molecules the plan says it will
//!   make, rebuild the final construct from the junctions alone and compare it
//!   base by base with the target the user approved.
//!
//! The comparison is deliberately unforgiving. A circular plasmid may be
//! rotated, because a different origin is the same molecule, but a single
//! substituted base fails — including a synonymous one, which PRD section 7
//! says may never be introduced without separate approval.

#![forbid(unsafe_code)]

use cloning::{Method, Plan, PlanStatus};
use dna_core::{orf, translate, Dna, Feature, Nuc, Strand, Topology};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Verdict {
    /// The reconstruction equals the approved target, base for base.
    ExactMatch,
    /// Reconstructed, but it differs from the target.
    Mismatch,
    /// The plan does not describe a product that can be reconstructed.
    NotReconstructable,
    /// The design is sound but verification cannot be completed, for example
    /// because no target was supplied to compare against. Never a pass.
    NotAssessable,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::ExactMatch => "EXACT_MATCH",
            Verdict::Mismatch => "MISMATCH",
            Verdict::NotReconstructable => "NOT_RECONSTRUCTABLE",
            Verdict::NotAssessable => "NOT_ASSESSABLE",
        }
    }

    pub fn is_pass(self) -> bool {
        self == Verdict::ExactMatch
    }
}

/// How the reconstruction differs from the target, when it does.
#[derive(Clone, PartialEq, Debug)]
pub enum Difference {
    /// Lengths differ. Reported first because it explains most other
    /// differences.
    Length { reconstructed: usize, target: usize },
    /// Same length, but bases differ at this many positions. The positions
    /// themselves are reported, not the bases, so this stays safe to log.
    Bases { positions: Vec<usize>, total: usize },
    /// Same bases but the other orientation: the construct was assembled
    /// backwards.
    ReverseComplement,
    /// Topology differs, for example a linear product where a plasmid was
    /// wanted.
    Topology { reconstructed: &'static str, target: &'static str },
    /// A protected feature's sequence no longer matches.
    ProtectedFeature { name: String },
    /// A coding sequence lost its reading frame or gained a stop.
    CodingFrame { name: String, detail: String },
}

impl core::fmt::Display for Difference {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Difference::Length { reconstructed, target } => write!(
                f,
                "reconstructed {reconstructed} bp against a {target} bp target \
                 ({:+} bp)",
                *reconstructed as i64 - *target as i64
            ),
            Difference::Bases { positions, total } => {
                let shown: Vec<String> =
                    positions.iter().take(8).map(|p| (p + 1).to_string()).collect();
                write!(
                    f,
                    "{total} base(s) differ, at position(s) {}{}",
                    shown.join(", "),
                    if *total > shown.len() { ", ..." } else { "" }
                )
            }
            Difference::ReverseComplement => {
                write!(f, "the construct matches the reverse complement of the target")
            }
            Difference::Topology { reconstructed, target } => {
                write!(f, "reconstructed a {reconstructed} molecule, target is {target}")
            }
            Difference::ProtectedFeature { name } => {
                write!(f, "protected feature '{name}' is no longer intact")
            }
            Difference::CodingFrame { name, detail } => {
                write!(f, "coding sequence '{name}': {detail}")
            }
        }
    }
}

#[derive(Clone, PartialEq, Debug)]
pub struct Gate3Report {
    pub verdict: Verdict,
    /// What this gate rebuilt, independently of what the plan claimed.
    pub reconstructed: Option<Dna>,
    pub differences: Vec<Difference>,
    pub notes: Vec<String>,
    /// Rotation that aligns the reconstruction with the target, for circular
    /// molecules. Present only on an exact match.
    pub rotation: Option<usize>,
}

impl Gate3Report {
    pub fn is_pass(&self) -> bool {
        self.verdict.is_pass() && self.differences.is_empty()
    }
}

fn revcomp(seq: &[Nuc]) -> Vec<Nuc> {
    seq.iter().rev().map(|n| n.complement()).collect()
}

/// Rebuilds the construct from the plan's fragments and junctions.
///
/// Written as an overlap-collapsing walk rather than a concatenation, so that
/// it derives the product from the homologies the plan actually specifies. A
/// plan whose junction arms do not line up cannot be rebuilt here, which is
/// the independent check: Gate 2 verifies the arms exist on the right ends,
/// this gate verifies that following them produces the molecule claimed.
pub fn reconstruct(plan: &Plan) -> Option<Dna> {
    if plan.fragments.is_empty() || plan.status == PlanStatus::UnsupportedMethod {
        return None;
    }
    if plan.status == PlanStatus::NoAssemblyRoute {
        return None;
    }

    // A single fragment closing on itself: strip the duplicated terminal
    // repeat and read the remainder as the circle.
    if plan.fragments.len() == 1 {
        let f = &plan.fragments[0];
        let Some(j) = plan.junctions.first() else {
            // No junction: the product is whatever was amplified, linear.
            return Some(Dna::new(f.amplified.clone(), Topology::Linear));
        };
        let ov = j.overlap_bp();
        if ov == 0 || f.amplified.len() <= ov {
            return None;
        }
        let a = &f.amplified;
        // The ends must be a direct repeat; otherwise it cannot close.
        if a[..ov] != a[a.len() - ov..] {
            return None;
        }
        return Some(Dna::new(a[..a.len() - ov].to_vec(), Topology::Circular));
    }

    // Several fragments: walk the junctions, collapsing each overlap once.
    //
    // Start from the first fragment's amplified molecule and append each
    // downstream one with its shared arm removed. The final junction closes
    // the circle, so its arm is trimmed from the running total.
    let mut assembled: Vec<Nuc> = plan.fragments[0].amplified.clone();
    let count = plan.fragments.len();
    for step in 0..count {
        let j = plan.junctions.get(step)?;
        let ov = j.overlap_bp();
        let down = plan.fragments.get(j.downstream)?;

        // The arm must be shared by the two ends being joined.
        if assembled.len() < ov || assembled[assembled.len() - ov..] != j.overlap[..] {
            return None;
        }
        if down.amplified.len() < ov || down.amplified[..ov] != j.overlap[..] {
            return None;
        }
        if j.downstream == 0 {
            // Closing the circle: drop the duplicated arm and stop.
            assembled.truncate(assembled.len() - ov);
            return Some(Dna::new(assembled, Topology::Circular));
        }
        // Append the downstream fragment past its shared arm.
        assembled.extend_from_slice(&down.amplified[ov..]);
    }
    Some(Dna::new(assembled, Topology::Circular))
}

/// Runs Gate 3 against the target the user approved.
///
/// `protected` lists features that must survive unchanged; each is checked by
/// sequence against the reconstruction, not merely by coordinate, because an
/// upstream indel shifts coordinates without touching the feature.
pub fn run_gate3(
    plan: &Plan,
    approved_target: Option<&Dna>,
    protected: &[Feature],
    target_source: Option<&Dna>,
) -> Gate3Report {
    let mut differences = Vec::new();
    let mut notes = Vec::new();

    if plan.status == PlanStatus::UnsupportedMethod {
        return Gate3Report {
            verdict: Verdict::NotReconstructable,
            reconstructed: None,
            differences,
            notes: vec!["the plan uses a retired method".into()],
            rotation: None,
        };
    }
    if plan.status == PlanStatus::NoAssemblyRoute {
        return Gate3Report {
            verdict: Verdict::NotReconstructable,
            reconstructed: None,
            differences,
            notes: vec![
                "no assembly route closes this product, so there is nothing to \
                 reconstruct"
                    .into(),
            ],
            rotation: None,
        };
    }

    let Some(built) = reconstruct(plan) else {
        return Gate3Report {
            verdict: Verdict::NotReconstructable,
            reconstructed: None,
            differences,
            notes: vec![
                "the fragments and junctions do not join into a single molecule; the \
                 homology arms do not line up"
                    .into(),
            ],
            rotation: None,
        };
    };

    // An independent cross-check of the plan's own claim. The plan is not
    // trusted; this just records whether it agreed.
    if let Some(claimed) = plan.product.as_ref() {
        if !claimed.same_molecule(&built) {
            notes.push(
                "the plan's stated product disagrees with the molecule rebuilt from \
                 its own fragments"
                    .into(),
            );
        }
    }

    let Some(target) = approved_target else {
        return Gate3Report {
            verdict: Verdict::NotAssessable,
            reconstructed: Some(built),
            differences,
            notes: {
                notes.push(
                    "no approved target was supplied, so exact identity could not be \
                     confirmed"
                        .into(),
                );
                notes
            },
            rotation: None,
        };
    };

    // --- topology ---------------------------------------------------------
    let name = |t: Topology| if t == Topology::Circular { "circular" } else { "linear" };
    if built.topology() != target.topology() {
        differences.push(Difference::Topology {
            reconstructed: name(built.topology()),
            target: name(target.topology()),
        });
    }

    // --- length and bases -------------------------------------------------
    let mut rotation = None;
    if built.len() != target.len() {
        differences.push(Difference::Length {
            reconstructed: built.len(),
            target: target.len(),
        });
    } else if let Some(offset) = built.rotation_offset_to(target) {
        rotation = Some(offset);
        if offset != 0 {
            notes.push(format!(
                "matches the target after rotating {offset} bp; a plasmid cut at a \
                 different origin is the same molecule"
            ));
        }
    } else {
        // Same length, different sequence. Distinguish a flipped assembly from
        // scattered substitutions, since the fixes are entirely different.
        let flipped = Dna::new(revcomp(built.bases()), built.topology());
        if flipped.same_molecule(target) {
            differences.push(Difference::ReverseComplement);
        } else {
            let positions = mismatch_positions(&built, target);
            differences.push(Difference::Bases {
                total: positions.len(),
                positions,
            });
        }
    }

    // --- protected features ----------------------------------------------
    if let Some(source) = target_source {
        for feature in protected {
            if !feature.is_protected() {
                continue;
            }
            let Some(expected) = feature_sequence(source, feature) else {
                notes.push(format!(
                    "protected feature '{}' lies outside the source and was not \
                     checked",
                    feature.name
                ));
                continue;
            };
            if !contains_subsequence(&built, &expected) {
                differences.push(Difference::ProtectedFeature {
                    name: feature.name.clone(),
                });
                continue;
            }
            if feature.kind.is_protected_by_default() && feature.kind == dna_core::FeatureKind::Cds
            {
                if !orf::is_in_frame(expected.len()) {
                    differences.push(Difference::CodingFrame {
                        name: feature.name.clone(),
                        detail: format!("{} bp is not a whole number of codons", expected.len()),
                    });
                } else if orf::has_premature_stop(&expected) {
                    differences.push(Difference::CodingFrame {
                        name: feature.name.clone(),
                        detail: "a stop codon appears before the end".into(),
                    });
                }
            }
        }
    } else if !protected.is_empty() {
        notes.push(
            "protected features were listed but no source molecule was supplied to \
             read them from; they were not checked"
                .into(),
        );
    }

    let verdict = if differences.is_empty() {
        Verdict::ExactMatch
    } else {
        Verdict::Mismatch
    };
    if verdict == Verdict::ExactMatch {
        notes.push(format!(
            "{} reconstruction matches the approved target exactly ({} bp).",
            match plan.method {
                Method::Sdm => "SDM",
                Method::InFusion => "In-Fusion",
                Method::InversePcr => "Inverse PCR",
            },
            built.len()
        ));
    }

    Gate3Report {
        verdict,
        reconstructed: Some(built),
        differences,
        notes,
        rotation,
    }
}

/// Positions where two equal-length molecules differ, best-aligned over all
/// rotations for a circular pair so the count reflects real substitutions
/// rather than a rotation offset.
fn mismatch_positions(a: &Dna, b: &Dna) -> Vec<usize> {
    let n = a.len();
    if n == 0 || n != b.len() {
        return Vec::new();
    }
    let rotations: Vec<usize> = if a.topology() == Topology::Circular {
        (0..n).collect()
    } else {
        vec![0]
    };
    let mut best: Option<Vec<usize>> = None;
    for k in rotations {
        let mut diffs = Vec::new();
        for i in 0..n {
            if a.bases()[(i + k) % n] != b.bases()[i] {
                diffs.push(i);
                if let Some(current) = &best {
                    if diffs.len() > current.len() {
                        break;
                    }
                }
            }
        }
        if best.as_ref().is_none_or(|c| diffs.len() < c.len()) {
            best = Some(diffs);
        }
    }
    best.unwrap_or_default()
}

/// A feature's sequence, taken from the molecule it is annotated on.
fn feature_sequence(source: &Dna, feature: &Feature) -> Option<Vec<Nuc>> {
    let len = feature.end.checked_sub(feature.start)?;
    let slice = source.slice(feature.start, len)?;
    Some(match feature.strand {
        Strand::Plus => slice,
        Strand::Minus => revcomp(&slice),
    })
}

/// Whether `needle` occurs in `haystack`, wrapping the origin when circular.
fn contains_subsequence(haystack: &Dna, needle: &[Nuc]) -> bool {
    if needle.is_empty() || needle.len() > haystack.len() {
        return false;
    }
    let n = haystack.len();
    let limit = if haystack.topology() == Topology::Circular {
        n
    } else {
        n - needle.len() + 1
    };
    (0..limit).any(|start| {
        haystack
            .slice(start, needle.len())
            .is_some_and(|w| w == needle)
    })
}

/// Whether a sequencing read starting at `start` and reading `read_len` bases
/// actually covers `region`, with `margin` bases of clean sequence on each
/// side.
///
/// A design whose intended change cannot be read out is `QC_INSUFFICIENT`
/// (PRD T37, T38): proving the clone is correct is part of the design, not an
/// afterthought.
pub fn read_covers_region(
    start: usize,
    read_len: usize,
    region: (usize, usize),
    margin: usize,
) -> bool {
    let read_end = start + read_len;
    region.0 >= start + margin && region.1 + margin <= read_end
}

/// Translated protein of a region, for reporting alongside a frame difference.
pub fn protein_of(dna: &Dna, start: usize, len: usize) -> Option<String> {
    let bases = dna.slice(start, len)?;
    Some(translate::to_string(&translate::translate(&bases)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use cloning::{
        apply_edits, plan_infusion, plan_inverse_pcr, plan_sdm, unsupported_method_plan,
        CloningParams, Edit, InsertSpec, Recircularization, VectorPreparation,
    };
    use dna_core::FeatureKind;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
        fn dna(&mut self, n: usize) -> String {
            (0..n).map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char).collect()
        }
    }

    fn plasmid(seed: u64, n: usize) -> Dna {
        Dna::parse(&Rng(seed).dna(n), Topology::Circular).unwrap()
    }

    fn bases(s: &str) -> Vec<Nuc> {
        Dna::parse(s, Topology::Linear).unwrap().bases().to_vec()
    }

    // -------------------------------------------------------------- SDM --

    #[test]
    fn gate3_confirms_a_correct_sdm_design() {
        let source = plasmid(0x01, 2400);
        let k = CloningParams::default();
        let edit = Edit { start: 1200, end: 1203, replacement: bases("TTT") };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();

        let report = run_gate3(&plan, Some(&target), &[], Some(&source));
        assert!(report.is_pass(), "{:?}", report.differences);
        assert_eq!(report.verdict, Verdict::ExactMatch);
        let built = report.reconstructed.as_ref().unwrap();
        assert_eq!(built.len(), target.len());
        assert_eq!(built.topology(), Topology::Circular);
    }

    /// The reconstruction is built from the junctions, not copied from the
    /// plan's own claim. A plan that lies about its product is caught.
    #[test]
    fn a_plan_that_misstates_its_product_is_noticed() {
        let source = plasmid(0x02, 2000);
        let k = CloningParams::default();
        let edit = Edit { start: 900, end: 901, replacement: bases("G") };
        let mut plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();

        // Claim a different product while leaving the fragments alone.
        plan.product = Some(plasmid(0xBAD, 2000));

        let report = run_gate3(&plan, Some(&target), &[], Some(&source));
        // The rebuild still matches the real target, and the lie is recorded.
        assert!(report.is_pass(), "{:?}", report.differences);
        assert!(
            report.notes.iter().any(|n| n.contains("disagrees")),
            "{:?}",
            report.notes
        );
    }

    /// One wrong base must fail. This is the rule that makes the gate useful:
    /// a near-miss is a miss.
    #[test]
    fn a_single_substituted_base_fails() {
        let source = plasmid(0x03, 2000);
        let k = CloningParams::default();
        let edit = Edit { start: 900, end: 903, replacement: bases("TTT") };
        let plan = plan_sdm(&source, &[edit], &k).unwrap();

        // The target the user approved differs by exactly one base.
        let mut wrong = plan.product.clone().unwrap().bases().to_vec();
        wrong[500] = if wrong[500] == Nuc::A { Nuc::C } else { Nuc::A };
        let wrong_target = Dna::new(wrong, Topology::Circular);

        let report = run_gate3(&plan, Some(&wrong_target), &[], Some(&source));
        assert!(!report.is_pass());
        assert_eq!(report.verdict, Verdict::Mismatch);
        match report.differences.first().expect("a difference") {
            Difference::Bases { total, .. } => assert_eq!(*total, 1, "exactly one base"),
            other => panic!("expected a base difference, got {other:?}"),
        }
        // The message names positions, never bases, so it is safe to display.
        let shown = report.differences[0].to_string();
        assert!(!shown.contains("ATGC"), "{shown}");
    }

    /// A silent, synonymous change is still a change. PRD section 7 forbids
    /// introducing one without separate approval, so it must fail here.
    #[test]
    fn a_synonymous_substitution_is_still_a_mismatch() {
        // GCT, GCC, GCA, GCG all encode alanine.
        let body = "ATGGCTGCTGCTGCTGCTGCTTAA".repeat(60);
        let source = Dna::parse(&body, Topology::Circular).unwrap();
        let k = CloningParams::default();
        let edit = Edit { start: 700, end: 701, replacement: bases("A") };
        let plan = plan_sdm(&source, &[edit], &k).unwrap();

        let built = plan.product.clone().unwrap();
        // Recode one alanine codon: same protein, different DNA.
        let mut recoded = built.bases().to_vec();
        let at = 102; // third base of a GCT codon
        if recoded[at] == Nuc::T {
            recoded[at] = Nuc::C;
        } else {
            recoded[at] = Nuc::T;
        }
        let recoded_target = Dna::new(recoded, Topology::Circular);

        let report = run_gate3(&plan, Some(&recoded_target), &[], Some(&source));
        assert!(
            !report.is_pass(),
            "a synonymous change must not pass as equal: {:?}",
            report.notes
        );
        assert_eq!(report.verdict, Verdict::Mismatch);
    }

    /// A plasmid entered at a different origin is the same molecule and must
    /// pass, with the rotation reported rather than hidden.
    #[test]
    fn a_rotated_target_still_matches_and_the_offset_is_reported() {
        let source = plasmid(0x05, 2000);
        let k = CloningParams::default();
        let edit = Edit { start: 900, end: 902, replacement: bases("GC") };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();
        let rotated = target.rotated(777);

        let report = run_gate3(&plan, Some(&rotated), &[], Some(&source));
        assert!(report.is_pass(), "{:?}", report.differences);
        assert!(report.rotation.is_some());
        if report.rotation != Some(0) {
            assert!(
                report.notes.iter().any(|n| n.contains("rotating")),
                "{:?}",
                report.notes
            );
        }
    }

    // -------------------------------------------------------- In-Fusion --

    fn donor(seed: u64, len: usize, id: &str) -> InsertSpec {
        InsertSpec {
            source_id: id.into(),
            source: Dna::parse(&Rng(seed).dna(len + 400), Topology::Linear).unwrap(),
            start: 200,
            end: 200 + len,
            orientation: Strand::Plus,
        }
    }

    /// The multi-fragment walk must collapse each arm exactly once.
    #[test]
    fn gate3_reconstructs_a_three_insert_assembly() {
        let vector = plasmid(0x11, 3000);
        let k = CloningParams::default();
        let inserts = vec![
            donor(0x201, 600, "dA"),
            donor(0x202, 450, "dB"),
            donor(0x203, 300, "dC"),
        ];
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 1000 },
            &inserts,
            &k,
        )
        .unwrap();

        let built = reconstruct(&plan).expect("reconstruction");
        assert_eq!(
            built.len(),
            3000 + 600 + 450 + 300,
            "arms must collapse, not accumulate"
        );
        let report = run_gate3(&plan, plan.product.as_ref(), &[], Some(&vector));
        assert!(report.is_pass(), "{:?}", report.differences);
    }

    /// An inverted insert has the right length but the wrong sequence. Gate 3
    /// must call that out specifically, because a length check would miss it
    /// entirely (PRD T30).
    #[test]
    fn an_inverted_insert_is_caught_even_though_the_length_is_right() {
        let vector = plasmid(0x12, 2000);
        let k = CloningParams::default();
        let prep = VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 500 };

        let forward = donor(0x301, 400, "d");
        let mut flipped = forward.clone();
        flipped.orientation = Strand::Minus;

        let intended = plan_infusion(&vector, &prep, &[forward], &k).unwrap();
        let built_backwards = plan_infusion(&vector, &prep, &[flipped], &k).unwrap();

        let target = intended.product.clone().unwrap();
        let report = run_gate3(&built_backwards, Some(&target), &[], Some(&vector));
        assert!(!report.is_pass());
        assert_eq!(
            report.reconstructed.as_ref().unwrap().len(),
            target.len(),
            "same length, so only a base-level check can catch it"
        );
        assert!(
            report
                .differences
                .iter()
                .any(|d| matches!(d, Difference::Bases { .. } | Difference::ReverseComplement)),
            "{:?}",
            report.differences
        );
    }

    /// A junction arm that does not line up cannot be walked, so no product is
    /// invented.
    #[test]
    fn a_broken_junction_yields_no_reconstruction() {
        let vector = plasmid(0x13, 2000);
        let k = CloningParams::default();
        let mut plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 400 },
            &[donor(0x401, 500, "d")],
            &k,
        )
        .unwrap();
        plan.junctions[0].overlap = bases("AAAAAAAAAAAAAAA");

        assert!(reconstruct(&plan).is_none());
        let report = run_gate3(&plan, plan.product.as_ref(), &[], Some(&vector));
        assert_eq!(report.verdict, Verdict::NotReconstructable);
        assert!(report.reconstructed.is_none());
        assert!(!report.is_pass());
    }

    // -------------------------------------------------- Inverse PCR ------

    #[test]
    fn inverse_pcr_without_a_route_cannot_be_reconstructed() {
        let t = plasmid(0x21, 2500);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(&t, 1000, 1300, &Recircularization::None, true, &k).unwrap();
        let report = run_gate3(&plan, None, &[], Some(&t));
        assert_eq!(report.verdict, Verdict::NotReconstructable);
        assert!(!report.is_pass());
        assert!(report.notes.iter().any(|n| n.contains("no assembly route")));
    }

    #[test]
    fn inverse_pcr_with_a_closure_reconstructs_the_deletion() {
        let t = plasmid(0x22, 2500);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(
            &t,
            1000,
            1300,
            &Recircularization::InFusionOverlap { bp: 20 },
            true,
            &k,
        )
        .unwrap();
        let expected =
            apply_edits(&t, &[Edit { start: 1000, end: 1300, replacement: vec![] }]).unwrap();
        let report = run_gate3(&plan, Some(&expected), &[], Some(&t));
        assert!(report.is_pass(), "{:?}", report.differences);
        assert_eq!(report.reconstructed.as_ref().unwrap().len(), 2200);
    }

    // ---------------------------------------------- protected features --

    #[test]
    fn a_destroyed_protected_feature_fails_the_gate() {
        let source = plasmid(0x31, 2400);
        let k = CloningParams::default();
        // A resistance marker well away from the edit survives; one that the
        // edit lands inside does not.
        let safe = Feature::new("AmpR", FeatureKind::ResistanceMarker, 100, 400);
        let hit = Feature::new("ori", FeatureKind::Origin, 1195, 1260);

        let edit = Edit { start: 1200, end: 1210, replacement: bases("AC") };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();

        let ok = run_gate3(&plan, Some(&target), &[safe.clone()], Some(&source));
        assert!(ok.is_pass(), "an untouched marker must survive: {:?}", ok.differences);

        let bad = run_gate3(&plan, Some(&target), &[hit], Some(&source));
        assert!(!bad.is_pass());
        assert!(
            bad.differences
                .iter()
                .any(|d| matches!(d, Difference::ProtectedFeature { .. })),
            "{:?}",
            bad.differences
        );
    }

    #[test]
    fn unprotected_features_are_not_enforced() {
        let source = plasmid(0x32, 2000);
        let k = CloningParams::default();
        let note = Feature::new("note", FeatureKind::Other, 900, 960);
        let edit = Edit { start: 910, end: 920, replacement: bases("AC") };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();
        let report = run_gate3(&plan, Some(&target), &[note], Some(&source));
        assert!(report.is_pass(), "{:?}", report.differences);
    }

    // ----------------------------------------------------- behaviours ----

    /// Missing a target is not a pass. Silence must never stand in for
    /// confirmation.
    #[test]
    fn without_an_approved_target_the_gate_does_not_pass() {
        let source = plasmid(0x41, 2000);
        let k = CloningParams::default();
        let plan = plan_sdm(
            &source,
            &[Edit { start: 900, end: 901, replacement: bases("A") }],
            &k,
        )
        .unwrap();
        let report = run_gate3(&plan, None, &[], Some(&source));
        assert_eq!(report.verdict, Verdict::NotAssessable);
        assert!(!report.verdict.is_pass());
        assert!(!report.is_pass());
        assert!(report.reconstructed.is_some(), "it still rebuilt the molecule");
    }

    #[test]
    fn a_retired_method_is_not_reconstructable() {
        let plan = unsupported_method_plan("RE_T4_LIGATION");
        let report = run_gate3(&plan, None, &[], None);
        assert_eq!(report.verdict, Verdict::NotReconstructable);
        assert!(!report.is_pass());
    }

    #[test]
    fn topology_differences_are_reported() {
        let t = plasmid(0x51, 2000);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(&t, 800, 1000, &Recircularization::None, false, &k).unwrap();
        // Compare a linear product against a circular target of equal length.
        let circular_target = Dna::new(
            reconstruct(&plan).unwrap().bases().to_vec(),
            Topology::Circular,
        );
        let report = run_gate3(&plan, Some(&circular_target), &[], Some(&t));
        assert!(!report.is_pass());
        assert!(
            report
                .differences
                .iter()
                .any(|d| matches!(d, Difference::Topology { .. })),
            "{:?}",
            report.differences
        );
    }

    /// T37/T38: a verification read that does not span the change proves
    /// nothing.
    #[test]
    fn sequencing_coverage_requires_clean_margins_on_both_sides() {
        // A 700 base read from position 100 covers 150..600 with room to spare.
        assert!(read_covers_region(100, 700, (150, 600), 30));
        // Starting right on the region leaves no clean margin at the 5' end.
        assert!(!read_covers_region(100, 700, (110, 600), 30));
        // Running past the end of the read.
        assert!(!read_covers_region(100, 700, (150, 795), 30));
        assert!(read_covers_region(100, 700, (150, 770), 30));
    }

    #[test]
    fn subsequence_search_wraps_a_circular_molecule() {
        let c = Dna::parse("ATGCATGCGGTT", Topology::Circular).unwrap();
        assert!(contains_subsequence(&c, &bases("GCATGC")));
        // Spanning the origin: the last three and the first three bases.
        assert!(contains_subsequence(&c, &bases("GTTATG")));
        assert!(!contains_subsequence(&c, &bases("AAAAAA")));

        let l = Dna::parse("ATGCATGCGGTT", Topology::Linear).unwrap();
        assert!(contains_subsequence(&l, &bases("GCATGC")));
        assert!(
            !contains_subsequence(&l, &bases("GTTATG")),
            "a linear molecule has no join between its ends"
        );
    }
}
