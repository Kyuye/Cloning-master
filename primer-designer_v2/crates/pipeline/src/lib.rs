//! Runs a design through all three gates and combines their verdicts.
//!
//! This is the only crate that sees all three. The gates themselves do not
//! know about each other, which is what keeps them independent:
//!
//! | Gate | Question | Direction |
//! |---|---|---|
//! | 1 | Are the primers and rules self-consistent? | the oligos alone |
//! | 2 | What could this reaction produce? | forwards from the primers |
//! | 3 | Does rebuilding the construct give the target? | backwards from the junctions |
//!
//! A design is only order-ready when **all three** pass. PRD section 9 is
//! explicit that a gate which cannot reach a conclusion reports that, and
//! never defaults to success: [`Combined::order_ready`] requires three actual
//! passes, so an unknown behaves exactly like a failure.

#![forbid(unsafe_code)]

use cloning::{Plan, PlanStatus};
use dna_core::{Dna, Feature};
use primer_design::{evaluate_pair, Constraints, Pair};
use product_validator::{run_gate3, Gate3Report, Verdict};
use reaction_sim::{run_gate2, Assessment, Gate2Report};

/// Gate 1 across all of a plan's primers.
#[derive(Clone, PartialEq, Debug)]
pub struct Gate1Report {
    pub pairs: Vec<Pair>,
    pub passed: bool,
}

impl Gate1Report {
    pub fn hard_failures(&self) -> usize {
        self.pairs.iter().filter(|p| p.has_hard_failure()).count()
    }
}

/// The three verdicts together.
#[derive(Clone, PartialEq, Debug)]
pub struct Combined {
    pub gate1: Gate1Report,
    pub gate2: Gate2Report,
    pub gate3: Gate3Report,
    pub status: &'static str,
}

impl Combined {
    /// True only when every gate actually passed.
    pub fn order_ready(&self) -> bool {
        self.gate1.passed && self.gate2.assessment.is_pass() && self.gate3.is_pass()
    }

    /// Short reasons for the gates that did not pass.
    pub fn failures(&self) -> Vec<String> {
        let mut out = Vec::new();
        if !self.gate1.passed {
            let codes: Vec<&str> = self
                .gate1
                .pairs
                .iter()
                .flat_map(|p| p.findings.iter())
                .filter(|f| f.severity == primer_design::Severity::Hard)
                .map(|f| f.code)
                .collect();
            out.push(format!("Gate 1: {}", codes.join(", ")));
        }
        if !self.gate2.assessment.is_pass() {
            let codes: Vec<&str> = self.gate2.blocking().map(|o| o.code).collect();
            out.push(format!(
                "Gate 2 ({}): {}",
                self.gate2.assessment.as_str(),
                codes.join(", ")
            ));
        }
        if !self.gate3.is_pass() {
            let diffs: Vec<String> =
                self.gate3.differences.iter().map(|d| d.to_string()).collect();
            out.push(format!(
                "Gate 3 ({}): {}",
                self.gate3.verdict.as_str(),
                if diffs.is_empty() { "no comparison made".into() } else { diffs.join("; ") }
            ));
        }
        out
    }
}

/// Runs Gate 1 over every primer pair in a plan, against the template each
/// pair amplifies.
pub fn run_gate1(plan: &Plan, templates: &[Option<Dna>], k: &Constraints) -> Gate1Report {
    let mut pairs = Vec::new();
    for (i, chunk) in plan.primers.chunks(2).enumerate() {
        if chunk.len() != 2 {
            continue;
        }
        let Some(Some(template)) = templates.get(i) else {
            continue;
        };
        pairs.push(evaluate_pair(
            chunk[0].primer.clone(),
            chunk[1].primer.clone(),
            template,
            None,
            k,
        ));
    }
    let passed = !pairs.is_empty() && pairs.iter().all(|p| p.passes_gate1());
    Gate1Report { pairs, passed }
}

/// Runs the full three-gate pipeline.
///
/// `gate1_templates` indexes by primer pair; `gate2_templates` by fragment.
/// They differ because a backbone cut with an enzyme is a fragment with no
/// primers of its own.
pub fn run_all_gates(
    plan: &Plan,
    gate1_templates: &[Option<Dna>],
    gate2_templates: &[Option<Dna>],
    approved_target: Option<&Dna>,
    protected: &[Feature],
    target_source: Option<&Dna>,
    k: &Constraints,
) -> Combined {
    let gate1 = run_gate1(plan, gate1_templates, k);
    let gate2 = run_gate2(plan, gate2_templates);
    let gate3 = run_gate3(plan, approved_target, protected, target_source);

    let status = if plan.status == PlanStatus::UnsupportedMethod {
        "UNSUPPORTED_METHOD"
    } else if plan.status == PlanStatus::NoAssemblyRoute {
        "NO_ASSEMBLY_ROUTE"
    } else if gate1.passed && gate2.assessment.is_pass() && gate3.is_pass() {
        if plan.status == PlanStatus::LinearProductOnly {
            "PASS_3X_LINEAR_PRODUCT_ONLY"
        } else {
            "PASS_3X_IN_SILICO"
        }
    } else if gate2.assessment == Assessment::NotAssessable
        || gate3.verdict == Verdict::NotAssessable
    {
        "NOT_ASSESSABLE"
    } else {
        "BLOCKED"
    };

    Combined { gate1, gate2, gate3, status }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cloning::{
        apply_edits, plan_infusion, plan_inverse_pcr, plan_sdm, CloningParams, Edit, InsertSpec,
        Recircularization, VectorPreparation,
    };
    use dna_core::{Nuc, Strand, Topology};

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

    /// A sound SDM design passes all three gates and is labelled accordingly.
    #[test]
    fn a_sound_sdm_design_passes_all_three_gates() {
        let source = plasmid(0x01, 2400);
        let k = CloningParams::default();
        let edit = Edit { start: 1200, end: 1203, replacement: bases("TTT") };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();

        let templates = vec![Some(source.clone())];
        let combined = run_all_gates(
            &plan,
            &templates,
            &templates,
            Some(&target),
            &[],
            Some(&source),
            &k.constraints,
        );
        assert!(
            combined.order_ready(),
            "{} / {:?}",
            combined.status,
            combined.failures()
        );
        assert_eq!(combined.status, "PASS_3X_IN_SILICO");
    }

    #[test]
    fn a_sound_infusion_design_passes_all_three_gates() {
        let vector = plasmid(0x02, 3000);
        let k = CloningParams::default();
        let inserts = vec![
            InsertSpec {
                source_id: "dA".into(),
                source: Dna::parse(&Rng(0x201).dna(1000), Topology::Linear).unwrap(),
                start: 200,
                end: 800,
                orientation: Strand::Plus,
            },
            InsertSpec {
                source_id: "dB".into(),
                source: Dna::parse(&Rng(0x202).dna(900), Topology::Linear).unwrap(),
                start: 200,
                end: 650,
                orientation: Strand::Plus,
            },
        ];
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 1000 },
            &inserts,
            &k,
        )
        .unwrap();

        // Gate 1 indexes by primer pair (one per insert); Gate 2 by fragment
        // (the cut backbone first, which has no primers).
        let by_pair = vec![Some(inserts[0].source.clone()), Some(inserts[1].source.clone())];
        let by_fragment = vec![
            None,
            Some(inserts[0].source.clone()),
            Some(inserts[1].source.clone()),
        ];
        let target = plan.product.clone().unwrap();

        let combined = run_all_gates(
            &plan,
            &by_pair,
            &by_fragment,
            Some(&target),
            &[],
            Some(&vector),
            &k.constraints,
        );
        assert!(
            combined.order_ready(),
            "{} / {:?}",
            combined.status,
            combined.failures()
        );
    }

    /// T28 end to end: inverse PCR claiming a circular clone with no assembly
    /// route is blocked by the pipeline, not merely warned about.
    #[test]
    fn inverse_pcr_without_a_route_is_blocked_by_the_pipeline() {
        let t = plasmid(0x03, 2500);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(&t, 1000, 1300, &Recircularization::None, true, &k).unwrap();
        let templates = vec![Some(t.clone())];
        let combined = run_all_gates(
            &plan,
            &templates,
            &templates,
            None,
            &[],
            Some(&t),
            &k.constraints,
        );
        assert!(!combined.order_ready());
        assert_eq!(combined.status, "NO_ASSEMBLY_ROUTE");
    }

    /// A linear-only result can pass all three gates, but its status says so
    /// plainly so nothing downstream treats it as a finished clone.
    #[test]
    fn a_linear_only_result_passes_but_is_labelled_distinctly() {
        let t = plasmid(0x04, 2500);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(&t, 1000, 1300, &Recircularization::None, false, &k).unwrap();
        let templates = vec![Some(t.clone())];
        let target = plan.product.clone().unwrap();
        let combined = run_all_gates(
            &plan,
            &templates,
            &templates,
            Some(&target),
            &[],
            Some(&t),
            &k.constraints,
        );
        assert!(combined.order_ready(), "{:?}", combined.failures());
        assert_eq!(combined.status, "PASS_3X_LINEAR_PRODUCT_ONLY");
        assert_ne!(combined.status, "PASS_3X_IN_SILICO");
    }

    /// **The test that justifies having three gates.**
    ///
    /// Each mutation corrupts one part of a design that otherwise passes
    /// cleanly. Every one must be caught by at least one gate. If a corruption
    /// slipped through all three, the gates would be agreeing because they
    /// share a blind spot, which is exactly what independent implementations
    /// are supposed to prevent.
    #[test]
    fn every_injected_corruption_is_caught_by_at_least_one_gate() {
        let source = plasmid(0x11, 2400);
        let k = CloningParams::default();
        let edit = Edit { start: 1200, end: 1203, replacement: bases("TTT") };
        let good = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();
        let templates = vec![Some(source.clone())];

        // Baseline: it really does pass before being corrupted.
        let base = run_all_gates(
            &good,
            &templates,
            &templates,
            Some(&target),
            &[],
            Some(&source),
            &k.constraints,
        );
        assert!(base.order_ready(), "baseline must pass: {:?}", base.failures());

        // Each corruption, with the gate expected to notice it.
        let corruptions: Vec<(&str, Box<dyn Fn(&mut Plan)>)> = vec![
            (
                "one base changed in the product",
                Box::new(|p: &mut Plan| {
                    let f = &mut p.fragments[0];
                    let at = 600;
                    f.amplified[at] = if f.amplified[at] == Nuc::A { Nuc::C } else { Nuc::A };
                }),
            ),
            (
                "the terminal repeat broken",
                Box::new(|p: &mut Plan| {
                    let f = &mut p.fragments[0];
                    let last = f.amplified.len() - 1;
                    f.amplified[last] =
                        if f.amplified[last] == Nuc::G { Nuc::T } else { Nuc::G };
                }),
            ),
            (
                "the junction homology replaced",
                Box::new(|p: &mut Plan| {
                    p.junctions[0].overlap = bases("AAAAAAAAAAAAAAA");
                }),
            ),
            (
                "a primer core that does not match the template",
                Box::new(|p: &mut Plan| {
                    let pr = &mut p.primers[0].primer;
                    pr.core = bases("GGGGGGGGGGGGGGGGGGGG");
                    pr.full = pr.core.clone();
                }),
            ),
            (
                "a primer given the wrong orientation",
                Box::new(|p: &mut Plan| {
                    p.primers[1].primer.strand = Strand::Plus;
                }),
            ),
            (
                "the amplicon truncated",
                Box::new(|p: &mut Plan| {
                    let f = &mut p.fragments[0];
                    f.amplified.truncate(f.amplified.len() - 30);
                }),
            ),
        ];

        for (label, corrupt) in corruptions {
            let mut broken = good.clone();
            corrupt(&mut broken);
            let got = run_all_gates(
                &broken,
                &templates,
                &templates,
                Some(&target),
                &[],
                Some(&source),
                &k.constraints,
            );
            assert!(
                !got.order_ready(),
                "corruption slipped past all three gates: {label}"
            );
            // And the failure is explained, not silent.
            assert!(
                !got.failures().is_empty(),
                "blocked without a stated reason: {label}"
            );
        }
    }

    /// The gates must be able to disagree. If Gate 3 simply echoed Gate 2,
    /// a design that Gate 2 accepts would always satisfy Gate 3 too.
    #[test]
    fn gate3_can_fail_a_design_that_gate2_accepts() {
        let source = plasmid(0x21, 2000);
        let k = CloningParams::default();
        let edit = Edit { start: 900, end: 903, replacement: bases("TTT") };
        let plan = plan_sdm(&source, &[edit], &k).unwrap();
        let templates = vec![Some(source.clone())];

        // The reaction is sound, so Gate 2 is satisfied.
        let g2 = run_gate2(&plan, &templates);
        assert!(g2.assessment.is_pass(), "{:?}", g2.observations);

        // But compare it against a different target: Gate 3 must object, even
        // though nothing about the reaction changed.
        let wrong_target = plasmid(0x22, 2000);
        let g3 = run_gate3(&plan, Some(&wrong_target), &[], Some(&source));
        assert!(!g3.is_pass(), "Gate 3 agreed with Gate 2 on a wrong target");
        assert_eq!(g3.verdict, Verdict::Mismatch);
    }

    /// And the converse: Gate 2 catches a reaction problem that Gate 3's
    /// reconstruction cannot see, because Gate 3 never looks at the template.
    #[test]
    fn gate2_can_fail_a_design_that_gate3_accepts() {
        let source = plasmid(0x31, 2000);
        let k = CloningParams::default();
        let edit = Edit { start: 900, end: 903, replacement: bases("TTT") };
        let mut plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();

        // Replace a primer core with one that has no site on the template. The
        // fragments and junctions are untouched, so the reconstruction still
        // yields the right molecule.
        plan.primers[0].primer.core = bases("GGGGGGGGGGGGGGGGGGGG");
        plan.primers[0].primer.full = plan.primers[0].primer.core.clone();

        let g3 = run_gate3(&plan, Some(&target), &[], Some(&source));
        assert!(g3.is_pass(), "Gate 3 should still rebuild the target: {:?}", g3.differences);

        let g2 = run_gate2(&plan, &[Some(source)]);
        assert!(!g2.assessment.is_pass(), "Gate 2 missed an unprimable design");
        assert!(g2.blocking().any(|o| o.code == "NO_FORWARD_PRIMING"), "{:?}", g2.observations);
    }

    /// An unknown verdict must behave exactly like a failure, never like a
    /// pass (PRD section 9).
    #[test]
    fn an_unassessable_gate_is_not_order_ready() {
        let source = plasmid(0x41, 2000);
        let k = CloningParams::default();
        let plan = plan_sdm(
            &source,
            &[Edit { start: 900, end: 901, replacement: bases("A") }],
            &k,
        )
        .unwrap();
        let templates = vec![Some(source.clone())];

        // No approved target: Gate 3 cannot conclude.
        let combined = run_all_gates(
            &plan,
            &templates,
            &templates,
            None,
            &[],
            Some(&source),
            &k.constraints,
        );
        assert_eq!(combined.gate3.verdict, Verdict::NotAssessable);
        assert!(!combined.order_ready(), "unknown must not count as a pass");
        assert_eq!(combined.status, "NOT_ASSESSABLE");
    }

    /// The three methods are evaluated on identical terms; none gets a free
    /// pass or an automatic preference (PRD METHOD-V16-012).
    #[test]
    fn all_three_methods_are_held_to_the_same_bar() {
        let k = CloningParams::default();
        let mut passed = Vec::new();

        // SDM.
        let s1 = plasmid(0x51, 2400);
        let e = Edit { start: 1200, end: 1202, replacement: bases("GC") };
        let p1 = plan_sdm(&s1, &[e.clone()], &k).unwrap();
        let t1 = apply_edits(&s1, &[e]).unwrap();
        let tm1 = vec![Some(s1.clone())];
        passed.push((
            "SDM",
            run_all_gates(&p1, &tm1, &tm1, Some(&t1), &[], Some(&s1), &k.constraints)
                .order_ready(),
        ));

        // In-Fusion, one insert.
        let v = plasmid(0x52, 2500);
        let ins = InsertSpec {
            source_id: "d".into(),
            source: Dna::parse(&Rng(0x53).dna(900), Topology::Linear).unwrap(),
            start: 200,
            end: 700,
            orientation: Strand::Plus,
        };
        let p2 = plan_infusion(
            &v,
            &VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 800 },
            &[ins.clone()],
            &k,
        )
        .unwrap();
        let t2 = p2.product.clone().unwrap();
        passed.push((
            "In-Fusion",
            run_all_gates(
                &p2,
                &[Some(ins.source.clone())],
                &[None, Some(ins.source.clone())],
                Some(&t2),
                &[],
                Some(&v),
                &k.constraints,
            )
            .order_ready(),
        ));

        // Inverse PCR with an explicit closure.
        let s3 = plasmid(0x54, 2500);
        let p3 = plan_inverse_pcr(
            &s3,
            1000,
            1200,
            &Recircularization::InFusionOverlap { bp: 20 },
            true,
            &k,
        )
        .unwrap();
        let t3 = p3.product.clone().unwrap();
        let tm3 = vec![Some(s3.clone())];
        passed.push((
            "Inverse PCR",
            run_all_gates(&p3, &tm3, &tm3, Some(&t3), &[], Some(&s3), &k.constraints)
                .order_ready(),
        ));

        for (name, ok) in &passed {
            assert!(*ok, "{name} did not pass on its own merits");
        }
        assert_eq!(passed.len(), 3, "all three methods must be exercised");
    }
}
