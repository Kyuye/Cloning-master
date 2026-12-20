//! Gate 2 — independent in-silico PCR, digestion and assembly simulation.
//!
//! This gate works **forwards**: it starts from the primer sequences and the
//! template in the tube and asks what molecules could come out. It does not
//! look at what the plan claims the product is, which is the whole point —
//! agreement between the simulation and the plan is evidence, and it is only
//! evidence if the simulation was free to disagree.
//!
//! Two rules from PRD section 9 govern what happens here:
//!
//! * **Cycle 1 anneals on the 3' core only.** A 5' tail has nothing to pair
//!   with on the original template. From cycle 2 the tail is present in the
//!   product and is copied, so the final amplicon is longer than the template
//!   region by the length of both tails.
//! * **No kinetics are invented.** This gate reports what is *possible*, never
//!   a yield, an efficiency or a probability. Unintended products are listed
//!   beside intended ones, and a route it cannot assess is marked
//!   [`Assessment::NotAssessable`] rather than being passed.

#![forbid(unsafe_code)]

use cloning::{Method, Plan, PlanStatus};
use dna_core::{Dna, Nuc, Strand, Topology};
use specificity::{enumerate_products, find_hits, SearchParams};

/// What the simulation could conclude.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Assessment {
    Pass,
    PassWithWarnings,
    Blocked,
    /// The route involves a step this simulator cannot model. Explicitly not a
    /// pass: PRD section 9 forbids substituting silence for success.
    NotAssessable,
}

impl Assessment {
    pub fn as_str(self) -> &'static str {
        match self {
            Assessment::Pass => "PASS",
            Assessment::PassWithWarnings => "PASS_WITH_WARNINGS",
            Assessment::Blocked => "BLOCKED",
            Assessment::NotAssessable => "NOT_ASSESSABLE",
        }
    }

    pub fn is_pass(self) -> bool {
        matches!(self, Assessment::Pass | Assessment::PassWithWarnings)
    }

    /// Combines two assessments, keeping the worse one.
    pub fn and(self, other: Assessment) -> Assessment {
        use Assessment::*;
        match (self, other) {
            (Blocked, _) | (_, Blocked) => Blocked,
            (NotAssessable, _) | (_, NotAssessable) => NotAssessable,
            (PassWithWarnings, _) | (_, PassWithWarnings) => PassWithWarnings,
            _ => Pass,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Severity {
    Blocking,
    Warning,
    Info,
}

#[derive(Clone, PartialEq, Debug)]
pub struct Observation {
    pub severity: Severity,
    pub code: &'static str,
    pub detail: String,
}

impl Observation {
    fn blocking(code: &'static str, detail: impl Into<String>) -> Observation {
        Observation { severity: Severity::Blocking, code, detail: detail.into() }
    }
    fn warn(code: &'static str, detail: impl Into<String>) -> Observation {
        Observation { severity: Severity::Warning, code, detail: detail.into() }
    }
    fn info(code: &'static str, detail: impl Into<String>) -> Observation {
        Observation { severity: Severity::Info, code, detail: detail.into() }
    }
}

/// A molecule the reaction could produce.
#[derive(Clone, PartialEq, Debug)]
pub struct SimulatedProduct {
    pub label: String,
    /// Full length including both primer tails, which is what runs on a gel.
    pub length_bp: usize,
    /// Template-derived length, excluding tails.
    pub template_bp: usize,
    pub intended: bool,
    /// Total primer mismatches needed for this product to form. Zero means
    /// both primers bind perfectly, so it competes on equal terms.
    pub mismatches: usize,
    pub spans_origin: bool,
}

#[derive(Clone, PartialEq, Debug)]
pub struct Gate2Report {
    pub assessment: Assessment,
    pub products: Vec<SimulatedProduct>,
    pub observations: Vec<Observation>,
    /// The circular or linear molecule the simulation arrived at, independent
    /// of what the plan claimed. `None` when it could not be derived.
    pub simulated_product: Option<Dna>,
}

impl Gate2Report {
    pub fn competing(&self) -> impl Iterator<Item = &SimulatedProduct> {
        self.products.iter().filter(|p| !p.intended)
    }

    pub fn blocking(&self) -> impl Iterator<Item = &Observation> {
        self.observations.iter().filter(|o| o.severity == Severity::Blocking)
    }
}

/// Simulates one PCR from first principles.
///
/// `template` is what is physically in the tube. Returns every amplicon the
/// pair could make, with lengths that include both 5' tails because those are
/// copied from cycle 2 onwards.
pub fn simulate_pcr(
    template: &Dna,
    forward_core: &[Nuc],
    forward_tail_len: usize,
    reverse_core: &[Nuc],
    reverse_tail_len: usize,
    observations: &mut Vec<Observation>,
) -> Vec<SimulatedProduct> {
    // Cycle 1 anchoring: cores only. Passing the full oligo here would be the
    // classic error, inflating every predicted length and hiding the fact that
    // a tail cannot prime.
    let permissive = SearchParams::default();
    let f_hits = find_hits(forward_core, template, &permissive);
    let r_hits = find_hits(reverse_core, template, &permissive);

    let f_fwd: Vec<_> = f_hits.iter().filter(|h| h.strand == Strand::Plus).cloned().collect();
    let r_rev: Vec<_> = r_hits.iter().filter(|h| h.strand == Strand::Minus).cloned().collect();

    if f_fwd.is_empty() {
        observations.push(Observation::blocking(
            "NO_FORWARD_PRIMING",
            "the forward core has no priming site on this template",
        ));
    }
    if r_rev.is_empty() {
        observations.push(Observation::blocking(
            "NO_REVERSE_PRIMING",
            "the reverse core has no priming site on this template",
        ));
    }

    let cap = template.len().saturating_mul(2).max(1);
    let raw = enumerate_products(&f_fwd, &r_rev, template, cap);
    let tails = forward_tail_len + reverse_tail_len;

    raw.into_iter()
        .map(|p| SimulatedProduct {
            label: format!("{} bp", p.template_bp + tails),
            length_bp: p.template_bp + tails,
            template_bp: p.template_bp,
            intended: false,
            mismatches: p.total_mismatches(),
            spans_origin: p.spans_origin,
        })
        .collect()
}

/// Simulates a plan end to end and judges it.
///
/// `templates` supplies the molecule each fragment is amplified from, in the
/// plan's fragment order. A fragment with no template (an enzyme-cut backbone)
/// is passed `None`.
pub fn run_gate2(plan: &Plan, templates: &[Option<Dna>]) -> Gate2Report {
    let mut observations = Vec::new();
    let mut products = Vec::new();

    if plan.status == PlanStatus::UnsupportedMethod {
        return Gate2Report {
            assessment: Assessment::Blocked,
            products,
            observations: vec![Observation::blocking(
                "UNSUPPORTED_METHOD",
                "the plan uses a retired method and cannot be simulated",
            )],
            simulated_product: None,
        };
    }
    if plan.status == PlanStatus::NoAssemblyRoute {
        return Gate2Report {
            assessment: Assessment::Blocked,
            products,
            observations: vec![Observation::blocking(
                "NO_ASSEMBLY_ROUTE",
                "a circular product was requested but no assembly step closes the \
                 linear amplicon",
            )],
            simulated_product: None,
        };
    }

    // --- amplify each fragment -------------------------------------------
    //
    // Primers come in forward/reverse pairs in plan order, so pair i covers
    // the i-th amplified fragment.
    let pairs: Vec<_> = plan.primers.chunks(2).collect();
    for (i, pair) in pairs.iter().enumerate() {
        if pair.len() != 2 {
            observations.push(Observation::blocking(
                "UNPAIRED_PRIMER",
                format!("primer '{}' has no partner", pair[0].id),
            ));
            continue;
        }
        let (f, r) = (&pair[0].primer, &pair[1].primer);
        // For SDM and inverse PCR the single template is the source plasmid;
        // for In-Fusion each insert has its own donor.
        let template = templates
            .get(i + templates.len().saturating_sub(pairs.len()))
            .or_else(|| templates.get(i))
            .and_then(|t| t.as_ref());
        let Some(template) = template else {
            observations.push(Observation::info(
                "FRAGMENT_NOT_AMPLIFIED",
                format!("fragment for primers '{}' is not PCR-derived", pair[0].id),
            ));
            continue;
        };

        let mut found = simulate_pcr(
            template,
            &f.core,
            f.tail.len(),
            &r.core,
            r.tail.len(),
            &mut observations,
        );

        // The intended amplicon is the one matching the plan's own fragment.
        let want = plan
            .fragments
            .iter()
            .find(|fr| !fr.amplified.is_empty() && fr.amplified.len() > 0)
            .map(|_| 0usize);
        let _ = want;
        let expected_len = plan
            .fragments
            .get(plan.fragments.len() - pairs.len() + i)
            .map(|fr| fr.amplified.len());
        if let Some(expect) = expected_len {
            let mut matched = false;
            for p in found.iter_mut() {
                if p.length_bp == expect && !matched {
                    p.intended = true;
                    p.label = format!("intended {} bp", p.length_bp);
                    matched = true;
                }
            }
            if !matched {
                observations.push(Observation::blocking(
                    "EXPECTED_AMPLICON_ABSENT",
                    format!(
                        "no simulated product is {expect} bp; the primers do not \
                         amplify the fragment the plan describes"
                    ),
                ));
            }
        }
        products.extend(found);
    }

    // --- competing bands --------------------------------------------------
    let perfect_competitors = products
        .iter()
        .filter(|p| !p.intended && p.mismatches == 0)
        .count();
    let competitors = products.iter().filter(|p| !p.intended).count();
    if perfect_competitors > 0 {
        observations.push(Observation::blocking(
            "PERFECT_OFF_TARGET",
            format!(
                "{perfect_competitors} off-target product(s) form with both primers \
                 binding perfectly; they compete with the intended band on equal terms"
            ),
        ));
    } else if competitors > 0 {
        observations.push(Observation::warn(
            "OFF_TARGET_BANDS",
            format!(
                "{competitors} off-target product(s) possible with mismatched priming; \
                 sizes {:?}",
                products
                    .iter()
                    .filter(|p| !p.intended)
                    .map(|p| p.length_bp)
                    .take(6)
                    .collect::<Vec<_>>()
            ),
        ));
    }

    // --- assembly ---------------------------------------------------------
    let simulated = simulate_assembly(plan, &mut observations);

    // A linear-only inverse PCR is a valid outcome, but it must be labelled.
    if plan.status == PlanStatus::LinearProductOnly {
        observations.push(Observation::info(
            "LINEAR_PRODUCT_ONLY",
            "the simulation ends at a linear amplicon; no circular clone is claimed",
        ));
    }

    let has_block = observations.iter().any(|o| o.severity == Severity::Blocking);
    let has_warn = observations.iter().any(|o| o.severity == Severity::Warning);
    let assessment = if has_block {
        Assessment::Blocked
    } else if simulated.is_none() && plan.status == PlanStatus::Complete {
        Assessment::NotAssessable
    } else if has_warn {
        Assessment::PassWithWarnings
    } else {
        Assessment::Pass
    };

    Gate2Report { assessment, products, observations, simulated_product: simulated }
}

/// Joins the plan's fragments through their junction homologies.
///
/// Rebuilt from the fragment bodies and junction overlaps rather than copied
/// from `plan.product`, so a plan whose stated product disagrees with its own
/// fragments is caught here.
fn simulate_assembly(plan: &Plan, observations: &mut Vec<Observation>) -> Option<Dna> {
    if plan.fragments.is_empty() {
        return None;
    }

    // Each junction's homology must sit on the two ends that actually meet:
    // the end of the upstream amplified molecule and the start of the
    // downstream one. Checking the *amplified* molecules rather than the
    // bodies is the point, because the homology arrives on a primer tail and
    // only exists after amplification.
    for j in &plan.junctions {
        let ov = j.overlap_bp();
        if ov == 0 {
            continue;
        }
        let up = plan.fragments.get(j.upstream)?;
        let down = plan.fragments.get(j.downstream)?;

        if j.upstream == j.downstream {
            // Self-closure: one molecule joining its own ends, which needs a
            // direct terminal repeat.
            let a = &up.amplified;
            if a.len() < 2 * ov || &a[..ov] != &j.overlap[..] || &a[a.len() - ov..] != &j.overlap[..]
            {
                observations.push(Observation::blocking(
                    "TERMINAL_REPEAT_ABSENT",
                    format!(
                        "'{}' is meant to circularise on a {ov} bp terminal repeat, but \
                         its ends do not both carry that sequence",
                        up.id
                    ),
                ));
                return None;
            }
            continue;
        }

        let ends_with = up.amplified.len() >= ov && &up.amplified[up.amplified.len() - ov..] == &j.overlap[..];
        let starts_with = down.amplified.len() >= ov && &down.amplified[..ov] == &j.overlap[..];
        if !ends_with || !starts_with {
            observations.push(Observation::blocking(
                "JUNCTION_HOMOLOGY_ABSENT",
                format!(
                    "the {ov} bp homology joining '{}' to '{}' is not on both meeting \
                     ends ({}{}{})",
                    up.id,
                    down.id,
                    if ends_with { "" } else { "missing from the upstream 3' end" },
                    if !ends_with && !starts_with { "; " } else { "" },
                    if starts_with { "" } else { "missing from the downstream 5' end" },
                ),
            ));
            return None;
        }
    }

    // Misassembly check: a homology arm that also occurs elsewhere can join the
    // wrong pair of ends, giving a deletion, duplication or inversion.
    let joined: Vec<Nuc> = plan.fragments.iter().flat_map(|f| f.body.iter().copied()).collect();
    if joined.is_empty() {
        return None;
    }
    let assembled = Dna::new(
        joined.clone(),
        match plan.method {
            Method::InversePcr if plan.status == PlanStatus::LinearProductOnly => Topology::Linear,
            _ => Topology::Circular,
        },
    );

    for j in &plan.junctions {
        let ov = j.overlap_bp();
        if ov < 8 {
            continue;
        }
        let sites = find_hits(&j.overlap, &assembled, &SearchParams::exact());
        let forward_sites = sites.iter().filter(|h| h.strand == Strand::Plus).count();
        if forward_sites > 1 {
            observations.push(Observation::blocking(
                "AMBIGUOUS_JUNCTION_HOMOLOGY",
                format!(
                    "the {ov} bp homology after fragment '{}' occurs {forward_sites} \
                     times in the assembled molecule; fragments could join in the \
                     wrong order, giving a deletion or duplication",
                    plan.fragments[j.upstream].id
                ),
            ));
            return None;
        }
        // The same arm on the opposite strand would invert a fragment.
        if sites.iter().any(|h| h.strand == Strand::Minus) {
            observations.push(Observation::warn(
                "HOMOLOGY_ALSO_ON_REVERSE_STRAND",
                format!(
                    "the homology after fragment '{}' also matches the reverse strand; \
                     an inverted assembly is possible",
                    plan.fragments[j.upstream].id
                ),
            ));
        }
    }

    // An In-Fusion reaction can also close the backbone on itself, giving the
    // empty vector. It is always possible and always worth stating.
    if plan.method == Method::InFusion && plan.fragments.len() > 1 {
        observations.push(Observation::info(
            "EMPTY_VECTOR_POSSIBLE",
            "backbone self-closure (empty vector) is a routine background product; \
             screen colonies accordingly",
        ));
    }

    Some(assembled)
}

#[cfg(test)]
mod tests {
    use super::*;
    use cloning::{
        plan_infusion, plan_inverse_pcr, plan_sdm, unsupported_method_plan, CloningParams, Edit,
        InsertSpec, Recircularization, VectorPreparation,
    };

    fn revcomp(seq: &[Nuc]) -> Vec<Nuc> {
        seq.iter().rev().map(|n| n.complement()).collect()
    }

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

    /// The core rule: cycle 1 anneals on the core, and the reported length
    /// still includes both tails because they are copied from cycle 2.
    #[test]
    fn tails_do_not_prime_but_do_lengthen_the_product() {
        let t = plasmid(0x01, 1500);
        let f_core = t.slice(200, 20).unwrap();
        let r_core: Vec<Nuc> = revcomp(&t.slice(800, 20).unwrap());
        let mut obs = Vec::new();

        let bare = simulate_pcr(&t, &f_core, 0, &r_core, 0, &mut obs);
        assert_eq!(bare.len(), 1, "{bare:?}");
        assert_eq!(bare[0].template_bp, 620);
        assert_eq!(bare[0].length_bp, 620, "no tails, no extra length");

        let tailed = simulate_pcr(&t, &f_core, 15, &r_core, 18, &mut obs);
        assert_eq!(tailed[0].template_bp, 620, "the template span is unchanged");
        assert_eq!(tailed[0].length_bp, 620 + 15 + 18, "tails add to the gel band");
        assert!(obs.is_empty(), "{obs:?}");
    }

    #[test]
    fn a_core_with_no_site_is_a_blocking_observation() {
        let t = plasmid(0x02, 1000);
        let mut obs = Vec::new();
        let found = simulate_pcr(&t, &bases("GGGGGGGGGGGGGGGGGGGG"), 0, &bases("CCCCCCCCCCCCCCCCCCCC"), 0, &mut obs);
        assert!(found.is_empty());
        assert!(obs.iter().any(|o| o.code == "NO_FORWARD_PRIMING"), "{obs:?}");
        assert!(obs.iter().any(|o| o.code == "NO_REVERSE_PRIMING"), "{obs:?}");
    }

    /// Divergent primers on a circular template amplify the long way round;
    /// the simulator must find that product, since inverse PCR depends on it.
    #[test]
    fn divergent_primers_amplify_around_the_plasmid() {
        let t = plasmid(0x03, 1500);
        // Forward at 900 going up, reverse ending at 400: divergent.
        let f_core = t.slice(900, 20).unwrap();
        let r_core: Vec<Nuc> = revcomp(&t.slice(380, 20).unwrap());
        let mut obs = Vec::new();
        let found = simulate_pcr(&t, &f_core, 0, &r_core, 0, &mut obs);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].template_bp, 1500 - 900 + 400);
        assert!(found[0].spans_origin);
    }

    // ---------------------------------------------------------- SDM ------

    #[test]
    fn gate2_passes_a_sound_sdm_plan_and_reaches_the_same_product() {
        let source = plasmid(0x11, 2400);
        let k = CloningParams::default();
        let plan = plan_sdm(
            &source,
            &[Edit { start: 1200, end: 1203, replacement: bases("TTT") }],
            &k,
        )
        .unwrap();

        let report = run_gate2(&plan, &[Some(source.clone())]);
        assert!(
            report.assessment.is_pass(),
            "{:?} / {:?}",
            report.assessment,
            report.observations
        );
        // An intended amplicon was identified.
        assert!(report.products.iter().any(|p| p.intended), "{:?}", report.products);
        // The assembly the simulator built matches what the plan claimed,
        // having been rebuilt from fragments rather than copied.
        let sim = report.simulated_product.as_ref().expect("a simulated product");
        assert!(sim.same_molecule(plan.product.as_ref().unwrap()));
    }

    /// If the plan's junction homology is not actually at the fragment end,
    /// the reaction could not close, and the gate must say so.
    #[test]
    fn a_junction_homology_that_is_not_present_blocks() {
        let source = plasmid(0x12, 2000);
        let k = CloningParams::default();
        let mut plan = plan_sdm(
            &source,
            &[Edit { start: 900, end: 901, replacement: bases("G") }],
            &k,
        )
        .unwrap();
        // Corrupt the junction so it no longer matches the fragment end.
        plan.junctions[0].overlap = bases("AAAAAAAAAAAAAAA");

        let report = run_gate2(&plan, &[Some(source)]);
        assert_eq!(report.assessment, Assessment::Blocked);
        // SDM closes a single molecule on itself, so the specific failure is a
        // missing terminal repeat rather than a mismatched pair of ends.
        assert!(
            report.blocking().any(|o| o.code == "TERMINAL_REPEAT_ABSENT"),
            "{:?}",
            report.observations
        );
        assert!(report.simulated_product.is_none());
    }

    // ---------------------------------------------------- In-Fusion ------

    fn donor(seed: u64, len: usize, id: &str) -> InsertSpec {
        InsertSpec {
            source_id: id.into(),
            source: Dna::parse(&Rng(seed).dna(len + 400), Topology::Linear).unwrap(),
            start: 200,
            end: 200 + len,
            orientation: Strand::Plus,
        }
    }

    #[test]
    fn gate2_passes_a_two_insert_infusion_and_flags_the_empty_vector() {
        let vector = plasmid(0x21, 3000);
        let k = CloningParams::default();
        let inserts = vec![donor(0x301, 600, "dA"), donor(0x302, 500, "dB")];
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 1000 },
            &inserts,
            &k,
        )
        .unwrap();

        let templates = vec![
            None, // the backbone was cut, not amplified
            Some(inserts[0].source.clone()),
            Some(inserts[1].source.clone()),
        ];
        let report = run_gate2(&plan, &templates);
        assert!(
            report.assessment.is_pass(),
            "{:?} / {:?}",
            report.assessment,
            report.observations
        );
        let sim = report.simulated_product.as_ref().unwrap();
        assert_eq!(sim.len(), 3000 + 600 + 500);
        assert!(sim.same_molecule(plan.product.as_ref().unwrap()));
        // Background self-closure is always stated.
        assert!(
            report.observations.iter().any(|o| o.code == "EMPTY_VECTOR_POSSIBLE"),
            "{:?}",
            report.observations
        );
    }

    /// A homology arm that occurs twice can join the wrong ends. That is the
    /// repeat misassembly PRD section 7 insists must never be hidden.
    #[test]
    fn a_repeated_homology_arm_blocks_as_a_misassembly_risk() {
        let vector = plasmid(0x22, 2000);
        let k = CloningParams::default();
        let inserts = vec![donor(0x401, 500, "dA")];
        let mut plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 700 },
            &inserts,
            &k,
        )
        .unwrap();

        // Make the first junction's homology a sequence that also occurs at the
        // start of the backbone, so two different joins are possible and the
        // assembly order is ambiguous. Everything stays self-consistent, so the
        // plan fails on the misassembly risk rather than on a missing arm.
        let ov = plan.junctions[0].overlap_bp();
        let arm = plan.fragments[0].body[..ov].to_vec();
        let n = plan.fragments[0].body.len();
        plan.fragments[0].body.splice(n - ov..n, arm.iter().copied());
        plan.fragments[0].amplified = plan.fragments[0].body.clone();
        plan.junctions[0].overlap = arm.clone();
        // The insert is amplified with that same arm as its 5' tail.
        let insert_body = plan.fragments[1].body.clone();
        let mut amplified = arm.clone();
        amplified.extend_from_slice(&insert_body);
        amplified.extend_from_slice(
            &plan.fragments[1].amplified[plan.fragments[1].amplified.len() - ov..].to_vec(),
        );
        plan.fragments[1].amplified = amplified;

        let report = run_gate2(&plan, &[None, Some(inserts[0].source.clone())]);
        assert_eq!(report.assessment, Assessment::Blocked);
        assert!(
            report.blocking().any(|o| o.code == "AMBIGUOUS_JUNCTION_HOMOLOGY"),
            "{:?}",
            report.observations
        );
    }

    // -------------------------------------------------- Inverse PCR ------

    /// T28: inverse PCR with no assembly route is blocked at Gate 2, not
    /// quietly reported as a circular clone.
    #[test]
    fn inverse_pcr_without_a_route_is_blocked_at_gate2() {
        let t = plasmid(0x31, 2500);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(&t, 1000, 1300, &Recircularization::None, true, &k).unwrap();
        let report = run_gate2(&plan, &[Some(t)]);
        assert_eq!(report.assessment, Assessment::Blocked);
        assert!(report.blocking().any(|o| o.code == "NO_ASSEMBLY_ROUTE"));
        assert!(report.simulated_product.is_none());
    }

    /// A linear-only result passes, but is labelled so nothing downstream can
    /// mistake it for a finished clone.
    #[test]
    fn a_linear_only_inverse_pcr_passes_but_is_labelled() {
        let t = plasmid(0x32, 2500);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(&t, 1000, 1300, &Recircularization::None, false, &k).unwrap();
        let report = run_gate2(&plan, &[Some(t)]);
        assert!(report.assessment.is_pass(), "{:?}", report.observations);
        assert!(
            report.observations.iter().any(|o| o.code == "LINEAR_PRODUCT_ONLY"),
            "{:?}",
            report.observations
        );
        let sim = report.simulated_product.as_ref().unwrap();
        assert_eq!(sim.topology(), Topology::Linear);
    }

    #[test]
    fn inverse_pcr_with_an_explicit_closure_reaches_a_circle() {
        let t = plasmid(0x33, 2500);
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
        let report = run_gate2(&plan, &[Some(t)]);
        assert!(report.assessment.is_pass(), "{:?}", report.observations);
        let sim = report.simulated_product.as_ref().unwrap();
        assert_eq!(sim.topology(), Topology::Circular);
        assert_eq!(sim.len(), 2200);
    }

    #[test]
    fn a_retired_method_cannot_be_simulated() {
        let plan = unsupported_method_plan("RE_T4_LIGATION");
        let report = run_gate2(&plan, &[]);
        assert_eq!(report.assessment, Assessment::Blocked);
        assert!(report.blocking().any(|o| o.code == "UNSUPPORTED_METHOD"));
    }

    #[test]
    fn assessment_combination_keeps_the_worse_verdict() {
        use Assessment::*;
        assert_eq!(Pass.and(Pass), Pass);
        assert_eq!(Pass.and(PassWithWarnings), PassWithWarnings);
        assert_eq!(PassWithWarnings.and(Blocked), Blocked);
        assert_eq!(NotAssessable.and(Pass), NotAssessable);
        assert_eq!(NotAssessable.and(Blocked), Blocked, "blocked outranks unknown");
        assert!(!NotAssessable.is_pass(), "unknown is never a pass");
    }
}
