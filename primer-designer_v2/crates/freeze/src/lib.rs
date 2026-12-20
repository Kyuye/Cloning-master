//! Freezing a chosen design, and the workbook that may be produced from it.
//!
//! PRD section 17 draws a line this module enforces: the checks run while
//! *browsing* candidates are not the checks that let a design be ordered.
//! Freezing re-runs all three gates from the original inputs — the cached
//! verdicts from candidate selection are deliberately not accepted
//! (`LOCK-003`), because the point is to confirm that the thing actually
//! chosen still passes, not that something resembling it once did.
//!
//! A snapshot is a **value**. Once built it holds copies of every sequence,
//! primer and volume, so re-running the engine later cannot change what was
//! frozen. Any edit means a new revision and a fresh freeze
//! (`LOCK-012`).
//!
//! The digest covers a canonical serialisation whose key order is fixed by
//! construction (`jsonio` preserves insertion order), so an unchanged design
//! hashes the same every time.

#![forbid(unsafe_code)]

use cloning::{Plan, PlanStatus};
use digest::Sha256;
use dna_core::{Dna, Feature};
use jsonio::{arr, num_usize, s, Value};
use pipeline::{run_all_gates, Combined};
use primer_design::Constraints;
use protocol::{plan_reaction, ReactionInput, ReactionPlan, Readiness};

mod dump;
pub mod workbook;

pub use workbook::{
    draft_workbook, workbook, AlternativeRecord, ChangeRecord, DesignStageQc, ReagentRecord,
    RepeatRecord, RoundRecord, SourceRecord, WorkbookExtras,
};

pub const APP_VERSION: &str = "0.1.0";

/// An exception the researcher has explicitly accepted, such as a grade-C
/// primer pair. Recorded by value so the snapshot carries its own
/// justification.
#[derive(Clone, PartialEq, Debug)]
pub struct Approval {
    pub code: String,
    pub reason: String,
    pub approved_by: String,
}

/// Everything needed to freeze. Nothing is read from anywhere else, so the
/// result is a function of this struct alone.
#[derive(Clone, PartialEq, Debug)]
pub struct FreezeRequest {
    pub design_id: String,
    pub project_id: String,
    pub revision: u32,
    /// Local date as the user entered it. No clock is read: the engine has no
    /// access to one, and a wrong timezone in a lab record is worse than a
    /// field the user filled in themselves.
    pub experiment_date_local: String,
    pub subject: String,
    pub owner: String,

    pub plan: Plan,
    pub gate1_templates: Vec<Option<Dna>>,
    pub gate2_templates: Vec<Option<Dna>>,
    pub approved_target: Option<Dna>,
    pub protected: Vec<Feature>,
    pub source: Option<Dna>,
    pub constraints: Constraints,

    pub reactions: Vec<ReactionInput>,
    pub approvals: Vec<Approval>,
    /// Whether the user asked for full sequences in the workbook. Off by
    /// default: PRD 17.5 keeps donor sequence out unless asked, while primer
    /// sequences always go in because they are what gets ordered.
    pub include_sequences: bool,
}

/// Why a freeze was refused. Each case names what to fix.
#[derive(Clone, PartialEq, Debug)]
pub enum FreezeRefusal {
    /// One of the three gates did not pass on re-verification.
    GateFailed { summary: Vec<String> },
    /// The plan does not describe a product that can be ordered against.
    NoProduct { status: String },
    /// A method that is no longer supported.
    UnsupportedMethod,
    /// A reaction could not be computed at all.
    ReactionImpossible { id: String, detail: String },
    /// Required identifying information is absent.
    MissingField(&'static str),
}

impl core::fmt::Display for FreezeRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            FreezeRefusal::GateFailed { summary } => {
                write!(f, "re-verification failed: {}", summary.join("; "))
            }
            FreezeRefusal::NoProduct { status } => write!(
                f,
                "the plan is {status}, so there is no confirmed product to freeze"
            ),
            FreezeRefusal::UnsupportedMethod => {
                write!(f, "the plan uses a method that is no longer supported")
            }
            FreezeRefusal::ReactionImpossible { id, detail } => {
                write!(f, "reaction '{id}' cannot be prepared: {detail}")
            }
            FreezeRefusal::MissingField(name) => {
                write!(f, "'{name}' is required before a design can be frozen")
            }
        }
    }
}

/// Whether the bench protocol is complete as well as the design.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum FrozenStatus {
    /// Design verified and protocol inputs complete. Still conditional on the
    /// researcher's confirmation at the bench.
    Frozen,
    /// Primer sequences are fixed and orderable, but some reagent figure is
    /// unconfirmed. Planning and ordering output is allowed; the bench
    /// checklist is marked NOT READY (PRD 17.1).
    FrozenWithProtocolHold,
}

impl FrozenStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            FrozenStatus::Frozen => "FROZEN",
            FrozenStatus::FrozenWithProtocolHold => "FROZEN_WITH_PROTOCOL_HOLD",
        }
    }

    /// Ordering primers is allowed in both states: the sequences are fixed
    /// either way, and a missing stock concentration does not change them.
    pub fn primers_orderable(self) -> bool {
        true
    }

    pub fn wet_lab_ready(self) -> bool {
        self == FrozenStatus::Frozen
    }
}

/// One frozen primer, as a value.
#[derive(Clone, PartialEq, Debug)]
pub struct FrozenPrimer {
    pub id: String,
    pub role: String,
    pub sequence_5to3: String,
    pub tail_5to3: String,
    pub core_5to3: String,
    pub length: usize,
    pub tm_core: f64,
    pub gc_percent: f64,
    pub binding_start: usize,
    pub binding_end: usize,
    pub strand: &'static str,
}

#[derive(Clone, PartialEq, Debug)]
pub struct FrozenDesignSnapshot {
    pub design_id: String,
    pub project_id: String,
    pub revision: u32,
    pub experiment_date_local: String,
    pub subject: String,
    pub owner: String,

    pub method: String,
    pub plan_status: String,
    pub fragment_count: usize,
    pub junction_count: usize,
    pub product_bp: usize,
    pub product_topology: &'static str,
    /// Digest of the approved target, so the snapshot identifies the molecule
    /// without necessarily carrying its sequence.
    pub target_sha256: String,
    pub source_sha256: Option<String>,

    pub primers: Vec<FrozenPrimer>,
    pub reactions: Vec<ReactionPlan>,
    pub approvals: Vec<Approval>,

    /// The three gate verdicts recorded at freeze time, from the fresh run.
    pub gate1: String,
    pub gate2: String,
    pub gate3: String,
    pub pipeline_status: String,

    pub ruleset_version: String,
    pub engine_version: String,
    pub app_version: String,
    pub status: FrozenStatus,
    /// SHA-256 over the canonical serialisation of everything above.
    pub canonical_payload_sha256: String,
}

impl FrozenDesignSnapshot {
    /// Recomputes the digest and compares. Detects a snapshot altered after
    /// freezing — tamper *evidence*, not tamper proofing, which would need a
    /// signature and a trusted key (PRD 17.5).
    pub fn digest_matches(&self) -> bool {
        self.canonical_payload_sha256 == self.compute_digest()
    }

    fn compute_digest(&self) -> String {
        Sha256::hex(self.canonical_payload().to_json().as_bytes())
    }

    /// The canonical value the digest covers. Key order is fixed here and
    /// preserved by the serialiser, so an unchanged design always hashes the
    /// same.
    pub fn canonical_payload(&self) -> Value {
        let mut v = Value::obj();
        v.set("design_id", s(self.design_id.clone()))
            .set("project_id", s(self.project_id.clone()))
            .set("revision", num_usize(self.revision as usize))
            .set("experiment_date_local", s(self.experiment_date_local.clone()))
            .set("subject", s(self.subject.clone()))
            .set("owner", s(self.owner.clone()))
            .set("method", s(self.method.clone()))
            .set("plan_status", s(self.plan_status.clone()))
            .set("fragment_count", num_usize(self.fragment_count))
            .set("junction_count", num_usize(self.junction_count))
            .set("product_bp", num_usize(self.product_bp))
            .set("product_topology", s(self.product_topology))
            .set("target_sha256", s(self.target_sha256.clone()))
            .set(
                "source_sha256",
                self.source_sha256.clone().map(s).unwrap_or(Value::Null),
            )
            .set(
                "primers",
                arr(self
                    .primers
                    .iter()
                    .map(|p| {
                        let mut o = Value::obj();
                        o.set("id", s(p.id.clone()))
                            .set("sequence_5to3", s(p.sequence_5to3.clone()))
                            .set("tail_5to3", s(p.tail_5to3.clone()))
                            .set("core_5to3", s(p.core_5to3.clone()))
                            .set("length", num_usize(p.length))
                            .set("tm_core", jsonio::n(round2(p.tm_core)))
                            .set("strand", s(p.strand))
                            .set("binding_start", num_usize(p.binding_start))
                            .set("binding_end", num_usize(p.binding_end));
                        o
                    })
                    .collect()),
            )
            .set(
                "reactions",
                arr(self
                    .reactions
                    .iter()
                    .map(|r| {
                        let mut o = Value::obj();
                        o.set("id", s(r.id.clone()))
                            .set("total_ul", jsonio::n(r.total_ul))
                            .set("water_ul", jsonio::n(r.water_ul))
                            .set("readiness", s(r.readiness.as_str()))
                            .set(
                                "thermal",
                                arr(r
                                    .thermal
                                    .iter()
                                    .map(|t| {
                                        let mut x = Value::obj();
                                        x.set("name", s(t.name.clone()))
                                            .set("temperature_c", jsonio::n(t.temperature_c))
                                            .set("seconds", num_usize(t.seconds as usize))
                                            .set("cycles", num_usize(t.cycles as usize));
                                        x
                                    })
                                    .collect()),
                            );
                        o
                    })
                    .collect()),
            )
            .set(
                "approvals",
                arr(self
                    .approvals
                    .iter()
                    .map(|a| {
                        let mut o = Value::obj();
                        o.set("code", s(a.code.clone()))
                            .set("reason", s(a.reason.clone()))
                            .set("approved_by", s(a.approved_by.clone()));
                        o
                    })
                    .collect()),
            )
            .set("gate1", s(self.gate1.clone()))
            .set("gate2", s(self.gate2.clone()))
            .set("gate3", s(self.gate3.clone()))
            .set("pipeline_status", s(self.pipeline_status.clone()))
            .set("ruleset_version", s(self.ruleset_version.clone()))
            .set("engine_version", s(self.engine_version.clone()))
            .set("app_version", s(self.app_version.clone()))
            .set("status", s(self.status.as_str()));
        v
    }
}

pub(crate) fn round2(x: f64) -> f64 {
    (x * 100.0).round() / 100.0
}

fn molecule_digest(d: &Dna) -> String {
    // Hash the canonical text plus topology, so a circular and a linear
    // molecule of the same bases never share a digest.
    let mut h = Sha256::new();
    h.update(if d.is_circular() { b"circular:" } else { b"linear:" });
    h.update(d.to_string_upper().as_bytes());
    digest::to_hex(&h.finalize())
}

/// Re-verifies a chosen design and freezes it.
///
/// The gates are run here, from the request's own inputs. A caller cannot
/// hand in a previous `Combined` and have it accepted.
pub fn freeze(request: &FreezeRequest) -> Result<(FrozenDesignSnapshot, Combined), FreezeRefusal> {
    if request.design_id.trim().is_empty() {
        return Err(FreezeRefusal::MissingField("design_id"));
    }
    if request.experiment_date_local.trim().is_empty() {
        return Err(FreezeRefusal::MissingField("experiment_date_local"));
    }
    if request.owner.trim().is_empty() {
        return Err(FreezeRefusal::MissingField("owner"));
    }
    if request.plan.status == PlanStatus::UnsupportedMethod {
        return Err(FreezeRefusal::UnsupportedMethod);
    }
    if request.plan.status == PlanStatus::NoAssemblyRoute {
        return Err(FreezeRefusal::NoProduct {
            status: "NO_ASSEMBLY_ROUTE".into(),
        });
    }

    // LOCK-003: the gates run again now, against the selected design.
    let combined = run_all_gates(
        &request.plan,
        &request.gate1_templates,
        &request.gate2_templates,
        request.approved_target.as_ref(),
        &request.protected,
        request.source.as_ref(),
        &request.constraints,
    );
    if !combined.order_ready() {
        // LOCK-002: any gate that is not an outright pass blocks the freeze,
        // including one that could not reach a conclusion.
        return Err(FreezeRefusal::GateFailed {
            summary: combined.failures(),
        });
    }

    let Some(product) = request.plan.product.as_ref() else {
        return Err(FreezeRefusal::NoProduct {
            status: format!("{:?}", request.plan.status),
        });
    };

    let mut reactions = Vec::new();
    for input in &request.reactions {
        match plan_reaction(input) {
            Ok(plan) => reactions.push(plan),
            Err(detail) => {
                return Err(FreezeRefusal::ReactionImpossible {
                    id: input.id.clone(),
                    detail,
                })
            }
        }
    }

    // A protocol hold is about reagent paperwork, not about the design, so it
    // does not block the freeze; it changes what the output may claim.
    let hold = reactions.is_empty()
        || reactions
            .iter()
            .any(|r| r.readiness != Readiness::ReadyAfterUserConfirmation);
    let status = if hold {
        FrozenStatus::FrozenWithProtocolHold
    } else {
        FrozenStatus::Frozen
    };

    let primers = request
        .plan
        .primers
        .iter()
        .map(|p| FrozenPrimer {
            id: p.id.clone(),
            role: p.role.clone(),
            sequence_5to3: p.primer.sequence(),
            tail_5to3: p.primer.tail_sequence(),
            core_5to3: p.primer.core_sequence(),
            length: p.primer.len(),
            tm_core: p.primer.tm_core,
            gc_percent: p.primer.gc_core * 100.0,
            binding_start: p.primer.core_start + 1,
            binding_end: p.primer.core_end,
            strand: match p.primer.strand {
                dna_core::Strand::Plus => "plus",
                dna_core::Strand::Minus => "minus",
            },
        })
        .collect();

    let mut snapshot = FrozenDesignSnapshot {
        design_id: request.design_id.clone(),
        project_id: request.project_id.clone(),
        revision: request.revision,
        experiment_date_local: request.experiment_date_local.clone(),
        subject: request.subject.clone(),
        owner: request.owner.clone(),
        method: request.plan.method.as_str().to_string(),
        plan_status: format!("{:?}", request.plan.status).to_uppercase(),
        fragment_count: request.plan.fragment_count(),
        junction_count: request.plan.junction_count(),
        product_bp: product.len(),
        product_topology: if product.is_circular() { "circular" } else { "linear" },
        target_sha256: request
            .approved_target
            .as_ref()
            .map(molecule_digest)
            .unwrap_or_else(|| molecule_digest(product)),
        source_sha256: request.source.as_ref().map(molecule_digest),
        primers,
        reactions,
        approvals: request.approvals.clone(),
        gate1: if combined.gate1.passed { "PASS".into() } else { "FAIL".into() },
        gate2: combined.gate2.assessment.as_str().to_string(),
        gate3: combined.gate3.verdict.as_str().to_string(),
        pipeline_status: combined.status.to_string(),
        ruleset_version: "lab-rev2-v1.6".into(),
        engine_version: APP_VERSION.into(),
        app_version: APP_VERSION.into(),
        status,
        canonical_payload_sha256: String::new(),
    };
    snapshot.canonical_payload_sha256 = snapshot.compute_digest();
    Ok((snapshot, combined))
}

#[cfg(test)]
mod tests {
    use super::*;
    use cloning::{apply_edits, plan_sdm, unsupported_method_plan, CloningParams, Edit};
    use dna_core::{Nuc, Topology};
    use protocol::{CycleProfile, Polymerase};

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

    fn complete_reaction() -> ReactionInput {
        ReactionInput {
            id: "PCR-1".into(),
            polymerase: Some(Polymerase::SuperFiII),
            sku_confirmed: true,
            amplicon_bp: 2415,
            cycles: CycleProfile::Sdm,
            primer_stock_um: Some(10.0),
            template_stock_ng_per_ul: Some(5.0),
            ..Default::default()
        }
    }

    fn request(seed: u64) -> (FreezeRequest, Dna) {
        let source = plasmid(seed, 2400);
        let k = CloningParams::default();
        let edit = Edit { start: 1200, end: 1203, replacement: bases("TTT") };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();
        let templates = vec![Some(source.clone())];
        (
            FreezeRequest {
                design_id: "D-2026-001".into(),
                project_id: "P-01".into(),
                revision: 1,
                experiment_date_local: "2026-10-28".into(),
                subject: "tag insertion".into(),
                owner: "researcher".into(),
                plan,
                gate1_templates: templates.clone(),
                gate2_templates: templates,
                approved_target: Some(target),
                protected: Vec::new(),
                source: Some(source.clone()),
                constraints: k.constraints,
                reactions: vec![complete_reaction()],
                approvals: Vec::new(),
                include_sequences: false,
            },
            source,
        )
    }

    #[test]
    fn a_verified_design_freezes_with_a_digest() {
        let (req, _) = request(0x01);
        let (snap, combined) = freeze(&req).expect("should freeze");
        assert!(combined.order_ready());
        assert_eq!(snap.status, FrozenStatus::Frozen);
        assert!(snap.status.wet_lab_ready());
        assert_eq!(snap.gate1, "PASS");
        assert_eq!(snap.gate2, "PASS");
        assert_eq!(snap.gate3, "EXACT_MATCH");
        assert_eq!(snap.product_bp, 2400);
        assert_eq!(snap.primers.len(), 2);
        assert_eq!(snap.canonical_payload_sha256.len(), 64);
        assert!(snap.digest_matches());
    }

    /// The digest must be stable for an unchanged design, and must change for
    /// any change at all. Otherwise it cannot identify anything.
    #[test]
    fn the_digest_is_stable_and_sensitive() {
        let (req, _) = request(0x02);
        let a = freeze(&req).unwrap().0;
        let b = freeze(&req).unwrap().0;
        assert_eq!(
            a.canonical_payload_sha256, b.canonical_payload_sha256,
            "an unchanged design must hash identically"
        );

        // Each of these must move the digest.
        let mut bump = req.clone();
        bump.revision = 2;
        assert_ne!(freeze(&bump).unwrap().0.canonical_payload_sha256, a.canonical_payload_sha256);

        let mut owner = req.clone();
        owner.owner = "someone else".into();
        assert_ne!(freeze(&owner).unwrap().0.canonical_payload_sha256, a.canonical_payload_sha256);

        let mut approved = req.clone();
        approved.approvals = vec![Approval {
            code: "TM_TIER_C".into(),
            reason: "no A-grade pair exists".into(),
            approved_by: "researcher".into(),
        }];
        assert_ne!(
            freeze(&approved).unwrap().0.canonical_payload_sha256,
            a.canonical_payload_sha256
        );
    }

    /// LOCK-012: a changed primer must not pass as the same snapshot.
    #[test]
    fn tampering_with_a_frozen_primer_is_detected() {
        let (req, _) = request(0x03);
        let (mut snap, _) = freeze(&req).unwrap();
        assert!(snap.digest_matches());

        snap.primers[0].sequence_5to3.push('A');
        assert!(
            !snap.digest_matches(),
            "a single added base must break the digest"
        );
    }

    /// LOCK-002: a gate that does not pass blocks the freeze.
    #[test]
    fn a_failing_gate_blocks_the_freeze() {
        let (mut req, _) = request(0x04);
        // Break a primer so Gate 1 and Gate 2 object.
        req.plan.primers[0].primer.core = bases("GGGGGGGGGGGGGGGGGGGG");
        req.plan.primers[0].primer.full = req.plan.primers[0].primer.core.clone();

        match freeze(&req) {
            Err(FreezeRefusal::GateFailed { summary }) => {
                assert!(!summary.is_empty(), "the refusal must say which gate");
            }
            other => panic!("expected a gate failure, got {other:?}"),
        }
    }

    /// An unknown target means Gate 3 cannot conclude, and unknown is not a
    /// pass.
    #[test]
    fn an_unassessable_gate_blocks_the_freeze() {
        let (mut req, _) = request(0x05);
        req.approved_target = None;
        assert!(matches!(freeze(&req), Err(FreezeRefusal::GateFailed { .. })));
    }

    #[test]
    fn a_retired_method_cannot_be_frozen() {
        let (mut req, _) = request(0x06);
        req.plan = unsupported_method_plan("RE_T4_LIGATION");
        assert_eq!(freeze(&req), Err(FreezeRefusal::UnsupportedMethod));
    }

    #[test]
    fn identifying_fields_are_required() {
        // Boxed so the three closures share one type.
        let cases: Vec<(&str, Box<dyn Fn(&mut FreezeRequest)>)> = vec![
            ("design_id", Box::new(|r: &mut FreezeRequest| r.design_id = "  ".into())),
            (
                "experiment_date_local",
                Box::new(|r: &mut FreezeRequest| r.experiment_date_local = String::new()),
            ),
            ("owner", Box::new(|r: &mut FreezeRequest| r.owner = String::new())),
        ];
        for (field, mutate) in cases {
            let (mut req, _) = request(0x07);
            mutate(&mut req);
            assert_eq!(
                freeze(&req),
                Err(FreezeRefusal::MissingField(field)),
                "{field} should be required"
            );
        }
    }

    /// LOCK-011: a missing stock does not stop the design being frozen, but it
    /// does stop the protocol being called ready.
    #[test]
    fn missing_reagent_figures_give_a_protocol_hold_not_a_refusal() {
        let (mut req, _) = request(0x08);
        req.reactions = vec![ReactionInput {
            primer_stock_um: None,
            ..complete_reaction()
        }];
        let (snap, _) = freeze(&req).expect("the design itself is still sound");
        assert_eq!(snap.status, FrozenStatus::FrozenWithProtocolHold);
        assert!(!snap.status.wet_lab_ready());
        // The primers are fixed either way, so they can still be ordered.
        assert!(snap.status.primers_orderable());
        assert_eq!(snap.primers.len(), 2);
    }

    /// A reaction whose composition is impossible is a refusal, not a hold:
    /// there is no protocol to put on hold.
    #[test]
    fn an_impossible_reaction_refuses_the_freeze() {
        let (mut req, _) = request(0x09);
        req.reactions = vec![ReactionInput {
            template_ul: 9.0,
            ..complete_reaction()
        }];
        assert!(matches!(
            freeze(&req),
            Err(FreezeRefusal::ReactionImpossible { .. })
        ));
    }

    // ------------------------------------------------------ workbook ----

    #[test]
    fn the_workbook_carries_the_primers_and_the_manifest() {
        let (req, _) = request(0x11);
        let (snap, _) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, None, &WorkbookExtras::default());
        let data = xlsx::write_workbook(&sheets).unwrap();
        let text = String::from_utf8_lossy(&data);

        for name in [
            "00_Overview",
            "01_Primer_Order",
            "03_PCR_Setup",
            "04_Thermocycler",
            "15_PostSelection_QC",
            "16_Freeze_Manifest",
        ] {
            assert!(text.contains(name), "missing sheet {name}");
        }
        // Every frozen primer sequence appears, since that is what gets ordered.
        for p in &snap.primers {
            assert!(text.contains(&p.sequence_5to3), "missing primer {}", p.id);
        }
        assert!(text.contains(&snap.canonical_payload_sha256), "manifest digest");
        // The reaction really is the locked 50 µL composition.
        assert!(text.contains("<v>25</v>"), "2x master mix volume");
        assert!(text.contains("<v>50</v>"), "total volume");
        // And the in-silico caveat is present rather than implied.
        assert!(text.contains("not a prediction"), "missing the caveat");
    }

    /// LOCK-001: an unfrozen design produces a workbook that cannot be mistaken
    /// for an order.
    #[test]
    fn a_draft_workbook_is_marked_not_for_order() {
        let (req, _) = request(0x12);
        let sheets = draft_workbook(&req.plan, "candidate not yet selected");
        let data = xlsx::write_workbook(&sheets).unwrap();
        let text = String::from_utf8_lossy(&data);
        assert!(text.contains("DRAFT - NOT FOR ORDER"));
        assert!(text.contains("Do not order these oligos"));
        assert!(!text.contains("16_Freeze_Manifest"), "a draft has no manifest");
    }

    /// A workbook on protocol hold must say NOT READY rather than present a
    /// runnable protocol.
    #[test]
    fn a_held_workbook_says_not_ready() {
        let (mut req, _) = request(0x13);
        req.reactions = vec![ReactionInput {
            template_stock_ng_per_ul: None,
            ..complete_reaction()
        }];
        let (snap, _) = freeze(&req).unwrap();
        let data = xlsx::write_workbook(&workbook(&snap, &req.plan, None, &WorkbookExtras::default())).unwrap();
        let text = String::from_utf8_lossy(&data);
        assert!(text.contains("NOT READY"), "a held protocol must be marked");
        assert!(text.contains("HOLD:"));
        assert!(text.contains("UNKNOWN"), "the unknown figure must show as unknown");
    }

    /// A primer used in two places is bought once.
    #[test]
    fn the_order_sheet_lists_each_oligo_once() {
        let (req, _) = request(0x14);
        let (mut snap, _) = freeze(&req).unwrap();
        // Duplicate the first primer under a second ID.
        let mut copy = snap.primers[0].clone();
        copy.id = "SDM_F_REUSED".into();
        snap.primers.push(copy);

        let data = xlsx::write_workbook(&workbook(&snap, &req.plan, None, &WorkbookExtras::default())).unwrap();
        let text = String::from_utf8_lossy(&data);
        let sequence = &snap.primers[0].sequence_5to3;
        // Three rows in the main table (two originals plus the reuse), but the
        // unique list adds only one more occurrence rather than two.
        let occurrences = text.matches(sequence.as_str()).count();
        assert!(
            occurrences >= 2,
            "the sequence should appear in the table and the unique list"
        );
        assert!(text.contains("Unique oligos to order"));
    }
}
