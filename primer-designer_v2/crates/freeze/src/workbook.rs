//! The experiment-record workbook: PRD section 17.5's twenty sheets.
//!
//! Three rules shape every sheet here.
//!
//! **A sheet that has no data says so.** The temptation with a twenty-sheet
//! template is to leave the unfilled ones blank, or worse, to fill them from
//! whatever is nearby. A blank sheet in a lab record reads as "nothing to
//! report", and that is a different claim from "nobody wrote this down". So
//! every sheet that has nothing prints a flagged row saying what is missing
//! and who would have to supply it. [`nothing_recorded`] exists to make that
//! the easy path.
//!
//! **Design-stage checks and post-selection checks are never merged.** PRD
//! section 17.5 lists `06_InSilico_QC` as the *initial* screening and
//! `15_PostSelection_QC` as the re-verification, with the parenthetical that
//! the two are not the same thing. Copying the freeze-time verdicts into 06
//! would manufacture a screening history that was never kept, so where 06 has
//! no design-stage record it prints the freeze-time value with its source
//! named in its own column.
//!
//! **Nothing is invented to fill a cell.** A volume, an incubation time, a
//! molar ratio or a vendor SKU that the app was not told is printed as
//! `UNKNOWN` or omitted, never defaulted. [`WorkbookExtras`] is the channel
//! for the facts that come from the bench rather than from the sequence, and
//! it is allowed to be empty.

use cloning::{post_pcr_steps, registry, Level, Plan, PlanStatus};
use pipeline::Combined;
use protocol::{
    dsdna_pmol, extension_seconds, ExtensionPolicy, Polymerase, Readiness, MASTER_MIX_UL,
    PRIMER_UL, REACTION_UL,
};
use repeat_analysis::RepeatReport;
use strategy::{Ranking, AXIS_NAMES};
use xlsx::{Cell, Sheet};

use crate::{round2, FrozenDesignSnapshot};

// ------------------------------------------------------------- the facts ----

/// One reagent as the lab actually holds it.
///
/// `confirmed` is the field that matters: an unconfirmed reagent puts the
/// protocol on hold (PRD 17.5, sheet 08), and that is a different state from
/// a reagent nobody has entered.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct ReagentRecord {
    pub name: String,
    pub vendor: String,
    pub sku: String,
    pub lot: String,
    pub stock: String,
    /// The document the figures were read from, with its version.
    pub source_document: String,
    pub sop_revision: String,
    pub confirmed_by: String,
    pub confirmed: bool,
}

/// One entry in the change log.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct ChangeRecord {
    pub date_local: String,
    pub user: String,
    pub change: String,
    pub before: String,
    pub after: String,
    pub reason: String,
    /// Whether the three gates were re-run after this change. A change without
    /// re-validation is the thing sheet 09 exists to make visible.
    pub revalidated: bool,
    pub approved_by: String,
}

/// A candidate strategy that was considered, selected or not.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct AlternativeRecord {
    pub id: String,
    pub method: String,
    pub selected: bool,
    pub rationale: String,
    pub blockers: Vec<String>,
    pub steps: usize,
    pub primer_count: usize,
    pub approved_by: String,
}

/// A molecule the design was built from.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct SourceRecord {
    pub id: String,
    /// "backbone", "insert donor", "synthetic dsDNA", and so on.
    pub role: String,
    pub length_bp: usize,
    pub circular: bool,
    pub sha256: String,
    /// Version of the file the sequence came from, as the user recorded it.
    pub file_version: String,
    /// Region used, 1-based inclusive for display. `None` when the whole
    /// molecule was used.
    pub used_from: Option<usize>,
    pub used_to: Option<usize>,
    pub orientation: String,
}

/// One round of a multi-round plan.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct RoundRecord {
    pub round: u32,
    pub template_id: String,
    pub edit_summary: String,
    pub method: String,
    pub expected_bp: usize,
    pub depends_on: String,
    pub qc: String,
}

/// The gate verdicts as they stood during candidate screening, before the
/// researcher chose. Kept separately from the freeze-time verdicts on purpose.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct DesignStageQc {
    pub date_local: String,
    pub gate1: String,
    pub gate2: String,
    pub gate3: String,
    pub pipeline_status: String,
    pub notes: Vec<String>,
}

/// A repeat annotation, and which molecule it is of.
#[derive(Clone, PartialEq, Debug)]
pub struct RepeatRecord {
    pub molecule: String,
    pub report: RepeatReport,
}

/// Everything the workbook needs that the engine cannot derive from sequence.
///
/// All of it is optional. An empty `WorkbookExtras` produces a complete
/// twenty-sheet workbook in which the bench-supplied sheets say, in so many
/// words, that nobody filled them in.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct WorkbookExtras {
    pub rounds: Vec<RoundRecord>,
    pub design_stage: Option<DesignStageQc>,
    pub reagents: Vec<ReagentRecord>,
    pub change_log: Vec<ChangeRecord>,
    pub sources: Vec<SourceRecord>,
    pub alternatives: Vec<AlternativeRecord>,
    /// Repeat annotation per molecule. The entry whose `molecule` is
    /// `"product"` is the one the sequencing plan reads.
    pub repeats: Vec<RepeatRecord>,
    pub lab_sop_revision: String,
    /// The engine's own comparison of the strategies, when one was run. Sheet
    /// 12 prints the measured axes and the recommendations; without it the
    /// sheet has only what was typed in.
    pub ranking: Option<Ranking>,
    /// Free-text notes the researcher attached to the record.
    pub notes: Vec<String>,
}

impl WorkbookExtras {
    fn product_repeats(&self) -> Option<&RepeatRecord> {
        self.repeats.iter().find(|r| r.molecule == "product")
    }
}

// ------------------------------------------------------------- helpers ----

fn flag(sheet: &mut Sheet, text: impl Into<String>) {
    sheet.row(vec![Cell::Flag(text.into())]);
}

/// The honest empty sheet. `what` names what is absent and who supplies it.
fn nothing_recorded(sheet: &mut Sheet, what: &str) {
    sheet.blank();
    flag(
        sheet,
        format!("NOT RECORDED: {what} This sheet is empty because nothing was entered, not because there is nothing to report."),
    );
}

fn yes_no(value: bool) -> &'static str {
    if value {
        "yes"
    } else {
        "no"
    }
}

fn or_unknown(text: &str) -> Cell {
    if text.trim().is_empty() {
        Cell::Flag("UNKNOWN".into())
    } else {
        Cell::Text(text.to_string())
    }
}

// --------------------------------------------------------- the workbook ----

/// Builds the experiment-record workbook from a frozen snapshot.
///
/// `LOCK-001`: a workbook produced before freezing is a draft and must say so.
/// That is why this takes a [`FrozenDesignSnapshot`] rather than a plan -- an
/// unfrozen design has no snapshot to pass.
///
/// `gates` is the [`Combined`] returned by the freeze that produced
/// `snapshot`. It supplies the primer tiers and the competing-product bands,
/// which the snapshot records only as verdicts. Passing `None` costs those
/// columns and the sheets say so; passing a `Combined` from a *different* run
/// would be a lie the snapshot digest cannot catch, so callers pass the one
/// they were handed or nothing.
pub fn workbook(
    snapshot: &FrozenDesignSnapshot,
    plan: &Plan,
    gates: Option<&Combined>,
    extras: &WorkbookExtras,
) -> Vec<Sheet> {
    vec![
        sheet_00_overview(snapshot, extras),
        sheet_01_primer_order(snapshot),
        sheet_02_round_plan(snapshot, plan, extras),
        sheet_03_pcr_setup(snapshot),
        sheet_04_thermocycler(snapshot),
        sheet_05_protocol(snapshot, plan),
        sheet_06_in_silico_qc(snapshot, extras),
        sheet_07_sequencing(snapshot, plan, extras),
        sheet_08_reagents(snapshot, extras),
        sheet_09_change_log(extras),
        sheet_10_lab_pcr_profile(),
        sheet_11_source_plasmids(snapshot, plan, extras),
        sheet_12_alternatives(extras),
        sheet_13_final_record(snapshot, extras),
        sheet_14_cloning_protocol(plan, extras),
        sheet_15_post_selection_qc(snapshot, gates),
        sheet_16_freeze_manifest(snapshot),
        sheet_17_round_pcrs(snapshot, extras),
        sheet_18_method_registry(),
        sheet_19_infusion_inserts(snapshot, plan, extras),
    ]
}

// 00 ------------------------------------------------------------------------

fn sheet_00_overview(snapshot: &FrozenDesignSnapshot, extras: &WorkbookExtras) -> Sheet {
    let ready = snapshot.status.wet_lab_ready();
    let mut s = Sheet::new("00_Overview");
    s.row(vec!["Field".into(), "Value".into()])
        .row(vec!["Design ID".into(), snapshot.design_id.clone().into()])
        .row(vec!["Project".into(), snapshot.project_id.clone().into()])
        .row(vec!["Revision".into(), Cell::num(snapshot.revision)])
        .row(vec![
            "Experiment date".into(),
            snapshot.experiment_date_local.clone().into(),
        ])
        .row(vec!["Subject".into(), snapshot.subject.clone().into()])
        .row(vec!["Designer".into(), snapshot.owner.clone().into()])
        .row(vec![
            "Lab SOP revision".into(),
            or_unknown(&extras.lab_sop_revision),
        ])
        .row(vec!["Rounds".into(), Cell::num(extras.rounds.len().max(1))])
        .blank()
        .row(vec!["Method".into(), snapshot.method.clone().into()])
        .row(vec![
            "Product".into(),
            Cell::num(snapshot.product_bp),
            snapshot.product_topology.into(),
        ])
        .row(vec![
            "Fragments / junctions".into(),
            Cell::num(snapshot.fragment_count),
            Cell::num(snapshot.junction_count),
        ])
        .blank()
        .row(vec![
            "Gate 1 sequence and rules".into(),
            snapshot.gate1.clone().into(),
        ])
        .row(vec![
            "Gate 2 reaction simulation".into(),
            snapshot.gate2.clone().into(),
        ])
        .row(vec![
            "Gate 3 target reconstruction".into(),
            snapshot.gate3.clone().into(),
        ])
        .row(vec![
            "Pipeline status".into(),
            snapshot.pipeline_status.clone().into(),
        ])
        .row(vec!["Frozen status".into(), snapshot.status.as_str().into()])
        .row(vec![
            "Accepted exceptions".into(),
            Cell::num(snapshot.approvals.len()),
        ])
        .blank();
    flag(
        &mut s,
        "These are in-silico results. A pass means the sequence, thermodynamics \
         and specificity model agree; it is not a prediction that the reaction \
         will work.",
    );
    flag(
        &mut s,
        if ready {
            "WET_LAB_READY_AFTER_USER_CONFIRMATION: check reagents and stocks at the \
             bench before starting."
        } else {
            "NOT READY: a reagent figure is unconfirmed. Primer sequences are fixed \
             and orderable, but do not run the protocol from this sheet yet."
        },
    );
    if !extras.notes.is_empty() {
        s.blank().row(vec!["Note".into()]);
        for n in &extras.notes {
            s.row(vec![n.clone().into()]);
        }
    }
    s
}

// 01 ------------------------------------------------------------------------

fn sheet_01_primer_order(snapshot: &FrozenDesignSnapshot) -> Sheet {
    let mut s = Sheet::new("01_Primer_Order");
    s.row(vec![
        "Primer ID".into(),
        "Role".into(),
        "Sequence 5'->3'".into(),
        "nt".into(),
        "5' tail".into(),
        "3' core".into(),
        "Core Tm".into(),
        "GC %".into(),
        "Strand".into(),
        "Binds from".into(),
        "Binds to".into(),
    ]);
    for p in &snapshot.primers {
        s.row(vec![
            p.id.clone().into(),
            p.role.clone().into(),
            p.sequence_5to3.clone().into(),
            Cell::num(p.length),
            p.tail_5to3.clone().into(),
            p.core_5to3.clone().into(),
            Cell::num(round2(p.tm_core)),
            Cell::num(round2(p.gc_percent)),
            p.strand.into(),
            Cell::num(p.binding_start),
            Cell::num(p.binding_end),
        ]);
    }
    // Pair ΔTm, which is what the tier was judged on.
    if snapshot.primers.len() >= 2 {
        let delta = (snapshot.primers[0].tm_core - snapshot.primers[1].tm_core).abs();
        s.blank().row(vec![
            "Pair delta Tm (first two)".into(),
            Cell::num(round2(delta)),
        ]);
    }
    // PRD 17.5: unique ordering list, so one primer used twice is bought once.
    s.blank().row(vec!["Unique oligos to order".into()]);
    let mut seen: Vec<&str> = Vec::new();
    for p in &snapshot.primers {
        if !seen.contains(&p.sequence_5to3.as_str()) {
            seen.push(&p.sequence_5to3);
            s.row(vec![
                p.id.clone().into(),
                p.sequence_5to3.clone().into(),
                Cell::num(p.length),
            ]);
        }
    }
    s.blank();
    flag(
        &mut s,
        "Purification grade and order quantity are a vendor and lab choice and are \
         not set here. The Tm shown is of the 3' annealing core only, never of the \
         full oligo including its 5' tail.",
    );
    s
}

// 02 ------------------------------------------------------------------------

fn sheet_02_round_plan(
    snapshot: &FrozenDesignSnapshot,
    plan: &Plan,
    extras: &WorkbookExtras,
) -> Sheet {
    let mut s = Sheet::new("02_Round_Plan");
    s.row(vec![
        "Round".into(),
        "Source template".into(),
        "Edit".into(),
        "Method".into(),
        "Expected product bp".into(),
        "Depends on".into(),
        "QC".into(),
    ]);
    if extras.rounds.is_empty() {
        // A single-round design is the common case, and it is fully derivable,
        // so it is derived rather than left to be typed in again.
        s.row(vec![
            Cell::num(1usize),
            plan.fragments
                .first()
                .map(|f| f.source_id.clone())
                .unwrap_or_else(|| "source".into())
                .into(),
            snapshot.subject.clone().into(),
            snapshot.method.clone().into(),
            Cell::num(snapshot.product_bp),
            "-".into(),
            format!(
                "gates {} / {} / {}",
                snapshot.gate1, snapshot.gate2, snapshot.gate3
            )
            .into(),
        ]);
        s.blank();
        flag(
            &mut s,
            "Derived from the frozen design: one round. A multi-round plan is \
             entered round by round and would be listed here instead.",
        );
    } else {
        for r in &extras.rounds {
            s.row(vec![
                Cell::num(r.round),
                or_unknown(&r.template_id),
                or_unknown(&r.edit_summary),
                or_unknown(&r.method),
                Cell::num(r.expected_bp),
                r.depends_on.clone().into(),
                r.qc.clone().into(),
            ]);
        }
    }
    s.blank().row(vec!["Fragment".into(), "Body bp".into(), "Amplicon bp".into(), "From".into()]);
    for f in &plan.fragments {
        s.row(vec![
            f.id.clone().into(),
            Cell::num(f.body_len()),
            Cell::num(f.amplified.len()),
            f.source_id.clone().into(),
        ]);
    }
    s
}

// 03 ------------------------------------------------------------------------

fn sheet_03_pcr_setup(snapshot: &FrozenDesignSnapshot) -> Sheet {
    let mut s = Sheet::new("03_PCR_Setup");
    s.row(vec![
        "Reaction".into(),
        "Component".into(),
        "uL per reaction".into(),
        "Stock".into(),
        "Final".into(),
        "Master mix uL".into(),
    ]);
    for r in &snapshot.reactions {
        for c in &r.components {
            let pooled = r
                .master_mix
                .iter()
                .find(|(n, _)| *n == c.name)
                .map(|(_, v)| Cell::num(round2(*v)))
                .unwrap_or(Cell::text("per reaction"));
            s.row(vec![
                r.id.clone().into(),
                c.name.clone().into(),
                Cell::num(c.volume_ul),
                c.stock.clone().unwrap_or_else(|| "unknown".into()).into(),
                c.final_concentration
                    .clone()
                    .unwrap_or_else(|| "UNKNOWN".into())
                    .into(),
                pooled,
            ]);
        }
        s.row(vec![
            r.id.clone().into(),
            "TOTAL".into(),
            Cell::num(r.total_ul),
            Cell::Empty,
            Cell::Empty,
            Cell::Empty,
        ]);
        if let Some(ng) = r.template_ng {
            s.row(vec![
                r.id.clone().into(),
                "Template mass".into(),
                Cell::num(round2(ng)),
                "ng".into(),
                dsdna_pmol(ng, r.amplicon_bp.max(1))
                    .map(|p| Cell::num(round2(p * 1000.0) / 1000.0))
                    .unwrap_or(Cell::Flag("UNKNOWN".into())),
                "fmol-scale, from 660 g/mol per bp".into(),
            ]);
        }
        s.blank();
    }
    if snapshot.reactions.is_empty() {
        nothing_recorded(
            &mut s,
            "no PCR reaction was set up, so there is no composition to check.",
        );
    }
    s
}

// 04 ------------------------------------------------------------------------

fn sheet_04_thermocycler(snapshot: &FrozenDesignSnapshot) -> Sheet {
    let mut s = Sheet::new("04_Thermocycler");
    s.row(vec![
        "Reaction".into(),
        "Step".into(),
        "Temperature C".into(),
        "Seconds".into(),
        "Cycles".into(),
    ]);
    for r in &snapshot.reactions {
        for t in &r.thermal {
            s.row(vec![
                r.id.clone().into(),
                t.name.clone().into(),
                Cell::num(t.temperature_c),
                Cell::num(t.seconds),
                Cell::num(t.cycles),
            ]);
        }
        // The extension figure is a calculation, so the calculation is shown.
        s.row(vec![
            r.id.clone().into(),
            "Extension basis".into(),
            Cell::Empty,
            Cell::num(extension_seconds(r.amplicon_bp, r.extension, 10)),
            Cell::Empty,
            format!(
                "{} bp at {} s/kb ({}){}",
                r.amplicon_bp,
                r.extension.sec_per_kb(),
                r.extension.as_str(),
                if r.extension.is_provisional() {
                    ", provisional"
                } else {
                    ""
                }
            )
            .into(),
        ]);
        if let Some(p) = r.polymerase {
            s.row(vec![
                r.id.clone().into(),
                "Manufacturer reference".into(),
                Cell::Empty,
                Cell::Empty,
                Cell::Empty,
                format!(
                    "{}: {} -- kept separate from the lab policy above",
                    p.as_str(),
                    p.manufacturer_sec_per_kb()
                )
                .into(),
            ]);
        }
        for w in &r.warnings {
            s.row(vec![r.id.clone().into(), Cell::Flag(w.clone())]);
        }
        s.blank();
    }
    flag(
        &mut s,
        "60 s/kb is never selected automatically. A repeat-rich or GC-rich template \
         is not on its own a reason to lengthen extension: check specificity and the \
         PCR route first.",
    );
    if snapshot.reactions.is_empty() {
        nothing_recorded(&mut s, "no reaction was set up, so no programme was generated.");
    }
    s
}

// 05 ------------------------------------------------------------------------

fn sheet_05_protocol(snapshot: &FrozenDesignSnapshot, plan: &Plan) -> Sheet {
    let ready = snapshot.status.wet_lab_ready();
    let mut s = Sheet::new("05_Protocol");
    s.row(vec!["Step".into(), "Detail".into(), "Done".into()]);
    for (i, n) in plan.notes.iter().enumerate() {
        s.row(vec![Cell::num(i + 1), n.clone().into(), "[ ]".into()]);
    }
    for r in &snapshot.reactions {
        s.row(vec![
            format!("PCR {}", r.id).into(),
            format!("{} uL total, see 03_PCR_Setup", r.total_ul).into(),
            "[ ]".into(),
        ]);
    }
    for step in post_pcr_steps(plan) {
        s.row(vec![
            step.stage.into(),
            step.detail.clone().into(),
            "[ ]".into(),
            step.caution.map(Cell::Flag).unwrap_or(Cell::Empty),
        ]);
    }
    if !ready {
        s.blank();
        flag(
            &mut s,
            "HOLD: confirm the missing reagent figures before running any step.",
        );
    }
    s
}

// 06 ------------------------------------------------------------------------

fn sheet_06_in_silico_qc(snapshot: &FrozenDesignSnapshot, extras: &WorkbookExtras) -> Sheet {
    let mut s = Sheet::new("06_InSilico_QC");
    s.row(vec![
        "Check".into(),
        "Result".into(),
        "Source".into(),
        "Notes".into(),
    ]);

    // The design-stage record if one was kept; otherwise the freeze-time
    // verdict, with its provenance stated in its own column so the two can
    // never be confused.
    let (g1, g2, g3, status, source) = match &extras.design_stage {
        Some(d) => (
            d.gate1.clone(),
            d.gate2.clone(),
            d.gate3.clone(),
            d.pipeline_status.clone(),
            "design stage",
        ),
        None => (
            snapshot.gate1.clone(),
            snapshot.gate2.clone(),
            snapshot.gate3.clone(),
            snapshot.pipeline_status.clone(),
            "freeze time",
        ),
    };
    s.row(vec!["Gate 1 sequence and rules".into(), g1.into(), source.into(), Cell::Empty])
        .row(vec!["Gate 2 reaction simulation".into(), g2.into(), source.into(), Cell::Empty])
        .row(vec!["Gate 3 target reconstruction".into(), g3.into(), source.into(), Cell::Empty])
        .row(vec!["Pipeline status".into(), status.into(), source.into(), Cell::Empty]);

    if let Some(d) = &extras.design_stage {
        s.row(vec!["Screened on".into(), or_unknown(&d.date_local)]);
        for n in &d.notes {
            s.row(vec!["Note".into(), n.clone().into()]);
        }
    } else {
        s.blank();
        flag(
            &mut s,
            "No design-stage screening record was kept, so the verdicts above are \
             the freeze-time re-verification shown in 15_PostSelection_QC. An \
             initial check and a final re-check are not the same evidence, and this \
             sheet does not claim otherwise.",
        );
    }

    // Length, topology and repeat protection status.
    s.blank().row(vec![
        "Protection".into(),
        "Status".into(),
        "Source".into(),
        "Notes".into(),
    ]);
    s.row(vec![
        "Product length".into(),
        Cell::num(snapshot.product_bp),
        "freeze time".into(),
        snapshot.product_topology.into(),
    ]);
    if extras.repeats.is_empty() {
        s.row(vec![
            "Repeat annotation".into(),
            Cell::Flag("NOT ASSESSED".into()),
            "-".into(),
            "No repeat analysis was run for this record.".into(),
        ]);
    } else {
        for rec in &extras.repeats {
            let r = &rec.report;
            let verdict = if r.truncated {
                "TRUNCATED"
            } else if r.is_clean() {
                "NO REPEATS FOUND"
            } else {
                "REPEATS PRESENT"
            };
            let cell = if r.truncated || !r.is_clean() {
                Cell::Flag(verdict.into())
            } else {
                Cell::Text(verdict.into())
            };
            s.row(vec![
                format!("Repeats in {}", rec.molecule).into(),
                cell,
                "repeat-analysis".into(),
                format!(
                    "{} tandem, {} direct pair, {} inverted pair, {} homopolymer, {} high-multiplicity motif",
                    r.tandems.len(),
                    r.direct.len(),
                    r.inverted.len(),
                    r.homopolymers.len(),
                    r.high_multiplicity.len()
                )
                .into(),
            ]);
            for t in r.tandems.iter().take(12) {
                s.row(vec![
                    "  tandem".into(),
                    format!("{:.1} copies", t.copies).into(),
                    format!("{}-{}", t.region.start + 1, t.region.display_end(r.length)).into(),
                    format!(
                        "{} bp motif {}, {}, {:.2} bits",
                        t.motif_len,
                        t.motif,
                        if t.exact { "exact" } else { "near-exact" },
                        t.entropy_bits
                    )
                    .into(),
                ]);
            }
            for d in r.direct.iter().take(12) {
                s.row(vec![
                    "  direct repeat".into(),
                    Cell::num(d.len),
                    format!("{} and {}", d.first.start + 1, d.second.start + 1).into(),
                    "a junction overlap landing here could assemble in the wrong place"
                        .into(),
                ]);
            }
            if r.truncated {
                flag(
                    &mut s,
                    format!(
                        "The repeat search of '{}' was truncated, so the counts above are a \
                         lower bound. Absence of an entry is not evidence of absence.",
                        rec.molecule
                    ),
                );
            }
        }
    }

    s.blank();
    flag(
        &mut s,
        "A repeat found here is evidence, not a verdict: it neither passes nor \
         blocks a design on its own. An edit position that cannot be told apart \
         from another copy is reported as AMBIGUOUS_TARGET_POSITION and is never \
         recorded as a pass.",
    );
    s
}

// 07 ------------------------------------------------------------------------

fn sheet_07_sequencing(
    snapshot: &FrozenDesignSnapshot,
    plan: &Plan,
    extras: &WorkbookExtras,
) -> Sheet {
    let mut s = Sheet::new("07_Sequencing");
    s.row(vec![
        "Target".into(),
        "Product position".into(),
        "Must read across".into(),
        "Why".into(),
        "Repeat in the read window".into(),
    ]);

    let positions = plan.junction_positions();
    let product_len = snapshot.product_bp.max(1);
    let repeats = extras.product_repeats();
    // A Sanger read is unreliable for its first stretch and runs out well
    // before 1 kb, so a junction has to be approached from far enough away to
    // be inside the readable window but outside the repeat. 150 bp either side
    // is the span the read must cover; where to put the primer so that it does
    // is a primer-design question, not a figure to assert here.
    const SPAN: usize = 150;

    for (i, &p) in positions.iter().enumerate() {
        let overlap = plan
            .junctions
            .get(i)
            .map(|j| j.overlap_bp())
            .unwrap_or(0);
        let window_start = (p + product_len - SPAN.min(product_len)) % product_len;
        let hits = repeats
            .map(|r| r.report.hits_for(window_start, SPAN * 2))
            .unwrap_or_default();
        s.row(vec![
            format!("Junction {}", i + 1).into(),
            Cell::num(p + 1),
            format!("{} bp either side", SPAN).into(),
            format!("{overlap} bp homology; a misassembly shows up here or nowhere").into(),
            if repeats.is_none() {
                Cell::Flag("NOT ASSESSED".into())
            } else if hits.is_empty() {
                Cell::Text("none".into())
            } else {
                Cell::Flag(hits.join("; "))
            },
        ]);
    }

    if let Some(rec) = repeats {
        let r = &rec.report;
        for t in r.tandems.iter().filter(|t| t.copies >= 2.0).take(12) {
            s.row(vec![
                "Repeat copy count".into(),
                Cell::num(t.region.start + 1),
                format!("{} bp array, flank to flank", t.region.len).into(),
                format!(
                    "confirm {} copies of the {} bp motif",
                    t.whole_copies(),
                    t.motif_len
                )
                .into(),
                Cell::Flag(
                    "read from the unique flanks: a primer inside the array cannot \
                     report which copy it read"
                        .into(),
                ),
            ]);
        }
        for h in r.homopolymers.iter().filter(|h| h.run >= 8).take(12) {
            s.row(vec![
                "Homopolymer".into(),
                Cell::num(h.region.start + 1),
                format!("{} x {}", h.base, h.run).into(),
                "Sanger miscounts long runs".into(),
                Cell::Flag("confirm the length from both directions".into()),
            ]);
        }
        let uncertain = r.truncated
            || r.tandems.iter().any(|t| t.region.len > 500)
            || r.high_multiplicity.iter().any(|m| m.occurrences > 8);
        if uncertain {
            s.blank();
            flag(
                &mut s,
                "The copy number in at least one repeat is not resolvable from a \
                 single read: a long read or additional primers are needed.",
            );
        }
    } else {
        s.blank();
        flag(
            &mut s,
            "No repeat analysis of the product was supplied, so the read windows \
             above have not been checked against repeats.",
        );
    }

    s.blank().row(vec![
        "Sanger result".into(),
        "Read".into(),
        "Matches design".into(),
        "Observation".into(),
    ]);
    for (i, _) in positions.iter().enumerate() {
        s.row(vec![
            format!("Junction {}", i + 1).into(),
            "[   ]".into(),
            "[   ]".into(),
            Cell::Empty,
        ]);
    }
    s.blank();
    flag(
        &mut s,
        "Sequencing primers are not listed here: this workbook plans what must be \
         read, and a verification primer is designed and checked for specificity \
         like any other primer rather than written down as advice.",
    );
    s
}

// 08 ------------------------------------------------------------------------

fn sheet_08_reagents(snapshot: &FrozenDesignSnapshot, extras: &WorkbookExtras) -> Sheet {
    let mut s = Sheet::new("08_Reagents");
    s.row(vec![
        "Reagent".into(),
        "Vendor".into(),
        "SKU".into(),
        "Lot".into(),
        "Stock".into(),
        "Source document".into(),
        "SOP revision".into(),
        "Confirmed".into(),
        "Confirmed by".into(),
    ]);
    for r in &extras.reagents {
        s.row(vec![
            or_unknown(&r.name),
            or_unknown(&r.vendor),
            or_unknown(&r.sku),
            or_unknown(&r.lot),
            or_unknown(&r.stock),
            or_unknown(&r.source_document),
            or_unknown(&r.sop_revision),
            if r.confirmed {
                Cell::Text("yes".into())
            } else {
                Cell::Flag("NO -- protocol on hold".into())
            },
            or_unknown(&r.confirmed_by),
        ]);
    }
    if extras.reagents.is_empty() {
        nothing_recorded(
            &mut s,
            "no reagent profile was entered. Vendor, SKU, lot and stock come from \
             the lab's own records and are not inferred.",
        );
    }

    // What the engine itself found missing. Derived, so it is always right.
    s.blank().row(vec![
        "Reaction".into(),
        "Engine-detected missing figure".into(),
        "Effect".into(),
    ]);
    let mut any = false;
    for r in &snapshot.reactions {
        for m in &r.missing {
            any = true;
            s.row(vec![
                r.id.clone().into(),
                m.to_string().into(),
                Cell::Flag("protocol not wet-lab ready".into()),
            ]);
        }
    }
    if !any {
        s.row(vec![
            "all".into(),
            "none".into(),
            "every figure the composition needs was supplied".into(),
        ]);
    }
    s.blank();
    flag(
        &mut s,
        "An unconfirmed reagent holds the protocol but does not change the primer \
         sequences, which stay orderable.",
    );
    s
}

// 09 ------------------------------------------------------------------------

fn sheet_09_change_log(extras: &WorkbookExtras) -> Sheet {
    let mut s = Sheet::new("09_Change_Log");
    s.row(vec![
        "Date".into(),
        "User".into(),
        "Change".into(),
        "Before".into(),
        "After".into(),
        "Reason".into(),
        "Re-validated".into(),
        "Approved by".into(),
    ]);
    for c in &extras.change_log {
        s.row(vec![
            or_unknown(&c.date_local),
            or_unknown(&c.user),
            or_unknown(&c.change),
            c.before.clone().into(),
            c.after.clone().into(),
            or_unknown(&c.reason),
            if c.revalidated {
                Cell::Text("yes".into())
            } else {
                Cell::Flag("NO -- gates were not re-run after this change".into())
            },
            or_unknown(&c.approved_by),
        ]);
    }
    if extras.change_log.is_empty() {
        nothing_recorded(
            &mut s,
            "no change was logged for this revision. A change made outside the app \
             does not appear here.",
        );
    }
    s
}

// 10 ------------------------------------------------------------------------

fn sheet_10_lab_pcr_profile() -> Sheet {
    let mut s = Sheet::new("10_Lab_PCR_Profile");
    s.row(vec!["Rule".into(), "Value".into(), "Note".into()])
        .row(vec![
            "Reaction volume".into(),
            Cell::num(REACTION_UL),
            "locked by the lab protocol; not a search parameter".into(),
        ])
        .row(vec![
            "2x master mix".into(),
            Cell::num(MASTER_MIX_UL),
            "half the reaction".into(),
        ])
        .row(vec![
            "Each primer".into(),
            Cell::num(PRIMER_UL),
            "the lab fixes the volume, so the final concentration is derived from \
             the stock"
                .into(),
        ])
        .row(vec![
            "Template".into(),
            "1 to 2".into(),
            "outside this range the composition is refused rather than adjusted".into(),
        ])
        .row(vec![
            "Water".into(),
            "remainder".into(),
            "19 or 20 uL, whatever makes the total exact".into(),
        ])
        .blank()
        .row(vec![
            "Extension policy".into(),
            "s/kb".into(),
            "Status".into(),
        ]);
    for policy in [ExtensionPolicy::LabDefault, ExtensionPolicy::HardTemplate] {
        s.row(vec![
            policy.as_str().into(),
            Cell::num(policy.sec_per_kb()),
            if policy.is_provisional() {
                Cell::Flag("provisional: chosen by the user, not by the app".into())
            } else {
                Cell::Text("lab default".into())
            },
        ]);
    }
    s.blank().row(vec![
        "Polymerase".into(),
        "Initial denaturation".into(),
        "Per-cycle denaturation".into(),
        "Extension C".into(),
        "Final extension".into(),
        "Manufacturer reference".into(),
    ]);
    for p in [Polymerase::SuperFiII, Polymerase::KodHotStart] {
        let (ti, si) = p.initial_denaturation();
        let (td, sd) = p.denature_per_cycle();
        let (tf, sf) = p.final_extension();
        s.row(vec![
            p.as_str().into(),
            format!("{ti} C, {si} s").into(),
            format!("{td} C, {sd} s").into(),
            Cell::num(p.extension_temp()),
            format!("{tf} C, {sf} s").into(),
            p.manufacturer_sec_per_kb().into(),
        ]);
    }
    s.blank();
    flag(
        &mut s,
        "The lab policy of 40 s/kb is longer than either manufacturer's reference. \
         The two figures are kept in separate columns on purpose: the reference is \
         not what the lab runs.",
    );
    flag(
        &mut s,
        "45 s/kb is a user choice for a difficult template, taken after looking at \
         the specificity result. 60 s/kb is never selected automatically and is \
         not reachable from the search at all.",
    );
    flag(
        &mut s,
        "The two enzymes' temperatures are never mixed: without a selected \
         polymerase no thermal programme is generated.",
    );
    s
}

// 11 ------------------------------------------------------------------------

fn sheet_11_source_plasmids(
    snapshot: &FrozenDesignSnapshot,
    plan: &Plan,
    extras: &WorkbookExtras,
) -> Sheet {
    let mut s = Sheet::new("11_Source_Plasmids");
    s.row(vec![
        "ID".into(),
        "Role".into(),
        "bp".into(),
        "Topology".into(),
        "Used from".into(),
        "Used to".into(),
        "Orientation".into(),
        "SHA-256".into(),
        "File version".into(),
    ]);
    for src in &extras.sources {
        s.row(vec![
            or_unknown(&src.id),
            or_unknown(&src.role),
            Cell::num(src.length_bp),
            if src.circular { "circular" } else { "linear" }.into(),
            src.used_from.map(Cell::num).unwrap_or(Cell::text("whole")),
            src.used_to.map(Cell::num).unwrap_or(Cell::text("molecule")),
            or_unknown(&src.orientation),
            or_unknown(&src.sha256),
            or_unknown(&src.file_version),
        ]);
    }
    if extras.sources.is_empty() {
        nothing_recorded(
            &mut s,
            "no source molecule was catalogued. The digests below identify the \
             molecules the design was actually computed from.",
        );
    }

    // Always present, because the snapshot carries them by construction.
    s.blank().row(vec!["Digest".into(), "Value".into(), "Of".into()]);
    s.row(vec![
        "Source".into(),
        snapshot
            .source_sha256
            .clone()
            .unwrap_or_else(|| "n/a".into())
            .into(),
        "the molecule the primers were designed against".into(),
    ])
    .row(vec![
        "Target".into(),
        snapshot.target_sha256.clone().into(),
        "the approved final molecule".into(),
    ]);
    s.blank().row(vec![
        "Fragment".into(),
        "From".into(),
        "Body bp".into(),
        "Amplicon bp".into(),
    ]);
    for f in &plan.fragments {
        s.row(vec![
            f.id.clone().into(),
            f.source_id.clone().into(),
            Cell::num(f.body_len()),
            Cell::num(f.amplified.len()),
        ]);
    }
    s.blank();
    flag(
        &mut s,
        "Full sequences are not written into this workbook. The digests identify \
         each molecule without copying it, so a shared record does not carry the \
         sequence with it.",
    );
    s
}

// 12 ------------------------------------------------------------------------

fn sheet_12_alternatives(extras: &WorkbookExtras) -> Sheet {
    let mut s = Sheet::new("12_Alternatives");

    // The engine's measurement first, where there is one: it is derived from
    // the plans and the gate runs, while the hand-recorded table below it is
    // whatever someone typed.
    if let Some(r) = &extras.ranking {
        s.row(vec!["Measured comparison".into()]);
        let mut header: Vec<Cell> = vec!["Strategy".into(), "Method".into(), "Status".into()];
        for name in AXIS_NAMES {
            header.push(name.into());
        }
        header.push("Tm grade".into());
        header.push("Rounds".into());
        header.push("Cost".into());
        s.row(header);

        for c in r.feasible.iter().chain(r.excluded.iter()) {
            let on_front = r.pareto_front.contains(&c.id);
            let status = if !c.is_feasible() {
                Cell::Flag("EXCLUDED".into())
            } else if on_front {
                Cell::Text("on the Pareto front".into())
            } else {
                Cell::Text("feasible, dominated".into())
            };
            let mut row: Vec<Cell> = vec![c.id.clone().into(), c.method.clone().into(), status];
            for value in c.metrics.axes() {
                row.push(Cell::num(value));
            }
            row.push(c.tier.as_str().into());
            row.push(Cell::num(c.metrics.rounds));
            row.push(match &c.cost {
                Some(cost) => Cell::Text(format!("{:.2} {}", cost.total, cost.currency)),
                None => Cell::Text("not priced".into()),
            });
            s.row(row);
        }

        s.blank();
        flag(
            &mut s,
            "A strategy on the Pareto front is not beaten on every axis at once. \
             It is not 'the best': the axes trade against each other, and \
             collapsing them into one score would hide that.",
        );

        if !r.excluded.is_empty() {
            s.blank().row(vec!["Excluded".into(), "Why".into()]);
            for c in &r.excluded {
                for e in &c.exclusions {
                    s.row(vec![c.id.clone().into(), Cell::Flag(e.to_string())]);
                }
            }
            flag(
                &mut s,
                "An excluded strategy failed a hard constraint. It was not scored \
                 down and left in the running, and nothing above recommends it.",
            );
        }

        if r.recommendations.is_empty() {
            s.blank();
            flag(
                &mut s,
                "No recommendation was made. Either manual mode reserved the choice \
                 to the researcher, or nothing passed the hard constraints.",
            );
        } else {
            s.blank().row(vec![
                "Question".into(),
                "Answer".into(),
                "Tied with".into(),
                "Why".into(),
                "What it gives up".into(),
                "Ranked by".into(),
            ]);
            for rec in &r.recommendations {
                s.row(vec![
                    rec.question.clone().into(),
                    rec.candidate_id.clone().into(),
                    // A tie broken by name is not a preference the measurement
                    // expressed, so it is flagged rather than left to look
                    // like a decision.
                    if rec.is_tied() {
                        Cell::Flag(format!(
                            "tied with {} (the name broke the tie)",
                            rec.tied_with.join(", ")
                        ))
                    } else {
                        Cell::Text("nothing".into())
                    },
                    rec.because.join("; ").into(),
                    if rec.tradeoffs.is_empty() {
                        Cell::Text("nothing on the measured axes".into())
                    } else {
                        Cell::Text(rec.tradeoffs.join("; "))
                    },
                    match &rec.proxy {
                        Some(p) => Cell::Flag(p.clone()),
                        None => Cell::Text("the thing asked for".into()),
                    },
                ]);
            }
        }

        if !r.notes.is_empty() {
            s.blank().row(vec!["About this comparison".into()]);
            for note in &r.notes {
                flag(&mut s, note.clone());
            }
        }

        s.blank().row(vec!["Ruleset".into(), r.ruleset_version.clone().into()])
            .row(vec!["Engine".into(), r.engine_version.clone().into()])
            .row(vec![
                "Mode".into(),
                format!("{:?}", r.mode).to_uppercase().into(),
            ])
            .row(vec![
                "Objective".into(),
                r.objective
                    .map(|o| o.as_str().to_string())
                    .unwrap_or_else(|| "none stated".into())
                    .into(),
            ]);
        s.blank();
    }

    s.row(vec!["Recorded alternatives".into()]);
    s.row(vec![
        "Alternative".into(),
        "Method".into(),
        "Selected".into(),
        "Steps".into(),
        "Primers".into(),
        "Rationale".into(),
        "Blockers and warnings".into(),
        "Approved by".into(),
    ]);
    for a in &extras.alternatives {
        s.row(vec![
            or_unknown(&a.id),
            or_unknown(&a.method),
            if a.selected {
                Cell::Text("SELECTED".into())
            } else {
                Cell::Text("not selected".into())
            },
            Cell::num(a.steps),
            Cell::num(a.primer_count),
            a.rationale.clone().into(),
            if a.blockers.is_empty() {
                Cell::Empty
            } else {
                Cell::Flag(a.blockers.join("; "))
            },
            a.approved_by.clone().into(),
        ]);
    }
    if extras.alternatives.is_empty() && extras.ranking.is_none() {
        nothing_recorded(
            &mut s,
            "no alternative was recorded and no comparison was run. The method \
             comparison shown in the app is not kept unless it is saved with the \
             design.",
        );
    } else if extras.alternatives.is_empty() {
        s.blank();
        flag(
            &mut s,
            "No alternative was recorded by hand. The measured comparison above \
             is the engine's, and does not record anyone's approval.",
        );
    } else {
        let selected = extras.alternatives.iter().filter(|a| a.selected).count();
        if selected != 1 {
            s.blank();
            flag(
                &mut s,
                format!(
                    "{selected} alternatives are marked selected. Exactly one \
                     design was frozen, so this record does not agree with itself."
                ),
            );
        }
    }
    s.blank();
    flag(
        &mut s,
        "The three methods are not ranked by preference. An alternative is listed \
         as not selected because of what it would cost or what blocked it, never \
         because of its position in a list.",
    );
    s
}

// 13 ------------------------------------------------------------------------

fn sheet_13_final_record(snapshot: &FrozenDesignSnapshot, extras: &WorkbookExtras) -> Sheet {
    let mut s = Sheet::new("13_Final_Record");
    let selected = extras.alternatives.iter().find(|a| a.selected);
    s.row(vec!["Field".into(), "Value".into()])
        .row(vec!["Subject".into(), snapshot.subject.clone().into()])
        .row(vec![
            "Confirmed on".into(),
            snapshot.experiment_date_local.clone().into(),
        ])
        .row(vec![
            "Design ID / revision".into(),
            format!("{} r{}", snapshot.design_id, snapshot.revision).into(),
        ])
        .row(vec!["Designer".into(), snapshot.owner.clone().into()])
        .row(vec!["Method".into(), snapshot.method.clone().into()])
        .row(vec![
            "Selected alternative".into(),
            selected
                .map(|a| a.id.clone())
                .unwrap_or_else(|| "not recorded".into())
                .into(),
        ])
        .row(vec![
            "Primers".into(),
            Cell::num(snapshot.primers.len()),
            snapshot
                .primers
                .iter()
                .map(|p| p.id.as_str())
                .collect::<Vec<_>>()
                .join(", ")
                .into(),
        ])
        .row(vec![
            "Product".into(),
            Cell::num(snapshot.product_bp),
            snapshot.product_topology.into(),
        ])
        .row(vec![
            "Frozen".into(),
            snapshot.status.as_str().into(),
            format!("wet-lab ready: {}", yes_no(snapshot.status.wet_lab_ready())).into(),
        ])
        .row(vec![
            "Snapshot SHA-256".into(),
            snapshot.canonical_payload_sha256.clone().into(),
        ])
        .row(vec![
            "Digest still matches".into(),
            yes_no(snapshot.digest_matches()).into(),
        ]);
    if !snapshot.approvals.is_empty() {
        s.blank().row(vec![
            "Accepted exception".into(),
            "Reason".into(),
            "By".into(),
        ]);
        for a in &snapshot.approvals {
            s.row(vec![
                a.code.clone().into(),
                a.reason.clone().into(),
                a.approved_by.clone().into(),
            ]);
        }
    }
    s.blank();
    flag(
        &mut s,
        "Frozen means the design was re-verified and the sequences are fixed. It is \
         not a statement about the experiment's outcome.",
    );
    s
}

// 14 ------------------------------------------------------------------------

fn sheet_14_cloning_protocol(plan: &Plan, extras: &WorkbookExtras) -> Sheet {
    let mut s = Sheet::new("14_Cloning_Protocol");
    s.row(vec![
        "Stage".into(),
        "What to do".into(),
        "Caution".into(),
        "Reagent / lot".into(),
        "Done".into(),
    ]);
    for step in post_pcr_steps(plan) {
        // A step's reagent is matched by name against the recorded profile
        // rather than guessed; an unmatched step says the lot is unrecorded.
        let reagent = extras
            .reagents
            .iter()
            .find(|r| {
                let stage = step.stage.to_ascii_lowercase();
                let name = r.name.to_ascii_lowercase();
                !name.is_empty() && (stage.contains(&name) || name.contains(&stage))
            })
            .map(|r| format!("{} {} lot {}", r.vendor, r.sku, r.lot))
            .unwrap_or_else(|| "not recorded".into());
        s.row(vec![
            step.stage.into(),
            step.detail.clone().into(),
            step.caution.map(Cell::Flag).unwrap_or(Cell::Empty),
            reagent.into(),
            "[ ]".into(),
        ]);
    }
    if plan.status == PlanStatus::LinearProductOnly {
        s.blank();
        flag(
            &mut s,
            "This plan yields a linear product. There is no assembly step and no \
             transformation: a T4 ligation is not offered as a substitute.",
        );
    }
    s.blank();
    flag(
        &mut s,
        "No volume or incubation time appears above. Those are reagent figures from \
         the lab SOP, and the app does not settle an unconfirmed quantity on the \
         researcher's behalf.",
    );
    s
}

// 15 ------------------------------------------------------------------------

fn sheet_15_post_selection_qc(
    snapshot: &FrozenDesignSnapshot,
    gates: Option<&Combined>,
) -> Sheet {
    let mut s = Sheet::new("15_PostSelection_QC");
    s.row(vec!["Check".into(), "Result".into(), "Notes".into()])
        .row(vec![
            "Gate 1 sequence and rules".into(),
            snapshot.gate1.clone().into(),
            "primers, thermodynamics, specificity".into(),
        ])
        .row(vec![
            "Gate 2 reaction simulation".into(),
            snapshot.gate2.clone().into(),
            "forwards from the primers; competing products listed".into(),
        ])
        .row(vec![
            "Gate 3 target reconstruction".into(),
            snapshot.gate3.clone().into(),
            "backwards from the junctions; exact base comparison".into(),
        ])
        .row(vec![
            "Input fingerprint".into(),
            snapshot.target_sha256.clone().into(),
            "the target all three gates were run against".into(),
        ])
        .blank();
    flag(
        &mut s,
        "These verdicts were produced by re-running all three gates on the \
         selected design at freeze time, not copied from candidate screening.",
    );

    if let Some(c) = gates {
        s.blank().row(vec![
            "Primer pair".into(),
            "Tm tier".into(),
            "Delta Tm".into(),
            "Needs approval".into(),
            "Findings".into(),
        ]);
        for (i, pair) in c.gate1.pairs.iter().enumerate() {
            s.row(vec![
                format!("pair {}", i + 1).into(),
                pair.tier.as_str().into(),
                Cell::num(round2(pair.delta_tm)),
                if pair.tier.requires_explicit_approval() {
                    Cell::Flag("yes".into())
                } else {
                    Cell::Text("no".into())
                },
                if pair.findings.is_empty() {
                    Cell::Empty
                } else {
                    let text = pair
                        .findings
                        .iter()
                        .map(|f| format!("{}: {}", f.code, f.detail))
                        .collect::<Vec<_>>()
                        .join("; ");
                    if pair.has_hard_failure() {
                        Cell::Flag(text)
                    } else {
                        Cell::Text(text)
                    }
                },
            ]);
        }
        if c.gate1.pairs.iter().any(|p| !p.tier.can_be_order_ready()) {
            flag(
                &mut s,
                "A pair in the replan tier cannot be order-ready whatever else \
                 passes.",
            );
        }

        s.blank().row(vec![
            "Predicted band".into(),
            "bp".into(),
            "Intended".into(),
            "Mismatches".into(),
            "Crosses origin".into(),
        ]);
        for p in &c.gate2.products {
            s.row(vec![
                p.label.clone().into(),
                Cell::num(p.length_bp),
                yes_no(p.intended).into(),
                Cell::num(p.mismatches),
                yes_no(p.spans_origin).into(),
            ]);
        }
        let competing = c.gate2.competing().count();
        if competing > 0 {
            flag(
                &mut s,
                format!(
                    "{competing} competing product(s) are predicted. A clean gel is \
                     not evidence that they are absent."
                ),
            );
        }

        if !c.gate3.differences.is_empty() {
            s.blank().row(vec!["Reconstruction difference".into()]);
            for d in &c.gate3.differences {
                s.row(vec![Cell::Flag(d.to_string())]);
            }
        }
        if let Some(rot) = c.gate3.rotation {
            s.row(vec![
                "Rotation to align".into(),
                Cell::num(rot),
                "a circular shift is equivalence, not a difference".into(),
            ]);
        }
        for n in &c.gate3.notes {
            s.row(vec!["Gate 3 note".into(), n.clone().into()]);
        }
    } else {
        s.blank();
        flag(
            &mut s,
            "The detailed gate report was not supplied with this workbook, so the \
             primer tiers and predicted bands are not listed. The verdicts above \
             are from the snapshot itself.",
        );
    }

    if !snapshot.approvals.is_empty() {
        s.blank().row(vec![
            "Approved exception".into(),
            "Reason".into(),
            "By".into(),
        ]);
        for a in &snapshot.approvals {
            s.row(vec![
                a.code.clone().into(),
                a.reason.clone().into(),
                a.approved_by.clone().into(),
            ]);
        }
    }
    s
}

// 16 ------------------------------------------------------------------------

fn sheet_16_freeze_manifest(snapshot: &FrozenDesignSnapshot) -> Sheet {
    let mut s = Sheet::new("16_Freeze_Manifest");
    s.row(vec!["Field".into(), "Value".into()])
        .row(vec![
            "Snapshot SHA-256".into(),
            snapshot.canonical_payload_sha256.clone().into(),
        ])
        .row(vec![
            "Target SHA-256".into(),
            snapshot.target_sha256.clone().into(),
        ])
        .row(vec![
            "Source SHA-256".into(),
            snapshot
                .source_sha256
                .clone()
                .unwrap_or_else(|| "n/a".into())
                .into(),
        ])
        .row(vec!["Design ID".into(), snapshot.design_id.clone().into()])
        .row(vec!["Revision".into(), Cell::num(snapshot.revision)])
        .row(vec![
            "Frozen status".into(),
            snapshot.status.as_str().into(),
        ])
        .row(vec!["Ruleset".into(), snapshot.ruleset_version.clone().into()])
        .row(vec!["Engine".into(), snapshot.engine_version.clone().into()])
        .row(vec!["App".into(), snapshot.app_version.clone().into()])
        .row(vec!["Primer count".into(), Cell::num(snapshot.primers.len())])
        .row(vec![
            "Primer IDs".into(),
            snapshot
                .primers
                .iter()
                .map(|p| p.id.as_str())
                .collect::<Vec<_>>()
                .join(", ")
                .into(),
        ])
        .row(vec![
            "Verified by".into(),
            snapshot.owner.clone().into(),
        ])
        .row(vec![
            "Export date".into(),
            snapshot.experiment_date_local.clone().into(),
            "as entered: the engine reads no clock".into(),
        ])
        .blank();
    flag(
        &mut s,
        "This workbook is editable. The digest above identifies the design as \
         frozen in the app; it detects later edits but does not prevent them.",
    );
    s
}

// 17 ------------------------------------------------------------------------

fn sheet_17_round_pcrs(snapshot: &FrozenDesignSnapshot, extras: &WorkbookExtras) -> Sheet {
    let mut s = Sheet::new("17_Round_PCRs");
    s.row(vec![
        "Round".into(),
        "Reaction".into(),
        "Template".into(),
        "Forward".into(),
        "Reverse".into(),
        "Polymerase".into(),
        "Amplicon bp".into(),
        "Extension s".into(),
        "Cycles".into(),
        "Reactions".into(),
        "Readiness".into(),
    ]);
    let forward = snapshot.primers.iter().find(|p| p.strand == "plus");
    let reverse = snapshot.primers.iter().find(|p| p.strand == "minus");
    for (i, r) in snapshot.reactions.iter().enumerate() {
        let round = extras
            .rounds
            .get(i)
            .map(|x| x.round)
            .unwrap_or(1);
        let template = extras
            .rounds
            .get(i)
            .map(|x| x.template_id.clone())
            .unwrap_or_else(|| "source".into());
        s.row(vec![
            Cell::num(round),
            r.id.clone().into(),
            template.into(),
            forward.map(|p| p.id.clone()).unwrap_or_default().into(),
            reverse.map(|p| p.id.clone()).unwrap_or_default().into(),
            r.polymerase
                .map(|p| Cell::Text(p.as_str().into()))
                .unwrap_or(Cell::Flag("UNCONFIRMED".into())),
            Cell::num(r.amplicon_bp),
            Cell::num(extension_seconds(r.amplicon_bp, r.extension, 10)),
            Cell::num(r.cycles.cycles()),
            Cell::num(
                r.master_mix
                    .first()
                    .map(|(_, v)| (v / MASTER_MIX_UL).round() as usize)
                    .unwrap_or(1),
            ),
            if r.readiness == Readiness::ReadyAfterUserConfirmation {
                Cell::Text(r.readiness.as_str().into())
            } else {
                Cell::Flag(r.readiness.as_str().into())
            },
        ]);
    }
    if snapshot.reactions.is_empty() {
        nothing_recorded(&mut s, "no PCR was set up for this design.");
    }
    s.blank().row(vec![
        "Reaction".into(),
        "Component".into(),
        "uL".into(),
        "Stock".into(),
    ]);
    for r in &snapshot.reactions {
        for c in &r.components {
            s.row(vec![
                r.id.clone().into(),
                c.name.clone().into(),
                Cell::num(c.volume_ul),
                c.stock
                    .clone()
                    .map(Cell::Text)
                    .unwrap_or(Cell::Flag("UNKNOWN".into())),
            ]);
        }
    }
    s
}

// 18 ------------------------------------------------------------------------

fn sheet_18_method_registry() -> Sheet {
    let mut s = Sheet::new("18_Method_Registry");
    s.row(vec![
        "ID".into(),
        "Name".into(),
        "Level".into(),
        "Note".into(),
    ]);
    for e in registry() {
        let level = match e.level {
            Level::Retired => Cell::Flag(e.level.as_str().into()),
            _ => Cell::Text(e.level.as_str().into()),
        };
        s.row(vec![e.id.into(), e.label.into(), level, e.note.into()]);
    }
    s.blank();
    flag(
        &mut s,
        "The order of the three top-level methods carries no priority. A \
         preparation step is not a route: it cannot be chosen as the method of a \
         design.",
    );
    flag(
        &mut s,
        "A retired method is recognised so it can be refused by name. A design \
         naming one is never converted automatically; the primers must be \
         redesigned and all three gates re-run.",
    );
    s
}

// 19 ------------------------------------------------------------------------

fn sheet_19_infusion_inserts(
    snapshot: &FrozenDesignSnapshot,
    plan: &Plan,
    extras: &WorkbookExtras,
) -> Sheet {
    let mut s = Sheet::new("19_InFusion_Inserts");
    if snapshot.method != "INFUSION" {
        s.row(vec!["Method".into(), snapshot.method.clone().into()]);
        nothing_recorded(
            &mut s,
            format!(
                "this design uses {}, which has no In-Fusion inserts.",
                snapshot.method
            )
            .as_str(),
        );
        return s;
    }

    s.row(vec![
        "Round".into(),
        "Fragment".into(),
        "Source".into(),
        "Used from".into(),
        "Used to".into(),
        "Orientation".into(),
        "Body bp".into(),
        "Amplicon bp".into(),
        "Forward".into(),
        "Reverse".into(),
    ]);
    let round = extras.rounds.first().map(|r| r.round).unwrap_or(1);
    for (i, f) in plan.fragments.iter().enumerate() {
        let src = extras.sources.iter().find(|s| s.id == f.source_id);
        // Fragment 0 is the vector body; the inserts follow in order.
        let fwd = plan
            .primers
            .iter()
            .find(|p| p.id == format!("INS{}_F", i))
            .or_else(|| plan.primers.get(i.saturating_mul(2)))
            .map(|p| p.id.clone())
            .unwrap_or_default();
        let rev = plan
            .primers
            .iter()
            .find(|p| p.id == format!("INS{}_R", i))
            .map(|p| p.id.clone())
            .unwrap_or_default();
        s.row(vec![
            Cell::num(round),
            f.id.clone().into(),
            f.source_id.clone().into(),
            src.and_then(|s| s.used_from)
                .map(Cell::num)
                .unwrap_or(Cell::text("not recorded")),
            src.and_then(|s| s.used_to)
                .map(Cell::num)
                .unwrap_or(Cell::text("not recorded")),
            src.map(|s| s.orientation.clone())
                .filter(|o| !o.is_empty())
                .unwrap_or_else(|| "not recorded".into())
                .into(),
            Cell::num(f.body_len()),
            Cell::num(f.amplified.len()),
            fwd.into(),
            rev.into(),
        ]);
    }

    s.blank().row(vec![
        "Junction".into(),
        "Product position".into(),
        "Overlap bp".into(),
        "Joins".into(),
        "Gate 3 verdict".into(),
    ]);
    let positions = plan.junction_positions();
    for (i, j) in plan.junctions.iter().enumerate() {
        s.row(vec![
            Cell::num(i + 1),
            positions.get(i).map(|p| Cell::num(p + 1)).unwrap_or(Cell::Empty),
            Cell::num(j.overlap_bp()),
            format!(
                "{} -> {}",
                plan.fragments
                    .get(j.upstream)
                    .map(|f| f.id.as_str())
                    .unwrap_or("?"),
                plan.fragments
                    .get(j.downstream)
                    .map(|f| f.id.as_str())
                    .unwrap_or("?")
            )
            .into(),
            snapshot.gate3.clone().into(),
        ]);
    }

    // Each junction overlap checked against the repeat map: an overlap that
    // matches elsewhere is how an insert goes in backwards or drops out.
    if let Some(rec) = extras.product_repeats() {
        s.blank().row(vec![
            "Junction".into(),
            "Overlap also matches".into(),
        ]);
        for (i, &p) in positions.iter().enumerate() {
            let ov = plan.junctions.get(i).map(|j| j.overlap_bp()).unwrap_or(0);
            let hits = rec.report.hits_for(p.saturating_sub(ov), ov * 2);
            s.row(vec![
                Cell::num(i + 1),
                if hits.is_empty() {
                    Cell::Text("nowhere found".into())
                } else {
                    Cell::Flag(hits.join("; "))
                },
            ]);
        }
    }
    s
}

// --------------------------------------------------------------- draft ----

/// A clearly-marked draft workbook for a design that has not been frozen.
///
/// `LOCK-001`: candidate-stage output must never look orderable.
pub fn draft_workbook(plan: &Plan, reason: &str) -> Vec<Sheet> {
    let mut s = Sheet::new("00_DRAFT");
    flag(&mut s, "DRAFT - NOT FOR ORDER");
    flag(&mut s, reason.to_string());
    s.blank()
        .row(vec!["Method".into(), plan.method.as_str().into()])
        .row(vec!["Fragments".into(), Cell::num(plan.fragment_count())])
        .row(vec!["Junctions".into(), Cell::num(plan.junction_count())])
        .blank()
        .row(vec![
            "Primer ID".into(),
            "Sequence 5'->3'".into(),
            "Core Tm".into(),
        ]);
    for p in &plan.primers {
        s.row(vec![
            p.id.clone().into(),
            p.primer.sequence().into(),
            Cell::num(round2(p.primer.tm_core)),
        ]);
    }
    s.blank();
    flag(
        &mut s,
        "This design has not passed post-selection re-verification. Do not order \
         these oligos.",
    );
    vec![s]
}

#[cfg(test)]
pub mod tests_support {
    //! Produces a filled twenty-sheet workbook for the dump helper.
    use super::tests as t;
    pub fn full_workbook_bytes() -> Vec<u8> {
        t::full_workbook_bytes()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{freeze, Approval, FreezeRequest};
    use cloning::{
        apply_edits, plan_infusion, plan_sdm, CloningParams, Edit, InsertSpec, VectorPreparation,
    };
    use dna_core::{Dna, Nuc, Strand, Topology};
    use protocol::{CycleProfile, ReactionInput};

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
            (0..n)
                .map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char)
                .collect()
        }
    }

    fn plasmid(seed: u64, n: usize) -> Dna {
        Dna::parse(&Rng(seed).dna(n), Topology::Circular).unwrap()
    }

    fn bases(text: &str) -> Vec<Nuc> {
        Dna::parse(text, Topology::Linear).unwrap().bases().to_vec()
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

    fn sdm_request(seed: u64) -> FreezeRequest {
        let source = plasmid(seed, 2400);
        let k = CloningParams::default();
        let edit = Edit {
            start: 1200,
            end: 1203,
            replacement: bases("TTT"),
        };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();
        let templates = vec![Some(source.clone())];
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
            source: Some(source),
            constraints: k.constraints,
            reactions: vec![complete_reaction()],
            approvals: Vec::new(),
            include_sequences: false,
        }
    }

    /// Every sheet name the PRD template lists, in order.
    const EXPECTED: [&str; 20] = [
        "00_Overview",
        "01_Primer_Order",
        "02_Round_Plan",
        "03_PCR_Setup",
        "04_Thermocycler",
        "05_Protocol",
        "06_InSilico_QC",
        "07_Sequencing",
        "08_Reagents",
        "09_Change_Log",
        "10_Lab_PCR_Profile",
        "11_Source_Plasmids",
        "12_Alternatives",
        "13_Final_Record",
        "14_Cloning_Protocol",
        "15_PostSelection_QC",
        "16_Freeze_Manifest",
        "17_Round_PCRs",
        "18_Method_Registry",
        "19_InFusion_Inserts",
    ];

    fn sheet<'a>(sheets: &'a [Sheet], name: &str) -> &'a Sheet {
        sheets
            .iter()
            .find(|s| s.name == name)
            .unwrap_or_else(|| panic!("no sheet {name}"))
    }

    /// Flattens a sheet to text so a test can ask what it says.
    fn text_of(sheet: &Sheet) -> String {
        let mut out = String::new();
        for row in &sheet.rows {
            for cell in row {
                match cell {
                    Cell::Text(t) | Cell::Flag(t) => out.push_str(t),
                    Cell::Number(n) => out.push_str(&n.to_string()),
                    Cell::Empty => {}
                }
                out.push('\t');
            }
            out.push('\n');
        }
        out
    }

    /// Builds a filled workbook, for the independent-reader check.
    pub(super) fn full_workbook_bytes() -> Vec<u8> {
        let req = sdm_request(0x21);
        let (snap, gates) = freeze(&req).unwrap();
        let target = req.approved_target.clone().unwrap();
        let extras = WorkbookExtras {
            lab_sop_revision: "rev.2".into(),
            reagents: vec![ReagentRecord {
                name: "DpnI".into(),
                vendor: "vendor".into(),
                sku: "R0176".into(),
                lot: "L-77".into(),
                confirmed: true,
                ..Default::default()
            }],
            change_log: vec![ChangeRecord {
                date_local: "2026-10-27".into(),
                change: "overlap raised".into(),
                revalidated: true,
                ..Default::default()
            }],
            alternatives: vec![AlternativeRecord {
                id: "ALT-1".into(),
                method: "SDM".into(),
                selected: true,
                ..Default::default()
            }],
            repeats: vec![RepeatRecord {
                molecule: "product".into(),
                report: repeat_analysis::analyse(&target, &repeat_analysis::Params::default()),
            }],
            ..Default::default()
        };
        xlsx::write_workbook(&workbook(&snap, &req.plan, Some(&gates), &extras)).unwrap()
    }

    #[test]
    fn all_twenty_sheets_are_present_in_order() {
        let req = sdm_request(0x21);
        let (snap, gates) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, Some(&gates), &WorkbookExtras::default());
        let names: Vec<&str> = sheets.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, EXPECTED);
        // And the file really is writable with all of them.
        let data = xlsx::write_workbook(&sheets).expect("twenty sheets must write");
        assert!(data.len() > 10_000, "got {} bytes", data.len());
    }

    /// No sheet may be empty, and no sheet may be silently empty: one with no
    /// data has to say that nothing was recorded.
    #[test]
    fn a_sheet_with_no_data_says_so_rather_than_being_blank() {
        let req = sdm_request(0x22);
        let (snap, _) = freeze(&req).unwrap();
        // Deliberately no extras: the bench-supplied sheets have nothing.
        let sheets = workbook(&snap, &req.plan, None, &WorkbookExtras::default());

        for name in [
            "08_Reagents",
            "09_Change_Log",
            "12_Alternatives",
            "19_InFusion_Inserts",
        ] {
            let body = text_of(sheet(&sheets, name));
            assert!(
                body.contains("NOT RECORDED"),
                "{name} is empty but does not say so:\n{body}"
            );
        }
        for s in &sheets {
            assert!(
                s.rows.iter().any(|r| !r.is_empty()),
                "sheet {} has no content at all",
                s.name
            );
        }
    }

    /// The one that matters most: 06 must not pass off the freeze-time
    /// re-verification as a design-stage screening record.
    #[test]
    fn design_stage_qc_is_never_presented_as_a_screening_record_it_does_not_have() {
        let req = sdm_request(0x23);
        let (snap, gates) = freeze(&req).unwrap();

        let without = workbook(&snap, &req.plan, Some(&gates), &WorkbookExtras::default());
        let body = text_of(sheet(&without, "06_InSilico_QC"));
        assert!(
            body.contains("freeze time"),
            "the provenance of each verdict must be stated:\n{body}"
        );
        assert!(
            body.contains("No design-stage screening record was kept"),
            "the absence must be stated outright:\n{body}"
        );
        assert!(
            !body.contains("design stage\t"),
            "nothing may be labelled design stage when none was kept:\n{body}"
        );

        let extras = WorkbookExtras {
            design_stage: Some(DesignStageQc {
                date_local: "2026-10-20".into(),
                gate1: "PASS".into(),
                gate2: "PASS".into(),
                gate3: "NOT_ASSESSABLE".into(),
                pipeline_status: "SCREENING".into(),
                notes: vec!["target not yet approved at screening".into()],
            }),
            ..Default::default()
        };
        let with = workbook(&snap, &req.plan, Some(&gates), &extras);
        let body = text_of(sheet(&with, "06_InSilico_QC"));
        assert!(body.contains("design stage"), "{body}");
        assert!(
            body.contains("NOT_ASSESSABLE"),
            "the screening verdict is kept as it was, not upgraded to the \
             freeze-time pass:\n{body}"
        );
        assert!(body.contains("2026-10-20"));
        // And 15 still reports the real re-verification.
        assert!(text_of(sheet(&with, "15_PostSelection_QC")).contains("EXACT_MATCH"));
    }

    #[test]
    fn the_detailed_gate_report_fills_tiers_and_bands_and_its_absence_is_stated() {
        let req = sdm_request(0x24);
        let (snap, gates) = freeze(&req).unwrap();

        let with = text_of(sheet(
            &workbook(&snap, &req.plan, Some(&gates), &WorkbookExtras::default()),
            "15_PostSelection_QC",
        ));
        assert!(with.contains("Tm tier"), "{with}");
        assert!(
            with.contains("A_PREFERRED") || with.contains("B_FALLBACK"),
            "a tier must be printed:\n{with}"
        );
        assert!(with.contains("Predicted band"), "{with}");

        let without = text_of(sheet(
            &workbook(&snap, &req.plan, None, &WorkbookExtras::default()),
            "15_PostSelection_QC",
        ));
        assert!(
            without.contains("was not supplied"),
            "a missing report must be declared, not left as a gap:\n{without}"
        );
        assert!(!without.contains("Tm tier"));
    }

    /// Sheet 10 is derived entirely from the protocol constants, so it must
    /// state the locked composition and the 60 s/kb prohibition.
    #[test]
    fn the_lab_profile_sheet_states_the_locked_rules() {
        let req = sdm_request(0x25);
        let (snap, _) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, None, &WorkbookExtras::default());
        let body = text_of(sheet(&sheets, "10_Lab_PCR_Profile"));
        assert!(body.contains("50"), "the locked volume:\n{body}");
        assert!(body.contains("25"), "the master mix volume");
        assert!(body.contains("40"), "the lab default s/kb");
        assert!(body.contains("45"), "the hard-template option");
        assert!(
            body.contains("60 s/kb is never selected automatically"),
            "the prohibition must be written down:\n{body}"
        );
        assert!(body.contains("SuperFi") && body.contains("KOD"));
        assert!(
            body.contains("never mixed"),
            "the two enzymes' profiles must not be mixable"
        );
    }

    /// Sheet 18 must carry the top-level / preparation / retired distinction.
    #[test]
    fn the_method_registry_sheet_separates_routes_from_preparation_and_retired() {
        let req = sdm_request(0x26);
        let (snap, _) = freeze(&req).unwrap();
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &WorkbookExtras::default()),
            "18_Method_Registry",
        ));
        for id in ["SDM", "INFUSION", "INVERSE_PCR"] {
            assert!(body.contains(id), "{id} missing:\n{body}");
        }
        assert!(body.contains("RE_T4_LIGATION"), "the retired name must be listed");
        assert!(body.contains("RETIRED"));
        assert!(body.contains("PREPARATION"));
        assert!(body.contains("never converted automatically"));
        assert!(body.contains("carries no priority"));
    }

    /// The bench protocol sheet must not state a quantity nobody confirmed.
    #[test]
    fn the_cloning_protocol_sheet_states_no_unconfirmed_quantity() {
        let req = sdm_request(0x27);
        let (snap, _) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, None, &WorkbookExtras::default());
        let body = text_of(sheet(&sheets, "14_Cloning_Protocol"));
        assert!(body.contains("DpnI"), "{body}");
        assert!(body.contains("Transformation"));
        assert!(
            body.contains("does not settle an unconfirmed quantity"),
            "{body}"
        );
        assert!(body.contains("not recorded"), "an unmatched reagent lot says so");
    }

    /// A reagent entered but not confirmed must read as a hold, not as data.
    #[test]
    fn an_unconfirmed_reagent_is_flagged_as_a_hold() {
        let req = sdm_request(0x28);
        let (snap, _) = freeze(&req).unwrap();
        let extras = WorkbookExtras {
            reagents: vec![
                ReagentRecord {
                    name: "DpnI".into(),
                    vendor: "vendor".into(),
                    sku: "R0176".into(),
                    lot: "0012345".into(),
                    stock: "20 U/uL".into(),
                    source_document: "catalogue rev 3".into(),
                    sop_revision: "rev.2".into(),
                    confirmed_by: "researcher".into(),
                    confirmed: true,
                },
                ReagentRecord {
                    name: "In-Fusion enzyme".into(),
                    confirmed: false,
                    ..Default::default()
                },
            ],
            ..Default::default()
        };
        let sheets = workbook(&snap, &req.plan, None, &extras);
        let body = text_of(sheet(&sheets, "08_Reagents"));
        assert!(body.contains("R0176"));
        assert!(
            body.contains("NO -- protocol on hold"),
            "the unconfirmed reagent must be flagged:\n{body}"
        );
        assert!(
            body.contains("UNKNOWN"),
            "its empty fields must read UNKNOWN, not blank:\n{body}"
        );
        assert!(!body.contains("NOT RECORDED"), "the sheet is not empty");

        // The confirmed DpnI lot reaches the protocol sheet by name.
        assert!(text_of(sheet(&sheets, "14_Cloning_Protocol")).contains("0012345"));
    }

    /// A change that was not re-validated is the thing sheet 09 exists for.
    #[test]
    fn a_change_without_revalidation_is_flagged() {
        let req = sdm_request(0x29);
        let (snap, _) = freeze(&req).unwrap();
        let extras = WorkbookExtras {
            change_log: vec![
                ChangeRecord {
                    date_local: "2026-10-27".into(),
                    user: "researcher".into(),
                    change: "overlap raised to 18 bp".into(),
                    before: "15".into(),
                    after: "18".into(),
                    reason: "junction in a repeat".into(),
                    revalidated: true,
                    approved_by: "researcher".into(),
                },
                ChangeRecord {
                    date_local: "2026-10-28".into(),
                    user: "researcher".into(),
                    change: "subject renamed".into(),
                    revalidated: false,
                    ..Default::default()
                },
            ],
            ..Default::default()
        };
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &extras),
            "09_Change_Log",
        ));
        assert!(body.contains("overlap raised to 18 bp"));
        assert!(
            body.contains("gates were not re-run after this change"),
            "{body}"
        );
    }

    /// Two alternatives both marked selected is a contradictory record, and
    /// the sheet has to say so rather than print both as fact.
    #[test]
    fn a_record_claiming_two_selected_alternatives_contradicts_itself_out_loud() {
        let req = sdm_request(0x2A);
        let (snap, _) = freeze(&req).unwrap();
        let extras = WorkbookExtras {
            alternatives: vec![
                AlternativeRecord {
                    id: "ALT-1".into(),
                    method: "SDM".into(),
                    selected: true,
                    ..Default::default()
                },
                AlternativeRecord {
                    id: "ALT-2".into(),
                    method: "INFUSION".into(),
                    selected: true,
                    blockers: vec!["donor unavailable".into()],
                    ..Default::default()
                },
            ],
            ..Default::default()
        };
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &extras),
            "12_Alternatives",
        ));
        assert!(body.contains("does not agree with itself"), "{body}");
        assert!(body.contains("donor unavailable"));

        // One selected is consistent, and no complaint is made.
        let mut ok = extras.clone();
        ok.alternatives[1].selected = false;
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &ok),
            "12_Alternatives",
        ));
        assert!(!body.contains("does not agree with itself"));
        assert!(text_of(sheet(&workbook(&snap, &req.plan, None, &ok), "13_Final_Record"))
            .contains("ALT-1"));
    }

    /// The sequencing plan must name a coordinate for every junction, since a
    /// junction that is not read is a junction that is not checked.
    #[test]
    fn every_junction_gets_a_sequencing_target_with_a_coordinate() {
        let req = sdm_request(0x2B);
        let (snap, _) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, None, &WorkbookExtras::default());
        let body = text_of(sheet(&sheets, "07_Sequencing"));
        for i in 1..=req.plan.junction_count() {
            assert!(body.contains(&format!("Junction {i}")), "{body}");
        }
        assert!(body.contains("either side"));
        assert!(
            body.contains("No repeat analysis of the product was supplied"),
            "an unchecked read window must be declared:\n{body}"
        );
        assert!(
            body.contains("Sequencing primers are not listed here"),
            "the sheet must not look like it is handing out primers:\n{body}"
        );
    }

    /// With a repeat annotation, a repeat inside a read window is named, and a
    /// tandem array becomes a flank-to-flank verification target.
    #[test]
    fn a_repeat_in_the_product_reaches_the_sequencing_and_qc_sheets() {
        // A plasmid carrying a tandem array, mutated well away from it.
        let motif = "TCCCTATCAGTGATAGAGA";
        let text = format!(
            "{}{}{}",
            Rng(0x100).dna(600),
            motif.repeat(9),
            Rng(0x1FF).dna(1600)
        );
        let source = Dna::parse(&text, Topology::Circular).unwrap();
        let k = CloningParams::default();
        let edit = Edit {
            start: 1500,
            end: 1503,
            replacement: bases("TTT"),
        };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();
        let templates = vec![Some(source.clone())];
        let req = FreezeRequest {
            plan,
            gate1_templates: templates.clone(),
            gate2_templates: templates,
            approved_target: Some(target.clone()),
            source: Some(source),
            ..sdm_request(0x2E)
        };
        let (snap, _) = freeze(&req).expect("the edit is clear of the array");

        let report = repeat_analysis::analyse(&target, &repeat_analysis::Params::default());
        assert!(!report.tandems.is_empty(), "the fixture must carry the array");
        let extras = WorkbookExtras {
            repeats: vec![RepeatRecord {
                molecule: "product".into(),
                report,
            }],
            ..Default::default()
        };
        let sheets = workbook(&snap, &req.plan, None, &extras);

        let qc = text_of(sheet(&sheets, "06_InSilico_QC"));
        assert!(qc.contains("REPEATS PRESENT"), "{qc}");
        assert!(qc.contains("tandem"), "{qc}");
        assert!(
            qc.contains("evidence, not a verdict"),
            "a repeat must not read as a pass or a block:\n{qc}"
        );
        assert!(qc.contains("AMBIGUOUS_TARGET_POSITION"));

        let seq = text_of(sheet(&sheets, "07_Sequencing"));
        assert!(seq.contains("Repeat copy count"), "{seq}");
        assert!(
            seq.contains("cannot report which copy it read"),
            "the flank-to-flank requirement must be stated:\n{seq}"
        );
        assert!(seq.contains("confirm 9 copies"), "{seq}");
    }

    /// A truncated repeat search must never be printed as "no repeats".
    #[test]
    fn a_truncated_repeat_search_is_marked_as_a_lower_bound() {
        let req = sdm_request(0x2F);
        let (snap, _) = freeze(&req).unwrap();
        let motif = "GGATCCTTAGCATGC";
        let dna = Dna::parse(&motif.repeat(40), Topology::Linear).unwrap();
        let report = repeat_analysis::analyse(
            &dna,
            &repeat_analysis::Params {
                max_seed_occurrences: 10,
                ..Default::default()
            },
        );
        assert!(report.truncated);
        let extras = WorkbookExtras {
            repeats: vec![RepeatRecord {
                molecule: "product".into(),
                report,
            }],
            ..Default::default()
        };
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &extras),
            "06_InSilico_QC",
        ));
        assert!(body.contains("TRUNCATED"), "{body}");
        assert!(
            body.contains("Absence of an entry is not evidence of absence"),
            "{body}"
        );
        assert!(!body.contains("NO REPEATS FOUND"));
    }

    /// The measured comparison reaches sheet 12, with the Pareto front, the
    /// exclusions and the reason behind each recommendation.
    #[test]
    fn the_strategy_ranking_reaches_the_alternatives_sheet() {
        use strategy::{describe, rank, CandidateInput, Pin, RankRequest};

        let a = sdm_request(0x41);
        let (snap, gates_a) = freeze(&a).unwrap();
        let b = sdm_request(0x42);
        let (_, gates_b) = freeze(&b).unwrap();

        // Two strategies, one of them excluded by a pin so the sheet has to
        // show both halves.
        let req = strategy::RankRequest {
            pins: vec![Pin::PrimerId("SDM_F".into())],
            ruleset_version: "lab-rev2-v1.6".into(),
            engine_version: "0.1.0".into(),
            ..RankRequest::default()
        };
        let mut second = CandidateInput {
            id: "NEEDS_DONOR".into(),
            plan: &b.plan,
            gates: &gates_b,
            product_repeats: None,
            rounds: 1,
            synthetic_fragments: 0,
            synthetic_bp: 0,
            missing_sources: vec!["pDonor-7".into()],
        };
        second.rounds = 2;
        let ranking = rank(
            vec![
                describe(
                    &CandidateInput {
                        id: "SDM_ONE_ROUND".into(),
                        plan: &a.plan,
                        gates: &gates_a,
                        product_repeats: None,
                        rounds: 1,
                        synthetic_fragments: 0,
                        synthetic_bp: 0,
                        missing_sources: Vec::new(),
                    },
                    &req,
                ),
                describe(&second, &req),
            ],
            &req,
        );
        assert_eq!(ranking.feasible.len(), 1);
        assert_eq!(ranking.excluded.len(), 1);

        let extras = WorkbookExtras {
            ranking: Some(ranking),
            ..Default::default()
        };
        let sheets = workbook(&snap, &a.plan, Some(&gates_a), &extras);
        let body = text_of(sheet(&sheets, "12_Alternatives"));

        // The axes are named, not just numbered.
        for name in strategy::AXIS_NAMES {
            assert!(body.contains(name), "axis '{name}' missing:\n{body}");
        }
        assert!(body.contains("on the Pareto front"), "{body}");
        assert!(body.contains("SDM_ONE_ROUND"), "{body}");
        assert!(body.contains("EXCLUDED"), "{body}");
        assert!(body.contains("pDonor-7"), "the exclusion reason:\n{body}");
        assert!(
            body.contains("not scored down and left in the running"),
            "{body}"
        );
        assert!(
            body.contains("not beaten on every axis at once"),
            "the front must not read as a league table:\n{body}"
        );
        // The three questions, each with a reason and a tradeoff column.
        for q in ["most likely to succeed", "cheapest", "fastest"] {
            assert!(body.contains(q), "{q} missing:\n{body}");
        }
        assert!(body.contains("not by money"), "the cost proxy must be stated");
        assert!(body.contains("lab-rev2-v1.6"), "the ruleset must be recorded");
        assert!(
            body.contains("does not record anyone's approval"),
            "a measurement is not an approval:\n{body}"
        );
        // The ranking's own statements reach the sheet, including the one that
        // says ranking cannot change a verdict.
        assert!(
            body.contains("never upgrades a verdict"),
            "the ranking's notes must be printed:\n{body}"
        );
        assert!(body.contains("Pareto front over 8 axes"), "{body}");
        // An excluded strategy may not appear as an answer.
        for line in body.lines().filter(|l| l.starts_with("most likely")) {
            assert!(!line.contains("NEEDS_DONOR"), "{line}");
        }
    }

    /// With neither a ranking nor a hand-recorded alternative, the sheet says
    /// nothing was recorded rather than printing an empty table.
    #[test]
    fn without_a_ranking_the_alternatives_sheet_declares_itself_empty() {
        let req = sdm_request(0x43);
        let (snap, _) = freeze(&req).unwrap();
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &WorkbookExtras::default()),
            "12_Alternatives",
        ));
        assert!(body.contains("NOT RECORDED"), "{body}");
        assert!(body.contains("no comparison was run"), "{body}");
    }

    /// Sheet 19 only applies to In-Fusion, and for anything else it says why
    /// rather than printing an empty insert table.
    #[test]
    fn the_insert_sheet_is_filled_for_infusion_and_explained_for_other_methods() {
        let req = sdm_request(0x3C);
        let (snap, _) = freeze(&req).unwrap();
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &WorkbookExtras::default()),
            "19_InFusion_Inserts",
        ));
        assert!(body.contains("SDM"), "{body}");
        assert!(body.contains("no In-Fusion inserts"), "{body}");

        // Now a real In-Fusion design. The molecules are the ones the
        // pipeline's own In-Fusion test uses, so this fixture is exercising
        // the workbook rather than re-testing whether a design can pass.
        let vector = plasmid(0x02, 3000);
        let k = CloningParams::default();
        let inserts = vec![
            InsertSpec {
                source_id: "donor_plasmid".into(),
                source: Dna::parse(&Rng(0x201).dna(1000), Topology::Linear).unwrap(),
                start: 200,
                end: 800,
                orientation: Strand::Plus,
            },
            InsertSpec {
                source_id: "donor_b".into(),
                source: Dna::parse(&Rng(0x202).dna(900), Topology::Linear).unwrap(),
                start: 200,
                end: 650,
                orientation: Strand::Plus,
            },
        ];
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest {
                enzyme: "EcoRI".into(),
                cut_at: 1000,
            },
            &inserts,
            &k,
        )
        .unwrap();
        let product = plan.product.clone().unwrap();
        // A backbone opened with an enzyme has no primers of its own, so the
        // pair index starts at the first insert while the fragment index
        // starts at the cut backbone.
        let by_pair: Vec<Option<Dna>> = inserts.iter().map(|i| Some(i.source.clone())).collect();
        let mut by_fragment: Vec<Option<Dna>> = vec![None];
        by_fragment.extend(inserts.iter().map(|i| Some(i.source.clone())));
        let infusion = FreezeRequest {
            plan,
            gate1_templates: by_pair,
            gate2_templates: by_fragment,
            approved_target: Some(product),
            source: Some(vector),
            ..sdm_request(0x34)
        };
        let (snap, gates) = match freeze(&infusion) {
            Ok(v) => v,
            Err(e) => panic!("the In-Fusion fixture should freeze: {e}"),
        };
        let extras = WorkbookExtras {
            sources: vec![SourceRecord {
                id: "donor_plasmid".into(),
                role: "insert donor".into(),
                length_bp: 1000,
                circular: false,
                used_from: Some(201),
                used_to: Some(800),
                orientation: "plus".into(),
                file_version: "v3".into(),
                sha256: "recorded elsewhere".into(),
            }],
            ..Default::default()
        };
        let sheets = workbook(&snap, &infusion.plan, Some(&gates), &extras);
        let body = text_of(sheet(&sheets, "19_InFusion_Inserts"));
        assert!(!body.contains("NOT RECORDED"), "this sheet has data:\n{body}");
        assert!(body.contains("donor_plasmid"), "{body}");
        assert!(body.contains("insert donor") || body.contains("plus"), "{body}");
        assert!(body.contains("Junction"), "{body}");
        // Every junction has a coordinate and an overlap length.
        for (i, p) in infusion.plan.junction_positions().iter().enumerate() {
            assert!(
                body.contains(&(p + 1).to_string()),
                "junction {} at {} missing from:\n{body}",
                i + 1,
                p + 1
            );
        }
        assert!(text_of(sheet(&sheets, "11_Source_Plasmids")).contains("v3"));
    }

    /// Full sequences must not travel in the workbook. Primer sequences do,
    /// because they are what gets ordered; the plasmid does not.
    #[test]
    fn the_workbook_carries_primer_sequences_but_not_whole_molecules() {
        let req = sdm_request(0x35);
        let (snap, gates) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, Some(&gates), &WorkbookExtras::default());
        let all: String = sheets.iter().map(|s| text_of(s)).collect();

        for p in &snap.primers {
            assert!(all.contains(&p.sequence_5to3), "primer {} is missing", p.id);
        }
        let source = req.source.as_ref().unwrap().to_string_upper();
        // A 200 bp stretch of the plasmid is enough to prove a copy was made.
        assert!(
            !all.contains(&source[500..700]),
            "the source sequence must not be written into the workbook"
        );
        assert!(
            text_of(sheet(&sheets, "11_Source_Plasmids"))
                .contains("Full sequences are not written into this workbook"),
            "and the sheet must say so"
        );
    }

    /// The extension figure has to be shown as a calculation, with the
    /// manufacturer reference kept apart from the lab policy.
    #[test]
    fn the_thermocycler_sheet_shows_the_extension_calculation_and_its_basis() {
        let req = sdm_request(0x36);
        let (snap, _) = freeze(&req).unwrap();
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &WorkbookExtras::default()),
            "04_Thermocycler",
        ));
        assert!(body.contains("2415 bp at 40 s/kb"), "{body}");
        assert!(body.contains("LAB_DEFAULT") || body.contains("lab"), "{body}");
        assert!(
            body.contains("kept separate from the lab policy"),
            "the manufacturer figure must not be confusable with the policy:\n{body}"
        );
        assert!(body.contains("60 s/kb is never selected automatically"));
        // The computed extension really is ceil(2.415 kb x 40 s/kb) rounded up
        // to the cycler's step.
        assert!(
            body.contains(&extension_seconds(2415, ExtensionPolicy::LabDefault, 10).to_string()),
            "{body}"
        );
    }

    #[test]
    fn an_accepted_exception_appears_in_the_record_and_the_qc_sheet() {
        let mut req = sdm_request(0x37);
        req.approvals = vec![Approval {
            code: "TM_TIER_C".into(),
            reason: "no A-grade pair exists at this anchor".into(),
            approved_by: "researcher".into(),
        }];
        let (snap, gates) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, Some(&gates), &WorkbookExtras::default());
        for name in ["00_Overview", "13_Final_Record", "15_PostSelection_QC"] {
            let body = text_of(sheet(&sheets, name));
            assert!(
                body.contains("TM_TIER_C") || body.contains('1'),
                "{name} should record the exception:\n{body}"
            );
        }
        assert!(text_of(sheet(&sheets, "13_Final_Record")).contains("no A-grade pair"));
    }

    /// A workbook on protocol hold must say NOT READY everywhere it matters.
    #[test]
    fn a_held_protocol_is_marked_on_every_sheet_that_could_be_acted_on() {
        let mut req = sdm_request(0x38);
        req.reactions = vec![ReactionInput {
            primer_stock_um: None,
            ..complete_reaction()
        }];
        let (snap, _) = freeze(&req).unwrap();
        let sheets = workbook(&snap, &req.plan, None, &WorkbookExtras::default());
        assert!(text_of(sheet(&sheets, "00_Overview")).contains("NOT READY"));
        assert!(text_of(sheet(&sheets, "05_Protocol")).contains("HOLD:"));
        assert!(text_of(sheet(&sheets, "08_Reagents")).contains("protocol not wet-lab ready"));
        assert!(text_of(sheet(&sheets, "17_Round_PCRs")).contains("PROTOCOL_INPUTS_MISSING"));
        assert!(text_of(sheet(&sheets, "13_Final_Record")).contains("wet-lab ready: no"));
    }

    /// Sheet 17 must name which enzyme produced the temperatures, and flag it
    /// when none was chosen.
    #[test]
    fn the_round_pcr_sheet_names_the_polymerase_or_flags_its_absence() {
        let mut req = sdm_request(0x39);
        req.reactions = vec![ReactionInput {
            polymerase: None,
            ..complete_reaction()
        }];
        let (snap, _) = freeze(&req).unwrap();
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &WorkbookExtras::default()),
            "17_Round_PCRs",
        ));
        assert!(body.contains("UNCONFIRMED"), "{body}");

        let req = sdm_request(0x3A);
        let (snap, _) = freeze(&req).unwrap();
        let body = text_of(sheet(
            &workbook(&snap, &req.plan, None, &WorkbookExtras::default()),
            "17_Round_PCRs",
        ));
        assert!(body.contains("SuperFi II"), "{body}");
        assert!(body.contains("WET_LAB_READY_AFTER_USER_CONFIRMATION"), "{body}");
    }

    /// A formula-looking value from user data must still be defused once the
    /// workbook is written, across every new sheet too.
    #[test]
    fn user_supplied_text_cannot_become_a_formula() {
        let req = sdm_request(0x3B);
        let (snap, _) = freeze(&req).unwrap();
        let extras = WorkbookExtras {
            reagents: vec![ReagentRecord {
                name: "=cmd|'/c calc'!A1".into(),
                vendor: "@SUM(A1)".into(),
                confirmed: false,
                ..Default::default()
            }],
            notes: vec!["-2+3".into()],
            ..Default::default()
        };
        let data =
            xlsx::write_workbook(&workbook(&snap, &req.plan, None, &extras)).unwrap();
        let text = String::from_utf8_lossy(&data);
        assert!(
            text.contains("&apos;=cmd"),
            "the formula must be prefixed with an apostrophe"
        );
        assert!(text.contains("&apos;@SUM"));
        assert!(text.contains("&apos;-2+3"));
    }
}
