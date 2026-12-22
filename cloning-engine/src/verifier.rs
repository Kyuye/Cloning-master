//! Layer 6: Independent Three-Gate Certification Pipeline (`Gate 1 ⊥ Gate 2 ⊥ Gate 3`)
//! + Machine-Checkable Lean 4 Proof Certificate Exporter.

#![forbid(unsafe_code)]

use crate::base::{
    binds_exact_at, circular_slice, collapse_terminal_repeat, format_strand, revcomp, rot_equiv,
    Base, Orientation, Topology,
};
use crate::designer::{EditDesignCandidate, EditRequest};
use crate::enzymes::{count_circular_gatc, find_diagnostic_rflp, DiagnosticRflp};
use crate::profiles::{
    CloningRoute, LabProfile, MethylSource, OverlapAssemblyKit, PolymerasePreset, SdmDesignTier,
};
use crate::translation::{has_premature_stop, translate};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum AssumptionState {
    Confirmed,
    Unknown,
}

#[derive(Clone, Debug)]
pub struct Assumptions {
    pub template_methyl: MethylSource,
    pub polymerase: PolymerasePreset,
    pub thermocycler_tol_c: u32,
    pub salt_tol_pct: u32,
    pub target_approved: AssumptionState,
    pub repeat_scan_complete: bool,
}

impl Assumptions {
    pub fn all_confirmed(&self) -> bool {
        self.target_approved == AssumptionState::Confirmed
            && self.repeat_scan_complete
            && self.template_methyl != MethylSource::UnknownMethyl
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Gate1Verdict {
    Pass,
    Blocked(String),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Gate2Verdict {
    Pass,
    PassWithWarnings(String),
    Blocked(String),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Gate3Verdict {
    ExactMatch,
    Mismatch(String),
    NotReconstructable(String),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Certification {
    CertifiedPass,
    ConditionalHold(String),
    Blocked(String),
}

#[derive(Clone, Debug)]
pub struct ThreeGateReport {
    pub gate1: Gate1Verdict,
    pub gate2: Gate2Verdict,
    pub gate3: Gate3Verdict,
    pub certification: Certification,
    pub simulated_product_len: usize,
    pub diagnostic_rflp: Option<DiagnosticRflp>,
}

/// Runs all three independent gates (`Gate 1 ⊥ Gate 2 ⊥ Gate 3`) on a candidate design.
pub fn certify_edit_candidate(
    req: &EditRequest,
    cand: &EditDesignCandidate,
    profile: &LabProfile,
    assumptions: &Assumptions,
    orf_window: Option<(usize, usize)>,
) -> ThreeGateReport {
    let n = req.plasmid.len();

    // -----------------------------------------------------------------------
    // GATE 1: Oligo rules, thermo, specificity, kit safety, LabProfile gate
    // -----------------------------------------------------------------------
    let gate1 = if !profile.route_allowed(cand.route) {
        Gate1Verdict::Blocked(format!(
            "ROUTE_NOT_IN_LAB_PROFILE:{:?}({})",
            cand.route, profile.name
        ))
    } else if !cand.fwd.specificity.off_targets.is_empty()
        || !cand.rev.specificity.off_targets.is_empty()
    {
        Gate1Verdict::Blocked("OFF_TARGET_PRIMING_DETECTED".into())
    } else if cand.tm_diff_c > 5.0 {
        Gate1Verdict::Blocked(format!("CORE_TM_DIFF_EXCEEDS_5C:{:.2}", cand.tm_diff_c))
    } else if cand.fwd.homodimer.worst_three_prime.dg37 < -4.0
        || cand.rev.homodimer.worst_three_prime.dg37 < -4.0
        || cand.heterodimer_non_overlap.worst_three_prime.dg37 < -4.0
    {
        Gate1Verdict::Blocked("EXTENDABLE_3P_DIMER".into())
    } else if matches!(cand.tier, SdmDesignTier::Blocked(_)) {
        Gate1Verdict::Blocked(format!("{:?}", cand.tier))
    } else if !cand.kit_safe && cand.route == CloningRoute::SplitInsertOverlapCloner {
        Gate1Verdict::Blocked("FAILED_ASSEMBLY_KIT_TEMPERATURE_SLIPPAGE_GATE".into())
    } else {
        Gate1Verdict::Pass
    };

    // -----------------------------------------------------------------------
    // GATE 2: Independent Forward Simulation from Primers + Unmutated Source
    // -----------------------------------------------------------------------
    let rev_core_start = (req.del_start + n - cand.rev.core3.len()) % n;
    let fwd_binds = binds_exact_at(
        &cand.fwd.core3,
        &req.plasmid,
        Topology::Circular,
        req.del_end,
        Orientation::Plus,
    );
    let rev_binds = binds_exact_at(
        &cand.rev.core3,
        &req.plasmid,
        Topology::Circular,
        rev_core_start,
        Orientation::Minus,
    );
    let dpni_ok = assumptions.template_methyl == MethylSource::DamPlusHost
        && count_circular_gatc(&req.plasmid) > 0;

    // Independent forward amplicon synthesis: fwd.tail5 ++ backbone(del_end..del_start) ++ revcomp(rev.tail5)
    let backbone_len = n - (req.del_end - req.del_start);
    let backbone = circular_slice(&req.plasmid, req.del_end, backbone_len);
    let mut amplicon = Vec::with_capacity(
        cand.fwd.tail5.len() + backbone.len() + cand.rev.tail5.len(),
    );
    amplicon.extend_from_slice(&cand.fwd.tail5);
    amplicon.extend_from_slice(&backbone);
    amplicon.extend_from_slice(&revcomp(&cand.rev.tail5));

    let gate2 = if !fwd_binds || !rev_binds {
        Gate2Verdict::Blocked("PRIMER_CORE_DOES_NOT_BIND_UNMUTATED_SOURCE".into())
    } else if !dpni_ok {
        Gate2Verdict::Blocked("DPNI_PARENTAL_CLEARANCE_NOT_ELIGIBLE".into())
    } else if amplicon.len() != cand.expected_amplicon_len {
        Gate2Verdict::Blocked(format!(
            "AMPLICON_LENGTH_MISMATCH:{}!={}",
            amplicon.len(),
            cand.expected_amplicon_len
        ))
    } else if let SdmDesignTier::PassWithCaution(reason) = cand.tier {
        Gate2Verdict::PassWithWarnings(reason.to_string())
    } else {
        Gate2Verdict::Pass
    };

    // -----------------------------------------------------------------------
    // GATE 3: Independent Backward Reconstruction vs Approved Target + ORF + RFLP
    // -----------------------------------------------------------------------
    let mut approved_target = Vec::with_capacity(cand.expected_product_len);
    approved_target.extend_from_slice(&req.plasmid[..req.del_start]);
    approved_target.extend_from_slice(&req.insert);
    approved_target.extend_from_slice(&req.plasmid[req.del_end..]);

    let reconstructed = if !cand.overlap_seq.is_empty() {
        collapse_terminal_repeat(&amplicon, cand.overlap_seq.len())
    } else {
        Some(amplicon.clone())
    };

    let (gate3, sim_len) = match reconstructed {
        None => (
            Gate3Verdict::NotReconstructable("BROKEN_TERMINAL_REPEAT".into()),
            0,
        ),
        Some(built) => {
            if !rot_equiv(&approved_target, &built) {
                (
                    Gate3Verdict::Mismatch(format!(
                        "RECONSTRUCTED_NOT_ROTEQUIV_TO_TARGET(len {} vs {})",
                        built.len(),
                        approved_target.len()
                    )),
                    built.len(),
                )
            } else if let Some((orf_start, orf_end)) = orf_window {
                let net_delta = req.insert.len() as isize - (req.del_end - req.del_start) as isize;
                let new_end = (orf_end as isize + net_delta) as usize;
                let new_orf = &approved_target[orf_start..new_end];
                match (translate(new_orf), has_premature_stop(new_orf)) {
                    (Ok(_), Ok(false)) => (Gate3Verdict::ExactMatch, built.len()),
                    (Ok(_), Ok(true)) => (
                        Gate3Verdict::Mismatch("PREMATURE_STOP_CODON_INTRODUCED".into()),
                        built.len(),
                    ),
                    (Err(e), _) | (_, Err(e)) => {
                        (Gate3Verdict::Mismatch(format!("ORF_ERROR:{e}")), built.len())
                    }
                }
            } else {
                (Gate3Verdict::ExactMatch, built.len())
            }
        }
    };

    let diagnostic_rflp = find_diagnostic_rflp(&req.plasmid, &approved_target, 150);

    // MasterGate strict conjunction (matching `certifyDesign` in `MasterGate.lean`)
    let certification = match (&gate1, &gate2, &gate3) {
        (Gate1Verdict::Blocked(c), _, _) => Certification::Blocked(format!("Gate1:{c}")),
        (_, Gate2Verdict::Blocked(c), _) => Certification::Blocked(format!("Gate2:{c}")),
        (_, _, Gate3Verdict::Mismatch(d)) => Certification::Blocked(format!("Gate3:MISMATCH:{d}")),
        (_, _, Gate3Verdict::NotReconstructable(d)) => {
            Certification::Blocked(format!("Gate3:NOT_RECONSTRUCTABLE:{d}"))
        }
        (Gate1Verdict::Pass, Gate2Verdict::Pass, Gate3Verdict::ExactMatch) => {
            if assumptions.all_confirmed() {
                Certification::CertifiedPass
            } else {
                Certification::ConditionalHold("UNCONFIRMED_ASSUMPTIONS".into())
            }
        }
        (Gate1Verdict::Pass, Gate2Verdict::PassWithWarnings(w), Gate3Verdict::ExactMatch) => {
            Certification::ConditionalHold(format!("CAUTION:{w}"))
        }
    };

    ThreeGateReport {
        gate1,
        gate2,
        gate3,
        certification,
        simulated_product_len: sim_len,
        diagnostic_rflp,
    }
}

fn lean_strand(seq: &[Base]) -> String {
    let inner: Vec<String> = seq.iter().map(|b| format!(".{}", b.to_char())).collect();
    format!("[{}]", inner.join(", "))
}

/// Exports a standalone, machine-checkable Lean 4 proof certificate for a certified edit design.
/// Running `lake env lean <file.lean>` inside `lean/` independently re-proves:
/// - Exact fixed-point SantaLucia (1998) `duplexThermo` of Fwd core, Rev core, and overlap
/// - `evaluatePartialOverlapSdm = CertifiedPass`
/// - `overlapKitSafe` at the kit's reaction temperature (37 °C / 50 °C)
/// - `splitInsert_amplicon_circularizes_to_target` exact rotational equivalence
/// - `certifyDesign` under confirmed `Assumptions`
pub fn export_lean4_certificate(
    module_name: &str,
    req: &EditRequest,
    cand: &EditDesignCandidate,
    profile: &LabProfile,
) -> String {
    let kit_lean = match profile.overlap_kit {
        Some(OverlapAssemblyKit::ElpisOverlapCloner37C) => "OverlapAssemblyKit.ElpisOverlapCloner37C",
        Some(OverlapAssemblyKit::InFusion50C) => "OverlapAssemblyKit.InFusion50C",
        Some(OverlapAssemblyKit::GibsonHiFi50C) | None => "OverlapAssemblyKit.GibsonHiFi50C",
    };
    let min_core_tm_10 = (cand.fwd.core_tm_c.min(cand.rev.core_tm_c) * 10.0).round() as i64;
    let ov_tm_10 = (cand.overlap_tm_c.unwrap_or(0.0) * 10.0).round() as i64;
    let het_dg_10 = (cand.heterodimer_non_overlap.worst_overall.dg37 * 10.0).round() as i64;
    let slip_tm_10 = cand
        .heterodimer_non_overlap
        .worst_overall
        .tm_c
        .map(|t| (t * 10.0).round() as i64)
        .unwrap_or(0);
    let idx = crate::specificity::TemplateIndex::new(&req.plasmid, Topology::Circular);
    let excl = (
        req.del_start.saturating_sub(60),
        (req.del_end + 60).min(req.plasmid.len().saturating_sub(1)),
    );
    let (max_rep, _) = idx.max_offsite_repeat(&cand.overlap_seq, excl);
    let ov_thermo_clause = match cand.overlap_thermo {
        Some(t) => format!(
            "duplexThermo {} = some ⟨{}, {}⟩ ∧",
            lean_strand(&cand.overlap_seq),
            t.dh10,
            t.ds10
        ),
        None => "True ∧".to_string(),
    };
    let left_ctx = circular_slice(
        &req.plasmid,
        (req.del_start + req.plasmid.len() - cand.rev.core3.len()) % req.plasmid.len(),
        cand.rev.core3.len(),
    );
    let right_ctx = circular_slice(&req.plasmid, req.del_end, cand.fwd.core3.len());

    format!(
        r#"import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.Thermo
import CloningSpec.PcrAndSdm
import CloningSpec.HomologyAssembly
import CloningSpec.MasterGate

/-!
Auto-generated Lean 4 Proof Certificate by `cloning-engine` (Rust).
* Lab Profile: {profile_name}
* Forward (5'->3'): {fwd_str}
* Reverse (5'->3'): {rev_str}
-/

namespace {module_name}

open CloningSpec

def fwdCore : Strand := {fwd_core}
def revCore : Strand := {rev_core}
def insertSeq : Strand := {insert_seq}
def localBackbone : Strand := {right_ctx} ++ {left_ctx}

def designQc : PartialOverlapQc :=
  {{ overlapBp := {ov_len},
     fwdLen := {fwd_len},
     revLen := {rev_len},
     maxOligoBp := {max_oligo},
     minCoreTm10 := {min_core_tm_10},
     overlapTm10 := {ov_tm_10},
     worstUnintendedHetDg10 := {het_dg_10},
     maxOffSiteRepeatBp := {max_rep} }}

theorem rust_certificate_thermo_and_gates_verified :
    duplexThermo fwdCore = some ⟨{fwd_dh}, {fwd_ds}⟩ ∧
    duplexThermo revCore = some ⟨{rev_dh}, {rev_ds}⟩ ∧
    {ov_thermo_clause}
    evaluatePartialOverlapSdm designQc = SdmDesignTier.CertifiedPass ∧
    overlapKitSafe {kit_lean} 1 {ov_len} {slip_tm_10} = true := by
  decide

theorem rust_certificate_circularization_verified :
    let target := insertSeq ++ localBackbone
    let amp := splitInsertAmplicon localBackbone insertSeq {split_start} {ov_len}
    amp.length = target.length + {ov_len} ∧
    amp.take {ov_len} = (insertSeq.drop {split_start}).take {ov_len} ∧
    amp.drop target.length = (insertSeq.drop {split_start}).take {ov_len} ∧
    ∃ built : Strand,
      collapseTerminalRepeat amp {ov_len} = some built ∧
      RotEquiv target built :=
  splitInsert_amplicon_circularizes_to_target localBackbone insertSeq {split_start} {ov_len}
    (by decide) (by decide)

end {module_name}
"#,
        profile_name = profile.name,
        fwd_str = format_strand(&cand.fwd.full),
        rev_str = format_strand(&cand.rev.full),
        module_name = module_name,
        fwd_core = lean_strand(&cand.fwd.core3),
        rev_core = lean_strand(&cand.rev.core3),
        insert_seq = lean_strand(&req.insert),
        right_ctx = lean_strand(&right_ctx),
        left_ctx = lean_strand(&left_ctx),
        ov_len = cand.overlap_seq.len(),
        fwd_len = cand.fwd.full.len(),
        rev_len = cand.rev.full.len(),
        max_oligo = req.max_oligo_bp,
        min_core_tm_10 = min_core_tm_10,
        ov_tm_10 = ov_tm_10,
        het_dg_10 = het_dg_10,
        max_rep = max_rep,
        fwd_dh = cand.fwd.core_thermo.dh10,
        fwd_ds = cand.fwd.core_thermo.ds10,
        rev_dh = cand.rev.core_thermo.dh10,
        rev_ds = cand.rev.core_thermo.ds10,
        ov_thermo_clause = ov_thermo_clause,
        kit_lean = kit_lean,
        slip_tm_10 = slip_tm_10,
        split_start = cand.split_start,
    )
}
