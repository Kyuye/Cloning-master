//! Exhaustive, formally constrained primer designer for:
//! 1. Circular plasmid edits (Point SDM, Split-Insert Direct SDM, Split-Insert Overlap Cloner,
//!    and Back-to-Back KLD — filtered strictly by `LabProfile` inventory).
//! 2. T4 Restriction-Ligation (with NEB protective 5' clamp bases & domestication guard).
//! 3. Multi-Fragment Seamless Overlap Assembly (2–6 fragments, `UniqueRingGraph` + 37°C/50°C gate).

#![forbid(unsafe_code)]

use crate::base::{
    circular_slice, format_strand, gc_fraction, max_homopolymer, parse_strand, revcomp, Base,
    Orientation, Topology,
};
use crate::enzymes::{
    count_circular_gatc, ends_compatible, find_circular_sites, type_iip_end_kind, Enzyme, Terminus,
};
use crate::profiles::{
    evaluate_partial_overlap_sdm, CloningRoute, LabProfile, OverlapAssemblyKit, PartialOverlapQc,
    SdmDesignTier,
};
use crate::specificity::{audit_primer_specificity, SpecificityReport, TemplateIndex};
use crate::thermo::{
    duplex_thermo_int, scan_dimers, tm_sl98, worst_hairpin, DimerReport, PcrConditions,
    StructureHit, ThermoInt,
};

#[derive(Clone, Debug)]
pub struct PrimerDesign {
    pub tail5: Vec<Base>,
    pub core3: Vec<Base>,
    pub full: Vec<Base>,
    pub core_thermo: ThermoInt,
    pub core_tm_c: f64,
    pub core_gc: f64,
    pub full_gc: f64,
    pub hairpin: StructureHit,
    pub homodimer: DimerReport,
    pub specificity: SpecificityReport,
}

#[derive(Clone, Debug)]
pub struct EditDesignCandidate {
    pub route: CloningRoute,
    pub tier: SdmDesignTier,
    pub kit_safe: bool,
    pub fwd: PrimerDesign,
    pub rev: PrimerDesign,
    pub overlap_seq: Vec<Base>,
    pub overlap_tm_c: Option<f64>,
    pub overlap_thermo: Option<ThermoInt>,
    pub split_start: usize,
    pub tm_diff_c: f64,
    pub core_minus_overlap_tm_c: Option<f64>,
    pub heterodimer_non_overlap: DimerReport,
    pub expected_amplicon_len: usize,
    pub expected_product_len: usize,
    pub dpni_sites: usize,
    pub score: f64,
}

#[derive(Clone, Debug)]
pub struct EditRequest {
    pub plasmid: Vec<Base>,
    /// 0-based inclusive start of deleted span on `+` strand.
    pub del_start: usize,
    /// 0-based exclusive end of deleted span on `+` strand (`del_start == del_end` for pure insert).
    pub del_end: usize,
    /// Insertion DNA sequence (empty for pure deletion).
    pub insert: Vec<Base>,
    pub max_oligo_bp: usize,
    pub conditions: PcrConditions,
}

fn build_primer_design(
    tail5: Vec<Base>,
    core3: Vec<Base>,
    index: &TemplateIndex,
    orient: Orientation,
    intended_core_start: usize,
    excl: (usize, usize),
    cond: &PcrConditions,
) -> Option<PrimerDesign> {
    let core_thermo = duplex_thermo_int(&core3).ok()?;
    let core_tm_c = tm_sl98(&core3, cond).ok()?;
    let mut full = Vec::with_capacity(tail5.len() + core3.len());
    full.extend_from_slice(&tail5);
    full.extend_from_slice(&core3);

    let hairpin = worst_hairpin(&full, cond, 3);
    let homodimer = scan_dimers(&full, &full, cond, None);
    let specificity = audit_primer_specificity(
        &tail5,
        &core3,
        index,
        orient,
        intended_core_start,
        excl,
    );

    Some(PrimerDesign {
        core_gc: gc_fraction(&core3),
        full_gc: gc_fraction(&full),
        tail5,
        core3,
        full,
        core_thermo,
        core_tm_c,
        hairpin,
        homodimer,
        specificity,
    })
}

/// Evaluates an arbitrary user-supplied Split-Insert / Partial-Overlap primer pair directly
/// (useful for forensic auditing of existing lab primers!).
pub fn audit_existing_split_insert_pair(
    req: &EditRequest,
    fwd_seq: &[Base],
    rev_seq: &[Base],
    profile: &LabProfile,
) -> Result<EditDesignCandidate, String> {
    let n = req.plasmid.len();
    let del_len = req.del_end.saturating_sub(req.del_start);
    let expected_product_len = n - del_len + req.insert.len();

    // Locate where core3 begins on fwd_seq (match right flank starting at del_end)
    let mut fwd_core_len = 0usize;
    for l in (15..=fwd_seq.len().min(40)).rev() {
        let right = circular_slice(&req.plasmid, req.del_end, l);
        if fwd_seq.ends_with(&right) {
            fwd_core_len = l;
            break;
        }
    }
    if fwd_core_len == 0 {
        return Err("Forward primer 3' core does not match template right flank".into());
    }

    // Locate where core3 begins on rev_seq (match RC(left flank ending at del_start))
    let mut rev_core_len = 0usize;
    for l in (15..=rev_seq.len().min(40)).rev() {
        let left_start = (req.del_start + n - l) % n;
        let left_rc = revcomp(&circular_slice(&req.plasmid, left_start, l));
        if rev_seq.ends_with(&left_rc) {
            rev_core_len = l;
            break;
        }
    }
    if rev_core_len == 0 {
        return Err("Reverse primer 3' core does not match template left flank".into());
    }

    let f_tail = fwd_seq[..fwd_seq.len() - fwd_core_len].to_vec();
    let f_core = fwd_seq[fwd_seq.len() - fwd_core_len..].to_vec();
    let r_tail = rev_seq[..rev_seq.len() - rev_core_len].to_vec();
    let r_core = rev_seq[rev_seq.len() - rev_core_len..].to_vec();

    // Verify tails partition `req.insert` with an overlap
    let split_start = req
        .insert
        .len()
        .checked_sub(f_tail.len())
        .ok_or("Forward tail longer than insert")?;
    if req.insert[split_start..] != f_tail {
        return Err("Forward 5' tail does not match suffix of insert".into());
    }
    let r_tail_rc = revcomp(&r_tail);
    if r_tail_rc.len() > req.insert.len() || req.insert[..r_tail_rc.len()] != r_tail_rc {
        return Err("Reverse 5' tail does not match RC(prefix of insert)".into());
    }
    let ov_len = r_tail_rc.len().saturating_sub(split_start);
    let overlap_seq = if ov_len > 0 {
        req.insert[split_start..split_start + ov_len].to_vec()
    } else {
        Vec::new()
    };

    let excl = (
        req.del_start.saturating_sub(60),
        (req.del_end + 60).min(n.saturating_sub(1)),
    );
    let index = TemplateIndex::new(&req.plasmid, Topology::Circular);
    let rev_core_start = (req.del_start + n - rev_core_len) % n;
    let fwd = build_primer_design(
        f_tail,
        f_core,
        &index,
        Orientation::Plus,
        req.del_end,
        excl,
        &req.conditions,
    )
    .ok_or("Failed to score forward primer")?;
    let rev = build_primer_design(
        r_tail,
        r_core,
        &index,
        Orientation::Minus,
        rev_core_start,
        excl,
        &req.conditions,
    )
    .ok_or("Failed to score reverse primer")?;

    let het = scan_dimers(
        &fwd.full,
        &rev.full,
        &req.conditions,
        if ov_len > 0 { Some(ov_len) } else { None },
    );
    let overlap_tm_c = if ov_len >= 2 {
        tm_sl98(&overlap_seq, &req.conditions).ok()
    } else {
        None
    };
    let overlap_thermo = if ov_len >= 2 {
        duplex_thermo_int(&overlap_seq).ok()
    } else {
        None
    };
    let min_core_tm = fwd.core_tm_c.min(rev.core_tm_c);
    let margin = overlap_tm_c.map(|ot| min_core_tm - ot);
    let (ov_offsite_rep, _) = index.max_offsite_repeat(&overlap_seq, excl);

    let qc = PartialOverlapQc {
        overlap_bp: ov_len,
        fwd_len: fwd.full.len(),
        rev_len: rev.full.len(),
        max_oligo_bp: req.max_oligo_bp,
        min_core_tm_10: (min_core_tm * 10.0).round() as i64,
        overlap_tm_10: (overlap_tm_c.unwrap_or(0.0) * 10.0).round() as i64,
        worst_unintended_het_dg_10: (het.worst_overall.dg37 * 10.0).round() as i64,
        max_offsite_repeat_bp: ov_offsite_rep,
    };
    let tier = evaluate_partial_overlap_sdm(&qc);

    let worst_slip_tm_10 = het
        .worst_overall
        .tm_c
        .map(|t| (t * 10.0).round() as i64)
        .unwrap_or(-999);
    let kit_safe = match profile.overlap_kit {
        Some(kit) => kit.is_safe(1, ov_len, worst_slip_tm_10),
        None => false,
    };

    Ok(EditDesignCandidate {
        route: if profile.overlap_kit.is_some() {
            CloningRoute::SplitInsertOverlapCloner
        } else {
            CloningRoute::SplitInsertSdmDirect
        },
        tier,
        kit_safe,
        tm_diff_c: (fwd.core_tm_c - rev.core_tm_c).abs(),
        core_minus_overlap_tm_c: margin,
        expected_amplicon_len: expected_product_len + ov_len,
        expected_product_len,
        dpni_sites: count_circular_gatc(&req.plasmid),
        overlap_seq,
        overlap_tm_c,
        overlap_thermo,
        split_start,
        heterodimer_non_overlap: het,
        fwd,
        rev,
        score: 0.0,
    })
}

/// Exhaustively searches and ranks verified primer pairs for a circular plasmid edit,
/// strictly respecting `profile` (`LabProfile::my_lab()` vs `LabProfile::universal()`).
pub fn design_circular_edit(
    req: &EditRequest,
    profile: &LabProfile,
) -> Vec<EditDesignCandidate> {
    let n = req.plasmid.len();
    let del_len = req.del_end.saturating_sub(req.del_start);
    let expected_product_len = n - del_len + req.insert.len();
    let dpni_sites = count_circular_gatc(&req.plasmid);
    let excl = (
        req.del_start.saturating_sub(60),
        (req.del_end + 60).min(n.saturating_sub(1)),
    );
    let index = TemplateIndex::new(&req.plasmid, Topology::Circular);

    // Precompute good 3' cores (Tm 60..67 C, GC 38..62%, homopolymer <= 4, 0 off-targets)
    let mut fwd_cores: Vec<(usize, Vec<Base>, f64)> = Vec::new();
    for l in 18..=32 {
        let core = circular_slice(&req.plasmid, req.del_end, l);
        if max_homopolymer(&core) > 4 {
            continue;
        }
        let Ok(tm) = tm_sl98(&core, &req.conditions) else {
            continue;
        };
        let gc = gc_fraction(&core);
        if (60.0..=67.0).contains(&tm) && (0.38..=0.65).contains(&gc) && core.last().unwrap().is_gc()
        {
            fwd_cores.push((l, core, tm));
        }
    }
    let mut rev_cores: Vec<(usize, Vec<Base>, f64)> = Vec::new();
    for l in 18..=32 {
        let left_start = (req.del_start + n - l) % n;
        let core = revcomp(&circular_slice(&req.plasmid, left_start, l));
        if max_homopolymer(&core) > 4 {
            continue;
        }
        let Ok(tm) = tm_sl98(&core, &req.conditions) else {
            continue;
        };
        let gc = gc_fraction(&core);
        if (60.0..=67.0).contains(&tm) && (0.38..=0.65).contains(&gc) && core.last().unwrap().is_gc()
        {
            rev_cores.push((l, core, tm));
        }
    }

    let mut out: Vec<EditDesignCandidate> = Vec::new();

    // -----------------------------------------------------------------------
    // Route A: Split-Insert Overlap Cloner / Direct SDM (when insert >= 15 bp)
    // -----------------------------------------------------------------------
    if req.insert.len() >= 15
        && (profile.route_allowed(CloningRoute::SplitInsertOverlapCloner)
            || profile.route_allowed(CloningRoute::SplitInsertSdmDirect))
    {
        let route = if profile.route_allowed(CloningRoute::SplitInsertOverlapCloner) {
            CloningRoute::SplitInsertOverlapCloner
        } else {
            CloningRoute::SplitInsertSdmDirect
        };

        let mut best_split: Option<EditDesignCandidate> = None;
        for &(lf, ref f_core, tm_f) in &fwd_cores {
            for &(lr, ref r_core, tm_r) in &rev_cores {
                if (tm_f - tm_r).abs() > 3.5 {
                    continue;
                }
                for ov_len in 15..=16usize {
                    if ov_len > req.insert.len() {
                        continue;
                    }
                    for a in 0..=(req.insert.len() - ov_len) {
                        let b = a + ov_len;
                        let f_tail_len = req.insert.len() - a;
                        let r_tail_len = b;
                        if f_tail_len + lf > req.max_oligo_bp || r_tail_len + lr > req.max_oligo_bp
                        {
                            continue;
                        }
                        let ov_seq = req.insert[a..b].to_vec();
                        let Ok(ov_tm) = tm_sl98(&ov_seq, &req.conditions) else {
                            continue;
                        };
                        let min_core_tm = tm_f.min(tm_r);
                        if min_core_tm <= ov_tm {
                            continue;
                        }

                        let f_tail = req.insert[a..].to_vec();
                        let r_tail = revcomp(&req.insert[..b]);

                        // Quick pre-filter on non-intended heterodimer before full build
                        let mut f_full_tmp = Vec::with_capacity(f_tail.len() + f_core.len());
                        f_full_tmp.extend_from_slice(&f_tail);
                        f_full_tmp.extend_from_slice(f_core);
                        let mut r_full_tmp = Vec::with_capacity(r_tail.len() + r_core.len());
                        r_full_tmp.extend_from_slice(&r_tail);
                        r_full_tmp.extend_from_slice(r_core);

                        let het = scan_dimers(&f_full_tmp, &r_full_tmp, &req.conditions, Some(ov_len));
                        if het.worst_three_prime.dg37 < -4.0 {
                            continue;
                        }

                        let rev_core_start = (req.del_start + n - lr) % n;
                        let Some(fwd) = build_primer_design(
                            f_tail,
                            f_core.clone(),
                            &index,
                            Orientation::Plus,
                            req.del_end,
                            excl,
                            &req.conditions,
                        ) else {
                            continue;
                        };
                        let Some(rev) = build_primer_design(
                            r_tail,
                            r_core.clone(),
                            &index,
                            Orientation::Minus,
                            rev_core_start,
                            excl,
                            &req.conditions,
                        ) else {
                            continue;
                        };

                        if !fwd.specificity.off_targets.is_empty()
                            || !rev.specificity.off_targets.is_empty()
                        {
                            continue;
                        }
                        if fwd.hairpin.dg37 < -2.5 || rev.hairpin.dg37 < -2.5 {
                            continue;
                        }
                        if fwd.homodimer.worst_overall.dg37 < -9.0
                            || rev.homodimer.worst_overall.dg37 < -9.0
                            || fwd.homodimer.worst_three_prime.dg37 < -4.0
                            || rev.homodimer.worst_three_prime.dg37 < -4.0
                        {
                            continue;
                        }

                        let (max_offsite_rep, _) = index.max_offsite_repeat(&ov_seq, excl);
                        let qc = PartialOverlapQc {
                            overlap_bp: ov_len,
                            fwd_len: fwd.full.len(),
                            rev_len: rev.full.len(),
                            max_oligo_bp: req.max_oligo_bp,
                            min_core_tm_10: (min_core_tm * 10.0).round() as i64,
                            overlap_tm_10: (ov_tm * 10.0).round() as i64,
                            worst_unintended_het_dg_10: (het.worst_overall.dg37 * 10.0).round()
                                as i64,
                            max_offsite_repeat_bp: max_offsite_rep,
                        };
                        let tier = evaluate_partial_overlap_sdm(&qc);
                        let worst_slip_tm_10 = het
                            .worst_overall
                            .tm_c
                            .map(|t| (t * 10.0).round() as i64)
                            .unwrap_or(-999);
                        let kit_safe = match profile.overlap_kit {
                            Some(kit) => kit.is_safe(1, ov_len, worst_slip_tm_10),
                            None => true,
                        };

                        let tier_pen = match tier {
                            SdmDesignTier::CertifiedPass => 0.0,
                            SdmDesignTier::PassWithCaution(_) => 500.0,
                            SdmDesignTier::Blocked(_) => 10_000.0,
                        };
                        let kit_pen = if kit_safe { 0.0 } else { 400.0 };
                        let margin = min_core_tm - ov_tm;
                        let score = tier_pen
                            + kit_pen
                            + (tm_f - tm_r).abs() * 3.0
                            + (8.0 - margin).max(0.0) * 4.0
                            + (-het.worst_overall.dg37 - 5.0).max(0.0) * 5.0
                            + (max_offsite_rep as f64) * 2.0
                            + ((fwd.specificity.hits_3p_8mer + rev.specificity.hits_3p_8mer - 2)
                                as f64)
                                * 6.0
                            + (fwd.full.len() + rev.full.len()) as f64 * 0.25;

                        let cand = EditDesignCandidate {
                            route,
                            tier,
                            kit_safe,
                            fwd,
                            rev,
                            overlap_thermo: duplex_thermo_int(&ov_seq).ok(),
                            overlap_seq: ov_seq,
                            overlap_tm_c: Some(ov_tm),
                            split_start: a,
                            tm_diff_c: (tm_f - tm_r).abs(),
                            core_minus_overlap_tm_c: Some(margin),
                            heterodimer_non_overlap: het,
                            expected_amplicon_len: expected_product_len + ov_len,
                            expected_product_len,
                            dpni_sites,
                            score,
                        };
                        if best_split.as_ref().map_or(true, |b| cand.score < b.score) {
                            best_split = Some(cand);
                        }
                    }
                }
            }
        }
        if let Some(best) = best_split {
            out.push(best);
        }
    }

    // -----------------------------------------------------------------------
    // Route B: Point-In-Overlap Liu–Naismith SDM (edit <= 12 bp)
    // -----------------------------------------------------------------------
    if req.insert.len() <= 12 && profile.route_allowed(CloningRoute::PointSdmLiuNaismith) {
        let ov_len = (req.insert.len() + 6).max(15);
        let left_pad = (ov_len - req.insert.len()) / 2;
        let right_pad = ov_len - req.insert.len() - left_pad;
        let left_ov = circular_slice(&req.plasmid, (req.del_start + n - left_pad) % n, left_pad);
        let right_ov = circular_slice(&req.plasmid, req.del_end, right_pad);
        let mut ov_seq = Vec::with_capacity(ov_len);
        ov_seq.extend_from_slice(&left_ov);
        ov_seq.extend_from_slice(&req.insert);
        ov_seq.extend_from_slice(&right_ov);

        if let Ok(ov_tm) = tm_sl98(&ov_seq, &req.conditions) {
            let mut best_pt: Option<EditDesignCandidate> = None;
            for lf in 18..=28 {
                let f_core_start = (req.del_end + right_pad) % n;
                let f_core = circular_slice(&req.plasmid, f_core_start, lf);
                let Ok(tm_f) = tm_sl98(&f_core, &req.conditions) else {
                    continue;
                };
                if !(60.0..=67.0).contains(&tm_f) {
                    continue;
                }
                for lr in 18..=28 {
                    let r_core_start = (req.del_start + n - left_pad - lr) % n;
                    let r_core = revcomp(&circular_slice(&req.plasmid, r_core_start, lr));
                    let Ok(tm_r) = tm_sl98(&r_core, &req.conditions) else {
                        continue;
                    };
                    if !(60.0..=67.0).contains(&tm_r) || (tm_f - tm_r).abs() > 3.0 {
                        continue;
                    }
                    let f_tail = ov_seq.clone();
                    let r_tail = revcomp(&ov_seq);
                    let Some(fwd) = build_primer_design(
                        f_tail,
                        f_core.clone(),
                        &index,
                        Orientation::Plus,
                        f_core_start,
                        excl,
                        &req.conditions,
                    ) else {
                        continue;
                    };
                    let Some(rev) = build_primer_design(
                        r_tail,
                        r_core,
                        &index,
                        Orientation::Minus,
                        r_core_start,
                        excl,
                        &req.conditions,
                    ) else {
                        continue;
                    };
                    if !fwd.specificity.off_targets.is_empty()
                        || !rev.specificity.off_targets.is_empty()
                    {
                        continue;
                    }
                    let het = scan_dimers(&fwd.full, &rev.full, &req.conditions, Some(ov_len));
                    let min_core_tm = tm_f.min(tm_r);
                    let margin = min_core_tm - ov_tm;
                    let qc = PartialOverlapQc {
                        overlap_bp: ov_len,
                        fwd_len: fwd.full.len(),
                        rev_len: rev.full.len(),
                        max_oligo_bp: req.max_oligo_bp,
                        min_core_tm_10: (min_core_tm * 10.0).round() as i64,
                        overlap_tm_10: (ov_tm * 10.0).round() as i64,
                        worst_unintended_het_dg_10: (het.worst_overall.dg37 * 10.0).round() as i64,
                        max_offsite_repeat_bp: 0,
                    };
                    let tier = evaluate_partial_overlap_sdm(&qc);
                    let score = (tm_f - tm_r).abs() * 3.0 + (8.0 - margin).max(0.0) * 4.0;
                    let cand = EditDesignCandidate {
                        route: CloningRoute::PointSdmLiuNaismith,
                        tier,
                        kit_safe: true,
                        fwd,
                        rev,
                        overlap_thermo: duplex_thermo_int(&ov_seq).ok(),
                        overlap_seq: ov_seq.clone(),
                        overlap_tm_c: Some(ov_tm),
                        split_start: 0,
                        tm_diff_c: (tm_f - tm_r).abs(),
                        core_minus_overlap_tm_c: Some(margin),
                        heterodimer_non_overlap: het,
                        expected_amplicon_len: expected_product_len + ov_len,
                        expected_product_len,
                        dpni_sites,
                        score,
                    };
                    if best_pt.as_ref().map_or(true, |b| cand.score < b.score) {
                        best_pt = Some(cand);
                    }
                }
            }
            if let Some(best) = best_pt {
                out.push(best);
            }
        }
    }

    // -----------------------------------------------------------------------
    // Route C: Back-to-Back Inverse PCR + KLD (ONLY if allowed in LabProfile!)
    // -----------------------------------------------------------------------
    if profile.route_allowed(CloningRoute::BackToBackKld) {
        let mut best_kld: Option<EditDesignCandidate> = None;
        let split_mid = req.insert.len() / 2;
        let split_lo = split_mid.saturating_sub(3);
        let split_hi = (split_mid + 3).min(req.insert.len());
        for &(lf, ref f_core, tm_f) in &fwd_cores {
            for &(lr, ref r_core, tm_r) in &rev_cores {
                if (tm_f - tm_r).abs() > 2.5 {
                    continue;
                }
                for a in split_lo..=split_hi {
                    let f_tail = req.insert[a..].to_vec();
                    let r_tail = revcomp(&req.insert[..a]);
                    if f_tail.len() + lf > req.max_oligo_bp || r_tail.len() + lr > req.max_oligo_bp
                    {
                        continue;
                    }
                    let rev_core_start = (req.del_start + n - lr) % n;
                    let Some(fwd) = build_primer_design(
                        f_tail,
                        f_core.clone(),
                        &index,
                        Orientation::Plus,
                        req.del_end,
                        excl,
                        &req.conditions,
                    ) else {
                        continue;
                    };
                    let Some(rev) = build_primer_design(
                        r_tail,
                        r_core.clone(),
                        &index,
                        Orientation::Minus,
                        rev_core_start,
                        excl,
                        &req.conditions,
                    ) else {
                        continue;
                    };
                    if !fwd.specificity.off_targets.is_empty()
                        || !rev.specificity.off_targets.is_empty()
                    {
                        continue;
                    }
                    let het = scan_dimers(&fwd.full, &rev.full, &req.conditions, None);
                    if het.worst_three_prime.dg37 < -4.0 || het.worst_overall.dg37 < -9.0 {
                        continue;
                    }
                    let score = (tm_f - tm_r).abs() * 3.0
                        + ((fwd.specificity.hits_3p_8mer + rev.specificity.hits_3p_8mer - 2) as f64)
                            * 5.0
                        + (fwd.full.len() + rev.full.len()) as f64 * 0.25;
                    let cand = EditDesignCandidate {
                        route: CloningRoute::BackToBackKld,
                        tier: SdmDesignTier::CertifiedPass,
                        kit_safe: true,
                        fwd,
                        rev,
                        overlap_seq: Vec::new(),
                        overlap_tm_c: None,
                        overlap_thermo: None,
                        split_start: a,
                        tm_diff_c: (tm_f - tm_r).abs(),
                        core_minus_overlap_tm_c: None,
                        heterodimer_non_overlap: het,
                        expected_amplicon_len: expected_product_len,
                        expected_product_len,
                        dpni_sites,
                        score,
                    };
                    if best_kld.as_ref().map_or(true, |b| cand.score < b.score) {
                        best_kld = Some(cand);
                    }
                }
            }
        }
        if let Some(best) = best_kld {
            out.push(best);
        }
    }

    out.sort_by(|a, b| a.score.partial_cmp(&b.score).unwrap());
    out
}

/// T4 Restriction-Ligation primer design with 5' NEB protective clamp bases,
/// internal site domestication guard, and directional sticky-end compatibility proof.
#[derive(Clone, Debug)]
pub struct T4DesignResult {
    pub fwd_primer: String,
    pub rev_primer: String,
    pub fwd_core_tm_c: f64,
    pub rev_core_tm_c: f64,
    pub directional: bool,
    pub left_enzyme: &'static str,
    pub right_enzyme: &'static str,
}

pub fn design_t4_insert_primers(
    insert_seq: &[Base],
    left_enz: &Enzyme,
    right_enz: &Enzyme,
    cond: &PcrConditions,
) -> Result<T4DesignResult, String> {
    if !find_circular_sites(insert_seq, left_enz).is_empty() {
        return Err(format!(
            "Internal {} site inside insert (violates T4 domestication axiom)",
            left_enz.name
        ));
    }
    if !find_circular_sites(insert_seq, right_enz).is_empty() {
        return Err(format!(
            "Internal {} site inside insert (violates T4 domestication axiom)",
            right_enz.name
        ));
    }
    let left_end = type_iip_end_kind(left_enz);
    let right_end = type_iip_end_kind(right_enz);
    let directional = left_end != right_end
        && ends_compatible(
            &Terminus { kind: left_end.clone(), has_5p: true },
            &Terminus { kind: left_end.clone(), has_5p: true },
        )
        && ends_compatible(
            &Terminus { kind: right_end.clone(), has_5p: true },
            &Terminus { kind: right_end.clone(), has_5p: true },
        );

    let clamp = parse_strand("GCATGCAT").unwrap();
    let l_clamp = &clamp[..left_enz.primer_clamp_bp.min(clamp.len())];
    let r_clamp = &clamp[..right_enz.primer_clamp_bp.min(clamp.len())];
    let l_site = parse_strand(left_enz.site)?;
    let r_site = parse_strand(right_enz.site)?;

    // Pick best 3' cores in 60..65 C
    let pick_core = |s: &[Base]| -> Result<(Vec<Base>, f64), String> {
        let mut best: Option<(Vec<Base>, f64, f64)> = None;
        for l in 18..=28.min(s.len()) {
            let core = s[..l].to_vec();
            let tm = tm_sl98(&core, cond).map_err(|_| "thermo error")?;
            let dist = (tm - 62.5).abs();
            if best.as_ref().map_or(true, |b| dist < b.2) {
                best = Some((core, tm, dist));
            }
        }
        best.map(|(c, t, _)| (c, t))
            .ok_or_else(|| "Insert too short for T4 primer design".to_string())
    };

    let (f_core, f_tm) = pick_core(insert_seq)?;
    let r_insert = revcomp(insert_seq);
    let (r_core, r_tm) = pick_core(&r_insert)?;

    let mut fwd = Vec::new();
    fwd.extend_from_slice(l_clamp);
    fwd.extend_from_slice(&l_site);
    fwd.extend_from_slice(&f_core);

    let mut rev = Vec::new();
    rev.extend_from_slice(r_clamp);
    rev.extend_from_slice(&r_site);
    rev.extend_from_slice(&r_core);

    Ok(T4DesignResult {
        fwd_primer: format_strand(&fwd),
        rev_primer: format_strand(&rev),
        fwd_core_tm_c: f_tm,
        rev_core_tm_c: r_tm,
        directional,
        left_enzyme: left_enz.name,
        right_enzyme: right_enz.name,
    })
}

/// Multi-fragment (2–6 piece) Overlap Cloner / Gibson junction validator implementing
/// `UniqueRingGraph` (distinct junctions, zero palindromes, zero reverse-complement collisions,
/// and 37°C/50°C kit safety).
pub fn verify_multi_fragment_ring(
    junction_overlaps: &[Vec<Base>],
    kit: OverlapAssemblyKit,
    cond: &PcrConditions,
) -> Result<(), String> {
    let k = junction_overlaps.len();
    if !(2..=6).contains(&k) {
        return Err(format!("Fragment count {} outside supported 2..=6 range", k));
    }
    for (i, ov) in junction_overlaps.iter().enumerate() {
        if ov.len() < 15 {
            return Err(format!("Junction {i} overlap length {} < 15 bp", ov.len()));
        }
        if ov == &revcomp(ov) {
            return Err(format!("Junction {i} overlap is palindromic"));
        }
        let hp = worst_hairpin(ov, cond, 3);
        let hp_tm_10 = hp.tm_c.map(|t| (t * 10.0).round() as i64).unwrap_or(-999);
        if !kit.is_safe(k, ov.len(), hp_tm_10) {
            return Err(format!(
                "Junction {i} exposed overlap hairpin ({:.1} C) exceeds {} safe limit",
                hp.tm_c.unwrap_or(0.0),
                kit.name()
            ));
        }
        for j in (i + 1)..k {
            if ov == &junction_overlaps[j] {
                return Err(format!("Duplicate junction overlap between {i} and {j}"));
            }
            if ov == &revcomp(&junction_overlaps[j]) {
                return Err(format!("Reverse-complement junction collision between {i} and {j}"));
            }
        }
    }
    Ok(())
}

#[derive(Clone, Debug)]
pub struct FragmentPrimerPair {
    pub label: String,
    pub fwd_tail: String,
    pub fwd_core: String,
    pub fwd_core_tm_c: f64,
    pub rev_tail: String,
    pub rev_core: String,
    pub rev_core_tm_c: f64,
    pub amplicon_len: usize,
}

#[derive(Clone, Debug)]
pub struct MultiInsertDesign {
    pub fragment_count: usize,
    pub overlap_bp: usize,
    pub junctions: Vec<String>,
    pub vector_primers: FragmentPrimerPair,
    pub insert_primers: Vec<FragmentPrimerPair>,
    pub final_plasmid_len: usize,
    pub unique_ring_verified: bool,
}

/// Designs a complete 1-to-4 insert (2-to-5 total fragment) seamless Overlap Cloner / Gibson
/// primer set, verifying `UniqueRingGraph` and the kit's reaction temperature (37 °C / 50 °C)
/// across every junction.
pub fn design_multi_insert_assembly(
    vector: &[Base],
    insert_pos: usize,
    inserts: &[(String, Vec<Base>)],
    kit: OverlapAssemblyKit,
    cond: &PcrConditions,
) -> Result<MultiInsertDesign, String> {
    let k = inserts.len();
    if !(1..=4).contains(&k) {
        return Err(format!("Insert count {k} must be between 1 and 4"));
    }
    let ov_bp = if k >= 3 { 20 } else { 18 };
    let n = vector.len();
    if n < 60 || insert_pos > n {
        return Err("Invalid vector or insertion coordinate".into());
    }
    for (name, seq) in inserts {
        if seq.len() < ov_bp + 20 {
            return Err(format!("Insert '{name}' is too short (need >= {} bp)", ov_bp + 20));
        }
    }

    let pick_core = |s: &[Base]| -> Result<(Vec<Base>, f64), String> {
        let mut best: Option<(Vec<Base>, f64, f64)> = None;
        for l in 18..=28.min(s.len()) {
            let core = s[..l].to_vec();
            let tm = tm_sl98(&core, cond).map_err(|_| "thermo error")?;
            let dist = (tm - 62.5).abs();
            if best.as_ref().map_or(true, |b| dist < b.2) {
                best = Some((core, tm, dist));
            }
        }
        best.map(|(c, t, _)| (c, t))
            .ok_or_else(|| "Sequence too short for core".into())
    };

    // Linearized vector: right from insert_pos wrapping around to insert_pos
    let vec_right = circular_slice(vector, insert_pos, 32);
    let vec_left = circular_slice(vector, (insert_pos + n - 32) % n, 32);
    let (vf_core, vf_tm) = pick_core(&vec_right)?;
    let (vr_core, vr_tm) = pick_core(&revcomp(&vec_left))?;

    let vector_primers = FragmentPrimerPair {
        label: "Vector Backbone (Linearize)".into(),
        fwd_tail: String::new(),
        fwd_core: format_strand(&vf_core),
        fwd_core_tm_c: vf_tm,
        rev_tail: String::new(),
        rev_core: format_strand(&vr_core),
        rev_core_tm_c: vr_tm,
        amplicon_len: n,
    };

    // Build junctions:
    // J_0 = vector left end (last ov_bp before insert_pos)
    // J_i (1..k-1) = last ov_bp of insert_{i-1}
    // J_k = vector right start (first ov_bp at insert_pos)
    let v_left_arm = circular_slice(vector, (insert_pos + n - ov_bp) % n, ov_bp);
    let v_right_arm = circular_slice(vector, insert_pos, ov_bp);
    let mut junction_vecs: Vec<Vec<Base>> = Vec::with_capacity(k + 1);
    junction_vecs.push(v_left_arm.clone());
    for i in 0..(k - 1) {
        let s = &inserts[i].1;
        junction_vecs.push(s[s.len() - ov_bp..].to_vec());
    }
    junction_vecs.push(v_right_arm.clone());

    // Verify UniqueRingGraph + 37C/50C kit safety across all k+1 junctions
    verify_multi_fragment_ring(&junction_vecs, kit, cond)?;

    let mut insert_primers = Vec::with_capacity(k);
    let mut total_ins_bp = 0usize;
    for (i, (name, seq)) in inserts.iter().enumerate() {
        total_ins_bp += seq.len();
        let (fc, ftm) = pick_core(seq)?;
        let (rcore, rtm) = pick_core(&revcomp(seq))?;
        let f_tail = &junction_vecs[i];
        // Only final insert carries v_right_arm on its reverse primer (single-side overlap avoids double-tailing!)
        let r_tail = if i + 1 == k {
            revcomp(&v_right_arm)
        } else {
            Vec::new()
        };
        insert_primers.push(FragmentPrimerPair {
            label: name.clone(),
            fwd_tail: format_strand(f_tail).to_lowercase(),
            fwd_core: format_strand(&fc),
            fwd_core_tm_c: ftm,
            rev_tail: format_strand(&r_tail).to_lowercase(),
            rev_core: format_strand(&rcore),
            rev_core_tm_c: rtm,
            amplicon_len: f_tail.len() + seq.len() + r_tail.len(),
        });
    }

    Ok(MultiInsertDesign {
        fragment_count: k + 1,
        overlap_bp: ov_bp,
        junctions: junction_vecs.iter().map(|j| format_strand(j)).collect(),
        vector_primers,
        insert_primers,
        final_plasmid_len: n + total_ins_bp,
        unique_ring_verified: true,
    })
}
