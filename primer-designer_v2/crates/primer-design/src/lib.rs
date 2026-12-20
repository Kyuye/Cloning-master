//! Primer candidate generation, the A/B/C/D constraint ladder, and Gate 1.
//!
//! Two rules from the PRD shape this module and are worth stating up front,
//! because both are easy to get subtly wrong:
//!
//! 1. **Annealing Tm is computed on the 3' template-binding core only** (PRD
//!    section 5, a HARD rule). A 5' non-template tail does not anneal in cycle
//!    1. The tail is carried separately and used only for oligo length limits
//!    and whole-oligo secondary structure.
//!
//! 2. **The Tm tier and the specificity verdict are independent axes** (PRD
//!    section 10-A and T46). A grade-A pair with a serious repeat off-target is
//!    blocked, and a grade-C pair is not order-ready merely because its
//!    thermodynamics are inside the widened window. Relaxation applies only to
//!    temperature, never to sequence correctness or specificity.

#![forbid(unsafe_code)]

use dna_core::{Dna, Nuc, Strand};
use primer_thermo::{dimer, hairpin, three_prime_gc_clamp, tm, Conditions, StructureScore};
use specificity::{enumerate_products, find_hits, Hit, Product, SearchParams};

/// The relaxation ladder from PRD section 10-A.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub enum Tier {
    /// 60-65 C, pair delta <= 5 C. Automatically preferred.
    Preferred,
    /// 58-67 C, pair delta <= 5 C. Offered when no A candidate exists; shown as
    /// outside the recommended range.
    Fallback,
    /// 55-70 C, pair delta <= 8 C. Requires explicit user approval, recorded as
    /// an exception. Never auto-selected.
    Conditional,
    /// Outside every window. Not order-ready; the caller must redesign.
    Replan,
}

impl Tier {
    pub fn as_str(self) -> &'static str {
        match self {
            Tier::Preferred => "A_PREFERRED",
            Tier::Fallback => "B_FALLBACK",
            Tier::Conditional => "C_CONDITIONAL",
            Tier::Replan => "D_REPLAN",
        }
    }

    /// Whether choosing this tier needs a recorded user exception.
    pub fn requires_explicit_approval(self) -> bool {
        self == Tier::Conditional
    }

    /// Whether a design at this tier may ever be marked order-ready.
    pub fn can_be_order_ready(self) -> bool {
        self != Tier::Replan
    }
}

/// Design limits. Every value is a lab-tunable default, not a law of nature;
/// the comments mark which PRD classification each one carries.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Constraints {
    /// 3' template-annealing core length to search. SOFT: 18-22 preferred,
    /// widened to 18-27 for general PCR.
    pub core_len_min: usize,
    pub core_len_max: usize,
    /// Tier windows as (low, high) in Celsius.
    pub tm_preferred: (f64, f64),
    pub tm_fallback: (f64, f64),
    pub tm_conditional: (f64, f64),
    /// Maximum pair delta-Tm per tier.
    pub delta_preferred: f64,
    pub delta_fallback: f64,
    pub delta_conditional: f64,
    /// SOFT: GC fraction window for the core.
    pub gc_min: f64,
    pub gc_max: f64,
    /// SOFT: hairpin Tm above this is flagged.
    pub max_hairpin_tm: f64,
    /// SOFT: dimer free energy below this (more negative) is flagged.
    pub min_dimer_dg: f64,
    /// SOFT: synthesis length limit for the whole oligo including tail.
    pub max_oligo_len: usize,
    pub conditions: Conditions,
}

impl Default for Constraints {
    fn default() -> Constraints {
        Constraints {
            core_len_min: 18,
            core_len_max: 27,
            tm_preferred: (60.0, 65.0),
            tm_fallback: (58.0, 67.0),
            tm_conditional: (55.0, 70.0),
            delta_preferred: 5.0,
            delta_fallback: 5.0,
            delta_conditional: 8.0,
            gc_min: 0.40,
            gc_max: 0.60,
            max_hairpin_tm: 35.0,
            min_dimer_dg: -9.0,
            max_oligo_len: 60,
            conditions: Conditions::default(),
        }
    }
}

impl Constraints {
    /// Tier a single primer's core Tm falls in, ignoring its partner.
    pub fn tier_for_tm(&self, t: f64) -> Tier {
        if t >= self.tm_preferred.0 && t <= self.tm_preferred.1 {
            Tier::Preferred
        } else if t >= self.tm_fallback.0 && t <= self.tm_fallback.1 {
            Tier::Fallback
        } else if t >= self.tm_conditional.0 && t <= self.tm_conditional.1 {
            Tier::Conditional
        } else {
            Tier::Replan
        }
    }

    /// Tier for a pair, combining both single-primer tiers with the pair's
    /// delta-Tm. The result is the **worst** of the three constraints: a pair is
    /// only grade A if both primers are in the A window *and* their difference
    /// is within the A limit.
    pub fn tier_for_pair(&self, tm_f: f64, tm_r: f64) -> Tier {
        let delta = (tm_f - tm_r).abs();
        let by_tm = self.tier_for_tm(tm_f).max(self.tier_for_tm(tm_r));
        let by_delta = if delta <= self.delta_preferred {
            Tier::Preferred
        } else if delta <= self.delta_fallback {
            Tier::Fallback
        } else if delta <= self.delta_conditional {
            Tier::Conditional
        } else {
            Tier::Replan
        };
        by_tm.max(by_delta)
    }
}

/// Severity of a Gate 1 finding.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Severity {
    /// Chemically or logically impossible, or inconsistent with the requested
    /// product. Blocks the candidate outright; cannot be waived.
    Hard,
    /// A quality concern. The candidate survives if the user acknowledges it,
    /// and the waiver is recorded.
    Soft,
}

#[derive(Clone, PartialEq, Debug)]
pub struct Finding {
    pub severity: Severity,
    pub code: &'static str,
    pub detail: String,
}

impl Finding {
    fn hard(code: &'static str, detail: impl Into<String>) -> Finding {
        Finding {
            severity: Severity::Hard,
            code,
            detail: detail.into(),
        }
    }

    fn soft(code: &'static str, detail: impl Into<String>) -> Finding {
        Finding {
            severity: Severity::Soft,
            code,
            detail: detail.into(),
        }
    }
}

/// One primer: a 3' core that anneals plus an optional 5' tail that does not.
#[derive(Clone, PartialEq, Debug)]
pub struct Primer {
    /// 5'->3' full oligo as it would be ordered: tail then core.
    pub full: Vec<Nuc>,
    /// The 3' template-binding region, 5'->3'.
    pub core: Vec<Nuc>,
    /// The 5' non-template region, 5'->3'. Empty for a plain PCR primer.
    pub tail: Vec<Nuc>,
    /// Role on the template; see `specificity`'s coordinate convention.
    pub strand: Strand,
    /// Plus-strand footprint of the core on the template it was designed from.
    pub core_start: usize,
    pub core_end: usize,
    /// Tm of the core only, in Celsius.
    pub tm_core: f64,
    pub gc_core: f64,
    /// G/C count in the last 2 bases of the 3' end.
    pub gc_clamp: usize,
    /// Hairpin of the whole oligo, which is what folds in the tube.
    pub hairpin: StructureScore,
    /// Self-dimer of the whole oligo.
    pub homodimer: StructureScore,
}

impl Primer {
    pub fn len(&self) -> usize {
        self.full.len()
    }

    pub fn is_empty(&self) -> bool {
        self.full.is_empty()
    }

    pub fn sequence(&self) -> String {
        self.full.iter().map(|n| n.to_ascii() as char).collect()
    }

    pub fn core_sequence(&self) -> String {
        self.core.iter().map(|n| n.to_ascii() as char).collect()
    }

    pub fn tail_sequence(&self) -> String {
        self.tail.iter().map(|n| n.to_ascii() as char).collect()
    }
}

/// Builds a primer from a template footprint, computing all derived properties.
///
/// `strand` selects the role: a `Plus` primer takes the plus-strand text as its
/// core, a `Minus` primer takes its reverse complement, so the returned core is
/// always written 5'->3' as it would be ordered.
pub fn build_primer(
    template: &Dna,
    core_start: usize,
    core_len: usize,
    strand: Strand,
    tail: &[Nuc],
    c: &Conditions,
) -> Option<Primer> {
    let window = template.slice(core_start, core_len)?;
    let core: Vec<Nuc> = match strand {
        Strand::Plus => window,
        Strand::Minus => window.iter().rev().map(|b| b.complement()).collect(),
    };
    // Tm is deliberately computed on the core alone.
    let tm_core = tm(&core, c).ok()?;
    let mut full = tail.to_vec();
    full.extend_from_slice(&core);

    let gc = core.iter().filter(|n| n.is_gc()).count() as f64 / core.len() as f64;
    Some(Primer {
        gc_core: gc,
        gc_clamp: three_prime_gc_clamp(&core, 2),
        hairpin: hairpin(&full, c, 3),
        homodimer: dimer(&full, &full, c),
        core,
        tail: tail.to_vec(),
        strand,
        core_start,
        core_end: core_start + core_len,
        tm_core,
        full,
    })
}

/// A forward/reverse pair with its grade and everything Gate 1 found.
#[derive(Clone, PartialEq, Debug)]
pub struct Pair {
    pub forward: Primer,
    pub reverse: Primer,
    pub delta_tm: f64,
    pub tier: Tier,
    pub heterodimer: StructureScore,
    /// The product the pair is intended to make, if one was requested.
    pub intended_bp: Option<usize>,
    /// Every product the pair could make on the template, intended one first
    /// in size order. Never filtered.
    pub products: Vec<Product>,
    pub findings: Vec<Finding>,
}

impl Pair {
    pub fn has_hard_failure(&self) -> bool {
        self.findings.iter().any(|f| f.severity == Severity::Hard)
    }

    /// Soft findings the user would have to acknowledge.
    pub fn soft_findings(&self) -> impl Iterator<Item = &Finding> {
        self.findings.iter().filter(|f| f.severity == Severity::Soft)
    }

    /// Gate 1 verdict. Independent of the Tm tier: a pair can pass Gate 1 at
    /// grade C, or fail it at grade A.
    pub fn passes_gate1(&self) -> bool {
        !self.has_hard_failure()
    }

    /// A conservative ranking key: fewer problems first, then better tier, then
    /// closer Tm match. Lower sorts better.
    pub fn rank_key(&self) -> (usize, usize, u8, i64) {
        let hard = self.findings.iter().filter(|f| f.severity == Severity::Hard).count();
        let soft = self.soft_findings().count();
        (hard, soft, self.tier as u8, (self.delta_tm * 1000.0) as i64)
    }
}

/// Evaluates a pair against the template: grades it, runs Gate 1 checks, and
/// enumerates every product it could make.
///
/// `intended_bp` is the amplicon the caller expects. When given, a mismatch
/// between it and the predicted main product is a hard failure, which is how a
/// reverse-complement error gets caught (PRD T16).
pub fn evaluate_pair(
    forward: Primer,
    reverse: Primer,
    template: &Dna,
    intended_bp: Option<usize>,
    k: &Constraints,
) -> Pair {
    // Scans the template for both cores, then evaluates. Use
    // `evaluate_pair_with_sites` in a search loop, where the scans can be
    // shared across every pair that uses the same core.
    let f_sites = sites_for(&forward.core, template);
    let r_sites = sites_for(&reverse.core, template);
    evaluate_pair_with_sites(forward, reverse, template, intended_bp, k, &f_sites, &r_sites)
}

/// Orientation and Tm-tier findings, shared by both entry points.
fn role_and_tier_findings(
    forward: &Primer,
    reverse: &Primer,
    delta_tm: f64,
    tier: Tier,
    findings: &mut Vec<Finding>,
) {
    if forward.strand != Strand::Plus {
        findings.push(Finding::hard(
            "FORWARD_WRONG_ROLE",
            "the forward primer is not oriented to extend along the plus strand",
        ));
    }
    if reverse.strand != Strand::Minus {
        findings.push(Finding::hard(
            "REVERSE_WRONG_ROLE",
            "the reverse primer is not oriented to extend along the minus strand",
        ));
    }
    match tier {
        Tier::Replan => findings.push(Finding::hard(
            "TM_OUT_OF_RANGE",
            format!(
                "core Tm {:.1}/{:.1} C and delta {:.1} C fall outside the widest \
                 permitted window; redesign rather than relax further",
                forward.tm_core, reverse.tm_core, delta_tm
            ),
        )),
        Tier::Conditional => findings.push(Finding::soft(
            "TM_TIER_C",
            format!(
                "core Tm {:.1}/{:.1} C, delta {:.1} C is in the conditional window \
                 and needs a recorded exception approval",
                forward.tm_core, reverse.tm_core, delta_tm
            ),
        )),
        Tier::Fallback => findings.push(Finding::soft(
            "TM_TIER_B",
            format!(
                "core Tm {:.1}/{:.1} C, delta {:.1} C is outside the preferred \
                 60-65 C window",
                forward.tm_core, reverse.tm_core, delta_tm
            ),
        )),
        Tier::Preferred => {}
    }
}

fn heterodimer_finding(h: &StructureScore, k: &Constraints, findings: &mut Vec<Finding>) {
    if h.dg >= k.min_dimer_dg {
        return;
    }
    // A 3'-anchored heterodimer is extendable, so the polymerase makes
    // primer-dimer in preference to product. Stability elsewhere in the oligo
    // is a quality concern rather than a blocker.
    let severity = if h.three_prime_pairs >= 4 {
        Severity::Hard
    } else {
        Severity::Soft
    };
    findings.push(Finding {
        severity,
        code: "HETERODIMER",
        detail: format!(
            "forward/reverse dimer dG {:.1} kcal/mol with {} base pair(s) at the 3' end",
            h.dg, h.three_prime_pairs
        ),
    });
}

/// Every binding site of one core, exact and permissive, computed once.
///
/// Scanning the template is the expensive part of evaluation, and a candidate
/// search pairs each forward core with every reverse core. Computing sites per
/// *core* rather than per *pair* turns that from quadratic template scans into
/// linear ones, which is the difference between an interactive search and an
/// unusable one on a real plasmid.
#[derive(Clone, PartialEq, Debug)]
pub struct CoreSites {
    pub exact: Vec<Hit>,
    pub permissive: Vec<Hit>,
}

pub fn sites_for(core: &[Nuc], template: &Dna) -> CoreSites {
    CoreSites {
        exact: find_hits(core, template, &SearchParams::exact()),
        permissive: find_hits(core, template, &SearchParams::default()),
    }
}

/// As [`evaluate_pair`], but reusing binding sites the caller already computed.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_pair_with_sites(
    forward: Primer,
    reverse: Primer,
    template: &Dna,
    intended_bp: Option<usize>,
    k: &Constraints,
    f_sites: &CoreSites,
    r_sites: &CoreSites,
) -> Pair {
    let mut findings = Vec::new();
    let delta_tm = (forward.tm_core - reverse.tm_core).abs();
    let tier = k.tier_for_pair(forward.tm_core, reverse.tm_core);
    role_and_tier_findings(&forward, &reverse, delta_tm, tier, &mut findings);
    for (label, p) in [("forward", &forward), ("reverse", &reverse)] {
        check_primer(label, p, k, &mut findings);
    }
    let heterodimer = dimer(&forward.full, &reverse.full, &k.conditions);
    heterodimer_finding(&heterodimer, k, &mut findings);
    evaluate_with_sites(
        forward, reverse, template, intended_bp, findings, delta_tm, tier, heterodimer,
        f_sites, r_sites,
    )
}

#[allow(clippy::too_many_arguments)]
fn evaluate_with_sites(
    forward: Primer,
    reverse: Primer,
    template: &Dna,
    intended_bp: Option<usize>,
    mut findings: Vec<Finding>,
    delta_tm: f64,
    tier: Tier,
    heterodimer: StructureScore,
    f_sites: &CoreSites,
    r_sites: &CoreSites,
) -> Pair {
    let f_exact = &f_sites.exact;
    let r_exact = &r_sites.exact;

    if f_exact.is_empty() {
        findings.push(Finding::hard(
            "FORWARD_NO_EXACT_SITE",
            "the forward core does not match the template exactly anywhere",
        ));
    }
    if r_exact.is_empty() {
        findings.push(Finding::hard(
            "REVERSE_NO_EXACT_SITE",
            "the reverse core does not match the template exactly anywhere",
        ));
    }
    if f_exact.len() > 1 {
        findings.push(Finding::soft(
            "FORWARD_MULTIPLE_SITES",
            format!("the forward core binds {} sites exactly", f_exact.len()),
        ));
    }
    if r_exact.len() > 1 {
        findings.push(Finding::soft(
            "REVERSE_MULTIPLE_SITES",
            format!("the reverse core binds {} sites exactly", r_exact.len()),
        ));
    }

    // Products from permissive binding, so near-miss off-targets are visible.
    let f_fwd: Vec<Hit> = f_sites
        .permissive
        .iter()
        .filter(|h| h.strand == Strand::Plus)
        .cloned()
        .collect();
    let r_rev: Vec<Hit> = r_sites
        .permissive
        .iter()
        .filter(|h| h.strand == Strand::Minus)
        .cloned()
        .collect();
    let max_bp = template.len().max(1) * 2;
    let products = enumerate_products(&f_fwd, &r_rev, template, max_bp);

    if products.is_empty() {
        findings.push(Finding::hard(
            "NO_PRODUCT",
            "the pair cannot generate any product on this template in this \
             orientation",
        ));
    }

    // Competing products: anything that is not the intended size.
    if let Some(want) = intended_bp {
        let main = products.iter().find(|p| p.template_bp == want);
        if main.is_none() {
            findings.push(Finding::hard(
                "INTENDED_PRODUCT_ABSENT",
                format!(
                    "no predicted product is {want} bp; the primers do not amplify \
                     the requested region"
                ),
            ));
        }
        let competing: Vec<&Product> = products.iter().filter(|p| p.template_bp != want).collect();
        if !competing.is_empty() {
            // An off-target band that both primers bind perfectly is the
            // dangerous kind: it competes on equal footing with the intended
            // product (PRD T17, T46).
            let perfect = competing.iter().filter(|p| p.total_mismatches() == 0).count();
            let sev = if perfect > 0 { Severity::Hard } else { Severity::Soft };
            findings.push(Finding {
                severity: sev,
                code: "COMPETING_PRODUCTS",
                detail: format!(
                    "{} competing product(s) predicted ({} with both primers binding \
                     perfectly); sizes {:?}",
                    competing.len(),
                    perfect,
                    competing.iter().map(|p| p.template_bp).take(6).collect::<Vec<_>>()
                ),
            });
        }
    } else if products.len() > 1 {
        findings.push(Finding::soft(
            "MULTIPLE_PRODUCTS",
            format!(
                "{} products predicted; sizes {:?}",
                products.len(),
                products.iter().map(|p| p.template_bp).take(6).collect::<Vec<_>>()
            ),
        ));
    }

    Pair {
        forward,
        reverse,
        delta_tm,
        tier,
        heterodimer,
        intended_bp,
        products,
        findings,
    }
}

fn check_primer(label: &str, p: &Primer, k: &Constraints, out: &mut Vec<Finding>) {
    if p.len() > k.max_oligo_len {
        out.push(Finding::soft(
            "OLIGO_TOO_LONG",
            format!(
                "{label} oligo is {} nt, over the {} nt synthesis preference; consider \
                 splitting the tail or a synthetic fragment",
                p.len(),
                k.max_oligo_len
            ),
        ));
    }
    if p.core.len() < k.core_len_min {
        out.push(Finding::soft(
            "CORE_SHORT",
            format!("{label} annealing core is {} nt", p.core.len()),
        ));
    }
    if p.gc_core < k.gc_min || p.gc_core > k.gc_max {
        out.push(Finding::soft(
            "GC_OUT_OF_RANGE",
            format!("{label} core GC is {:.0}%", p.gc_core * 100.0),
        ));
    }
    if p.gc_clamp == 0 {
        out.push(Finding::soft(
            "NO_GC_CLAMP",
            format!("{label} has no G/C in its last 2 bases"),
        ));
    }
    if let Some(ht) = p.hairpin.tm {
        if ht > k.max_hairpin_tm {
            out.push(Finding::soft(
                "HAIRPIN",
                format!(
                    "{label} hairpin Tm {:.1} C over the {:.0} C limit, dG {:.1} \
                     kcal/mol",
                    ht, k.max_hairpin_tm, p.hairpin.dg
                ),
            ));
        }
    }
    if p.homodimer.dg < k.min_dimer_dg {
        let sev = if p.homodimer.three_prime_pairs >= 4 {
            Severity::Hard
        } else {
            Severity::Soft
        };
        out.push(Finding {
            severity: sev,
            code: "HOMODIMER",
            detail: format!(
                "{label} self-dimer dG {:.1} kcal/mol with {} base pair(s) at the 3' \
                 end",
                p.homodimer.dg, p.homodimer.three_prime_pairs
            ),
        });
    }
    // An ambiguous base in the core cannot be ordered as a single oligo and
    // makes the binding model inexact.
    if p.core.iter().any(|n| !n.is_definite()) {
        out.push(Finding::hard(
            "AMBIGUOUS_CORE",
            format!("{label} annealing core contains an ambiguous IUPAC base"),
        ));
    }
}

/// Searches for forward/reverse pairs that amplify `[region_start, region_end)`
/// from `template`, best first.
///
/// The forward core is placed so the amplicon begins at `region_start` and the
/// reverse core so it ends at `region_end`; core lengths are varied across the
/// permitted range and both ends are allowed to shift inward and outward by
/// `shift` bases, which is the "move the 3' anchor" step of PRD section 17.3.
///
/// Candidates are returned for every tier reached, so the caller can show the
/// best available and explain what was given up. Nothing is filtered on tier
/// here: that decision, including whether a C-grade exception is acceptable,
/// belongs to the user.
pub fn design_pairs(
    template: &Dna,
    region_start: usize,
    region_end: usize,
    shift: usize,
    k: &Constraints,
    max_results: usize,
) -> Vec<Pair> {
    let mut pairs = Vec::new();
    if region_end <= region_start || template.is_empty() {
        return pairs;
    }
    let intended = region_end - region_start;

    // Forward candidates anchored near the region start.
    let mut fwd = Vec::new();
    for ds in 0..=shift {
        for sign in [0i64, 1, -1] {
            let start = region_start as i64 + sign * ds as i64;
            if start < 0 {
                continue;
            }
            for len in k.core_len_min..=k.core_len_max {
                if let Some(p) =
                    build_primer(template, start as usize, len, Strand::Plus, &[], &k.conditions)
                {
                    fwd.push(p);
                }
            }
            if ds == 0 {
                break;
            }
        }
    }
    // Reverse candidates anchored so their footprint ends at the region end.
    let mut rev = Vec::new();
    for ds in 0..=shift {
        for sign in [0i64, 1, -1] {
            let end = region_end as i64 + sign * ds as i64;
            for len in k.core_len_min..=k.core_len_max {
                let start = end - len as i64;
                if start < 0 {
                    continue;
                }
                if let Some(p) =
                    build_primer(template, start as usize, len, Strand::Minus, &[], &k.conditions)
                {
                    rev.push(p);
                }
            }
            if ds == 0 {
                break;
            }
        }
    }

    // Scan the template once per distinct core rather than once per pair.
    // Without this the search does |fwd| * |rev| template scans; with it, only
    // |fwd| + |rev|. On a few-kb plasmid that is the difference between a
    // response and a hang.
    let f_sites: Vec<CoreSites> = fwd.iter().map(|p| sites_for(&p.core, template)).collect();
    let r_sites: Vec<CoreSites> = rev.iter().map(|p| sites_for(&p.core, template)).collect();

    for (fi, f) in fwd.iter().enumerate() {
        for (ri, r) in rev.iter().enumerate() {
            // Only consider pairs whose footprints actually bracket the region.
            let bp = r.core_end.saturating_sub(f.core_start);
            if bp == 0 {
                continue;
            }
            // Keep anything that could be offered; D-grade and hard failures are
            // retained only when nothing better exists, so the caller can
            // explain the failure rather than show an empty list.
            pairs.push(evaluate_pair_with_sites(
                f.clone(),
                r.clone(),
                template,
                Some(bp),
                k,
                &f_sites[fi],
                &r_sites[ri],
            ));
        }
    }

    pairs.sort_by_key(|p| {
        let (hard, soft, tier, delta) = p.rank_key();
        // Prefer amplicons close to what was asked for.
        let size_err = p
            .intended_bp
            .map(|b| (b as i64 - intended as i64).abs())
            .unwrap_or(0);
        (hard, size_err, tier, soft, delta)
    });
    pairs.truncate(max_results);
    pairs
}

#[cfg(test)]
mod tests {
    use super::*;
    use dna_core::Topology;

    fn lin(s: &str) -> Dna {
        Dna::parse(s, Topology::Linear).unwrap()
    }

    fn seq(s: &str) -> Vec<Nuc> {
        lin(s).bases().to_vec()
    }

    /// A deterministic template with mixed GC so that primers in the 60-65 C
    /// window actually exist.
    fn template() -> Dna {
        let mut s = String::new();
        let blocks = [
            "ATGCGTACGTTGACCTGTAAGCTAGCTAGGTCAAGCTTAC",
            "ACGTTGCAATCGGATCCTAGCCTTGACGTAACGTTAGCCA",
            "GGCATTACGGTCATGCAACGTTGCCATGGTCAATTGCCAG",
            "TTACCGGATCAGTTGCACGGATCCATTGCAGTCGAATTCC",
            "GATCCAGTTGCAATCGGCATTACGGTCATGCAACGTTGCC",
        ];
        for b in blocks {
            s.push_str(b);
        }
        lin(&s)
    }

    #[test]
    fn tier_windows_match_the_specification() {
        let k = Constraints::default();
        // Single-primer windows.
        assert_eq!(k.tier_for_tm(62.0), Tier::Preferred);
        assert_eq!(k.tier_for_tm(60.0), Tier::Preferred, "inclusive lower bound");
        assert_eq!(k.tier_for_tm(65.0), Tier::Preferred, "inclusive upper bound");
        assert_eq!(k.tier_for_tm(59.0), Tier::Fallback);
        assert_eq!(k.tier_for_tm(66.5), Tier::Fallback);
        assert_eq!(k.tier_for_tm(56.0), Tier::Conditional);
        assert_eq!(k.tier_for_tm(69.0), Tier::Conditional);
        assert_eq!(k.tier_for_tm(54.0), Tier::Replan);
        assert_eq!(k.tier_for_tm(71.0), Tier::Replan);
    }

    /// A pair's grade is the worst of both primers and their difference, so a
    /// perfect primer cannot carry a bad partner.
    #[test]
    fn pair_tier_is_the_worst_of_tm_and_delta() {
        let k = Constraints::default();
        assert_eq!(k.tier_for_pair(62.0, 63.0), Tier::Preferred);
        // Both in the A window but too far apart.
        assert_eq!(k.tier_for_pair(60.0, 65.0), Tier::Preferred, "delta 5 is allowed");
        // One primer only reaches B.
        assert_eq!(k.tier_for_pair(62.0, 59.0), Tier::Fallback);
        // Delta pushes it to C even though both are in the B window.
        assert_eq!(k.tier_for_pair(58.5, 66.5), Tier::Conditional);
        // Delta beyond the widest allowance is a redesign.
        assert_eq!(k.tier_for_pair(56.0, 69.0), Tier::Replan, "delta 13 C");
        assert_eq!(k.tier_for_pair(62.0, 40.0), Tier::Replan);
    }

    #[test]
    fn only_tier_c_requires_approval_and_only_tier_d_blocks_ordering() {
        assert!(!Tier::Preferred.requires_explicit_approval());
        assert!(!Tier::Fallback.requires_explicit_approval());
        assert!(Tier::Conditional.requires_explicit_approval());
        assert!(Tier::Preferred.can_be_order_ready());
        assert!(Tier::Conditional.can_be_order_ready());
        assert!(!Tier::Replan.can_be_order_ready());
    }

    /// The central rule: Tm is the core's, not the whole oligo's. A long tail
    /// must not change the reported annealing temperature at all.
    #[test]
    fn tail_does_not_affect_annealing_tm() {
        let t = template();
        let c = Conditions::default();
        let bare = build_primer(&t, 0, 20, Strand::Plus, &[], &c).unwrap();
        let tail = seq("GGGGCCCCGGGGCCCCGGGGCCCCGGGGCCCCGGGG");
        let tailed = build_primer(&t, 0, 20, Strand::Plus, &tail, &c).unwrap();

        assert_eq!(tailed.tm_core, bare.tm_core, "a tail must not shift core Tm");
        assert_eq!(tailed.core, bare.core);
        assert_eq!(tailed.len(), bare.len() + tail.len());
        assert_eq!(tailed.full.len(), 56);
        // The ordered sequence is tail then core, 5'->3'.
        assert!(tailed.sequence().starts_with(&tailed.tail_sequence()));
        assert!(tailed.sequence().ends_with(&tailed.core_sequence()));
        // T15/T45: whole-oligo structure is still assessed on the full length.
        assert!(tailed.hairpin.dg <= bare.hairpin.dg);
    }

    /// A reverse primer's core is the reverse complement of the template, given
    /// 5'->3' as it would be ordered.
    #[test]
    fn reverse_primer_core_is_the_reverse_complement() {
        let t = lin("AAAAAATGCGTACGTTGACCTGTAAGCTTTTTT");
        let c = Conditions::default();
        // The leading run is six A's, indices 0..=5, so ATGCGTACGT begins at 5.
        let p = build_primer(&t, 5, 10, Strand::Minus, &[], &c).unwrap();
        assert_eq!(p.core_sequence(), "ACGTACGCAT");
        assert_eq!(p.strand, Strand::Minus);
        let fwd = build_primer(&t, 5, 10, Strand::Plus, &[], &c).unwrap();
        assert_eq!(fwd.core_sequence(), "ATGCGTACGT");
        // Same duplex, so the same Tm.
        assert!((p.tm_core - fwd.tm_core).abs() < 1e-9);
    }

    /// T16: a primer entered as the wrong complement does not bind, and that
    /// must be a hard failure rather than a low score.
    #[test]
    fn a_reverse_complement_error_is_a_hard_failure() {
        let t = template();
        let c = Conditions::default();
        let f = build_primer(&t, 0, 20, Strand::Plus, &[], &c).unwrap();
        // Build the "reverse" primer with the wrong orientation: plus-strand
        // text where the reverse complement was needed.
        let wrong = build_primer(&t, 150, 20, Strand::Plus, &[], &c).unwrap();
        let pair = evaluate_pair(f, wrong, &t, Some(170), &Constraints::default());
        assert!(pair.has_hard_failure(), "{:?}", pair.findings);
        assert!(
            pair.findings.iter().any(|x| x.code == "REVERSE_WRONG_ROLE"),
            "{:?}",
            pair.findings
        );
        assert!(!pair.passes_gate1());
    }

    /// T46: grade A thermodynamics must not rescue a pair that amplifies a
    /// perfect off-target as well. The tier and the verdict are separate axes.
    #[test]
    fn a_perfect_off_target_blocks_even_a_good_tier() {
        // A template carrying the forward site twice, so one pair makes two
        // perfectly-primed bands.
        let f_site = "ATGCGTACGTTGACCTGTAAG";
        let r_site = "GGCATTACGGTCATGCAACGT";
        let filler = "TTACCGGATCAGTTGCACGGATCCATTGCAGTCGAATTCC";
        let t = lin(&format!("{f_site}{filler}{f_site}{filler}{r_site}"));
        let c = Conditions::default();

        let f = build_primer(&t, 0, f_site.len(), Strand::Plus, &[], &c).unwrap();
        let r_start = t.len() - r_site.len();
        let r = build_primer(&t, r_start, r_site.len(), Strand::Minus, &[], &c).unwrap();

        let intended = t.len() - 0;
        let pair = evaluate_pair(f, r, &t, Some(intended), &Constraints::default());
        assert!(
            pair.products.len() >= 2,
            "both bands must be enumerated: {:?}",
            pair.products.iter().map(|p| p.template_bp).collect::<Vec<_>>()
        );
        let competing = pair
            .findings
            .iter()
            .find(|x| x.code == "COMPETING_PRODUCTS")
            .expect("competing products must be reported");
        assert_eq!(
            competing.severity,
            Severity::Hard,
            "a perfectly-primed off-target is a hard failure, not a warning"
        );
        assert!(!pair.passes_gate1());
        // And the duplicated forward site is itself reported.
        assert!(pair.findings.iter().any(|x| x.code == "FORWARD_MULTIPLE_SITES"));
    }

    /// A primer that does not match its own template exactly is a hard failure:
    /// the binding model must be exact (PRD section 9).
    #[test]
    fn a_core_absent_from_the_template_is_a_hard_failure() {
        let t = template();
        let c = Conditions::default();
        let f = build_primer(&t, 0, 20, Strand::Plus, &[], &c).unwrap();
        let r = build_primer(&t, 150, 20, Strand::Minus, &[], &c).unwrap();
        // Replace the forward core with something absent from the template.
        let mut alien = f.clone();
        alien.core = seq("GGGGGGGGGGGGGGGGGGGG");
        alien.full = alien.core.clone();
        let pair = evaluate_pair(alien, r, &t, None, &Constraints::default());
        assert!(
            pair.findings.iter().any(|x| x.code == "FORWARD_NO_EXACT_SITE"),
            "{:?}",
            pair.findings
        );
        assert!(!pair.passes_gate1());
    }

    /// An ambiguous base cannot be ordered as one oligo, so it blocks.
    #[test]
    fn an_ambiguous_core_blocks_the_candidate() {
        let t = lin("AAAAAATGCGNACGTTGACCTGTAAGCTTTTTT");
        let c = Conditions::default();
        // A core overlapping the N. Tm is refused for ambiguous cores, so build
        // from a clean region and substitute, mirroring a user-entered primer.
        let clean = lin("AAAAAATGCGTACGTTGACCTGTAAGCTTTTTT");
        let mut p = build_primer(&clean, 6, 20, Strand::Plus, &[], &c).unwrap();
        p.core = seq("ATGCGNACGTTGACCTGTAA");
        p.full = p.core.clone();
        let r = build_primer(&clean, 10, 20, Strand::Minus, &[], &c).unwrap();
        let pair = evaluate_pair(p, r, &t, None, &Constraints::default());
        assert!(
            pair.findings.iter().any(|x| x.code == "AMBIGUOUS_CORE"),
            "{:?}",
            pair.findings
        );
        assert!(!pair.passes_gate1());
    }

    /// Tm refuses to compute for an ambiguous core rather than averaging, so
    /// `build_primer` declines instead of returning a misleading number.
    #[test]
    fn build_primer_declines_an_ambiguous_region() {
        let t = lin("AAAAAATGCGNACGTTGACCTGTAAGCTTTTTT");
        let c = Conditions::default();
        assert!(build_primer(&t, 6, 20, Strand::Plus, &[], &c).is_none());
        // A clean window in the same molecule still works.
        assert!(build_primer(&t, 11, 20, Strand::Plus, &[], &c).is_some());
    }

    /// T41: when grade-A primers exist for a region, the search finds them and
    /// ranks one first.
    #[test]
    fn design_finds_and_prefers_a_grade_a_pair() {
        let t = template();
        let k = Constraints::default();
        let pairs = design_pairs(&t, 0, 180, 6, &k, 40);
        assert!(!pairs.is_empty(), "no candidates at all");

        let best = &pairs[0];
        assert!(best.passes_gate1(), "best candidate failed gate 1: {:?}", best.findings);
        assert_eq!(best.tier, Tier::Preferred, "best tier was {:?}", best.tier);
        assert!(best.delta_tm <= k.delta_preferred, "delta {:.2}", best.delta_tm);
        for p in [&best.forward, &best.reverse] {
            let t_c = p.tm_core;
            assert!(
                (k.tm_preferred.0..=k.tm_preferred.1).contains(&t_c),
                "core Tm {t_c:.2} outside the A window"
            );
        }
        // Results are ordered best-first.
        let keys: Vec<_> = pairs.iter().map(|p| p.rank_key().0).collect();
        assert!(keys.windows(2).all(|w| w[0] <= w[1]), "hard-failure count not sorted");
    }

    /// T42: with the A window closed off, the search must still return a
    /// candidate and label it B rather than silently widening.
    #[test]
    fn narrowing_the_window_shifts_the_reported_tier_not_the_silence() {
        let t = template();
        // A window nothing can satisfy, B window intact.
        let k = Constraints {
            tm_preferred: (64.9, 65.0),
            tm_fallback: (55.0, 68.0),
            delta_fallback: 5.0,
            ..Default::default()
        };
        let pairs = design_pairs(&t, 0, 180, 6, &k, 40);
        let ok: Vec<&Pair> = pairs.iter().filter(|p| p.passes_gate1()).collect();
        assert!(!ok.is_empty(), "nothing passed gate 1");
        let best = ok[0];
        assert!(
            best.tier >= Tier::Fallback,
            "expected B or worse, got {:?}",
            best.tier
        );
        // The reason for leaving the preferred window is stated.
        assert!(
            best.findings.iter().any(|f| f.code.starts_with("TM_TIER")),
            "{:?}",
            best.findings
        );
    }

    /// The amplicon the search returns must be the region that was asked for.
    #[test]
    fn designed_pairs_amplify_the_requested_region() {
        let t = template();
        let k = Constraints::default();
        let (start, end) = (20usize, 160usize);
        let pairs = design_pairs(&t, start, end, 4, &k, 20);
        let best = pairs.iter().find(|p| p.passes_gate1()).expect("a passing pair");

        // Forward footprint starts at the amplicon start, reverse ends at it.
        assert!(
            (best.forward.core_start as i64 - start as i64).abs() <= 4,
            "forward anchored at {}",
            best.forward.core_start
        );
        assert!(
            (best.reverse.core_end as i64 - end as i64).abs() <= 4,
            "reverse ends at {}",
            best.reverse.core_end
        );
        let bp = best.reverse.core_end - best.forward.core_start;
        assert_eq!(best.intended_bp, Some(bp));
        assert!(
            best.products.iter().any(|p| p.template_bp == bp),
            "intended product not predicted: {:?}",
            best.products.iter().map(|p| p.template_bp).collect::<Vec<_>>()
        );
    }

    /// Deterministic xorshift PRNG, so the fixture below is reproducible
    /// without depending on system entropy.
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

        fn dna(&mut self, len: usize) -> String {
            (0..len)
                .map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char)
                .collect()
        }
    }

    /// A search on a plasmid-sized template must stay interactive.
    ///
    /// This guards a fix, not a hypothetical: evaluating each pair with its own
    /// template scan made the number of scans quadratic in the candidate count,
    /// and even a 200 bp fixture took seconds. Sites are now scanned once per
    /// distinct core, so the count is linear.
    ///
    /// The template is pseudo-random rather than built from a repeated motif.
    /// An earlier version of this test concatenated rotations of one 90-mer,
    /// which made every candidate core occur in almost every block; the engine
    /// correctly blocked all of them on perfectly-primed off-targets, and the
    /// test measured repeat handling instead of throughput. Random sequence has
    /// essentially no repeated 20-mers at this length.
    #[test]
    fn search_on_a_plasmid_sized_template_stays_interactive() {
        let mut rng = Rng(0x0CEA_1105_5EED_0001);
        let t = lin(&rng.dna(6000));
        assert_eq!(t.len(), 6000);

        let k = Constraints::default();
        let began = std::time::Instant::now();
        let pairs = design_pairs(&t, 1000, 2200, 5, &k, 25);
        let elapsed = began.elapsed();

        assert!(!pairs.is_empty(), "no candidates on a {} bp template", t.len());
        let passing = pairs.iter().filter(|p| p.passes_gate1()).count();
        assert!(
            passing > 0,
            "nothing passed gate 1 on a non-repetitive template; findings on the \
             best candidate were {:?}",
            pairs[0].findings
        );
        // Quadratic scanning on a 6 kb template would take minutes, so this
        // bound catches the regression while tolerating a slow debug build.
        assert!(
            elapsed.as_secs_f64() < 45.0,
            "search took {:.1}s on a {} bp template, which suggests the per-core \
             site cache has regressed to per-pair scanning",
            elapsed.as_secs_f64(),
            t.len()
        );
    }

    #[test]
    fn empty_and_inverted_regions_yield_nothing_without_panicking() {
        let t = template();
        let k = Constraints::default();
        assert!(design_pairs(&t, 50, 50, 4, &k, 10).is_empty());
        assert!(design_pairs(&t, 100, 50, 4, &k, 10).is_empty());
        assert!(design_pairs(&lin("ATGC"), 0, 4, 0, &k, 10).is_empty());
    }
}
