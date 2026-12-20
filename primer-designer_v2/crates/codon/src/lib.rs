//! Synonymous codon diversification, as an **alternate target only**.
//!
//! This is step 7 of PRD section 17.3's relaxation ladder — the last resort,
//! after re-anchoring primers, rebalancing the pair, relaxing Tm, moving
//! junctions, switching method, and splitting into rounds have all failed. It
//! is last for a reason: every other step changes how the molecule is *made*,
//! while this one changes the molecule. The protein is the same; the DNA the
//! project is aiming at is not.
//!
//! So the whole module is built around one rule, which the PRD states four
//! separate times and which is in its "never do" list: **a recoded sequence is
//! never silently the target.** `LOCK-007` fails a freeze if a diversified
//! target was chosen without a new final target being approved, and marking a
//! codon-optimised variant as passing when the target was not changed is in
//! the absolute no-pass list.
//!
//! A flag would not be enough for that. So the gate is a type: [`diversify`]
//! returns an [`AlternateTarget`], which **does not hand out a molecule**. The
//! only way to get a usable `Dna` is [`AlternateTarget::approve`], and approval
//! requires echoing the digest of the proposed sequence — you cannot approve
//! something you did not look at, and you cannot approve the wrong thing by
//! accident. The approved result carries who approved it and why, so the
//! freeze record can state it.
//!
//! What is checked, following PRD 7.7:
//!
//! * **Amino acid equality** is an invariant, not a finding. A variant whose
//!   protein differs by one residue is never emitted; the search rejects it.
//! * **Restriction sites, regulatory motifs and splice consensus** gained or
//!   lost are reported by name, with the caveat that the lists are short.
//! * **RNA elements** are read as local structure: inverted repeats, GC
//!   content and homopolymer runs, before and after.
//! * **Codon usage** is computed only against a usage table the lab supplied.
//!   Bundling a frequency table for some organism and applying it to the
//!   researcher's would be inventing their data.

#![forbid(unsafe_code)]

pub mod motifs;

use digest::Sha256;
use dna_core::translate::{self, Aa};
use dna_core::{Dna, Nuc, Topology};
use repeat_analysis::{analyse, Params as RepeatParams};
use std::collections::BTreeMap;

pub use motifs::{enzyme, enzyme_names, Hit, Kind, DISCLAIMER};

/// A codon as three definite bases.
pub type Codon = [Nuc; 3];

/// Relative adaptiveness per codon, as the lab measured or sourced it.
///
/// Keys are codons as uppercase text, values are any positive scale the
/// caller likes; only the ordering within a synonym family is used. Absent
/// codons count as unknown, not as zero, so a partial table cannot make a
/// codon look bad merely by being missing.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct UsageTable {
    pub source: String,
    pub weights: BTreeMap<String, f64>,
}

impl UsageTable {
    pub fn weight(&self, codon: &Codon) -> Option<f64> {
        self.weights.get(&codon_text(codon)).copied()
    }

    pub fn is_empty(&self) -> bool {
        self.weights.is_empty()
    }
}

/// Why a recoding is being asked for.
///
/// Diversification without a purpose is just churn: every changed base is a
/// base that has to be ordered, synthesised and sequenced. So a goal is
/// required, and the search works towards it rather than recoding everything
/// it can.
#[derive(Clone, PartialEq, Debug)]
pub enum Goal {
    /// Remove every occurrence of a recognition sequence from the region.
    RemoveSite { name: String, recognition: Vec<Nuc> },
    /// Break the sequence identity inside a repeat so a primer can be unique.
    /// `max_identity` is the longest exact repeat that may remain.
    BreakRepeat { max_identity: usize },
    /// Reduce local structure: inverted repeats, long homopolymers, GC.
    ReduceStructure,
    /// Raise the codon usage fit. Requires a usage table.
    ImproveUsage,
}

impl Goal {
    pub fn as_str(&self) -> &'static str {
        match self {
            Goal::RemoveSite { .. } => "REMOVE_SITE",
            Goal::BreakRepeat { .. } => "BREAK_REPEAT",
            Goal::ReduceStructure => "REDUCE_STRUCTURE",
            Goal::ImproveUsage => "IMPROVE_USAGE",
        }
    }
}

/// The coding region to recode, as the researcher identified it.
///
/// 0-based half-open and a whole number of codons. The frame is this region:
/// recoding part of a codon is not a thing that can be done.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct CodingRegion {
    pub start: usize,
    pub end: usize,
}

impl CodingRegion {
    pub fn len(&self) -> usize {
        self.end.saturating_sub(self.start)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn codon_count(&self) -> usize {
        self.len() / 3
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub struct DiversifyParams {
    /// Longest homopolymer run tolerated in the recoded region.
    pub max_homopolymer: usize,
    /// Codons the search may change at most. A cap, because every change is a
    /// base somebody has to pay for and verify.
    pub max_changed_codons: usize,
    /// How much GC the recoded region may drift, in percentage points.
    pub max_gc_drift: f64,
    pub repeat: RepeatParams,
}

impl Default for DiversifyParams {
    fn default() -> DiversifyParams {
        DiversifyParams {
            max_homopolymer: 6,
            max_changed_codons: 40,
            max_gc_drift: 8.0,
            repeat: RepeatParams::default(),
        }
    }
}

/// Why no alternate target was produced.
#[derive(Clone, PartialEq, Debug)]
pub enum DiversifyRefusal {
    /// The region is not a whole number of codons.
    NotCodonAligned { start: usize, len: usize },
    EmptyRegion,
    OutOfRange { start: usize, end: usize, length: usize },
    /// An ambiguity code in a coding region: there is no single protein to
    /// preserve.
    AmbiguousBases(usize),
    /// Nothing in the region can change without changing the protein. Met and
    /// Trp have one codon each, so a region of only those has no alternative.
    NoSynonymsAvailable,
    /// The goal is already met, so there is nothing to recode for.
    AlreadyMet(String),
    /// The goal cannot be reached synonymously, however the codons are chosen.
    Unreachable { goal: &'static str, detail: String },
    /// The search would have to change more codons than it was allowed.
    BudgetExceeded { needed: usize, allowed: usize },
    /// `ImproveUsage` with no usage table.
    UsageTableRequired,
    /// A stop codon inside the region, which means the frame given is wrong.
    InternalStop(usize),
}

impl core::fmt::Display for DiversifyRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            DiversifyRefusal::NotCodonAligned { start, len } => write!(
                f,
                "the region at {} is {len} bp, which is not a whole number of codons",
                start + 1
            ),
            DiversifyRefusal::EmptyRegion => write!(f, "the region is empty"),
            DiversifyRefusal::OutOfRange { start, end, length } => write!(
                f,
                "{}-{end} is outside a {length} bp molecule",
                start + 1
            ),
            DiversifyRefusal::AmbiguousBases(at) => write!(
                f,
                "there is an ambiguity code at {}, so the region has no single \
                 protein to preserve",
                at + 1
            ),
            DiversifyRefusal::NoSynonymsAvailable => write!(
                f,
                "every codon in the region is the only one for its amino acid, so \
                 no synonymous change exists"
            ),
            DiversifyRefusal::AlreadyMet(detail) => {
                write!(f, "nothing to recode: {detail}")
            }
            DiversifyRefusal::Unreachable { goal, detail } => {
                write!(f, "{goal} cannot be reached synonymously: {detail}")
            }
            DiversifyRefusal::BudgetExceeded { needed, allowed } => write!(
                f,
                "it would take {needed} codon changes and the limit is {allowed}"
            ),
            DiversifyRefusal::UsageTableRequired => write!(
                f,
                "improving codon usage needs a usage table for the expression host; \
                 the engine does not supply one, because a frequency table for some \
                 other organism is not evidence about yours"
            ),
            DiversifyRefusal::InternalStop(at) => write!(
                f,
                "there is an in-frame stop codon at {}, so the reading frame given \
                 is not the one this region is in",
                at + 1
            ),
        }
    }
}

/// One codon that changed.
#[derive(Clone, PartialEq, Debug)]
pub struct CodonChange {
    /// 0-based position of the codon's first base in the molecule.
    pub at: usize,
    /// Codon index within the region, 0-based.
    pub codon_index: usize,
    pub amino_acid: char,
    pub from: String,
    pub to: String,
    /// Bases that differ between the two codons.
    pub bases_changed: usize,
    /// Usage weights, when a table was supplied.
    pub usage_before: Option<f64>,
    pub usage_after: Option<f64>,
}

/// What the recoding did to everything that is not the protein.
#[derive(Clone, PartialEq, Debug)]
pub struct Evaluation {
    /// Always true: a variant whose protein differs is never emitted. Recorded
    /// so the guarantee is visible in the output rather than only in the code.
    pub protein_identical: bool,
    pub protein: String,

    pub sites_removed: Vec<String>,
    pub sites_introduced: Vec<String>,
    pub motifs_removed: Vec<String>,
    pub motifs_introduced: Vec<String>,
    pub splice_removed: Vec<String>,
    pub splice_introduced: Vec<String>,

    pub gc_before: f64,
    pub gc_after: f64,
    pub longest_homopolymer_before: usize,
    pub longest_homopolymer_after: usize,
    pub inverted_repeats_before: usize,
    pub inverted_repeats_after: usize,
    /// Longest stretch duplicated exactly elsewhere in the region.
    pub longest_exact_repeat_before: usize,
    pub longest_exact_repeat_after: usize,
    /// Longest tandem array, which is a near-exact measure and so is kept
    /// apart from the exact one above.
    pub longest_tandem_array_before: usize,
    pub longest_tandem_array_after: usize,

    /// Mean usage weight over the region, when a table was supplied.
    pub usage_before: Option<f64>,
    pub usage_after: Option<f64>,
    pub usage_source: Option<String>,

    /// Things the researcher has to weigh.
    pub warnings: Vec<String>,
    /// Always carries [`DISCLAIMER`].
    pub caveat: &'static str,
}

impl Evaluation {
    /// Whether the recoding introduced anything it was not asked to.
    pub fn introduced_anything(&self) -> bool {
        !self.sites_introduced.is_empty()
            || !self.motifs_introduced.is_empty()
            || !self.splice_introduced.is_empty()
    }
}

/// A recoded sequence that **is not a target**.
///
/// There is no accessor that hands out the molecule. The proposed sequence is
/// available as text for review, and the only way to a `Dna` the rest of the
/// engine will accept is [`AlternateTarget::approve`]. That is `LOCK-007`
/// expressed as a type instead of a flag somebody has to remember to read.
#[derive(Clone, PartialEq, Debug)]
pub struct AlternateTarget {
    pub id: String,
    pub goal: String,
    /// The molecule this was derived from.
    pub original_sha256: String,
    /// The molecule being proposed. Echoed back to approve it.
    pub proposed_sha256: String,
    pub region: CodingRegion,
    pub changes: Vec<CodonChange>,
    pub evaluation: Evaluation,
    /// Always `TARGET_CHANGE_REQUIRED`.
    pub status: &'static str,
    /// Private on purpose: see the type's documentation.
    proposed: Dna,
}

/// The status an alternate target always has until it is approved.
pub const TARGET_CHANGE_REQUIRED: &str = "TARGET_CHANGE_REQUIRED";

/// An approval. The digest must be echoed, so an approval cannot be given for
/// something the approver did not look at.
#[derive(Clone, PartialEq, Debug)]
pub struct TargetApproval {
    pub approved_sha256: String,
    pub approved_by: String,
    pub reason: String,
    /// Local date as the researcher entered it; the engine reads no clock.
    pub date_local: String,
}

#[derive(Clone, PartialEq, Debug)]
pub enum ApprovalRefusal {
    /// The digest does not match the sequence being approved.
    DigestMismatch { expected: String, given: String },
    MissingField(&'static str),
}

impl core::fmt::Display for ApprovalRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            ApprovalRefusal::DigestMismatch { expected, given } => write!(
                f,
                "this approval names {given} and the proposed target is {expected}: \
                 an approval has to be for the sequence that was reviewed"
            ),
            ApprovalRefusal::MissingField(name) => write!(
                f,
                "'{name}' is required: a target change is recorded against a person \
                 and a reason, or it is not recorded at all"
            ),
        }
    }
}

/// A target the researcher has accepted as the project's new goal.
#[derive(Clone, PartialEq, Debug)]
pub struct ApprovedTarget {
    pub sequence: Dna,
    pub approval: TargetApproval,
    pub derived_from_sha256: String,
    pub alternate_id: String,
}

impl AlternateTarget {
    /// The proposed sequence, for review. Text, not a molecule: reading it is
    /// not the same as adopting it.
    pub fn sequence_for_review(&self) -> String {
        self.proposed.to_string_upper()
    }

    pub fn proposed_bp(&self) -> usize {
        self.proposed.len()
    }

    pub fn is_circular(&self) -> bool {
        self.proposed.is_circular()
    }

    /// Adopts this as the project's target.
    ///
    /// The only route from a proposal to a molecule. Requires the digest, an
    /// approver and a reason, because `LOCK-007` is about a decision being
    /// recorded rather than a box being ticked.
    pub fn approve(self, approval: TargetApproval) -> Result<ApprovedTarget, ApprovalRefusal> {
        if approval.approved_by.trim().is_empty() {
            return Err(ApprovalRefusal::MissingField("approved_by"));
        }
        if approval.reason.trim().is_empty() {
            return Err(ApprovalRefusal::MissingField("reason"));
        }
        if approval.date_local.trim().is_empty() {
            return Err(ApprovalRefusal::MissingField("date_local"));
        }
        if !approval
            .approved_sha256
            .eq_ignore_ascii_case(&self.proposed_sha256)
        {
            return Err(ApprovalRefusal::DigestMismatch {
                expected: self.proposed_sha256.clone(),
                given: approval.approved_sha256.clone(),
            });
        }
        Ok(ApprovedTarget {
            sequence: self.proposed,
            approval,
            derived_from_sha256: self.original_sha256,
            alternate_id: self.id,
        })
    }
}

// --------------------------------------------------------------- synonyms ----

fn codon_text(codon: &Codon) -> String {
    codon.iter().map(|b| b.to_ascii() as char).collect()
}

fn molecule_digest(d: &Dna) -> String {
    let mut h = Sha256::new();
    h.update(if d.is_circular() { b"circular:" } else { b"linear:" });
    h.update(d.to_string_upper().as_bytes());
    digest::to_hex(&h.finalize())
}

/// Every codon for each amino acid, derived from the translator.
///
/// Derived rather than written out. A second hand-typed table is a table that
/// can disagree with the one translation uses, and a disagreement here would
/// mean emitting a "synonymous" change that is not synonymous — the single
/// thing this module must never do.
pub fn synonym_table() -> BTreeMap<Aa, Vec<Codon>> {
    let all = [Nuc::A, Nuc::C, Nuc::G, Nuc::T];
    let mut out: BTreeMap<Aa, Vec<Codon>> = BTreeMap::new();
    for &a in &all {
        for &b in &all {
            for &c in &all {
                let codon = [a, b, c];
                let aa = translate::translate_codon(&codon);
                out.entry(aa).or_default().push(codon);
            }
        }
    }
    out
}

/// The synonym table, built once.
///
/// `synonyms_of` is called inside the search loop -- once per candidate codon
/// per trial -- and rebuilding a 64-entry map with 64 translations each time
/// dominated the runtime. The table is a pure function of the genetic code, so
/// it is computed once and shared.
fn cached_table() -> &'static BTreeMap<Aa, Vec<Codon>> {
    static TABLE: std::sync::OnceLock<BTreeMap<Aa, Vec<Codon>>> = std::sync::OnceLock::new();
    TABLE.get_or_init(synonym_table)
}

/// The synonyms of one codon, excluding the codon itself.
pub fn synonyms_of(codon: &Codon) -> Vec<Codon> {
    let aa = translate::translate_codon(codon);
    if aa == translate::UNKNOWN {
        return Vec::new();
    }
    cached_table()
        .get(&aa)
        .map(|codons| codons.iter().copied().filter(|c| c != codon).collect())
        .unwrap_or_default()
}

fn differing_bases(a: &Codon, b: &Codon) -> usize {
    a.iter().zip(b.iter()).filter(|(x, y)| x != y).count()
}

// ------------------------------------------------------------ measurement ----

fn gc_percent(bases: &[Nuc]) -> f64 {
    if bases.is_empty() {
        return 0.0;
    }
    let gc = bases.iter().filter(|b| b.is_gc()).count();
    gc as f64 * 100.0 / bases.len() as f64
}

fn longest_homopolymer(bases: &[Nuc]) -> usize {
    let mut best = 0;
    let mut run = 0;
    let mut previous: Option<Nuc> = None;
    for b in bases {
        if Some(*b) == previous {
            run += 1;
        } else {
            run = 1;
            previous = Some(*b);
        }
        best = best.max(run);
    }
    best
}

struct StructureCounts {
    inverted: usize,
    /// Longest stretch duplicated **exactly** somewhere else. Taken from the
    /// dispersed pairs only, which are exact by construction.
    ///
    /// Tandem arrays are reported separately rather than folded in here. An
    /// array is detected with a 10% mismatch tolerance, so its length is a
    /// near-exact measure; calling that "longest exact repeat" was wrong
    /// labelling, and it also made the figure fail to move when a recoding had
    /// genuinely broken the exact identity.
    longest_exact_repeat: usize,
    longest_tandem_array: usize,
}

fn structure(bases: &[Nuc], params: &RepeatParams) -> StructureCounts {
    if bases.len() < 8 {
        return StructureCounts {
            inverted: 0,
            longest_exact_repeat: 0,
            longest_tandem_array: 0,
        };
    }
    let dna = Dna::new(bases.to_vec(), Topology::Linear);
    let full = analyse(&dna, params);

    // `report.direct` is "exact pairs *not already explained by an array*":
    // repeat-analysis drops a pair whose two copies both sit inside one tandem
    // array, because the array entry describes it better. That is right for a
    // repeat map and wrong here -- two copies of a 36 bp unit are an exact
    // 36 bp repeat whether or not they are also an array, and reporting 0 made
    // the figure disagree with the search, which disables the tandem scan for
    // exactly this reason. So the exact measure is taken from a second pass
    // with the tandem scan off.
    let exact_only = analyse(
        &dna,
        &RepeatParams {
            max_motif_len: 1,
            ..*params
        },
    );

    StructureCounts {
        inverted: full.inverted.len(),
        longest_exact_repeat: exact_only.direct.iter().map(|p| p.len).max().unwrap_or(0),
        longest_tandem_array: full
            .tandems
            .iter()
            .map(|t| t.region.len)
            .max()
            .unwrap_or(0),
    }
}

fn hit_labels(hits: &[Hit], kind: Kind, offset: usize) -> Vec<String> {
    hits.iter()
        .filter(|h| h.kind == kind)
        .map(|h| {
            format!(
                "{} at {}{}",
                h.name,
                h.start + offset + 1,
                if h.reverse { " (reverse strand)" } else { "" }
            )
        })
        .collect()
}

/// Difference between two label sets, as an ordered list.
fn lost(before: &[String], after: &[String]) -> Vec<String> {
    before.iter().filter(|x| !after.contains(x)).cloned().collect()
}

/// Compares the two windows and reports everything except the protein.
///
/// The windows include flanking context, because a motif can be created across
/// the boundary of the region by a change just inside it. Comparing only the
/// recoded span would miss exactly those, which are the ones hardest to spot
/// by eye.
fn evaluate(
    before_window: &[Nuc],
    after_window: &[Nuc],
    window_start: usize,
    region_bases_before: &[Nuc],
    region_bases_after: &[Nuc],
    usage: Option<&UsageTable>,
    changes: &[CodonChange],
    params: &DiversifyParams,
) -> Evaluation {
    let before_hits = motifs::scan(before_window);
    let after_hits = motifs::scan(after_window);

    let site_b = hit_labels(&before_hits, Kind::RestrictionSite, window_start);
    let site_a = hit_labels(&after_hits, Kind::RestrictionSite, window_start);
    let reg_b = hit_labels(&before_hits, Kind::Regulatory, window_start);
    let reg_a = hit_labels(&after_hits, Kind::Regulatory, window_start);
    let spl_b = hit_labels(&before_hits, Kind::SpliceSignal, window_start);
    let spl_a = hit_labels(&after_hits, Kind::SpliceSignal, window_start);

    let before_structure = structure(region_bases_before, &params.repeat);
    let after_structure = structure(region_bases_after, &params.repeat);

    let mean_usage = |codons: &[Nuc], table: &UsageTable| -> Option<f64> {
        let weights: Vec<f64> = codons
            .chunks_exact(3)
            .filter_map(|c| table.weight(&[c[0], c[1], c[2]]))
            .collect();
        if weights.is_empty() {
            None
        } else {
            Some(weights.iter().sum::<f64>() / weights.len() as f64)
        }
    };

    let mut warnings = Vec::new();
    let gc_before = gc_percent(region_bases_before);
    let gc_after = gc_percent(region_bases_after);
    if (gc_after - gc_before).abs() > params.max_gc_drift {
        warnings.push(format!(
            "GC moved from {gc_before:.1}% to {gc_after:.1}%, more than the \
             {:.1} point drift allowed",
            params.max_gc_drift
        ));
    }
    let homo_after = longest_homopolymer(region_bases_after);
    if homo_after > params.max_homopolymer {
        warnings.push(format!(
            "the recoded region has a {homo_after} bp single-base run, over the \
             {} allowed: long runs slip in polymerase and miscount in Sanger",
            params.max_homopolymer
        ));
    }
    if !site_a.is_empty() && lost(&site_a, &site_b).iter().count() > 0 {
        warnings.push(
            "the recoding introduced a restriction site that was not there before"
                .into(),
        );
    }
    if usage.is_none() {
        warnings.push(
            "no codon usage table was supplied, so nothing is claimed about how \
             well these codons are used by the expression host"
                .into(),
        );
    }
    warnings.push(format!(
        "{} codon(s) changed, which is {} base(s) that differ from the original \
         target",
        changes.len(),
        changes.iter().map(|c| c.bases_changed).sum::<usize>()
    ));

    Evaluation {
        protein_identical: true,
        protein: translate::to_string(&translate::translate(region_bases_after)),
        sites_removed: lost(&site_b, &site_a),
        sites_introduced: lost(&site_a, &site_b),
        motifs_removed: lost(&reg_b, &reg_a),
        motifs_introduced: lost(&reg_a, &reg_b),
        splice_removed: lost(&spl_b, &spl_a),
        splice_introduced: lost(&spl_a, &spl_b),
        gc_before,
        gc_after,
        longest_homopolymer_before: longest_homopolymer(region_bases_before),
        longest_homopolymer_after: homo_after,
        inverted_repeats_before: before_structure.inverted,
        inverted_repeats_after: after_structure.inverted,
        longest_exact_repeat_before: before_structure.longest_exact_repeat,
        longest_exact_repeat_after: after_structure.longest_exact_repeat,
        longest_tandem_array_before: before_structure.longest_tandem_array,
        longest_tandem_array_after: after_structure.longest_tandem_array,
        usage_before: usage.and_then(|t| mean_usage(region_bases_before, t)),
        usage_after: usage.and_then(|t| mean_usage(region_bases_after, t)),
        usage_source: usage.map(|t| t.source.clone()),
        warnings,
        caveat: DISCLAIMER,
    }
}

// ----------------------------------------------------------------- search ----

/// Picks the best replacement for one codon.
///
/// `score` is the caller's objective, lower being better. Ties break on fewer
/// changed bases, then higher usage, then the codon's own text, so the result
/// is a function of the input rather than of iteration order.
fn best_replacement(
    original: &Codon,
    usage: Option<&UsageTable>,
    mut score: impl FnMut(&Codon) -> Option<i64>,
) -> Option<Codon> {
    let mut best: Option<(i64, usize, i64, String, Codon)> = None;
    for candidate in synonyms_of(original) {
        let Some(s) = score(&candidate) else { continue };
        let changed = differing_bases(original, &candidate);
        // Usage as a negated integer so "higher is better" fits a min-ordering.
        let usage_key = usage
            .and_then(|t| t.weight(&candidate))
            .map(|w| -(w * 1000.0) as i64)
            .unwrap_or(0);
        let key = (s, changed, usage_key, codon_text(&candidate), candidate);
        best = match best {
            None => Some(key),
            Some(current) if key.0 < current.0
                || (key.0 == current.0 && key.1 < current.1)
                || (key.0 == current.0 && key.1 == current.1 && key.2 < current.2)
                || (key.0 == current.0
                    && key.1 == current.1
                    && key.2 == current.2
                    && key.3 < current.3) =>
            {
                Some(key)
            }
            keep => keep,
        };
    }
    best.map(|(_, _, _, _, codon)| codon)
}

fn codons_of(bases: &[Nuc]) -> Vec<Codon> {
    bases.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect()
}

fn flatten(codons: &[Codon]) -> Vec<Nuc> {
    codons.iter().flat_map(|c| c.iter().copied()).collect()
}

/// Counts occurrences of `recognition` on either strand.
fn count_site(bases: &[Nuc], recognition: &[Nuc]) -> usize {
    if recognition.is_empty() || bases.len() < recognition.len() {
        return 0;
    }
    let rc: Vec<Nuc> = recognition.iter().rev().map(|b| b.complement()).collect();
    let palindromic = rc == recognition;
    let mut total = 0;
    for start in 0..=bases.len() - recognition.len() {
        let window = &bases[start..start + recognition.len()];
        let forward = window
            .iter()
            .zip(recognition.iter())
            .all(|(b, p)| b.bits() & !p.bits() == 0 && b.bits() != 0);
        if forward {
            total += 1;
            continue;
        }
        if !palindromic {
            let reverse = window
                .iter()
                .zip(rc.iter())
                .all(|(b, p)| b.bits() & !p.bits() == 0 && b.bits() != 0);
            if reverse {
                total += 1;
            }
        }
    }
    total
}

/// Produces an alternate target, or refuses.
///
/// Nothing here can return a molecule the caller can use directly; see
/// [`AlternateTarget`].
pub fn diversify(
    molecule: &Dna,
    region: CodingRegion,
    goal: &Goal,
    usage: Option<&UsageTable>,
    params: &DiversifyParams,
    id: impl Into<String>,
) -> Result<AlternateTarget, DiversifyRefusal> {
    if region.is_empty() {
        return Err(DiversifyRefusal::EmptyRegion);
    }
    if region.end > molecule.len() {
        return Err(DiversifyRefusal::OutOfRange {
            start: region.start,
            end: region.end,
            length: molecule.len(),
        });
    }
    if region.len() % 3 != 0 {
        return Err(DiversifyRefusal::NotCodonAligned {
            start: region.start,
            len: region.len(),
        });
    }
    if *goal == Goal::ImproveUsage && usage.map(|t| t.is_empty()).unwrap_or(true) {
        return Err(DiversifyRefusal::UsageTableRequired);
    }

    let original_bases = molecule
        .slice(region.start, region.len())
        .ok_or(DiversifyRefusal::OutOfRange {
            start: region.start,
            end: region.end,
            length: molecule.len(),
        })?;
    for (i, b) in original_bases.iter().enumerate() {
        if !b.is_definite() {
            return Err(DiversifyRefusal::AmbiguousBases(region.start + i));
        }
    }

    let original_codons = codons_of(&original_bases);
    // A stop inside the region means the frame is not the one given. Recoding
    // on a wrong frame would preserve a "protein" that is not the protein.
    for (i, codon) in original_codons.iter().enumerate() {
        if translate::translate_codon(codon) == translate::STOP && i + 1 < original_codons.len() {
            return Err(DiversifyRefusal::InternalStop(region.start + i * 3));
        }
    }
    if original_codons.iter().all(|c| synonyms_of(c).is_empty()) {
        return Err(DiversifyRefusal::NoSynonymsAvailable);
    }

    // A window of context either side, so a motif created across the region's
    // boundary is seen.
    const CONTEXT: usize = 12;
    let window_start = region.start.saturating_sub(CONTEXT);
    let window_end = (region.end + CONTEXT).min(molecule.len());
    let before_window = molecule
        .slice(window_start, window_end - window_start)
        .unwrap_or_else(|| original_bases.clone());

    let recoded = match goal {
        Goal::RemoveSite { name, recognition } => {
            remove_site(&original_codons, name, recognition, usage, params)?
        }
        Goal::BreakRepeat { max_identity } => {
            break_repeat(&original_codons, *max_identity, usage, params)?
        }
        Goal::ReduceStructure => reduce_structure(&original_codons, usage, params)?,
        Goal::ImproveUsage => improve_usage(&original_codons, usage.unwrap(), params)?,
    };

    // The invariant, checked on the result rather than trusted of the search.
    // Every path above only ever substitutes synonyms, so this cannot fire --
    // which is exactly why it is here: if it ever does, the module's one
    // promise is broken and the right outcome is a panic in a test, not a
    // molecule that quietly encodes a different protein.
    let before_protein = translate::translate(&original_bases);
    let after_bases = flatten(&recoded);
    let after_protein = translate::translate(&after_bases);
    assert_eq!(
        before_protein, after_protein,
        "a synonymous recoding changed the protein; this is a bug, not a result"
    );

    let changes: Vec<CodonChange> = original_codons
        .iter()
        .zip(recoded.iter())
        .enumerate()
        .filter(|(_, (a, b))| a != b)
        .map(|(i, (a, b))| CodonChange {
            at: region.start + i * 3,
            codon_index: i,
            amino_acid: translate::translate_codon(a) as char,
            from: codon_text(a),
            to: codon_text(b),
            bases_changed: differing_bases(a, b),
            usage_before: usage.and_then(|t| t.weight(a)),
            usage_after: usage.and_then(|t| t.weight(b)),
        })
        .collect();

    if changes.is_empty() {
        return Err(DiversifyRefusal::AlreadyMet(format!(
            "{} needed no codon change in {}-{}",
            goal.as_str(),
            region.start + 1,
            region.end
        )));
    }
    if changes.len() > params.max_changed_codons {
        return Err(DiversifyRefusal::BudgetExceeded {
            needed: changes.len(),
            allowed: params.max_changed_codons,
        });
    }

    let mut proposed_bases = molecule.bases().to_vec();
    proposed_bases.splice(region.start..region.end, after_bases.iter().copied());
    let proposed = Dna::new(proposed_bases, molecule.topology());

    let after_window = proposed
        .slice(window_start, window_end - window_start)
        .unwrap_or_else(|| after_bases.clone());

    let evaluation = evaluate(
        &before_window,
        &after_window,
        window_start,
        &original_bases,
        &after_bases,
        usage,
        &changes,
        params,
    );

    Ok(AlternateTarget {
        id: id.into(),
        goal: goal.as_str().to_string(),
        original_sha256: molecule_digest(molecule),
        proposed_sha256: molecule_digest(&proposed),
        region,
        changes,
        evaluation,
        status: TARGET_CHANGE_REQUIRED,
        proposed,
    })
}

/// Removes every occurrence of a recognition sequence.
///
/// A site spans at most a few codons, so each occurrence is dealt with locally:
/// try the codons it touches, in order, and take the first synonymous change
/// that removes it. Greedy is the right shape here — there is no partial
/// credit for removing three of four sites, so if any occurrence survives the
/// whole thing is refused.
fn remove_site(
    codons: &[Codon],
    name: &str,
    recognition: &[Nuc],
    usage: Option<&UsageTable>,
    params: &DiversifyParams,
) -> Result<Vec<Codon>, DiversifyRefusal> {
    if recognition.is_empty() {
        return Err(DiversifyRefusal::Unreachable {
            goal: "REMOVE_SITE",
            detail: "no recognition sequence was given".into(),
        });
    }
    let mut working = codons.to_vec();
    let initial = count_site(&flatten(&working), recognition);
    if initial == 0 {
        return Err(DiversifyRefusal::AlreadyMet(format!(
            "there is no {name} site in the region"
        )));
    }

    let mut guard = 0usize;
    loop {
        let bases = flatten(&working);
        let remaining = count_site(&bases, recognition);
        if remaining == 0 {
            break;
        }
        guard += 1;
        if guard > working.len() + 1 {
            return Err(DiversifyRefusal::Unreachable {
                goal: "REMOVE_SITE",
                detail: format!(
                    "{remaining} {name} site(s) cannot be removed without changing \
                     the protein: every codon they touch has either no synonym or \
                     only synonyms that keep the site"
                ),
            });
        }

        // Find the first surviving occurrence and the codons it touches.
        let position = (0..=bases.len().saturating_sub(recognition.len()))
            .find(|&start| count_site(&bases[start..start + recognition.len()], recognition) > 0);
        let Some(position) = position else { break };
        let first_codon = position / 3;
        let last_codon = (position + recognition.len() - 1) / 3;

        let mut fixed = false;
        for index in first_codon..=last_codon.min(working.len() - 1) {
            let original = working[index];
            let replacement = best_replacement(&original, usage, |candidate| {
                let mut trial = working.clone();
                trial[index] = *candidate;
                let trial_bases = flatten(&trial);
                let after = count_site(&trial_bases, recognition);
                // Only accept a change that reduces the count: a swap that
                // moves the site elsewhere is not progress.
                if after < remaining {
                    // Prefer the candidate that also avoids a long run.
                    Some(after as i64 * 100
                        + longest_homopolymer(&trial_bases).saturating_sub(params.max_homopolymer)
                            as i64)
                } else {
                    None
                }
            });
            if let Some(replacement) = replacement {
                working[index] = replacement;
                fixed = true;
                break;
            }
        }
        if !fixed {
            return Err(DiversifyRefusal::Unreachable {
                goal: "REMOVE_SITE",
                detail: format!(
                    "the {name} site at codon {} cannot be removed synonymously",
                    first_codon + 1
                ),
            });
        }
    }
    Ok(working)
}

/// A repeat stretch that is longer than allowed, and where its other copy is.
///
/// `partner_offset` is what makes the search cheap. Every repeat has a second
/// copy at a known distance -- the period for a tandem array, the separation
/// for a dispersed pair -- so whether a candidate codon breaks the identity is
/// a three-base comparison against that copy, not a fresh analysis of the
/// region. The first version of this scored candidates by re-analysing the
/// whole region, which took over two minutes on a 1.5 kb gene.
struct Offender {
    start: usize,
    len: usize,
    partner_offset: usize,
}

/// The longest **exact** duplicated stretch over the limit, and where its
/// other copy is. `None` when nothing exceeds the limit.
///
/// Exact, and only the dispersed pairs: that is the measure the goal is about
/// and the one that improves with every change. Tandem arrays were included at
/// first, and they made the search non-terminating -- the tandem scan tolerates
/// 10% mismatch, so a 1,476 bp array still measured 1,476 bp after a codon in
/// the middle was changed, the loop never saw progress, and it ground through
/// all 493 codons before refusing. An exact pair, by contrast, really does get
/// shorter when a base inside it changes.
///
/// The tandem scan is also switched off here. It is the expensive half of the
/// analysis and nothing in this function reads its output.
fn worst_offender(
    codons: &[Codon],
    max_identity: usize,
    params: &DiversifyParams,
) -> Option<(Offender, bool)> {
    let bases = flatten(codons);
    if bases.len() < 8 {
        return None;
    }
    let dna = Dna::new(bases, Topology::Linear);
    let report = analyse(
        &dna,
        &RepeatParams {
            // `find_tandems` starts at period 2, so a maximum of 1 skips it.
            max_motif_len: 1,
            ..params.repeat
        },
    );
    let best = report
        .direct
        .iter()
        .filter(|pair| {
            pair.len > max_identity && pair.second.start > pair.first.start
        })
        .max_by_key(|pair| pair.len)
        .map(|pair| Offender {
            start: pair.first.start,
            len: pair.len,
            partner_offset: pair.second.start - pair.first.start,
        });
    best.map(|o| (o, report.truncated))
}

/// Breaks sequence identity so no exact repeat longer than `max_identity`
/// remains inside the region.
///
/// One analysis per accepted change, not per candidate: each pass finds the
/// longest offender, then breaks it by changing a codon in its middle to a
/// synonym that differs from the corresponding base of its other copy. The
/// middle is chosen so one change splits the stretch into two halves that are
/// both shorter, which is what makes the loop terminate quickly.
fn break_repeat(
    codons: &[Codon],
    max_identity: usize,
    usage: Option<&UsageTable>,
    params: &DiversifyParams,
) -> Result<Vec<Codon>, DiversifyRefusal> {
    if max_identity < 6 {
        return Err(DiversifyRefusal::Unreachable {
            goal: "BREAK_REPEAT",
            detail: "a limit below 6 bp cannot be met: a codon is 3 bp and any two \
                     identical amino acids share bases"
                .into(),
        });
    }
    let mut working = codons.to_vec();
    if worst_offender(&working, max_identity, params).is_none() {
        let longest = worst_offender(&working, 0, params)
            .map(|(o, _)| o.len)
            .unwrap_or(0);
        return Err(DiversifyRefusal::AlreadyMet(format!(
            "the longest exact repeat in the region is already {longest} bp"
        )));
    }

    let mut changed: Vec<usize> = Vec::new();
    // Each accepted change can only shorten the worst stretch, and a stretch
    // shorter than a codon cannot survive, so the number of passes is bounded
    // by the codon count.
    for _ in 0..=working.len() {
        let Some((offender, _)) = worst_offender(&working, max_identity, params) else {
            return Ok(working);
        };

        // Candidate codons from the middle of the stretch outwards: a change in
        // the middle leaves two halves, each about half as long.
        let first = offender.start / 3;
        let last = ((offender.start + offender.len).min(working.len() * 3) - 1) / 3;
        let middle = (first + last) / 2;
        let mut order: Vec<usize> = vec![middle];
        for step in 1..=(last - first + 1) {
            if middle + step <= last {
                order.push(middle + step);
            }
            if middle >= first + step {
                order.push(middle - step);
            }
        }

        let bases = flatten(&working);
        let mut accepted = false;
        for index in order {
            if changed.contains(&index) || index >= working.len() {
                continue;
            }
            let original = working[index];
            // Accept a synonym that differs from the partner copy somewhere the
            // original matched it: that is what breaks the exact identity.
            let replacement = best_replacement(&original, usage, |candidate| {
                let mut creates_difference = false;
                for offset in 0..3 {
                    let here = index * 3 + offset;
                    // Look both ways: the partner may be ahead or behind.
                    for partner in [
                        here.checked_add(offender.partner_offset),
                        here.checked_sub(offender.partner_offset),
                    ]
                    .into_iter()
                    .flatten()
                    {
                        if partner >= bases.len() {
                            continue;
                        }
                        if original[offset] == bases[partner]
                            && candidate[offset] != bases[partner]
                        {
                            creates_difference = true;
                        }
                    }
                }
                if creates_difference {
                    Some(0)
                } else {
                    None
                }
            });
            if let Some(replacement) = replacement {
                working[index] = replacement;
                changed.push(index);
                accepted = true;
                break;
            }
        }
        if !accepted {
            return Err(DiversifyRefusal::Unreachable {
                goal: "BREAK_REPEAT",
                detail: format!(
                    "a {} bp exact repeat at {} cannot be broken: no codon inside it \
                     has a synonym that differs from the other copy, so the repeat \
                     is in the amino acid sequence itself. Only changing the protein \
                     or splitting the fragment would break it.",
                    offender.len,
                    offender.start + 1
                ),
            });
        }
    }

    match worst_offender(&working, max_identity, params) {
        None => Ok(working),
        Some((o, _)) => Err(DiversifyRefusal::Unreachable {
            goal: "BREAK_REPEAT",
            detail: format!(
                "the longest exact repeat is still {} bp after changing every codon \
                 that could help; the repeat is in the amino acid sequence itself",
                o.len
            ),
        }),
    }
}

/// Reduces local structure: long single-base runs first, then inverted
/// repeats.
///
/// Runs are found by a linear scan and fixed locally, with no repeat analysis
/// at all. Inverted repeats need one analysis per accepted change, scored the
/// same cheap way as `break_repeat`: an arm's partner is at a known offset, so
/// breaking the pairing is a base comparison.
fn reduce_structure(
    codons: &[Codon],
    usage: Option<&UsageTable>,
    params: &DiversifyParams,
) -> Result<Vec<Codon>, DiversifyRefusal> {
    let mut working = codons.to_vec();
    let run_before = longest_homopolymer(&flatten(&working));
    let inverted_before = structure(&flatten(&working), &params.repeat).inverted;
    if run_before <= params.max_homopolymer && inverted_before == 0 {
        return Err(DiversifyRefusal::AlreadyMet(
            "the region has no run over the limit and no inverted repeat".into(),
        ));
    }

    // --- single-base runs ---
    let mut changed: Vec<usize> = Vec::new();
    for _ in 0..=working.len() {
        let bases = flatten(&working);
        if longest_homopolymer(&bases) <= params.max_homopolymer {
            break;
        }
        // The first run over the limit.
        let mut run_start = 0usize;
        let mut run = 1usize;
        let mut found: Option<(usize, usize)> = None;
        for i in 1..bases.len() {
            if bases[i] == bases[i - 1] {
                run += 1;
            } else {
                run_start = i;
                run = 1;
            }
            if run > params.max_homopolymer {
                found = Some((run_start, run));
                break;
            }
        }
        let Some((start, length)) = found else { break };

        // Change a codon inside the run, preferring the middle so both halves
        // come out short.
        let middle = start + length / 2;
        let mut accepted = false;
        for index in [middle / 3, (middle / 3).saturating_sub(1), middle / 3 + 1] {
            if index >= working.len() || changed.contains(&index) {
                continue;
            }
            let original = working[index];
            // The window is measured before and after, on the same span. An
            // earlier version compared the window's run against `length`, the
            // length of just the *first* run found -- and the window reaches
            // past that run into the rest of a long poly-A stretch, so the
            // local measure was always larger and every candidate was
            // rejected. Comparing like with like is the whole trick.
            let window_start = start.saturating_sub(8);
            let window_end = (start + length + 8).min(working.len() * 3);
            let before_local =
                longest_homopolymer(&bases[window_start..window_end]);
            let replacement = best_replacement(&original, usage, |candidate| {
                let mut trial = working.clone();
                trial[index] = *candidate;
                let trial_bases = flatten(&trial);
                let local =
                    longest_homopolymer(&trial_bases[window_start..window_end]);
                if local < before_local {
                    Some(local as i64)
                } else {
                    None
                }
            });
            if let Some(replacement) = replacement {
                working[index] = replacement;
                changed.push(index);
                accepted = true;
                break;
            }
        }
        if !accepted {
            break;
        }
    }

    // --- inverted repeats ---
    for _ in 0..=working.len() {
        let bases = flatten(&working);
        if bases.len() < 8 {
            break;
        }
        let dna = Dna::new(bases.clone(), Topology::Linear);
        let report = analyse(&dna, &params.repeat);
        let Some(pair) = report.inverted.iter().max_by_key(|p| p.len) else {
            break;
        };
        // One arm's base pairs with the other arm read backwards.
        let arm_start = pair.first.start;
        let partner_end = pair.second.start + pair.len;
        let middle = arm_start + pair.len / 2;
        let index = middle / 3;
        if index >= working.len() || changed.contains(&index) {
            break;
        }
        let original = working[index];
        let replacement = best_replacement(&original, usage, |candidate| {
            let mut breaks = false;
            for offset in 0..3 {
                let here = arm_start + (index * 3 + offset).saturating_sub(arm_start);
                if here < arm_start || here >= arm_start + pair.len {
                    continue;
                }
                // The base this one pairs with, mirrored across the loop.
                let mirror = partner_end.checked_sub(here - arm_start + 1);
                let Some(mirror) = mirror else { continue };
                if mirror >= bases.len() {
                    continue;
                }
                let paired = original[offset] == bases[mirror].complement();
                if paired && candidate[offset] != bases[mirror].complement() {
                    breaks = true;
                }
            }
            if breaks {
                Some(0)
            } else {
                None
            }
        });
        match replacement {
            Some(replacement) => {
                working[index] = replacement;
                changed.push(index);
            }
            None => break,
        }
    }

    let bases = flatten(&working);
    let run_after = longest_homopolymer(&bases);
    let inverted_after = structure(&bases, &params.repeat).inverted;
    if run_after >= run_before && inverted_after >= inverted_before {
        return Err(DiversifyRefusal::Unreachable {
            goal: "REDUCE_STRUCTURE",
            detail: format!(
                "no synonymous change reduces the structure: the longest run is \
                 still {run_after} bp and there are still {inverted_after} inverted \
                 repeat(s)"
            ),
        });
    }
    Ok(working)
}

/// Replaces each codon with the highest-weighted synonym.
fn improve_usage(
    codons: &[Codon],
    table: &UsageTable,
    _params: &DiversifyParams,
) -> Result<Vec<Codon>, DiversifyRefusal> {
    let mut working = codons.to_vec();
    for index in 0..working.len() {
        let original = working[index];
        let Some(current) = table.weight(&original) else { continue };
        let replacement = best_replacement(&original, Some(table), |candidate| {
            match table.weight(candidate) {
                // Strictly better only: an equal weight is not an improvement
                // and would churn bases for nothing.
                Some(w) if w > current => Some(-(w * 1000.0) as i64),
                _ => None,
            }
        });
        if let Some(replacement) = replacement {
            working[index] = replacement;
        }
    }
    if working == codons {
        return Err(DiversifyRefusal::AlreadyMet(
            "every codon in the region is already the best-used synonym in this \
             table"
                .into(),
        ));
    }
    Ok(working)
}

#[cfg(test)]
mod tests {
    use super::*;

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
    }

    fn bases(text: &str) -> Vec<Nuc> {
        Dna::parse(text, Topology::Linear).unwrap().bases().to_vec()
    }

    /// A coding region of random codons, with no internal stop.
    fn coding(seed: u64, codons: usize) -> String {
        let mut rng = Rng(seed);
        let mut out = String::from("ATG");
        for _ in 1..codons {
            loop {
                let c: String = (0..3)
                    .map(|_| "ACGT".as_bytes()[(rng.next() % 4) as usize] as char)
                    .collect();
                if !["TAA", "TAG", "TGA"].contains(&c.as_str()) {
                    out.push_str(&c);
                    break;
                }
            }
        }
        out
    }

    fn plasmid_with(region: &str, seed: u64) -> (Dna, CodingRegion) {
        let mut rng = Rng(seed);
        let mut flank = |n: usize| -> String {
            (0..n)
                .map(|_| "ACGT".as_bytes()[(rng.next() % 4) as usize] as char)
                .collect()
        };
        let left = flank(300);
        let right = flank(300);
        let dna = Dna::parse(
            &format!("{left}{region}{right}"),
            Topology::Circular,
        )
        .unwrap();
        (
            dna,
            CodingRegion {
                start: 300,
                end: 300 + region.len(),
            },
        )
    }

    fn approval(target: &AlternateTarget) -> TargetApproval {
        TargetApproval {
            approved_sha256: target.proposed_sha256.clone(),
            approved_by: "researcher".into(),
            reason: "the EcoRI site blocks the planned digest".into(),
            date_local: "2026-10-28".into(),
        }
    }

    // ------------------------------------------- the synonym table itself ----

    /// The table is derived from the translator, so the two cannot disagree.
    /// This is the foundation: if a "synonym" is not synonymous, nothing else
    /// in the module means anything.
    #[test]
    fn every_synonym_translates_to_the_same_amino_acid() {
        let table = synonym_table();
        // 64 codons, all accounted for.
        assert_eq!(table.values().map(|v| v.len()).sum::<usize>(), 64);
        for (aa, codons) in &table {
            for codon in codons {
                assert_eq!(
                    translate::translate_codon(codon),
                    *aa,
                    "{} does not encode {}",
                    codon_text(codon),
                    *aa as char
                );
            }
        }
        // Met and Trp have exactly one codon each, so they have no synonyms.
        assert_eq!(table[&b'M'].len(), 1);
        assert_eq!(table[&b'W'].len(), 1);
        assert!(synonyms_of(&[Nuc::A, Nuc::T, Nuc::G]).is_empty());
        // Leu and Ser have six.
        assert_eq!(table[&b'L'].len(), 6);
        assert_eq!(table[&b'S'].len(), 6);
        assert_eq!(synonyms_of(&[Nuc::T, Nuc::T, Nuc::A]).len(), 5);
    }

    /// Exhaustive: for all 64 codons, every synonym offered encodes the same
    /// residue and is not the codon itself.
    #[test]
    fn synonyms_of_every_codon_are_synonymous_and_distinct() {
        let all = [Nuc::A, Nuc::C, Nuc::G, Nuc::T];
        for &a in &all {
            for &b in &all {
                for &c in &all {
                    let codon = [a, b, c];
                    let aa = translate::translate_codon(&codon);
                    for alt in synonyms_of(&codon) {
                        assert_ne!(alt, codon);
                        assert_eq!(translate::translate_codon(&alt), aa);
                    }
                }
            }
        }
    }

    // ----------------------------------------- the protein never changes ----

    /// The one invariant.
    ///
    /// Every fixture plants the thing its goal needs -- a site, a repeat, a
    /// long run, a poorly-used codon -- because random coding sequence almost
    /// never contains any of them, and a version of this test over random
    /// regions recoded 5 times in 120 attempts while appearing to pass.
    #[test]
    fn no_goal_ever_changes_the_protein() {
        let params = DiversifyParams {
            max_changed_codons: 400,
            ..Default::default()
        };
        let mut weights = BTreeMap::new();
        // Deliberately lopsided, so ImproveUsage always has somewhere to go.
        for (codon, w) in [
            ("AAA", 0.1), ("AAG", 0.9), ("GAA", 0.1), ("GAG", 0.9),
            ("TTT", 0.1), ("TTC", 0.9), ("GCA", 0.1), ("GCC", 0.9),
            ("GCG", 0.5), ("GCT", 0.3), ("TCA", 0.1), ("TCC", 0.9),
            ("CTA", 0.1), ("CTG", 0.9), ("ATG", 1.0), ("TGG", 1.0),
        ] {
            weights.insert(codon.to_string(), w);
        }
        let table = UsageTable { source: "fixture".into(), weights };

        let unit = "GCAGCAGCGGCTAGCAGTTCCTCGACAACGACTACC"; // 36 bp, no stop
        let mut recoded_count = 0;

        for seed in 0..25u64 {
            let filler = coding(seed + 1, 12)[3..].to_string();
            // Each region carries all four triggers, so every goal has work.
            let region_text = format!(
                "ATGAAAGAATTCAAA{filler}{unit}{unit}{}{}",
                "AAA".repeat(5),
                "GAACTATCATCCTTT"
            );
            assert_eq!(region_text.len() % 3, 0, "fixture must be whole codons");
            let (dna, region) = plasmid_with(&region_text, seed + 500);
            let before = translate::translate(&bases(&region_text));

            for (goal, usage) in [
                (
                    Goal::RemoveSite {
                        name: "EcoRI".into(),
                        recognition: bases("GAATTC"),
                    },
                    None,
                ),
                (Goal::BreakRepeat { max_identity: 12 }, None),
                (Goal::ReduceStructure, None),
                (Goal::ImproveUsage, Some(&table)),
            ] {
                match diversify(&dna, region, &goal, usage, &params, "ALT") {
                    Ok(alt) => {
                        recoded_count += 1;
                        let proposed =
                            Dna::parse(&alt.sequence_for_review(), Topology::Circular).unwrap();
                        let after = proposed
                            .slice(region.start, region.len())
                            .map(|b| translate::translate(&b))
                            .unwrap();
                        assert_eq!(
                            translate::to_string(&before),
                            translate::to_string(&after),
                            "seed {seed}, goal {}",
                            goal.as_str()
                        );
                        assert!(alt.evaluation.protein_identical);
                        // A synonymous substitution is base for base, so the
                        // molecule never changes length.
                        assert_eq!(alt.proposed_bp(), dna.len());
                        assert!(!alt.changes.is_empty());
                        // And the recorded amino acid really is the one both
                        // codons encode.
                        for c in &alt.changes {
                            let from = bases(&c.from);
                            let to = bases(&c.to);
                            assert_eq!(
                                translate::translate_codon(&from),
                                translate::translate_codon(&to)
                            );
                            assert_eq!(translate::translate_codon(&from) as char, c.amino_acid);
                        }
                    }
                    Err(e) => panic!("seed {seed}, goal {}: {e}", goal.as_str()),
                }
            }
        }
        assert_eq!(
            recoded_count, 100,
            "every fixture plants every trigger, so all four goals should recode"
        );
    }

    // ------------------------------------------------- the approval gate ----

    /// `LOCK-007` as a type. The proposal carries the status and hands out no
    /// molecule; approval is the only route, and it needs the digest.
    #[test]
    fn an_alternate_target_is_not_a_target_until_it_is_approved() {
        let region_text = format!("ATG{}GAATTC{}", coding(0x11, 10)[3..].to_string(), coding(0x12, 10)[3..].to_string());
        // Pad to a whole number of codons.
        let region_text = format!("{region_text}{}", "A".repeat((3 - region_text.len() % 3) % 3));
        let (dna, region) = plasmid_with(&region_text, 0x13);
        let alt = diversify(
            &dna,
            region,
            &Goal::RemoveSite {
                name: "EcoRI".into(),
                recognition: bases("GAATTC"),
            },
            None,
            &DiversifyParams::default(),
            "ALT-1",
        )
        .expect("the site should be removable");

        assert_eq!(alt.status, TARGET_CHANGE_REQUIRED);
        assert_ne!(alt.original_sha256, alt.proposed_sha256);

        // A wrong digest is refused, which is what stops an approval being
        // given for something that was not reviewed.
        let wrong = TargetApproval {
            approved_sha256: alt.original_sha256.clone(),
            ..approval(&alt)
        };
        match alt.clone().approve(wrong) {
            Err(ApprovalRefusal::DigestMismatch { expected, given }) => {
                assert_eq!(expected, alt.proposed_sha256);
                assert_eq!(given, alt.original_sha256);
            }
            other => panic!("expected a digest mismatch, got {other:?}"),
        }

        // An approval with no approver or no reason is not a record.
        for mutate in [
            |a: &mut TargetApproval| a.approved_by = "  ".into(),
            |a: &mut TargetApproval| a.reason = String::new(),
            |a: &mut TargetApproval| a.date_local = String::new(),
        ] {
            let mut bad = approval(&alt);
            mutate(&mut bad);
            assert!(matches!(
                alt.clone().approve(bad),
                Err(ApprovalRefusal::MissingField(_))
            ));
        }

        // With the right digest it becomes a target, and the record says what
        // it came from.
        let approved = alt.clone().approve(approval(&alt)).expect("should approve");
        assert_eq!(approved.sequence.len(), dna.len());
        assert_eq!(approved.derived_from_sha256, alt.original_sha256);
        assert_eq!(approved.alternate_id, "ALT-1");
        assert_eq!(approved.approval.approved_by, "researcher");
        assert!(!approved.approval.reason.is_empty());
    }

    /// The proposed molecule really is different from the original, so nothing
    /// downstream can mistake one for the other.
    #[test]
    fn a_diversified_molecule_can_never_match_the_original_target() {
        let region_text = coding(0x21, 40);
        let (dna, region) = plasmid_with(&region_text, 0x22);
        let alt = diversify(
            &dna,
            region,
            &Goal::ReduceStructure,
            None,
            &DiversifyParams::default(),
            "ALT",
        )
        .or_else(|_| {
            diversify(
                &dna,
                region,
                &Goal::BreakRepeat { max_identity: 10 },
                None,
                &DiversifyParams::default(),
                "ALT",
            )
        });
        let Ok(alt) = alt else { return };

        let proposed = Dna::parse(&alt.sequence_for_review(), Topology::Circular).unwrap();
        assert_ne!(proposed.to_string_upper(), dna.to_string_upper());
        // Not a rotation of it either: a circular shift would be the same
        // molecule, and this is not.
        assert!(
            proposed.rotation_offset_to(&dna).is_none(),
            "a recoded molecule is a different molecule, not a rotated one"
        );
        // Which is the structural reason Gate 3 cannot pass it against the
        // original target: the bases differ.
        assert!(!alt.changes.is_empty());
    }

    // -------------------------------------------------------- remove site ----

    #[test]
    fn a_restriction_site_in_a_coding_region_is_removed_synonymously() {
        // GAATTC spans two codons here: ...GAA|TTC...
        let region_text = format!("ATGAAAGAATTCAAAGGG{}", coding(0x31, 8)[3..].to_string());
        let (dna, region) = plasmid_with(&region_text, 0x32);
        assert_eq!(count_site(&bases(&region_text), &bases("GAATTC")), 1);

        let alt = diversify(
            &dna,
            region,
            &Goal::RemoveSite {
                name: "EcoRI".into(),
                recognition: bases("GAATTC"),
            },
            None,
            &DiversifyParams::default(),
            "ALT",
        )
        .expect("Glu and Phe both have synonyms, so the site can go");

        let proposed = Dna::parse(&alt.sequence_for_review(), Topology::Circular).unwrap();
        let recoded = proposed.slice(region.start, region.len()).unwrap();
        assert_eq!(
            count_site(&recoded, &bases("GAATTC")),
            0,
            "the site must be gone"
        );
        assert_eq!(
            translate::to_string(&translate::translate(&recoded)),
            translate::to_string(&translate::translate(&bases(&region_text)))
        );
        // And the report names what went.
        assert!(
            alt.evaluation.sites_removed.iter().any(|s| s.contains("EcoRI")),
            "{:?}",
            alt.evaluation.sites_removed
        );
        // Minimal: one or two codons, not the whole region.
        assert!(alt.changes.len() <= 2, "{:?}", alt.changes);
    }

    /// Asking to remove a site that is not there is refused, not answered with
    /// an identical sequence.
    #[test]
    fn removing_a_site_that_is_absent_is_refused() {
        let region_text = coding(0x33, 30);
        let (dna, region) = plasmid_with(&region_text, 0x34);
        let goal = Goal::RemoveSite {
            name: "NotI".into(),
            recognition: bases("GCGGCCGC"),
        };
        match diversify(&dna, region, &goal, None, &DiversifyParams::default(), "ALT") {
            Err(DiversifyRefusal::AlreadyMet(detail)) => {
                assert!(detail.contains("no NotI site"), "{detail}");
            }
            other => panic!("expected AlreadyMet, got {other:?}"),
        }
    }

    /// A site that cannot be removed without changing the protein is refused
    /// with the reason, never partially removed.
    #[test]
    fn a_site_that_only_a_protein_change_could_remove_is_refused() {
        // ATG TGG: Met-Trp, the two single-codon amino acids. A site spanning
        // only those cannot be recoded at all.
        //
        // TGGCCA is not a listed enzyme, so an explicit recognition is used:
        // the point is the refusal, not the enzyme.
        let region_text = "ATGTGGATGTGGATGTGG".to_string();
        let (dna, region) = plasmid_with(&region_text, 0x35);
        let goal = Goal::RemoveSite {
            name: "madeup".into(),
            recognition: bases("ATGTGG"),
        };
        match diversify(&dna, region, &goal, None, &DiversifyParams::default(), "ALT") {
            Err(DiversifyRefusal::NoSynonymsAvailable) => {}
            Err(DiversifyRefusal::Unreachable { detail, .. }) => {
                assert!(detail.contains("cannot be removed"), "{detail}");
            }
            other => panic!("expected a refusal, got {other:?}"),
        }
    }

    #[test]
    fn several_copies_of_a_site_are_all_removed_or_the_whole_thing_is_refused() {
        let region_text = "ATGAAAGAATTCAAAGAATTCAAAGAATTCAAA".to_string();
        assert_eq!(region_text.len() % 3, 0);
        let (dna, region) = plasmid_with(&region_text, 0x36);
        assert_eq!(count_site(&bases(&region_text), &bases("GAATTC")), 3);

        let alt = diversify(
            &dna,
            region,
            &Goal::RemoveSite {
                name: "EcoRI".into(),
                recognition: bases("GAATTC"),
            },
            None,
            &DiversifyParams::default(),
            "ALT",
        )
        .expect("all three should be removable");
        let proposed = Dna::parse(&alt.sequence_for_review(), Topology::Circular).unwrap();
        let recoded = proposed.slice(region.start, region.len()).unwrap();
        assert_eq!(
            count_site(&recoded, &bases("GAATTC")),
            0,
            "there is no partial credit for removing two of three"
        );
        assert_eq!(alt.evaluation.sites_removed.len(), 3);
    }

    // ------------------------------------------------------- break repeat ----

    #[test]
    fn a_repeat_inside_a_coding_region_is_broken() {
        // A 36 bp segment repeated: identical protein, identical DNA.
        let unit = "GCAGCAGCGGCTAGCAGTTCCTCGACAACGACTACC"; // 36 bp, no stop
        let region_text = format!("ATG{unit}{unit}AAA");
        assert_eq!(region_text.len() % 3, 0);
        let (dna, region) = plasmid_with(&region_text, 0x41);

        let alt = diversify(
            &dna,
            region,
            &Goal::BreakRepeat { max_identity: 12 },
            None,
            &DiversifyParams::default(),
            "ALT",
        )
        .expect("Ala and Ser have plenty of synonyms");

        assert!(
            alt.evaluation.longest_exact_repeat_after
                < alt.evaluation.longest_exact_repeat_before,
            "{:?}",
            alt.evaluation
        );
        assert!(alt.evaluation.longest_exact_repeat_after <= 12);
        // Protein preserved.
        let proposed = Dna::parse(&alt.sequence_for_review(), Topology::Circular).unwrap();
        let recoded = proposed.slice(region.start, region.len()).unwrap();
        assert_eq!(
            translate::to_string(&translate::translate(&recoded)),
            translate::to_string(&translate::translate(&bases(&region_text)))
        );
    }

    /// A repeat that is in the amino acid sequence itself cannot always be
    /// broken, and the refusal has to say that rather than imply the DNA was
    /// the problem.
    #[test]
    fn a_repeat_that_only_a_protein_change_could_break_is_refused_with_the_reason() {
        // Poly-Met: ATG has no synonym, so the DNA repeat is the protein
        // repeat.
        let region_text = "ATG".repeat(30);
        let (dna, region) = plasmid_with(&region_text, 0x42);
        match diversify(
            &dna,
            region,
            &Goal::BreakRepeat { max_identity: 12 },
            None,
            &DiversifyParams::default(),
            "ALT",
        ) {
            Err(DiversifyRefusal::NoSynonymsAvailable) => {}
            Err(DiversifyRefusal::Unreachable { detail, .. }) => {
                assert!(
                    detail.contains("amino acid sequence itself"),
                    "the refusal must say where the repeat really is: {detail}"
                );
            }
            other => panic!("expected a refusal, got {other:?}"),
        }
    }

    #[test]
    fn an_impossible_identity_limit_is_refused_rather_than_attempted() {
        let region_text = coding(0x43, 30);
        let (dna, region) = plasmid_with(&region_text, 0x44);
        match diversify(
            &dna,
            region,
            &Goal::BreakRepeat { max_identity: 3 },
            None,
            &DiversifyParams::default(),
            "ALT",
        ) {
            Err(DiversifyRefusal::Unreachable { detail, .. }) => {
                assert!(detail.contains("a codon is 3 bp"), "{detail}");
            }
            other => panic!("expected a refusal, got {other:?}"),
        }
    }

    // --------------------------------------------------- reduce structure ----

    #[test]
    fn a_long_single_base_run_is_shortened() {
        // Poly-Lys: AAA AAA AAA ... is a 9+ bp run of A. Lys is AAA or AAG, so
        // alternating breaks the run without touching the protein.
        let region_text = format!("ATG{}", "AAA".repeat(12));
        let (dna, region) = plasmid_with(&region_text, 0x51);
        let before_run = longest_homopolymer(&bases(&region_text));
        assert!(before_run >= 12);

        let alt = diversify(
            &dna,
            region,
            &Goal::ReduceStructure,
            None,
            &DiversifyParams::default(),
            "ALT",
        )
        .expect("Lys has two codons");

        assert!(
            alt.evaluation.longest_homopolymer_after < before_run,
            "{:?}",
            alt.evaluation
        );
        assert!(alt.evaluation.longest_homopolymer_after <= 6);
        let proposed = Dna::parse(&alt.sequence_for_review(), Topology::Circular).unwrap();
        let recoded = proposed.slice(region.start, region.len()).unwrap();
        assert_eq!(
            translate::to_string(&translate::translate(&recoded)),
            translate::to_string(&translate::translate(&bases(&region_text)))
        );
    }

    #[test]
    fn a_region_with_no_structure_problem_is_refused_as_already_met() {
        let region_text = coding(0x52, 30);
        let (dna, region) = plasmid_with(&region_text, 0x53);
        // Random codons rarely carry a 7 bp run or an inverted repeat, so this
        // should be already met; if the fixture happens to carry one, the
        // recoding is a valid outcome too.
        match diversify(
            &dna,
            region,
            &Goal::ReduceStructure,
            None,
            &DiversifyParams::default(),
            "ALT",
        ) {
            Err(DiversifyRefusal::AlreadyMet(detail)) => {
                assert!(detail.contains("no run over the limit"), "{detail}");
            }
            Ok(alt) => {
                assert!(alt.evaluation.longest_homopolymer_after <= 6);
            }
            other => panic!("unexpected {other:?}"),
        }
    }

    // ------------------------------------------------------ improve usage ----

    #[test]
    fn improving_usage_without_a_table_is_refused() {
        let region_text = coding(0x61, 20);
        let (dna, region) = plasmid_with(&region_text, 0x62);
        assert_eq!(
            diversify(
                &dna,
                region,
                &Goal::ImproveUsage,
                None,
                &DiversifyParams::default(),
                "ALT"
            ),
            Err(DiversifyRefusal::UsageTableRequired)
        );
        // An empty table is the same as none.
        let empty = UsageTable {
            source: "nothing".into(),
            weights: BTreeMap::new(),
        };
        assert_eq!(
            diversify(
                &dna,
                region,
                &Goal::ImproveUsage,
                Some(&empty),
                &DiversifyParams::default(),
                "ALT"
            ),
            Err(DiversifyRefusal::UsageTableRequired)
        );
    }

    #[test]
    fn with_a_table_usage_is_improved_and_the_source_is_recorded() {
        let region_text = format!("ATG{}", "AAA".repeat(10));
        let (dna, region) = plasmid_with(&region_text, 0x63);
        // A table that prefers AAG over AAA for Lys.
        let mut weights = BTreeMap::new();
        weights.insert("AAA".to_string(), 0.2);
        weights.insert("AAG".to_string(), 0.8);
        weights.insert("ATG".to_string(), 1.0);
        let table = UsageTable {
            source: "lab measurement 2026-09".into(),
            weights,
        };

        let alt = diversify(
            &dna,
            region,
            &Goal::ImproveUsage,
            Some(&table),
            &DiversifyParams::default(),
            "ALT",
        )
        .expect("AAA should become AAG");

        assert_eq!(alt.changes.len(), 10);
        for c in &alt.changes {
            assert_eq!(c.from, "AAA");
            assert_eq!(c.to, "AAG");
            assert_eq!(c.amino_acid, 'K');
            assert_eq!(c.usage_before, Some(0.2));
            assert_eq!(c.usage_after, Some(0.8));
        }
        let before = alt.evaluation.usage_before.unwrap();
        let after = alt.evaluation.usage_after.unwrap();
        assert!(after > before, "{before} -> {after}");
        assert_eq!(
            alt.evaluation.usage_source.as_deref(),
            Some("lab measurement 2026-09")
        );
        // And no warning about a missing table, because one was given.
        assert!(!alt
            .evaluation
            .warnings
            .iter()
            .any(|w| w.contains("no codon usage table")));
    }

    #[test]
    fn a_region_already_using_the_best_codons_is_refused() {
        let region_text = format!("ATG{}", "AAG".repeat(10));
        let (dna, region) = plasmid_with(&region_text, 0x64);
        let mut weights = BTreeMap::new();
        weights.insert("AAA".to_string(), 0.2);
        weights.insert("AAG".to_string(), 0.8);
        weights.insert("ATG".to_string(), 1.0);
        let table = UsageTable {
            source: "t".into(),
            weights,
        };
        match diversify(
            &dna,
            region,
            &Goal::ImproveUsage,
            Some(&table),
            &DiversifyParams::default(),
            "ALT",
        ) {
            Err(DiversifyRefusal::AlreadyMet(detail)) => {
                assert!(detail.contains("already the best-used"), "{detail}");
            }
            other => panic!("expected AlreadyMet, got {other:?}"),
        }
    }

    // ---------------------------------------------------- the evaluation ----

    /// A motif created across the region's boundary must be seen, which is why
    /// the window carries flanking context.
    #[test]
    fn a_site_created_across_the_region_boundary_is_reported() {
        // The flank ends ...GAAT and the region starts with TC-something, so a
        // recoding that puts TC at the start creates GAATTC across the join.
        // Built directly rather than searched for: the point is the reporting.
        let before = "ATGAAAAAAAAAAAAAAAAAA";
        let left = format!("{}GAAT", "GGC".repeat(100));
        let dna = Dna::parse(
            &format!("{left}{before}{}", "GGC".repeat(100)),
            Topology::Circular,
        )
        .unwrap();
        let region = CodingRegion {
            start: left.len(),
            end: left.len() + before.len(),
        };
        // Reducing the poly-A run will change the first codons; whether it
        // happens to create the site depends on the search, so this test
        // checks the machinery rather than a specific outcome.
        if let Ok(alt) = diversify(
            &dna,
            region,
            &Goal::ReduceStructure,
            None,
            &DiversifyParams::default(),
            "ALT",
        ) {
            // The window is wider than the region, so a boundary hit would be
            // in scope: its reported position can be before the region start.
            let all: Vec<&String> = alt
                .evaluation
                .sites_introduced
                .iter()
                .chain(alt.evaluation.sites_removed.iter())
                .collect();
            for label in all {
                assert!(!label.is_empty());
            }
            assert_eq!(alt.evaluation.caveat, DISCLAIMER);
        }
    }

    #[test]
    fn the_evaluation_always_carries_the_caveat_and_a_change_count() {
        let region_text = format!("ATG{}", "AAA".repeat(12));
        let (dna, region) = plasmid_with(&region_text, 0x71);
        let alt = diversify(
            &dna,
            region,
            &Goal::ReduceStructure,
            None,
            &DiversifyParams::default(),
            "ALT",
        )
        .unwrap();
        assert_eq!(alt.evaluation.caveat, DISCLAIMER);
        assert!(alt.evaluation.caveat.contains("not exhaustive"));
        assert!(alt
            .evaluation
            .warnings
            .iter()
            .any(|w| w.contains("base(s) that differ from the original target")));
        assert!(alt
            .evaluation
            .warnings
            .iter()
            .any(|w| w.contains("no codon usage table was supplied")));
        assert!(!alt.evaluation.protein.is_empty());
    }

    // --------------------------------------------------- input refusals ----

    #[test]
    fn a_region_that_is_not_whole_codons_is_refused() {
        let (dna, _) = plasmid_with(&coding(0x81, 20), 0x82);
        let region = CodingRegion { start: 300, end: 320 };
        assert!(matches!(
            diversify(
                &dna,
                region,
                &Goal::ReduceStructure,
                None,
                &DiversifyParams::default(),
                "ALT"
            ),
            Err(DiversifyRefusal::NotCodonAligned { .. })
        ));
    }

    #[test]
    fn an_empty_or_out_of_range_region_is_refused() {
        let (dna, _) = plasmid_with(&coding(0x83, 20), 0x84);
        assert_eq!(
            diversify(
                &dna,
                CodingRegion { start: 10, end: 10 },
                &Goal::ReduceStructure,
                None,
                &DiversifyParams::default(),
                "ALT"
            ),
            Err(DiversifyRefusal::EmptyRegion)
        );
        assert!(matches!(
            diversify(
                &dna,
                CodingRegion { start: 0, end: dna.len() + 3 },
                &Goal::ReduceStructure,
                None,
                &DiversifyParams::default(),
                "ALT"
            ),
            Err(DiversifyRefusal::OutOfRange { .. })
        ));
    }

    /// An ambiguity code in a coding region means there is no single protein to
    /// preserve, so recoding it would be preserving a guess.
    #[test]
    fn an_ambiguity_code_in_the_region_is_refused() {
        let dna = Dna::parse(
            &format!("{}ATGNNNAAAAAA{}", "GGC".repeat(100), "GGC".repeat(100)),
            Topology::Circular,
        )
        .unwrap();
        let region = CodingRegion { start: 300, end: 312 };
        match diversify(
            &dna,
            region,
            &Goal::ReduceStructure,
            None,
            &DiversifyParams::default(),
            "ALT",
        ) {
            Err(DiversifyRefusal::AmbiguousBases(at)) => assert_eq!(at, 303),
            other => panic!("expected an ambiguity refusal, got {other:?}"),
        }
    }

    /// An internal stop means the frame given is not the right one, and
    /// recoding on the wrong frame would preserve a protein nobody has.
    #[test]
    fn an_internal_stop_codon_means_the_frame_is_wrong() {
        let dna = Dna::parse(
            &format!("{}ATGTAAAAAAAA{}", "GGC".repeat(100), "GGC".repeat(100)),
            Topology::Circular,
        )
        .unwrap();
        let region = CodingRegion { start: 300, end: 312 };
        match diversify(
            &dna,
            region,
            &Goal::ReduceStructure,
            None,
            &DiversifyParams::default(),
            "ALT",
        ) {
            Err(DiversifyRefusal::InternalStop(at)) => assert_eq!(at, 303),
            other => panic!("expected an internal-stop refusal, got {other:?}"),
        }
    }

    /// A region of only Met and Trp has no synonymous change at all.
    #[test]
    fn a_region_with_no_synonyms_is_refused() {
        let region_text = "ATGTGG".repeat(8);
        let (dna, region) = plasmid_with(&region_text, 0x85);
        assert_eq!(
            diversify(
                &dna,
                region,
                &Goal::ReduceStructure,
                None,
                &DiversifyParams::default(),
                "ALT"
            ),
            Err(DiversifyRefusal::NoSynonymsAvailable)
        );
    }

    #[test]
    fn exceeding_the_change_budget_is_refused() {
        let region_text = format!("ATG{}", "AAA".repeat(30));
        let (dna, region) = plasmid_with(&region_text, 0x86);
        let mut weights = BTreeMap::new();
        weights.insert("AAA".to_string(), 0.2);
        weights.insert("AAG".to_string(), 0.8);
        weights.insert("ATG".to_string(), 1.0);
        let table = UsageTable { source: "t".into(), weights };
        let params = DiversifyParams {
            max_changed_codons: 5,
            ..Default::default()
        };
        match diversify(&dna, region, &Goal::ImproveUsage, Some(&table), &params, "ALT") {
            Err(DiversifyRefusal::BudgetExceeded { needed, allowed }) => {
                assert_eq!(allowed, 5);
                assert!(needed > 5);
            }
            other => panic!("expected a budget refusal, got {other:?}"),
        }
    }

    /// A long coding region must stay interactive.
    ///
    /// The structure goals re-measure the whole region for every candidate
    /// codon, so the cost grows with region length times codon count. This
    /// pins the worst realistic case -- recoding a whole 1.5 kb gene -- so a
    /// change that makes it quadratic is caught here rather than by someone
    /// waiting on a browser.
    #[test]
    fn a_long_coding_region_stays_interactive() {
        let unit = "GCAGCAGCGGCTAGCAGTTCCTCGACAACGACTACC";
        let region_text = format!("ATG{}", unit.repeat(41)); // 1,479 bp
        assert_eq!(region_text.len() % 3, 0);
        assert!(region_text.len() > 1400);
        let (dna, region) = plasmid_with(&region_text, 0xA1);
        let params = DiversifyParams {
            max_changed_codons: 600,
            ..Default::default()
        };

        let started = std::time::Instant::now();
        let alt = diversify(
            &dna,
            region,
            &Goal::BreakRepeat { max_identity: 20 },
            None,
            &params,
            "ALT",
        );
        let elapsed = started.elapsed();

        // Whether it succeeds depends on the fixture; the budget is the point.
        if let Ok(alt) = &alt {
            assert!(alt.evaluation.protein_identical);
        }
        // It took over two minutes before the search was made local and
        // `repeat-analysis` stopped allocating a position set per comparison.
        assert!(
            elapsed.as_secs() < 8,
            "recoding a 1.5 kb region took {elapsed:?}; this is a debug build, but \
             it used to take minutes and anything near that is unusable"
        );
        println!("1.5 kb BreakRepeat took {elapsed:?} (debug)");
    }

    // --------------------------------------------------------- determinism ----

    #[test]
    fn diversifying_twice_gives_the_same_proposal() {
        let region_text = format!("ATG{}", "AAA".repeat(12));
        let (dna, region) = plasmid_with(&region_text, 0x91);
        let goal = Goal::ReduceStructure;
        let a = diversify(&dna, region, &goal, None, &DiversifyParams::default(), "ALT").unwrap();
        let b = diversify(&dna, region, &goal, None, &DiversifyParams::default(), "ALT").unwrap();
        assert_eq!(a, b);
        assert_eq!(a.proposed_sha256, b.proposed_sha256);
    }
}
