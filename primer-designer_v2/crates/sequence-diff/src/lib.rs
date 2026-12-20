//! Source-to-target comparison, and the method routing that follows from it.
//!
//! Everything here is deterministic arithmetic over the two sequences. There
//! is no model, no heuristic ranking that cannot be explained, and no network
//! call — the engine this compiles into declares zero WASM imports, so it has
//! no way to reach anything outside its own memory.
//!
//! ## Two layers, not two answers
//!
//! The base-level diff is the truth: exact [`EditBlock`]s with exact
//! coordinates, which is what the cloning planner consumes. The ORF layer on
//! top is a **summary for the reader**, because a 1.2 kb domain swap reported
//! as 1,200 individual base differences tells a researcher nothing useful.
//!
//! The summary never replaces the exact diff and never relaxes it. A block
//! described as "ORF replaced" still carries its precise boundaries, and
//! Gate 3 still compares every base.
//!
//! ## Repeats are reported, not resolved
//!
//! When an edit could map to several places in a repeat, this module records
//! every plausible mapping and marks the result ambiguous rather than picking
//! one (PRD section 7, `AMBIGUOUS_TARGET_POSITION`). Guessing would produce a
//! confident design for the wrong copy.

#![forbid(unsafe_code)]

use std::collections::HashMap;

use cloning::{Edit, Method};
use dna_core::{orf, translate, Dna, Nuc, Topology};

/// What kind of change a block represents.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EditKind {
    /// Equal lengths, differing bases.
    Substitution,
    /// Bases present in the target only.
    Insertion,
    /// Bases present in the source only.
    Deletion,
    /// Unequal, non-zero lengths on both sides.
    Replacement,
}

impl EditKind {
    pub fn as_str(self) -> &'static str {
        match self {
            EditKind::Substitution => "substitution",
            EditKind::Insertion => "insertion",
            EditKind::Deletion => "deletion",
            EditKind::Replacement => "replacement",
        }
    }
}

/// One difference, in exact coordinates. 0-based half-open on both molecules.
#[derive(Clone, PartialEq, Debug)]
pub struct EditBlock {
    pub source_start: usize,
    pub source_end: usize,
    pub target_start: usize,
    pub target_end: usize,
    pub kind: EditKind,
    /// The target bases that replace the source span.
    pub replacement: Vec<Nuc>,
}

impl EditBlock {
    pub fn source_len(&self) -> usize {
        self.source_end - self.source_start
    }

    pub fn target_len(&self) -> usize {
        self.target_end - self.target_start
    }

    /// Net length change this block contributes.
    pub fn delta(&self) -> i64 {
        self.target_len() as i64 - self.source_len() as i64
    }

    /// The larger of the two spans: how much DNA this block touches.
    pub fn footprint(&self) -> usize {
        self.source_len().max(self.target_len())
    }

    /// As an [`Edit`] the cloning planner can apply.
    pub fn to_edit(&self) -> Edit {
        Edit {
            start: self.source_start,
            end: self.source_end,
            replacement: self.replacement.clone(),
        }
    }
}

/// A place an edit could equally well have been made, because the surrounding
/// sequence repeats.
#[derive(Clone, PartialEq, Debug)]
pub struct AmbiguousMapping {
    pub block_index: usize,
    /// Other source positions that would give an identical target.
    pub alternative_starts: Vec<usize>,
}

#[derive(Clone, PartialEq, Debug)]
pub struct DiffReport {
    pub blocks: Vec<EditBlock>,
    /// For a circular pair, the rotation applied to the source before
    /// comparing. A plasmid entered at a different origin is the same
    /// molecule, so this is normalised away rather than reported as edits.
    pub rotation: usize,
    /// True when the molecules are identical (allowing circular rotation).
    pub identical: bool,
    /// Blocks whose position cannot be pinned down because of repeats.
    pub ambiguous: Vec<AmbiguousMapping>,
    /// Total bases changed, counting the larger side of each block.
    pub total_footprint: usize,
    pub net_length_change: i64,
}

impl DiffReport {
    pub fn is_ambiguous(&self) -> bool {
        !self.ambiguous.is_empty()
    }

    /// The largest single block, which usually decides the method.
    pub fn largest_block(&self) -> Option<&EditBlock> {
        self.blocks.iter().max_by_key(|b| b.footprint())
    }

    /// Edits ready for the cloning planner.
    pub fn to_edits(&self) -> Vec<Edit> {
        self.blocks.iter().map(|b| b.to_edit()).collect()
    }
}

// ----------------------------------------------------------------- diff ----

/// Default anchor length. Long enough that a shared 20-mer is almost never
/// coincidental in a plasmid, short enough to survive dense mutation.
pub const DEFAULT_ANCHOR: usize = 20;

/// Compares `source` to `target` and returns exact edit blocks.
///
/// Works by finding shared k-mer anchors, chaining the ones that are
/// consistent in both coordinate systems, and treating the gaps between them
/// as edits. A plain global dynamic-programming alignment is deliberately
/// avoided: PRD section 4 warns it degenerates on long repeats, and it is
/// quadratic on plasmid-sized input.
pub fn diff(source: &Dna, target: &Dna, anchor_k: usize) -> DiffReport {
    let k = anchor_k.max(8);

    // A circular pair is compared after rotating the source into the target's
    // frame, so a different origin is not mistaken for a large edit.
    //
    // The rotation is chosen by **smallest resulting diff**, not by the most
    // votes. Vote counting alone is wrong whenever lengths differ: an
    // insertion splits the molecule into a stretch that aligns at offset 0 and
    // a stretch that aligns at offset n-len, and whichever stretch happens to
    // be longer wins the ballot even though only one of the two actually lines
    // the molecules up. Trying each candidate and keeping the one that
    // explains the target with the fewest changed bases is both correct and
    // the thing a reader would expect "best alignment" to mean.
    let (aligned, rotation) = if source.topology() == Topology::Circular
        && target.topology() == Topology::Circular
    {
        let mut best: Option<(usize, Dna, usize)> = None;
        for shift in candidate_rotations(source, target, k) {
            let rotated = source.rotated(shift);
            let footprint: usize = blocks_from_anchors(rotated.bases(), target.bases(), k)
                .iter()
                .map(|b| b.footprint())
                .sum();
            if best.as_ref().is_none_or(|(f, _, _)| footprint < *f) {
                best = Some((footprint, rotated, shift));
            }
            if footprint == 0 {
                break;
            }
        }
        match best {
            Some((_, rotated, shift)) => (rotated, shift),
            None => (source.clone(), 0),
        }
    } else {
        (source.clone(), 0)
    };

    if aligned.len() == target.len() && aligned.bases() == target.bases() {
        return DiffReport {
            blocks: Vec::new(),
            rotation,
            identical: true,
            ambiguous: Vec::new(),
            total_footprint: 0,
            net_length_change: 0,
        };
    }

    let blocks = blocks_from_anchors(aligned.bases(), target.bases(), k);
    let ambiguous = find_ambiguous(aligned.bases(), &blocks);
    let total_footprint = blocks.iter().map(|b| b.footprint()).sum();
    let net_length_change = blocks.iter().map(|b| b.delta()).sum();

    DiffReport {
        blocks,
        rotation,
        identical: false,
        ambiguous,
        total_footprint,
        net_length_change,
    }
}

/// Shortlists rotations worth trying, most-supported first.
///
/// Each uniquely-placed shared k-mer implies one offset. With an indel present
/// the implied offsets fall into a few clusters rather than one, so the top
/// handful are returned and the caller picks between them by actually
/// diffing. Offset 0 is always included, since two plasmids written from the
/// same origin are the common case and must never be missed.
const MAX_ROTATION_CANDIDATES: usize = 4;

fn candidate_rotations(source: &Dna, target: &Dna, k: usize) -> Vec<usize> {
    let n = source.len();
    let mut out = vec![0usize];
    if n == 0 || target.len() < k {
        return out;
    }
    let index = kmer_index(source.bases(), k, true);

    let mut votes: HashMap<usize, usize> = HashMap::new();
    for t_pos in 0..=target.len().saturating_sub(k) {
        let Some(key) = kmer_key(&target.bases()[t_pos..t_pos + k]) else {
            continue;
        };
        let Some(positions) = index.get(&key) else { continue };
        // Only unique anchors vote: a repeated k-mer would spread its vote over
        // every copy and bias the result toward whichever motif repeats most.
        if positions.len() != 1 {
            continue;
        }
        let shift = (positions[0] + n - (t_pos % n)) % n;
        *votes.entry(shift).or_insert(0) += 1;
    }

    let mut ranked: Vec<(usize, usize)> = votes.into_iter().collect();
    ranked.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    for (shift, _) in ranked.into_iter().take(MAX_ROTATION_CANDIDATES) {
        if !out.contains(&shift) {
            out.push(shift);
        }
    }
    out
}

fn kmer_key(window: &[Nuc]) -> Option<u64> {
    let mut key = 0u64;
    for n in window {
        let code = match n.bits() {
            0b0001 => 0u64,
            0b0010 => 1,
            0b0100 => 2,
            0b1000 => 3,
            // An ambiguous base cannot anchor an exact match.
            _ => return None,
        };
        key = key.wrapping_mul(4).wrapping_add(code);
    }
    Some(key)
}

fn kmer_index(seq: &[Nuc], k: usize, circular: bool) -> HashMap<u64, Vec<usize>> {
    let mut index: HashMap<u64, Vec<usize>> = HashMap::new();
    if seq.len() < k {
        return index;
    }
    let limit = if circular { seq.len() } else { seq.len() - k + 1 };
    for start in 0..limit {
        let window: Vec<Nuc> = (0..k).map(|i| seq[(start + i) % seq.len()]).collect();
        if let Some(key) = kmer_key(&window) {
            index.entry(key).or_default().push(start);
        }
    }
    index
}

/// Chains shared anchors and turns the gaps between them into edit blocks.
fn blocks_from_anchors(source: &[Nuc], target: &[Nuc], k: usize) -> Vec<EditBlock> {
    // Trim the matching head and tail first. For a localised edit this alone
    // isolates it exactly, and it keeps the anchor search to the middle.
    let mut head = 0;
    while head < source.len() && head < target.len() && source[head] == target[head] {
        head += 1;
    }
    let mut tail = 0;
    while tail < source.len() - head
        && tail < target.len() - head
        && source[source.len() - 1 - tail] == target[target.len() - 1 - tail]
    {
        tail += 1;
    }

    let s_mid = &source[head..source.len() - tail];
    let t_mid = &target[head..target.len() - tail];
    if s_mid.is_empty() && t_mid.is_empty() {
        return Vec::new();
    }

    // One contiguous difference: the common case, and already exact.
    let single = EditBlock {
        source_start: head,
        source_end: source.len() - tail,
        target_start: head,
        target_end: target.len() - tail,
        kind: classify(s_mid.len(), t_mid.len()),
        replacement: t_mid.to_vec(),
    };

    // If the differing middle is short, or has no internal anchors, keep it as
    // one block. Splitting further would not help the planner.
    if s_mid.len() < k * 2 || t_mid.len() < k * 2 {
        return vec![single];
    }

    // Several scattered edits: chain unique anchors through the middle and
    // split at each one.
    let index = kmer_index(s_mid, k, false);
    let mut chain: Vec<(usize, usize)> = Vec::new(); // (source, target)
    let mut last_s = 0usize;
    let mut t_pos = 0usize;
    while t_pos + k <= t_mid.len() {
        if let Some(key) = kmer_key(&t_mid[t_pos..t_pos + k]) {
            if let Some(positions) = index.get(&key) {
                if positions.len() == 1 && positions[0] >= last_s {
                    chain.push((positions[0], t_pos));
                    last_s = positions[0] + k;
                    t_pos += k;
                    continue;
                }
            }
        }
        t_pos += 1;
    }
    if chain.is_empty() {
        return vec![single];
    }

    // Walk the chain, emitting a block for each gap between anchors.
    let mut blocks = Vec::new();
    let (mut s_cursor, mut t_cursor) = (0usize, 0usize);
    for (s_at, t_at) in chain {
        if s_at > s_cursor || t_at > t_cursor {
            let s_gap = &s_mid[s_cursor..s_at];
            let t_gap = &t_mid[t_cursor..t_at];
            if s_gap != t_gap {
                blocks.push(EditBlock {
                    source_start: head + s_cursor,
                    source_end: head + s_at,
                    target_start: head + t_cursor,
                    target_end: head + t_at,
                    kind: classify(s_gap.len(), t_gap.len()),
                    replacement: t_gap.to_vec(),
                });
            }
        }
        s_cursor = s_at + k;
        t_cursor = t_at + k;
    }
    // Whatever remains after the last anchor.
    if s_cursor < s_mid.len() || t_cursor < t_mid.len() {
        let s_gap = &s_mid[s_cursor..];
        let t_gap = &t_mid[t_cursor..];
        if s_gap != t_gap {
            blocks.push(EditBlock {
                source_start: head + s_cursor,
                source_end: source.len() - tail,
                target_start: head + t_cursor,
                target_end: target.len() - tail,
                kind: classify(s_gap.len(), t_gap.len()),
                replacement: t_gap.to_vec(),
            });
        }
    }

    if blocks.is_empty() {
        vec![single]
    } else {
        blocks
    }
}

fn classify(source_len: usize, target_len: usize) -> EditKind {
    match (source_len, target_len) {
        (0, _) => EditKind::Insertion,
        (_, 0) => EditKind::Deletion,
        (a, b) if a == b => EditKind::Substitution,
        _ => EditKind::Replacement,
    }
}

/// Detects blocks whose position is not pinned down: a different position that
/// yields the **same target molecule**.
///
/// The test is outcome equivalence, applied literally. An earlier version only
/// checked whether the same bases appeared elsewhere, which was wrong in both
/// directions: a distant chance copy of the same 10-mer is not an alternative
/// explanation, because deleting it gives a different molecule, while a
/// genuine tandem slide is. Constructing both results and comparing them is a
/// few hundred bytes of work per candidate and is unarguable.
fn find_ambiguous(source: &[Nuc], blocks: &[EditBlock]) -> Vec<AmbiguousMapping> {
    let mut out = Vec::new();
    for (i, b) in blocks.iter().enumerate() {
        // Only pure indels can slide; a substitution is pinned by its bases.
        if !matches!(b.kind, EditKind::Insertion | EditKind::Deletion) {
            continue;
        }
        let len = b.source_len().max(b.replacement.len());
        if len == 0 || len > 1000 {
            continue;
        }
        let reference = apply_one(source, b.source_start, b.source_end, &b.replacement);

        let mut alternatives = Vec::new();
        let reach = (len * 2).min(64);
        for shift in 1..=reach {
            for at in [b.source_start.checked_sub(shift), Some(b.source_start + shift)]
                .into_iter()
                .flatten()
            {
                let end = at + b.source_len();
                if end > source.len() {
                    continue;
                }
                if apply_one(source, at, end, &b.replacement) == reference {
                    alternatives.push(at);
                }
            }
        }
        if !alternatives.is_empty() {
            alternatives.sort_unstable();
            alternatives.dedup();
            out.push(AmbiguousMapping {
                block_index: i,
                alternative_starts: alternatives,
            });
        }
    }
    out
}

fn apply_one(source: &[Nuc], start: usize, end: usize, replacement: &[Nuc]) -> Vec<Nuc> {
    let mut out = Vec::with_capacity(source.len());
    out.extend_from_slice(&source[..start]);
    out.extend_from_slice(replacement);
    out.extend_from_slice(&source[end.min(source.len())..]);
    out
}

// ------------------------------------------------------------ ORF layer ----

/// What a change does to a reading frame.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Consequence {
    /// Protein unchanged although the DNA changed.
    Synonymous,
    /// One or more residues differ, frame intact.
    Missense,
    /// Length changed by a non-multiple of three.
    Frameshift,
    /// A stop codon appears earlier than before.
    PrematureStop,
    /// Residues added or removed in frame.
    InFrameIndel,
    /// The reading frame is gone from the target entirely.
    Lost,
    /// A reading frame not present in the source.
    Gained,
}

impl Consequence {
    pub fn as_str(self) -> &'static str {
        match self {
            Consequence::Synonymous => "synonymous",
            Consequence::Missense => "missense",
            Consequence::Frameshift => "frameshift",
            Consequence::PrematureStop => "premature_stop",
            Consequence::InFrameIndel => "in_frame_indel",
            Consequence::Lost => "reading_frame_lost",
            Consequence::Gained => "reading_frame_gained",
        }
    }

    /// Whether this needs the user's explicit attention before proceeding.
    pub fn is_disruptive(self) -> bool {
        matches!(
            self,
            Consequence::Frameshift | Consequence::PrematureStop | Consequence::Lost
        )
    }
}

/// A change described in protein terms.
#[derive(Clone, PartialEq, Debug)]
pub struct OrfImpact {
    /// Source coordinates of the reading frame, 0-based half-open.
    pub source_start: usize,
    pub source_end: usize,
    pub consequence: Consequence,
    pub protein_before: String,
    pub protein_after: String,
    /// Fraction of residues that are identical, 0.0 to 1.0.
    pub identity: f64,
    /// Indices of the edit blocks that touch this frame.
    pub blocks: Vec<usize>,
}

impl OrfImpact {
    pub fn aa_before(&self) -> usize {
        self.protein_before.len()
    }

    pub fn aa_after(&self) -> usize {
        self.protein_after.len()
    }
}

/// Describes a diff in ORF terms.
///
/// This is the layer the user asked for: once a change is bigger than a
/// handful of bases, "1,200 substitutions" is noise, while "this 400-residue
/// ORF was replaced by a 380-residue one at 62% identity" is a fact a
/// researcher can act on.
///
/// `min_aa` filters incidental short frames; 80 is a sensible default for
/// plasmid work.
pub fn orf_impacts(
    source: &Dna,
    target: &Dna,
    report: &DiffReport,
    min_aa: usize,
) -> Vec<OrfImpact> {
    let source_orfs = outermost_orfs(orf::find_orfs(source, min_aa));
    let target_orfs = outermost_orfs(orf::find_orfs(target, min_aa));
    let mut out = Vec::new();

    for so in &source_orfs {
        // Which blocks fall inside this frame.
        let blocks: Vec<usize> = report
            .blocks
            .iter()
            .enumerate()
            .filter(|(_, b)| b.source_start < so.end && so.start < b.source_end.max(b.source_start + 1))
            .map(|(i, _)| i)
            .collect();
        if blocks.is_empty() {
            continue;
        }

        let before = so.protein_string();
        // The corresponding frame in the target: the one whose protein is
        // closest, searched near the shifted position.
        let shift: i64 = report
            .blocks
            .iter()
            .filter(|b| b.source_end <= so.start)
            .map(|b| b.delta())
            .sum();
        let expected = (so.start as i64 + shift).max(0) as usize;

        let best = target_orfs
            .iter()
            .filter(|t| t.strand == so.strand)
            .min_by_key(|t| (t.start as i64 - expected as i64).abs());

        let (after, consequence) = match best {
            None => (String::new(), Consequence::Lost),
            Some(t) => {
                let after = t.protein_string();
                let delta: i64 = blocks.iter().map(|i| report.blocks[*i].delta()).sum();

                // A shorter protein is only a premature stop if it is shorter
                // than the indel accounts for. Removing three codons in frame
                // shortens the protein by exactly three residues, which is the
                // intended result of a linker-length change, not a truncation.
                let expected_len = before.len() as i64 + delta / 3;

                let consequence = if after == before {
                    Consequence::Synonymous
                } else if delta % 3 != 0 {
                    Consequence::Frameshift
                } else if (after.len() as i64) < expected_len {
                    Consequence::PrematureStop
                } else if delta != 0 {
                    Consequence::InFrameIndel
                } else {
                    Consequence::Missense
                };
                (after, consequence)
            }
        };

        out.push(OrfImpact {
            source_start: so.start,
            source_end: so.end,
            identity: protein_identity(&before, &after),
            consequence,
            protein_before: before,
            protein_after: after,
            blocks,
        });
    }

    // Frames present only in the target.
    for to in &target_orfs {
        let overlaps_existing = out.iter().any(|i| {
            let shift: i64 = report.net_length_change;
            let projected = (i.source_start as i64 + shift).max(0) as usize;
            to.start.abs_diff(projected) < 60
        });
        if !overlaps_existing && !source_orfs.iter().any(|s| s.protein == to.protein) {
            out.push(OrfImpact {
                source_start: to.start,
                source_end: to.end,
                consequence: Consequence::Gained,
                protein_before: String::new(),
                protein_after: to.protein_string(),
                identity: 0.0,
                blocks: Vec::new(),
            });
        }
    }

    out.sort_by_key(|i| i.source_start);
    out
}

/// Keeps only the longest reading frame ending at each stop codon.
///
/// Every internal ATG downstream of a real start codon opens a nested frame
/// that shares the same stop. Reporting all of them would describe one gene
/// four or five times over and bury the actual change, so only the outermost
/// is kept.
fn outermost_orfs(mut orfs: Vec<orf::Orf>) -> Vec<orf::Orf> {
    orfs.sort_by_key(|o| (o.end, o.strand, o.start));
    let mut out: Vec<orf::Orf> = Vec::new();
    for o in orfs {
        match out.last() {
            // Same stop and strand as the one already kept: this is a nested
            // start, so it is dropped.
            Some(prev) if prev.end == o.end && prev.strand == o.strand => {}
            _ => out.push(o),
        }
    }
    out
}

fn protein_identity(a: &str, b: &str) -> f64 {
    if a.is_empty() && b.is_empty() {
        return 1.0;
    }
    let longest = a.len().max(b.len());
    if longest == 0 {
        return 0.0;
    }
    let same = a.bytes().zip(b.bytes()).filter(|(x, y)| x == y).count();
    same as f64 / longest as f64
}

/// A human-readable summary line for one block, at the right level of detail.
///
/// Small changes are described base by base, because that is what the
/// researcher is thinking about. Large ones are described structurally,
/// because listing a thousand substitutions is not a description.
pub fn describe_block(block: &EditBlock, impacts: &[OrfImpact], index: usize) -> String {
    let one_based = block.source_start + 1;
    let touching: Vec<&OrfImpact> = impacts.iter().filter(|i| i.blocks.contains(&index)).collect();

    // Small enough to read directly.
    if block.footprint() <= 50 {
        let base = match block.kind {
            EditKind::Substitution if block.source_len() == 1 => {
                format!("point mutation at {one_based}")
            }
            EditKind::Substitution => format!(
                "{} bp substitution at {one_based}-{}",
                block.source_len(),
                block.source_end
            ),
            EditKind::Insertion => {
                format!("{} bp insertion after {}", block.target_len(), block.source_start)
            }
            EditKind::Deletion => format!(
                "{} bp deletion at {one_based}-{}",
                block.source_len(),
                block.source_end
            ),
            EditKind::Replacement => format!(
                "{} bp at {one_based}-{} replaced by {} bp",
                block.source_len(),
                block.source_end,
                block.target_len()
            ),
        };
        return match touching.first() {
            Some(i) if i.consequence != Consequence::Synonymous => {
                format!("{base} ({})", i.consequence.as_str())
            }
            _ => base,
        };
    }

    // Large: describe it structurally.
    match touching.first() {
        Some(i) => format!(
            "{} at {one_based}-{}: reading frame of {} aa becomes {} aa, {:.0}% identical ({})",
            match block.kind {
                EditKind::Deletion => "reading frame removed",
                EditKind::Insertion => "reading frame inserted",
                _ => "reading frame replaced",
            },
            block.source_end,
            i.aa_before(),
            i.aa_after(),
            i.identity * 100.0,
            i.consequence.as_str()
        ),
        None => format!(
            "{} bp {} at {one_based}-{} (no reading frame affected)",
            block.footprint(),
            block.kind.as_str(),
            block.source_end
        ),
    }
}

// --------------------------------------------------------------- routing ---

/// One method's feasibility for a given diff.
#[derive(Clone, PartialEq, Debug)]
pub struct Route {
    pub method: Method,
    pub feasible: bool,
    /// Why it is or is not usable, in the user's terms.
    pub rationale: String,
    /// Concrete reasons it cannot be used, if any.
    pub blockers: Vec<String>,
    /// Extra materials the route would require.
    pub requirements: Vec<String>,
}

/// Evaluates all three methods against the same diff, on the same rules.
///
/// PRD `METHOD-V16-001` and `METHOD-V16-012` require that no method is
/// privileged, so every one is assessed and reported, including the ones that
/// do not fit and why. The caller chooses; this never picks for them.
///
/// `sdm_overlap` is the lab's Liu-Naismith overlap, which bounds how much new
/// sequence the primer tails can carry.
pub fn routes(report: &DiffReport, sdm_overlap: usize, source_len: usize) -> Vec<Route> {
    let mut out = Vec::new();

    // T32: nothing to build. Offering a method here would imply primers need
    // ordering for a construct the user already has.
    if report.identical {
        for method in [Method::Sdm, Method::InFusion, Method::InversePcr] {
            out.push(Route {
                method,
                feasible: false,
                rationale: "The target is already the source molecule.".into(),
                blockers: vec![
                    "there is nothing to change, so no cloning step and no primers \
                     are needed"
                        .into(),
                ],
                requirements: Vec::new(),
            });
        }
        return out;
    }

    let blocks = report.blocks.len();
    let largest = report.largest_block().map(|b| b.footprint()).unwrap_or(0);
    let new_bases: usize = report
        .blocks
        .iter()
        .map(|b| b.replacement.len())
        .sum();

    // --- SDM --------------------------------------------------------------
    // The edit has to fit inside the primer overlap, with room on both sides
    // for the two tails to share.
    let mut sdm_blockers = Vec::new();
    if blocks > 1 {
        sdm_blockers.push(format!(
            "{blocks} separate edits; SDM handles one site per round, so this \
             would need {blocks} rounds"
        ));
    }
    if largest + 2 > sdm_overlap {
        sdm_blockers.push(format!(
            "the largest change is {largest} bp but the {sdm_overlap} bp overlap can \
             carry at most {} bp",
            sdm_overlap.saturating_sub(2)
        ));
    }
    let mut sdm_requirements = vec!["two mutagenic primers; no donor DNA".into()];
    if report.is_ambiguous() {
        // An outcome-equivalent slide is not a correctness risk: every listed
        // alternative gives the identical molecule. What it does signal is a
        // repetitive neighbourhood, where unique primer placement is the real
        // question -- and that is Gate 1's judgement, made on the actual
        // binding sites, not a guess made here. So this is surfaced rather
        // than used to block.
        sdm_requirements.push(
            "the change sits in a repeat and could be described at more than one \
             position; every alternative gives the same molecule, but primer \
             placement must still be checked for a unique binding site"
                .into(),
        );
    }
    out.push(Route {
        method: Method::Sdm,
        feasible: sdm_blockers.is_empty(),
        rationale: if sdm_blockers.is_empty() {
            format!(
                "A {largest} bp change fits the {sdm_overlap} bp overlap, so one \
                 round of back-to-back mutagenic primers makes it directly."
            )
        } else {
            "Outside what mutagenic primer tails can carry in one round.".into()
        },
        blockers: sdm_blockers,
        requirements: sdm_requirements,
    });

    // --- In-Fusion --------------------------------------------------------
    let mut infusion_requirements = Vec::new();
    let mut infusion_blockers = Vec::new();
    if blocks > 3 {
        infusion_blockers.push(format!(
            "{blocks} separate edits exceed the 3 inserts allowed in one round; \
             split them across rounds"
        ));
    }
    if new_bases > 0 {
        infusion_requirements.push(format!(
            "{new_bases} bp of new sequence, from a donor plasmid, a PCR product or \
             synthetic DNA"
        ));
    }
    if new_bases > 120 {
        infusion_requirements
            .push("over 120 bp of new sequence, so synthesis or a donor is needed rather \
                   than primer tails"
                .into());
    }
    infusion_requirements.push("backbone opened by restriction digest or inverse PCR".into());
    out.push(Route {
        method: Method::InFusion,
        feasible: infusion_blockers.is_empty(),
        rationale: if blocks <= 3 && blocks > 0 {
            format!(
                "{blocks} change(s) map to {blocks} insert(s), giving {} fragments and \
                 {} junctions.",
                blocks + 1,
                blocks + 1
            )
        } else {
            "More changes than one assembly round can take.".into()
        },
        blockers: infusion_blockers,
        requirements: infusion_requirements,
    });

    // --- Inverse PCR ------------------------------------------------------
    let pure_deletions = report
        .blocks
        .iter()
        .all(|b| b.kind == EditKind::Deletion);
    let mut inv_blockers = Vec::new();
    if !pure_deletions {
        inv_blockers.push(
            "inverse PCR removes sequence; it cannot add any, so a change that \
             introduces bases needs an assembly step too"
                .into(),
        );
    }
    if blocks != 1 {
        inv_blockers.push(format!(
            "{blocks} separate regions; one divergent primer pair removes one \
             contiguous span"
        ));
    }
    if source_len == 0 {
        inv_blockers.push("no template".into());
    }
    out.push(Route {
        method: Method::InversePcr,
        feasible: inv_blockers.is_empty(),
        rationale: if inv_blockers.is_empty() {
            format!(
                "A single {largest} bp deletion is exactly what divergent primers do. \
                 The product is linear, so a validated recircularization must be \
                 chosen before this counts as a finished plasmid."
            )
        } else {
            "Does not match what divergent amplification can do on its own.".into()
        },
        blockers: inv_blockers,
        requirements: vec![
            "a validated recircularization route if a circular plasmid is the goal; \
             T4 ligation is not supported"
                .into(),
        ],
    });

    out
}

/// Translation of a region, for display alongside an impact.
pub fn protein_at(dna: &Dna, start: usize, len: usize) -> Option<String> {
    let bases = dna.slice(start, len)?;
    Some(translate::to_string(&translate::translate(&bases)))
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
        fn dna(&mut self, n: usize) -> String {
            (0..n).map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char).collect()
        }
    }

    fn circ(s: &str) -> Dna {
        Dna::parse(s, Topology::Circular).unwrap()
    }

    fn lin(s: &str) -> Dna {
        Dna::parse(s, Topology::Linear).unwrap()
    }

    fn plasmid(seed: u64, n: usize) -> Dna {
        circ(&Rng(seed).dna(n))
    }

    fn bases(s: &str) -> Vec<Nuc> {
        lin(s).bases().to_vec()
    }

    /// Applying the diff's own edits to the source must reproduce the target
    /// exactly. This is the property that makes the diff trustworthy, and it
    /// is checked for every case below.
    fn assert_round_trips(source: &Dna, target: &Dna, report: &DiffReport) {
        let rotated = source.rotated(report.rotation);
        let rebuilt = cloning::apply_edits(&rotated, &report.to_edits())
            .expect("the diff's edits must apply cleanly");
        assert!(
            rebuilt.same_molecule(target),
            "applying the diff gave a different molecule ({} bp vs {} bp)",
            rebuilt.len(),
            target.len()
        );
    }

    #[test]
    fn identical_sequences_produce_no_edits() {
        let s = plasmid(0x01, 1500);
        let r = diff(&s, &s, DEFAULT_ANCHOR);
        assert!(r.identical);
        assert!(r.blocks.is_empty());
        assert_eq!(r.total_footprint, 0);
        assert_eq!(r.net_length_change, 0);
    }

    /// T02: the same plasmid entered at a different origin is the same
    /// molecule, and must not be reported as a huge edit.
    #[test]
    fn a_rotated_plasmid_is_not_a_difference() {
        let s = plasmid(0x02, 1500);
        let rotated = s.rotated(620);
        let r = diff(&s, &rotated, DEFAULT_ANCHOR);
        assert!(r.identical, "{} blocks found", r.blocks.len());
        assert_eq!(r.rotation, 620);
    }

    #[test]
    fn a_point_mutation_is_found_exactly() {
        let s = plasmid(0x03, 1200);
        let mut t = s.bases().to_vec();
        t[700] = if t[700] == Nuc::A { Nuc::C } else { Nuc::A };
        let t = Dna::new(t, Topology::Circular);

        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert!(!r.identical);
        assert_eq!(r.blocks.len(), 1, "{:?}", r.blocks);
        let b = &r.blocks[0];
        assert_eq!(b.kind, EditKind::Substitution);
        assert_eq!((b.source_start, b.source_end), (700, 701));
        assert_eq!(b.delta(), 0);
        assert_round_trips(&s, &t, &r);
    }

    #[test]
    fn insertions_and_deletions_are_classified_and_sized() {
        let s = plasmid(0x04, 1500);

        let mut ins = s.bases().to_vec();
        let new = bases("ACGTACGTAC");
        ins.splice(700..700, new.iter().copied());
        let t_ins = Dna::new(ins, Topology::Circular);
        let r = diff(&s, &t_ins, DEFAULT_ANCHOR);
        assert_eq!(r.blocks.len(), 1, "{:?}", r.blocks);
        assert_eq!(r.blocks[0].kind, EditKind::Insertion);
        assert_eq!(r.blocks[0].target_len(), 10);
        assert_eq!(r.net_length_change, 10);
        assert_round_trips(&s, &t_ins, &r);

        let mut del = s.bases().to_vec();
        del.drain(700..740);
        let t_del = Dna::new(del, Topology::Circular);
        let r = diff(&s, &t_del, DEFAULT_ANCHOR);
        assert_eq!(r.blocks.len(), 1, "{:?}", r.blocks);
        assert_eq!(r.blocks[0].kind, EditKind::Deletion);
        assert_eq!(r.blocks[0].source_len(), 40);
        assert_eq!(r.net_length_change, -40);
        assert_round_trips(&s, &t_del, &r);
    }

    /// Several edits at once must each be found, not merged into one span
    /// covering the whole molecule.
    #[test]
    fn multiple_scattered_edits_are_separated() {
        let s = plasmid(0x05, 3000);
        let mut t = s.bases().to_vec();
        // Edit from the back so earlier coordinates stay valid.
        t.splice(2100..2140, [].into_iter());
        t.splice(1200..1200, bases("ACGTACGTACGTACGT").into_iter());
        t[400] = if t[400] == Nuc::G { Nuc::T } else { Nuc::G };
        let t = Dna::new(t, Topology::Circular);

        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert!(
            r.blocks.len() >= 3,
            "expected three separate edits, got {:?}",
            r.blocks.iter().map(|b| (b.source_start, b.kind)).collect::<Vec<_>>()
        );
        // The whole molecule must not be swallowed into one block.
        assert!(
            r.total_footprint < 500,
            "edits were merged: footprint {}",
            r.total_footprint
        );
        assert_round_trips(&s, &t, &r);
    }

    /// A large replacement is one block, and round-trips.
    #[test]
    fn a_large_domain_replacement_is_a_single_block() {
        let s = plasmid(0x06, 4000);
        let replacement = Rng(0x99).dna(900);
        let mut t = s.bases().to_vec();
        t.splice(1000..2200, bases(&replacement).into_iter());
        let t = Dna::new(t, Topology::Circular);

        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert!(!r.identical);
        let b = r.largest_block().expect("a block");
        assert!(b.footprint() > 800, "{:?}", b.footprint());
        assert_eq!(r.net_length_change, 900 - 1200);
        assert_round_trips(&s, &t, &r);
    }

    /// A deletion inside a tandem repeat could have removed any copy. The
    /// diff must say so rather than pick one (PRD section 7).
    #[test]
    fn an_edit_inside_a_repeat_is_flagged_as_ambiguous() {
        let unit = "ACGTACGTAC";
        let body = format!("{}{}{}", Rng(0x07).dna(300), unit.repeat(8), Rng(0x08).dna(300));
        let s = circ(&body);
        // Remove one copy of the repeat unit.
        let mut t = s.bases().to_vec();
        t.drain(300..310);
        let t = Dna::new(t, Topology::Circular);

        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert!(!r.identical);
        assert!(
            r.is_ambiguous(),
            "removing one copy of a tandem repeat must be ambiguous: {:?}",
            r.blocks
        );
        let amb = &r.ambiguous[0];
        assert!(
            amb.alternative_starts.len() >= 1,
            "other copies should be listed: {amb:?}"
        );
        // It still round-trips: ambiguity is about intent, not correctness.
        assert_round_trips(&s, &t, &r);
    }

    #[test]
    fn a_unique_context_edit_is_not_flagged_as_ambiguous() {
        let s = plasmid(0x09, 2000);
        let mut t = s.bases().to_vec();
        t.drain(900..930);
        let t = Dna::new(t, Topology::Circular);
        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert!(!r.is_ambiguous(), "{:?}", r.ambiguous);
    }

    #[test]
    fn linear_molecules_are_compared_without_rotation() {
        let s = lin("AAAACCCCGGGGTTTTAAAACCCC");
        let t = lin("AAAACCCCGGGGTTTTAAAATTTT");
        let r = diff(&s, &t, 8);
        assert_eq!(r.rotation, 0);
        assert_eq!(r.blocks.len(), 1);
        assert_eq!(r.blocks[0].kind, EditKind::Substitution);
        assert_round_trips(&s, &t, &r);
    }

    // ------------------------------------------------------ ORF layer ----

    /// A construct with a real reading frame, so the protein layer has
    /// something to describe.
    fn coding_plasmid(seed: u64) -> (Dna, usize) {
        // ATG + 300 codons of a repeating but non-degenerate pattern + stop.
        let mut body = String::from("ATG");
        let mut rng = Rng(seed);
        for _ in 0..300 {
            // Avoid stop codons by never starting a codon with TA or TG.
            loop {
                let c = rng.dna(3);
                if !matches!(c.as_str(), "TAA" | "TAG" | "TGA") {
                    body.push_str(&c);
                    break;
                }
            }
        }
        body.push_str("TAA");
        let orf_len = body.len();
        let full = format!("{}{}{}", Rng(seed ^ 0xFF).dna(400), body, Rng(seed ^ 0xAA).dna(400));
        (circ(&full), orf_len)
    }

    /// A synonymous change must be visible as such: the DNA differs but the
    /// protein does not. It is still a real difference, never ignorable.
    #[test]
    fn a_synonymous_change_is_reported_as_synonymous() {
        let (s, _) = coding_plasmid(0x11);
        // Find a leucine CTx codon in frame and swap its third base.
        let start = 400;
        let mut t = s.bases().to_vec();
        let mut changed = None;
        for codon in 1..290 {
            let at = start + codon * 3;
            let c: String = (0..3).map(|i| t[at + i].to_ascii() as char).collect();
            if c.starts_with("CT") && c.as_bytes()[2] != b'C' {
                t[at + 2] = Nuc::C;
                changed = Some(at);
                break;
            }
        }
        let at = changed.expect("a CTx codon in frame");
        let t = Dna::new(t, Topology::Circular);

        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert_eq!(r.blocks.len(), 1);
        assert_eq!(r.blocks[0].source_start, at + 2);

        let impacts = orf_impacts(&s, &t, &r, 80);
        let touched: Vec<&OrfImpact> =
            impacts.iter().filter(|i| i.blocks.contains(&0)).collect();
        assert!(!touched.is_empty(), "the ORF must be identified");
        assert_eq!(
            touched[0].consequence,
            Consequence::Synonymous,
            "protein before {} / after {}",
            touched[0].aa_before(),
            touched[0].aa_after()
        );
        assert_eq!(touched[0].protein_before, touched[0].protein_after);
        assert!(!touched[0].consequence.is_disruptive());
    }

    /// A single-base insertion inside a coding region shifts the frame, which
    /// is the consequence a researcher most needs flagged.
    #[test]
    fn a_one_base_insertion_in_a_coding_region_is_a_frameshift() {
        let (s, _) = coding_plasmid(0x12);
        let mut t = s.bases().to_vec();
        t.splice(700..700, [Nuc::A].into_iter());
        let t = Dna::new(t, Topology::Circular);

        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert_eq!(r.net_length_change, 1);
        let impacts = orf_impacts(&s, &t, &r, 80);
        let touched: Vec<&OrfImpact> =
            impacts.iter().filter(|i| i.blocks.contains(&0)).collect();
        assert!(!touched.is_empty(), "the affected ORF must be found");
        assert_eq!(touched[0].consequence, Consequence::Frameshift);
        assert!(touched[0].consequence.is_disruptive());
    }

    /// An in-frame change keeps the frame and is reported as such.
    #[test]
    fn an_in_frame_deletion_keeps_the_reading_frame() {
        let (s, _) = coding_plasmid(0x13);
        let mut t = s.bases().to_vec();
        t.drain(700..709); // nine bases: three whole codons
        let t = Dna::new(t, Topology::Circular);

        let r = diff(&s, &t, DEFAULT_ANCHOR);
        assert_eq!(r.net_length_change, -9);
        let impacts = orf_impacts(&s, &t, &r, 80);
        let touched: Vec<&OrfImpact> =
            impacts.iter().filter(|i| i.blocks.contains(&0)).collect();
        assert!(!touched.is_empty());
        assert_ne!(touched[0].consequence, Consequence::Frameshift);
        assert!(!touched[0].consequence.is_disruptive(), "{:?}", touched[0].consequence);
    }

    /// The point of the ORF layer: a large change is described structurally,
    /// a small one base by base.
    #[test]
    fn descriptions_scale_with_the_size_of_the_change() {
        let s = plasmid(0x21, 1200);
        let mut t = s.bases().to_vec();
        t[600] = if t[600] == Nuc::A { Nuc::C } else { Nuc::A };
        let t = Dna::new(t, Topology::Circular);
        let r = diff(&s, &t, DEFAULT_ANCHOR);
        let text = describe_block(&r.blocks[0], &[], 0);
        assert!(text.contains("point mutation"), "{text}");
        assert!(text.contains("601"), "1-based for the user: {text}");

        // A large replacement inside a coding region.
        let (cs, _) = coding_plasmid(0x22);
        let mut ct = cs.bases().to_vec();
        ct.splice(500..1100, bases(&Rng(0x23).dna(600)).into_iter());
        let ct = Dna::new(ct, Topology::Circular);
        let cr = diff(&cs, &ct, DEFAULT_ANCHOR);
        let impacts = orf_impacts(&cs, &ct, &cr, 80);
        let big = cr.largest_block().unwrap();
        let index = cr.blocks.iter().position(|b| b == big).unwrap();
        let text = describe_block(big, &impacts, index);
        assert!(
            text.contains("reading frame") || text.contains("no reading frame affected"),
            "a large change must be described structurally: {text}"
        );
        assert!(!text.contains("point mutation"));
    }

    // -------------------------------------------------------- routing ----

    /// A point mutation: SDM applies directly, which is what the user expects.
    #[test]
    fn a_point_mutation_routes_to_sdm() {
        let s = plasmid(0x31, 1500);
        let mut t = s.bases().to_vec();
        t[700] = if t[700] == Nuc::A { Nuc::C } else { Nuc::A };
        let t = Dna::new(t, Topology::Circular);
        let r = diff(&s, &t, DEFAULT_ANCHOR);

        let rs = routes(&r, 15, s.len());
        assert_eq!(rs.len(), 3, "all three methods are always assessed");
        let sdm = rs.iter().find(|x| x.method == Method::Sdm).unwrap();
        assert!(sdm.feasible, "{:?}", sdm.blockers);
        assert!(sdm.blockers.is_empty());
        // In-Fusion stays available as an alternative rather than being hidden.
        let inf = rs.iter().find(|x| x.method == Method::InFusion).unwrap();
        assert!(inf.feasible, "the alternative must remain visible");
    }

    /// A large insertion cannot ride on primer tails, and the route says so
    /// with a number rather than a vague refusal.
    #[test]
    fn a_large_insertion_rules_out_sdm_with_a_concrete_reason() {
        let s = plasmid(0x32, 2000);
        let mut t = s.bases().to_vec();
        t.splice(900..900, bases(&Rng(0x33).dna(400)).into_iter());
        let t = Dna::new(t, Topology::Circular);
        let r = diff(&s, &t, DEFAULT_ANCHOR);

        let rs = routes(&r, 15, s.len());
        let sdm = rs.iter().find(|x| x.method == Method::Sdm).unwrap();
        assert!(!sdm.feasible);
        assert!(
            sdm.blockers.iter().any(|b| b.contains("400") && b.contains("15")),
            "{:?}",
            sdm.blockers
        );
        // In-Fusion is feasible and names what it needs.
        let inf = rs.iter().find(|x| x.method == Method::InFusion).unwrap();
        assert!(inf.feasible);
        assert!(
            inf.requirements.iter().any(|x| x.contains("synthesis") || x.contains("donor")),
            "{:?}",
            inf.requirements
        );
    }

    /// A clean deletion is what inverse PCR is for, and the route states the
    /// recircularization condition rather than implying a finished plasmid.
    #[test]
    fn a_single_deletion_offers_inverse_pcr_with_its_condition_stated() {
        let s = plasmid(0x34, 2500);
        let mut t = s.bases().to_vec();
        t.drain(1000..1400);
        let t = Dna::new(t, Topology::Circular);
        let r = diff(&s, &t, DEFAULT_ANCHOR);

        let rs = routes(&r, 15, s.len());
        let inv = rs.iter().find(|x| x.method == Method::InversePcr).unwrap();
        assert!(inv.feasible, "{:?}", inv.blockers);
        assert!(inv.rationale.contains("linear"), "{}", inv.rationale);
        assert!(
            inv.requirements.iter().any(|x| x.contains("T4 ligation is not supported")),
            "{:?}",
            inv.requirements
        );
    }

    /// Inverse PCR cannot add sequence, and must say so instead of being
    /// silently omitted.
    #[test]
    fn inverse_pcr_is_refused_for_an_insertion_with_a_reason() {
        let s = plasmid(0x35, 2000);
        let mut t = s.bases().to_vec();
        t.splice(900..900, bases("ACGTACGTACGT").into_iter());
        let t = Dna::new(t, Topology::Circular);
        let r = diff(&s, &t, DEFAULT_ANCHOR);

        let rs = routes(&r, 15, s.len());
        let inv = rs.iter().find(|x| x.method == Method::InversePcr).unwrap();
        assert!(!inv.feasible);
        assert!(
            inv.blockers.iter().any(|b| b.contains("cannot add")),
            "{:?}",
            inv.blockers
        );
    }

    /// Every method is always reported, feasible or not, so the user sees the
    /// full picture rather than a pre-filtered one.
    #[test]
    fn all_three_methods_are_always_reported() {
        let s = plasmid(0x36, 2000);
        let mut t = s.bases().to_vec();
        t.splice(1500..1520, bases("AC").into_iter());
        t.splice(900..900, bases("ACGTACGTACGTACGTACGT").into_iter());
        t[300] = Nuc::A;
        let t = Dna::new(t, Topology::Circular);
        let r = diff(&s, &t, DEFAULT_ANCHOR);

        let rs = routes(&r, 15, s.len());
        assert_eq!(rs.len(), 3);
        for m in [Method::Sdm, Method::InFusion, Method::InversePcr] {
            let route = rs.iter().find(|x| x.method == m).expect("present");
            // Either it works, or there is a stated reason it does not.
            assert!(
                route.feasible || !route.blockers.is_empty(),
                "{:?} was refused without a reason",
                m
            );
        }
    }

    /// Round-trip the diff over many random edits: whatever it reports, the
    /// edits must reconstruct the target exactly.
    #[test]
    fn diffs_round_trip_over_many_random_edits() {
        let mut rng = Rng(0x5EED_0042);
        for case in 0..120 {
            let n = 800 + (rng.next() % 1200) as usize;
            let s = circ(&rng.dna(n));
            let mut t = s.bases().to_vec();

            let at = 200 + (rng.next() % (n as u64 - 500)) as usize;
            match case % 4 {
                0 => {
                    let i = at.min(t.len() - 1);
                    t[i] = if t[i] == Nuc::A { Nuc::C } else { Nuc::A };
                }
                1 => {
                    let len = 1 + (rng.next() % 80) as usize;
                    let end = (at + len).min(t.len());
                    t.drain(at..end);
                }
                2 => {
                    let len = 1 + (rng.next() % 80) as usize;
                    let new = bases(&rng.dna(len));
                    t.splice(at..at, new);
                }
                _ => {
                    let len = 1 + (rng.next() % 60) as usize;
                    let end = (at + len).min(t.len());
                    let new_len = 1 + (rng.next() % 60) as usize;
                    let new = bases(&rng.dna(new_len));
                    t.splice(at..end, new);
                }
            }
            if t.len() < 100 {
                continue;
            }
            let t = Dna::new(t, Topology::Circular);
            let r = diff(&s, &t, DEFAULT_ANCHOR);
            assert_round_trips(&s, &t, &r);
        }
    }
}
