//! The three cloning methods, and the plans they produce.
//!
//! PRD section 0 fixes the top-level menu at exactly three entries, with no
//! built-in preference between them:
//!
//! * [`Method::Sdm`] - Liu-Naismith partial-overlap mutagenesis
//! * [`Method::InFusion`] - backbone plus 1, 2 or 3 inserts
//! * [`Method::InversePcr`] - divergent amplification of a circular template
//!
//! Restriction digestion and inverse PCR are *preparation steps inside*
//! In-Fusion, not methods of their own. `RE + T4 ligase` is not supported at
//! all and is reported as [`PlanStatus::UnsupportedMethod`] rather than
//! quietly rewritten into something else.
//!
//! A plan here is a **claim about geometry**: which fragments exist, where they
//! join, and what the product should be. It asserts nothing about whether the
//! reaction works. Gate 2 ([`reaction_sim`](../reaction_sim/index.html))
//! simulates it, and Gate 3 reconstructs the product independently.

#![forbid(unsafe_code)]

use dna_core::{Dna, Nuc, Strand, Topology};
use primer_design::{build_primer, Constraints, Primer, Tier};

/// The three top-level methods. Ordering carries no priority: PRD
/// `METHOD-V16-001` requires that none of them is privileged.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Method {
    Sdm,
    InFusion,
    InversePcr,
}

impl Method {
    pub fn as_str(self) -> &'static str {
        match self {
            Method::Sdm => "SDM",
            Method::InFusion => "INFUSION",
            Method::InversePcr => "INVERSE_PCR",
        }
    }

    /// Parses a stored method name.
    ///
    /// Legacy `RE_T4_LIGATION` projects resolve to `None`; the caller must
    /// report `UNSUPPORTED_METHOD` and let the user pick a replacement, never
    /// silently convert the design (PRD `METHOD-007`, `METHOD-V16-011`).
    pub fn parse(name: &str) -> Option<Method> {
        match name.to_ascii_uppercase().as_str() {
            "SDM" => Some(Method::Sdm),
            "INFUSION" | "IN_FUSION" => Some(Method::InFusion),
            "INVERSE_PCR" | "INVERSEPCR" => Some(Method::InversePcr),
            _ => None,
        }
    }

    pub fn is_retired(name: &str) -> bool {
        matches!(
            name.to_ascii_uppercase().as_str(),
            "RE_T4_LIGATION" | "T4_LIGATION" | "RE_LIGATION" | "KLD"
        )
    }
}

/// How an In-Fusion backbone is opened. Neither choice is a top-level method
/// (PRD `METHOD-V16-004`).
#[derive(Clone, PartialEq, Debug)]
pub enum VectorPreparation {
    /// Cut once at this 0-based position; the plasmid opens into a linear
    /// molecule beginning there.
    RestrictionDigest { enzyme: String, cut_at: usize },
    /// Amplify everything except `[removed_start, removed_end)`.
    InversePcr {
        removed_start: usize,
        removed_end: usize,
    },
}

/// Where a fragment's sequence came from.
#[derive(Clone, PartialEq, Debug)]
pub struct InsertSpec {
    pub source_id: String,
    pub source: Dna,
    /// Region of `source` to amplify, 0-based half-open.
    pub start: usize,
    pub end: usize,
    /// `Minus` flips the fragment before assembly.
    pub orientation: Strand,
}

impl InsertSpec {
    /// The fragment body as it appears in the final construct.
    pub fn body(&self) -> Option<Vec<Nuc>> {
        let slice = self.source.slice(self.start, self.end.checked_sub(self.start)?)?;
        Some(match self.orientation {
            Strand::Plus => slice,
            Strand::Minus => slice.iter().rev().map(|n| n.complement()).collect(),
        })
    }
}

/// How an inverse-PCR product is turned back into a circle, if at all.
#[derive(Clone, PartialEq, Debug)]
pub enum Recircularization {
    /// Not specified. A circular target cannot be claimed.
    None,
    /// A subsequent In-Fusion step joining the product's own ends through a
    /// homology of this length, carried on the primer tails.
    InFusionOverlap { bp: usize },
}

/// A single edit to apply, 0-based half-open on the source.
///
/// `start == end` is an insertion; an empty `replacement` is a deletion.
#[derive(Clone, PartialEq, Debug)]
pub struct Edit {
    pub start: usize,
    pub end: usize,
    pub replacement: Vec<Nuc>,
}

impl Edit {
    pub fn removed(&self) -> usize {
        self.end.saturating_sub(self.start)
    }

    pub fn is_insertion(&self) -> bool {
        self.start == self.end && !self.replacement.is_empty()
    }

    pub fn is_deletion(&self) -> bool {
        self.start < self.end && self.replacement.is_empty()
    }
}

/// Applies edits to a molecule, producing the intended target.
///
/// Edits must not overlap. They are applied right to left so earlier
/// coordinates stay valid.
pub fn apply_edits(source: &Dna, edits: &[Edit]) -> Result<Dna, PlanError> {
    let mut sorted: Vec<&Edit> = edits.iter().collect();
    sorted.sort_by_key(|e| e.start);
    for pair in sorted.windows(2) {
        if pair[0].end > pair[1].start {
            return Err(PlanError::OverlappingEdits);
        }
    }
    for e in &sorted {
        if e.end > source.len() || e.start > e.end {
            return Err(PlanError::EditOutOfRange);
        }
    }
    let mut bases = source.bases().to_vec();
    for e in sorted.iter().rev() {
        bases.splice(e.start..e.end, e.replacement.iter().copied());
    }
    if bases.is_empty() {
        return Err(PlanError::EmptyProduct);
    }
    Ok(Dna::new(bases, source.topology()))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PlanError {
    OverlappingEdits,
    EditOutOfRange,
    EmptyProduct,
    /// The template must be circular for this method.
    NeedsCircularTemplate,
    /// No primer could be placed at a required anchor.
    NoPrimerAtAnchor,
    /// The edit does not fit inside the available overlap.
    EditLargerThanOverlap,
    /// In-Fusion takes 1 to 3 inserts in one round.
    InsertCountOutOfRange { got: usize },
    /// A requested interval was empty or inverted.
    BadInterval,
}

impl core::fmt::Display for PlanError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let text = match self {
            PlanError::OverlappingEdits => "edits overlap; combine or separate them",
            PlanError::EditOutOfRange => "an edit lies outside the template",
            PlanError::EmptyProduct => "the edits would remove the entire molecule",
            PlanError::NeedsCircularTemplate => {
                "this method needs a circular template; confirm the topology"
            }
            PlanError::NoPrimerAtAnchor => {
                "no primer could be placed at a required position; move the \
                 boundary or widen the constraints"
            }
            PlanError::EditLargerThanOverlap => {
                "the edit is larger than the primer overlap can carry; use a \
                 longer overlap or an In-Fusion route"
            }
            PlanError::InsertCountOutOfRange { got } => {
                return write!(
                    f,
                    "In-Fusion takes 1 to 3 inserts in one round, but {got} were given; \
                     split them across rounds"
                )
            }
            PlanError::BadInterval => "an interval was empty or inverted",
        };
        f.write_str(text)
    }
}

/// Outcome of planning. Distinguishes "a circle was produced" from "a linear
/// molecule was produced", which PRD section 0 insists must never be conflated.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum PlanStatus {
    /// A complete route to the intended product.
    Complete,
    /// A valid linear amplicon, but no assembly step was specified. Not a
    /// finished circular clone.
    LinearProductOnly,
    /// A circular product was requested but no validated recircularization
    /// exists. Blocks candidacy and freezing.
    NoAssemblyRoute,
    /// A retired method was requested.
    UnsupportedMethod,
}

impl PlanStatus {
    /// Whether this plan may be offered as an order-ready candidate.
    pub fn is_offerable(&self) -> bool {
        matches!(self, PlanStatus::Complete | PlanStatus::LinearProductOnly)
    }
}

/// One piece of DNA entering the assembly.
#[derive(Clone, PartialEq, Debug)]
pub struct Fragment {
    pub id: String,
    /// The fragment's contribution to the final construct, without the
    /// homology arms that collapse during assembly.
    pub body: Vec<Nuc>,
    /// The molecule as actually amplified, including any primer tails. For a
    /// fragment that is not amplified this is the body, so read it together
    /// with [`Fragment::pcr_amplified`] rather than on its own.
    pub amplified: Vec<Nuc>,
    /// Whether **this plan's own primers** produce this fragment by PCR.
    ///
    /// A backbone opened with a restriction enzyme is *prepared*, not
    /// amplified: it has no primers and no amplicon. Anything that counts
    /// reactions or weighs the long-PCR burden has to know the difference, and
    /// inferring it from `amplified.len()` gets it wrong -- a cut backbone's
    /// `amplified` holds its body, which is the largest number in the plan.
    ///
    /// Note what the wording excludes. A backbone opened by *inverse PCR* is
    /// physically a PCR product, but [`plan_infusion`] does not design that
    /// divergent pair: it describes the preparation and leaves the primers to
    /// a separate design step. This flag says what the plan contains, not what
    /// the bench will do, because a reaction counted here without primers to
    /// run it would be a reaction nobody can set up. The plan says so in its
    /// notes.
    pub pcr_amplified: bool,
    pub source_id: String,
}

impl Fragment {
    pub fn body_len(&self) -> usize {
        self.body.len()
    }

    /// Length of the PCR product, or `None` when no PCR makes this fragment.
    pub fn amplicon_bp(&self) -> Option<usize> {
        if self.pcr_amplified {
            Some(self.amplified.len())
        } else {
            None
        }
    }
}

/// A homology-mediated join between two fragments.
#[derive(Clone, PartialEq, Debug)]
pub struct Junction {
    /// Index of the fragment ending at this junction.
    pub upstream: usize,
    /// Index of the fragment starting at this junction.
    pub downstream: usize,
    pub overlap: Vec<Nuc>,
}

impl Junction {
    pub fn overlap_bp(&self) -> usize {
        self.overlap.len()
    }
}

/// A named primer in a plan.
#[derive(Clone, PartialEq, Debug)]
pub struct PlanPrimer {
    pub id: String,
    pub role: String,
    pub primer: Primer,
}

/// A complete design for one round.
#[derive(Clone, PartialEq, Debug)]
pub struct Plan {
    pub method: Method,
    pub status: PlanStatus,
    pub fragments: Vec<Fragment>,
    pub junctions: Vec<Junction>,
    pub primers: Vec<PlanPrimer>,
    /// The circular or linear molecule this plan claims to produce. `None`
    /// when the status says no product can be claimed.
    pub product: Option<Dna>,
    /// Human-readable notes that the UI must surface.
    pub notes: Vec<String>,
}

impl Plan {
    /// Fragment count, which PRD `METHOD-V16-002` ties to the insert count.
    pub fn fragment_count(&self) -> usize {
        self.fragments.len()
    }

    pub fn junction_count(&self) -> usize {
        self.junctions.len()
    }

    pub fn primer(&self, id: &str) -> Option<&PlanPrimer> {
        self.primers.iter().find(|p| p.id == id)
    }

    /// The fragments a PCR actually produces, in plan order.
    ///
    /// Anything counting reactions or weighing the long-PCR burden has to use
    /// this rather than every fragment: a restriction-digested backbone is the
    /// largest piece in an In-Fusion plan and no PCR makes it, so counting it
    /// charged the method for a reaction nobody runs and for an amplicon that
    /// does not exist.
    pub fn amplified_fragments(&self) -> impl Iterator<Item = &Fragment> {
        self.fragments.iter().filter(|f| f.pcr_amplified)
    }

    /// Length of the longest PCR product in the plan.
    pub fn longest_amplicon_bp(&self) -> usize {
        self.amplified_fragments()
            .map(|f| f.amplified.len())
            .max()
            .unwrap_or(0)
    }

    /// Where each junction sits in the product, 0-based.
    ///
    /// The product is the fragment bodies concatenated in order -- homology
    /// arms collapse and add nothing -- so the junction after fragment `i` is
    /// at the cumulative length of bodies `0..=i`. On a circular product that
    /// wraps, which is why the last junction of a self-circularising plan
    /// comes out at 0 rather than at the product length.
    ///
    /// This is what a sequencing plan needs: a junction has to be read
    /// *across*, and that cannot be asked for without a coordinate.
    pub fn junction_positions(&self) -> Vec<usize> {
        let total: usize = self.fragments.iter().map(|f| f.body_len()).sum();
        if total == 0 {
            return self.junctions.iter().map(|_| 0).collect();
        }
        self.junctions
            .iter()
            .map(|j| {
                let upto: usize = self
                    .fragments
                    .iter()
                    .take(j.upstream + 1)
                    .map(|f| f.body_len())
                    .sum();
                upto % total
            })
            .collect()
    }
}

/// Lab defaults for the method-specific overlaps (PRD section 5).
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct CloningParams {
    /// Liu-Naismith total partial overlap between the two SDM primer tails.
    pub sdm_overlap_bp: usize,
    /// In-Fusion homology arm per junction; 20 is preferred for multi-fragment
    /// assemblies.
    pub infusion_overlap_bp: usize,
    pub constraints: Constraints,
}

impl Default for CloningParams {
    fn default() -> CloningParams {
        CloningParams {
            sdm_overlap_bp: 15,
            infusion_overlap_bp: 15,
            constraints: Constraints::default(),
        }
    }
}

impl CloningParams {
    /// PRD section 5: multi-fragment In-Fusion prefers a 20 bp arm.
    pub fn overlap_for_inserts(&self, inserts: usize) -> usize {
        if inserts >= 2 {
            self.infusion_overlap_bp.max(20)
        } else {
            self.infusion_overlap_bp
        }
    }
}

/// Picks the best-grading primer core anchored at `start`.
///
/// Core length is varied across the permitted range and the candidate with the
/// best tier wins, ties broken by closeness to the middle of the preferred
/// window. Returns `None` when no length yields a computable Tm, which happens
/// when the region contains an ambiguous base.
fn pick_core(
    template: &Dna,
    start: usize,
    strand: Strand,
    tail: &[Nuc],
    k: &CloningParams,
) -> Option<Primer> {
    let want = (k.constraints.tm_preferred.0 + k.constraints.tm_preferred.1) / 2.0;
    let mut best: Option<(Tier, i64, Primer)> = None;
    for len in k.constraints.core_len_min..=k.constraints.core_len_max {
        let anchor = match strand {
            Strand::Plus => start,
            // A reverse primer's core ends at `start`, so it begins len before.
            Strand::Minus => start.checked_sub(len)?,
        };
        let Some(p) = build_primer(template, anchor, len, strand, tail, &k.constraints.conditions)
        else {
            continue;
        };
        let tier = k.constraints.tier_for_tm(p.tm_core);
        let distance = ((p.tm_core - want).abs() * 1000.0) as i64;
        if best
            .as_ref()
            .is_none_or(|(bt, bd, _)| (tier, distance) < (*bt, *bd))
        {
            best = Some((tier, distance, p));
        }
    }
    best.map(|(_, _, p)| p)
}

fn revcomp(seq: &[Nuc]) -> Vec<Nuc> {
    seq.iter().rev().map(|n| n.complement()).collect()
}

/// Rotates a circular molecule so `position` lands in the middle.
///
/// Every method below works with interior coordinates and would otherwise need
/// modular arithmetic at each step, which is where origin bugs breed. Circular
/// molecules are rotation-equivalent, and Gate 3 compares rotation-aware, so
/// re-centring is free and removes the whole class of error.
pub fn centre_on(dna: &Dna, position: usize) -> (Dna, usize) {
    if dna.topology() != Topology::Circular || dna.is_empty() {
        return (dna.clone(), position);
    }
    let n = dna.len();
    let mid = n / 2;
    let shift = (position + n - mid) % n;
    (dna.rotated(shift), mid)
}

// ---------------------------------------------------------------- SDM ------

/// Plans Liu-Naismith partial-overlap site-directed mutagenesis.
///
/// ## Geometry
///
/// Let `T` be the intended target (the source with `edits` applied), of length
/// `n`, and `ov` the overlap. Choose `c` so the edited span lies inside
/// `[c, c + ov)`. Then:
///
/// * the forward primer begins at `T[c]`, its 5' tail covering `T[c .. c+ov)`
///   and its 3' core annealing at `T[c+ov ..)`;
/// * the reverse primer begins at `T[c+ov-1]` reading backwards, so its 5'
///   tail is the reverse complement of the same overlap and its 3' core
///   anneals at `T[.. c)`.
///
/// Both cores sit in unedited flanks, so both anneal to the **source**, which
/// is the template in the tube. The product runs forward from `c` all the way
/// around, finishing at `c+ov-1`, so it is `n + ov` bases long and carries a
/// direct terminal repeat of `ov`. Collapsing that repeat circularises it to
/// exactly `T`.
///
/// Placing the edit inside the overlap is what makes the mutation travel on
/// the primer tails rather than having to anneal to a template that does not
/// contain it yet.
pub fn plan_sdm(source: &Dna, edits: &[Edit], k: &CloningParams) -> Result<Plan, PlanError> {
    if source.topology() != Topology::Circular {
        return Err(PlanError::NeedsCircularTemplate);
    }
    if edits.is_empty() {
        return Err(PlanError::BadInterval);
    }
    let ov = k.sdm_overlap_bp;

    // Work on a re-centred source so no coordinate wraps the origin.
    let first = edits.iter().map(|e| e.start).min().unwrap_or(0);
    let (source_c, _) = centre_on(source, first);
    let shift = (first + source.len() - source_c.len() / 2) % source.len();
    let edits_c: Vec<Edit> = edits
        .iter()
        .map(|e| Edit {
            start: (e.start + source.len() - shift) % source.len(),
            end: (e.start + source.len() - shift) % source.len() + e.removed(),
            replacement: e.replacement.clone(),
        })
        .collect();

    let target = apply_edits(&source_c, &edits_c)?;

    // Edited span in target coordinates.
    let lo = edits_c.iter().map(|e| e.start).min().unwrap();
    let delta: i64 = edits_c
        .iter()
        .map(|e| e.replacement.len() as i64 - e.removed() as i64)
        .sum();
    let last = edits_c.iter().max_by_key(|e| e.start).unwrap();
    let hi = (last.start as i64 + last.replacement.len() as i64).max(lo as i64) as usize;
    let span = hi.saturating_sub(lo);
    let _ = delta;

    if span + 2 > ov {
        // The overlap must carry the whole edit and still leave flanking bases
        // on both sides for the two primers to share.
        return Err(PlanError::EditLargerThanOverlap);
    }
    // Centre the overlap window on the edited span.
    let pad = (ov - span) / 2;
    let c = lo.checked_sub(pad).ok_or(PlanError::EditOutOfRange)?;
    if c + ov > target.len() {
        return Err(PlanError::EditOutOfRange);
    }

    let overlap: Vec<Nuc> = target.slice(c, ov).ok_or(PlanError::EditOutOfRange)?;

    // Forward: tail is the overlap, core anneals to the source after the edit.
    let f_core_start_t = c + ov;
    let f_core_start_s = map_to_source(f_core_start_t, &edits_c);
    let forward = pick_core(&source_c, f_core_start_s, Strand::Plus, &overlap, k)
        .ok_or(PlanError::NoPrimerAtAnchor)?;

    // Reverse: tail is the overlap reverse-complemented, core anneals before
    // the edit. `c` is at or before the edit, so target and source agree there.
    let reverse = pick_core(&source_c, c, Strand::Minus, &revcomp(&overlap), k)
        .ok_or(PlanError::NoPrimerAtAnchor)?;

    // The amplicon: the whole target plus the duplicated overlap.
    let n = target.len();
    let mut amplified = Vec::with_capacity(n + ov);
    for i in 0..(n + ov) {
        amplified.push(target.bases()[(c + i) % n]);
    }

    let fragment = Fragment {
        id: "sdm_amplicon".into(),
        body: target.bases().to_vec(),
        amplified: amplified.clone(),
        pcr_amplified: true,
        source_id: "source_plasmid".into(),
    };
    // One fragment circularising on itself: a single junction, where the two
    // terminal repeats meet.
    let junction = Junction {
        upstream: 0,
        downstream: 0,
        overlap: overlap.clone(),
    };

    let mut notes = vec![format!(
        "Liu-Naismith partial overlap of {ov} bp; the amplicon is {} bp and carries \
         a {ov} bp direct terminal repeat that circularises to {} bp.",
        amplified.len(),
        n
    )];
    if forward.tail.len() != ov || reverse.tail.len() != ov {
        notes.push("The primer tails do not both equal the overlap length.".into());
    }

    Ok(Plan {
        method: Method::Sdm,
        status: PlanStatus::Complete,
        fragments: vec![fragment],
        junctions: vec![junction],
        primers: vec![
            PlanPrimer {
                id: "SDM_F".into(),
                role: "forward mutagenic primer".into(),
                primer: forward,
            },
            PlanPrimer {
                id: "SDM_R".into(),
                role: "reverse mutagenic primer".into(),
                primer: reverse,
            },
        ],
        product: Some(target),
        notes,
    })
}

/// Maps a target coordinate at or after all edits back to source coordinates.
fn map_to_source(target_pos: usize, edits: &[Edit]) -> usize {
    let mut pos = target_pos as i64;
    for e in edits {
        if target_pos >= e.start + e.replacement.len() {
            pos += e.removed() as i64 - e.replacement.len() as i64;
        }
    }
    pos.max(0) as usize
}

// ----------------------------------------------------------- In-Fusion -----

/// Plans an In-Fusion assembly of a backbone plus 1 to 3 inserts.
///
/// The final construct is the linearised vector body followed by each insert
/// body in order. Homology arms are carried on primer tails and **collapse**
/// during assembly, so they add nothing to the product: `N` inserts give
/// `N + 1` fragments and `N + 1` circular junctions, exactly as PRD
/// `METHOD-V16-002` requires.
pub fn plan_infusion(
    vector: &Dna,
    preparation: &VectorPreparation,
    inserts: &[InsertSpec],
    k: &CloningParams,
) -> Result<Plan, PlanError> {
    if vector.topology() != Topology::Circular {
        return Err(PlanError::NeedsCircularTemplate);
    }
    if inserts.is_empty() || inserts.len() > 3 {
        return Err(PlanError::InsertCountOutOfRange { got: inserts.len() });
    }
    let ov = k.overlap_for_inserts(inserts.len());
    let n = vector.len();

    // Open the backbone. Either route yields a linear body; neither is a
    // method in its own right.
    let (vector_body, prep_note) = match preparation {
        VectorPreparation::RestrictionDigest { enzyme, cut_at } => {
            if *cut_at >= n {
                return Err(PlanError::BadInterval);
            }
            let rotated = vector.rotated(*cut_at);
            (
                rotated.bases().to_vec(),
                format!("Backbone linearised by {enzyme} at {}.", cut_at + 1),
            )
        }
        VectorPreparation::InversePcr {
            removed_start,
            removed_end,
        } => {
            if removed_end <= removed_start || *removed_end > n {
                return Err(PlanError::BadInterval);
            }
            // Everything except the removed span, beginning just after it.
            let keep = n - (removed_end - removed_start);
            let rotated = vector.rotated(*removed_end);
            (
                rotated.bases()[..keep].to_vec(),
                format!(
                    "Backbone linearised by inverse PCR, removing {}-{} ({} bp).",
                    removed_start + 1,
                    removed_end,
                    removed_end - removed_start
                ),
            )
        }
    };
    if vector_body.len() < ov {
        return Err(PlanError::BadInterval);
    }

    // Bodies in assembly order: vector, then each insert.
    let mut bodies: Vec<Vec<Nuc>> = vec![vector_body.clone()];
    for ins in inserts {
        let body = ins.body().ok_or(PlanError::BadInterval)?;
        if body.len() < ov {
            return Err(PlanError::BadInterval);
        }
        bodies.push(body);
    }

    // Junction j joins body j to body j+1, wrapping at the end.
    //
    // Each junction's homology is carried by exactly **one** of the two
    // fragments; the other supplies it natively. Carrying it on both would
    // leave the fragments overlapping at a shifted position instead of a
    // shared end, and they would not anneal.
    //
    // So every junction is mediated by the downstream fragment's forward tail,
    // taken from the end of the upstream body -- except the last junction,
    // which runs back into the backbone. The backbone is not amplified when it
    // was cut with an enzyme, so that one is carried by the final insert's
    // reverse tail instead, taken from the start of the backbone body.
    let count = bodies.len();
    let mut junctions = Vec::with_capacity(count);
    for j in 0..count {
        let overlap = if j + 1 == count {
            bodies[0][..ov].to_vec()
        } else {
            let upstream = &bodies[j];
            upstream[upstream.len() - ov..].to_vec()
        };
        junctions.push(Junction {
            upstream: j,
            downstream: (j + 1) % count,
            overlap,
        });
    }

    // Primers. The vector is not amplified when it was cut with an enzyme, so
    // only the inserts get primers in that case.
    let mut primers = Vec::new();
    let mut fragments = Vec::new();

    // The backbone carries no primers from this planner under either
    // preparation, so it is not one of this plan's PCR products. For the
    // inverse-PCR preparation that is a gap rather than a fact about the
    // bench, and the note below states it instead of the flag implying a
    // reaction whose primers do not exist.
    fragments.push(Fragment {
        id: "backbone".into(),
        body: vector_body.clone(),
        amplified: vector_body.clone(),
        pcr_amplified: false,
        source_id: "vector".into(),
    });

    for (i, ins) in inserts.iter().enumerate() {
        let upstream_body = &bodies[i];
        let is_last = i + 1 == inserts.len();

        // Forward tail: the last `ov` of whatever precedes this insert. This
        // alone mediates the junction, so the upstream fragment needs no
        // matching tail of its own.
        let f_tail = upstream_body[upstream_body.len() - ov..].to_vec();
        // Only the final insert carries a reverse tail, closing the circle back
        // into the backbone, which is not amplified and so cannot carry it.
        let r_tail = if is_last {
            revcomp(&bodies[0][..ov])
        } else {
            Vec::new()
        };

        // Cores anneal to the donor, in donor coordinates and orientation.
        let (f_anchor, r_anchor, strand_f, strand_r) = match ins.orientation {
            Strand::Plus => (ins.start, ins.end, Strand::Plus, Strand::Minus),
            // A flipped insert is amplified from the other end of the donor.
            Strand::Minus => (ins.end, ins.start, Strand::Minus, Strand::Plus),
        };
        // The orientation is already carried by the anchors and strands chosen
        // above, so both cases take the same call.
        let fwd = pick_core(&ins.source, f_anchor, strand_f, &f_tail, k)
            .ok_or(PlanError::NoPrimerAtAnchor)?;
        let rev = pick_core(&ins.source, r_anchor, strand_r, &r_tail, k)
            .ok_or(PlanError::NoPrimerAtAnchor)?;

        let body = bodies[i + 1].clone();
        let mut amplified = f_tail.clone();
        amplified.extend_from_slice(&body);
        amplified.extend_from_slice(&r_tail.iter().rev().map(|n| n.complement()).collect::<Vec<_>>());

        fragments.push(Fragment {
            id: format!("insert_{}", i + 1),
            body,
            amplified,
            pcr_amplified: true,
            source_id: ins.source_id.clone(),
        });
        primers.push(PlanPrimer {
            id: format!("INS{}_F", i + 1),
            role: format!("insert {} forward, {ov} bp homology arm", i + 1),
            primer: fwd,
        });
        primers.push(PlanPrimer {
            id: format!("INS{}_R", i + 1),
            role: format!("insert {} reverse, {ov} bp homology arm", i + 1),
            primer: rev,
        });
    }

    // The product: bodies concatenated, circularised. Homology arms collapse.
    let mut product_bases = Vec::new();
    for body in &bodies {
        product_bases.extend_from_slice(body);
    }
    let product = Dna::new(product_bases, Topology::Circular);

    let mut notes = vec![
        prep_note,
        format!(
            "{} insert(s): {} fragments, {} circular junctions, {ov} bp homology each.",
            inserts.len(),
            count,
            count
        ),
    ];
    if matches!(preparation, VectorPreparation::InversePcr { .. }) {
        notes.push(
            "The backbone's divergent primer pair is not designed here. Design it \
             as its own inverse PCR and validate it separately: this plan counts \
             neither the reaction nor its amplicon."
                .into(),
        );
    }

    Ok(Plan {
        method: Method::InFusion,
        status: PlanStatus::Complete,
        fragments,
        junctions,
        primers,
        product: Some(product),
        notes,
    })
}

// --------------------------------------------------------- Inverse PCR -----

/// Plans a standalone inverse PCR: divergent primers on a circular template.
///
/// The product is a **linear** amplicon of everything outside
/// `[removed_start, removed_end)`. PRD section 0 is emphatic that this is an
/// amplification technique, not an assembly chemistry: without a validated
/// recircularization the plan is [`PlanStatus::LinearProductOnly`], and if the
/// caller wants a circular plasmid it becomes
/// [`PlanStatus::NoAssemblyRoute`], which blocks candidacy. A T4 ligation step
/// is never offered as the way out.
pub fn plan_inverse_pcr(
    template: &Dna,
    removed_start: usize,
    removed_end: usize,
    recircularization: &Recircularization,
    want_circular_product: bool,
    k: &CloningParams,
) -> Result<Plan, PlanError> {
    if template.topology() != Topology::Circular {
        return Err(PlanError::NeedsCircularTemplate);
    }
    let n = template.len();
    if removed_end <= removed_start || removed_end > n {
        return Err(PlanError::BadInterval);
    }

    let kept = n - (removed_end - removed_start);
    // Re-centre so the kept span is interior and no primer anchor wraps.
    let rotated = template.rotated(removed_end);
    let body: Vec<Nuc> = rotated.bases()[..kept].to_vec();

    // Forward primer starts just after the removed span; reverse primer's core
    // ends just before it. On the original circle they point away from each
    // other, which is what makes this inverse PCR.
    let (f_tail, r_tail, overlap) = match recircularization {
        Recircularization::None => (Vec::new(), Vec::new(), Vec::new()),
        Recircularization::InFusionOverlap { bp } => {
            let bp = (*bp).min(kept);
            // The forward primer carries the kept region's own 3' end, so the
            // linear product gains a terminal direct repeat and can close.
            let arm = body[kept - bp..].to_vec();
            (arm.clone(), Vec::new(), arm)
        }
    };

    let forward = pick_core(&rotated, 0, Strand::Plus, &f_tail, k)
        .ok_or(PlanError::NoPrimerAtAnchor)?;
    let reverse = pick_core(&rotated, kept, Strand::Minus, &r_tail, k)
        .ok_or(PlanError::NoPrimerAtAnchor)?;

    let mut amplified = f_tail.clone();
    amplified.extend_from_slice(&body);

    let (status, product, mut notes) = match recircularization {
        Recircularization::None => {
            if want_circular_product {
                (
                    PlanStatus::NoAssemblyRoute,
                    None,
                    vec![
                        "A circular plasmid was requested, but inverse PCR only \
                         linearises. Specify a validated recircularization route, or \
                         add an explicit In-Fusion step. T4 ligation is not supported."
                            .to_string(),
                    ],
                )
            } else {
                (
                    PlanStatus::LinearProductOnly,
                    Some(Dna::new(body.clone(), Topology::Linear)),
                    vec![format!(
                        "Linear product of {kept} bp. This is not a finished circular \
                         clone; declaring one needs a separate assembly step."
                    )],
                )
            }
        }
        Recircularization::InFusionOverlap { bp } => (
            PlanStatus::Complete,
            Some(Dna::new(body.clone(), Topology::Circular)),
            vec![format!(
                "Linear product of {} bp closes through a {bp} bp terminal repeat in a \
                 subsequent In-Fusion step, giving a {kept} bp circle.",
                amplified.len()
            )],
        ),
    };
    notes.push(format!(
        "Removes {}-{} ({} bp) from a {n} bp template.",
        removed_start + 1,
        removed_end,
        removed_end - removed_start
    ));

    let junctions = if overlap.is_empty() {
        Vec::new()
    } else {
        vec![Junction {
            upstream: 0,
            downstream: 0,
            overlap,
        }]
    };

    Ok(Plan {
        method: Method::InversePcr,
        status,
        fragments: vec![Fragment {
            id: "inverse_amplicon".into(),
            body,
            amplified,
            pcr_amplified: true,
            source_id: "template".into(),
        }],
        junctions,
        primers: vec![
            PlanPrimer {
                id: "INV_F".into(),
                role: "divergent forward".into(),
                primer: forward,
            },
            PlanPrimer {
                id: "INV_R".into(),
                role: "divergent reverse".into(),
                primer: reverse,
            },
        ],
        product,
        notes,
    })
}

/// Builds the refusal for a retired method. Never rewrites the design.
pub fn unsupported_method_plan(name: &str) -> Plan {
    Plan {
        method: Method::InFusion,
        status: PlanStatus::UnsupportedMethod,
        fragments: Vec::new(),
        junctions: Vec::new(),
        primers: Vec::new(),
        product: None,
        notes: vec![format!(
            "'{name}' is not supported. Choose SDM, In-Fusion or Inverse PCR and \
             recalculate; the design is not converted automatically, and every \
             primer must be redesigned and revalidated."
        )],
    }
}


// -------------------------------------------------- the method registry ----

/// Where a named operation sits in the method hierarchy.
///
/// PRD `METHOD-V16-004` turns on this distinction: a restriction digest opens
/// a backbone, but calling it a cloning method is what lets a design claim a
/// route it does not have. The registry states the level explicitly so sheet
/// 18 can print it rather than imply it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Level {
    /// One of the three methods a design may be planned with.
    TopLevel,
    /// A preparation step used *inside* a method. Never a route on its own.
    Preparation,
    /// Recognised so it can be refused by name, never converted.
    Retired,
}

impl Level {
    pub fn as_str(self) -> &'static str {
        match self {
            Level::TopLevel => "TOP_LEVEL",
            Level::Preparation => "PREPARATION",
            Level::Retired => "RETIRED",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct RegistryEntry {
    pub id: &'static str,
    pub label: &'static str,
    pub level: Level,
    pub note: &'static str,
}

/// The complete method registry: what is supported, what is only a step
/// inside something else, and what is refused.
pub fn registry() -> Vec<RegistryEntry> {
    vec![
        RegistryEntry {
            id: "SDM",
            label: "Site-directed mutagenesis",
            level: Level::TopLevel,
            note: "Liu-Naismith partial overlap. One amplicon carries a direct \
                   terminal repeat and circularises on itself.",
        },
        RegistryEntry {
            id: "INFUSION",
            label: "In-Fusion",
            level: Level::TopLevel,
            note: "One to three inserts joined to a linearised backbone through \
                   homology arms carried on the primer tails.",
        },
        RegistryEntry {
            id: "INVERSE_PCR",
            label: "Inverse PCR",
            level: Level::TopLevel,
            note: "Divergent primers on a circular template. An amplification \
                   technique: the product is linear unless a separate assembly \
                   step closes it.",
        },
        RegistryEntry {
            id: "RESTRICTION_DIGEST",
            label: "Restriction digest (vector preparation)",
            level: Level::Preparation,
            note: "Opens an In-Fusion backbone at one site. Not a route on its own.",
        },
        RegistryEntry {
            id: "VECTOR_INVERSE_PCR",
            label: "Vector inverse PCR (vector preparation)",
            level: Level::Preparation,
            note: "Opens an In-Fusion backbone by amplifying around a removed \
                   region. Not a route on its own.",
        },
        RegistryEntry {
            id: "DPNI",
            label: "DpnI digest (template removal)",
            level: Level::Preparation,
            note: "Removes methylated parental plasmid after amplification. Not a \
                   route on its own.",
        },
        RegistryEntry {
            id: "RE_T4_LIGATION",
            label: "Restriction + T4 ligation",
            level: Level::Retired,
            note: "Not supported. A design naming it is refused as \
                   UNSUPPORTED_METHOD and is never converted automatically; every \
                   primer must be redesigned and revalidated.",
        },
        RegistryEntry {
            id: "T4_LIGATION",
            label: "T4 ligation",
            level: Level::Retired,
            note: "Not supported. See RE_T4_LIGATION.",
        },
        RegistryEntry {
            id: "RE_LIGATION",
            label: "Restriction + ligation",
            level: Level::Retired,
            note: "Not supported. See RE_T4_LIGATION.",
        },
        RegistryEntry {
            id: "KLD",
            label: "KLD (kinase-ligase-DpnI)",
            level: Level::Retired,
            note: "Not supported. The ligation-based circularisation it relies on \
                   is outside v1.6.",
        },
    ]
}

// --------------------------------------------------- bench steps after PCR ----

/// One bench step after the PCR itself.
///
/// No volume and no incubation time appears here. Those are reagent figures,
/// and PRD 17.1 forbids the app from settling an unconfirmed quantity on the
/// researcher's behalf; the Protocol Builder fills in what it has been told
/// and marks the rest as a hold. What a step *is* and what goes wrong if it is
/// skipped are design facts, so they are stated.
#[derive(Clone, PartialEq, Debug)]
pub struct ProtocolStep {
    pub stage: &'static str,
    pub detail: String,
    /// What goes wrong if the step is skipped or done out of order.
    pub caution: Option<String>,
}

fn step(stage: &'static str, detail: impl Into<String>) -> ProtocolStep {
    ProtocolStep {
        stage,
        detail: detail.into(),
        caution: None,
    }
}

fn step_with_caution(
    stage: &'static str,
    detail: impl Into<String>,
    caution: impl Into<String>,
) -> ProtocolStep {
    ProtocolStep {
        stage,
        detail: detail.into(),
        caution: Some(caution.into()),
    }
}

/// The method-specific bench steps that follow the PCR, derived from the plan.
///
/// Derived, not stored: the steps follow from the method, the number of
/// fragments and whether the plan actually reaches a circular product, so a
/// plan that stops at a linear molecule cannot print a transformation step.
pub fn post_pcr_steps(plan: &Plan) -> Vec<ProtocolStep> {
    let overlap_bp = plan.junctions.first().map(|j| j.overlap_bp()).unwrap_or(0);
    let circular = plan
        .product
        .as_ref()
        .map(|p| p.is_circular())
        .unwrap_or(false);

    let mut steps = Vec::new();

    match plan.status {
        PlanStatus::UnsupportedMethod => {
            return vec![step_with_caution(
                "Blocked",
                "This design names a method that v1.6 does not support, so there \
                 is no protocol to run.",
                "Do not adapt the steps of another method to it. Choose a \
                 supported method and recalculate the primers.",
            )];
        }
        PlanStatus::NoAssemblyRoute => {
            return vec![step_with_caution(
                "Blocked",
                "No validated route closes this product into a circle, so the \
                 protocol stops at the amplicon.",
                "A circular construct cannot be claimed from this plan.",
            )];
        }
        _ => {}
    }

    match plan.method {
        Method::Sdm => {
            steps.push(step_with_caution(
                "DpnI digest",
                "Digest the methylated parental plasmid carried over from the PCR.",
                "Parental plasmid transforms as well as the product does, so \
                 skipping this leaves mostly unedited colonies.",
            ));
            steps.push(step(
                "Cleanup",
                "Column- or bead-clean the digested amplicon before assembly.",
            ));
            steps.push(step(
                "Circularisation",
                format!(
                    "Join the amplicon to itself through its {overlap_bp} bp direct \
                     terminal repeat."
                ),
            ));
        }
        Method::InFusion => {
            steps.push(step_with_caution(
                "Fragment check",
                format!(
                    "Confirm each of the {} fragments runs as a single band at its \
                     expected length before pooling.",
                    plan.fragment_count()
                ),
                "A second band in any fragment becomes a misassembly that the \
                 in-silico check cannot see.",
            ));
            steps.push(step(
                "Cleanup",
                "Clean each fragment to remove primers and template.",
            ));
            steps.push(step_with_caution(
                "Assembly",
                format!(
                    "Pool the linearised backbone with the insert(s) and run the \
                     In-Fusion reaction. {} junctions of {overlap_bp} bp homology.",
                    plan.junction_count()
                ),
                "The vector-to-insert molar ratio is a bench figure and is not \
                 computed here; use the lab SOP value.",
            ));
        }
        Method::InversePcr => {
            steps.push(step_with_caution(
                "DpnI digest",
                "Digest the methylated parental plasmid carried over from the PCR.",
                "Parental plasmid transforms as well as the product does, so \
                 skipping this leaves mostly unedited colonies.",
            ));
            steps.push(step("Cleanup", "Clean the amplicon."));
            if circular && overlap_bp > 0 {
                steps.push(step(
                    "Circularisation",
                    format!(
                        "Close the linear product through its {overlap_bp} bp terminal \
                         repeat in a separate In-Fusion step."
                    ),
                ));
            } else {
                steps.push(step_with_caution(
                    "Stop",
                    "The product is linear and no recircularization has been \
                     validated for this plan.",
                    "There is no transformation step: a ligation is not offered as \
                     a substitute.",
                ));
                return steps;
            }
        }
    }

    steps.push(step("Transformation", "Transform and plate on the marker the backbone carries."));
    steps.push(step_with_caution(
        "Colony PCR",
        "Screen colonies for the expected product length.",
        "A colony PCR of the right length is not a sequence check.",
    ));
    steps.push(step(
        "Sanger",
        format!(
            "Read across every junction and across the edited region. {} junction(s) \
             to confirm.",
            plan.junction_count().max(1)
        ),
    ));
    steps
}


#[cfg(test)]
mod tests {
    use super::*;

    fn circ(s: &str) -> Dna {
        Dna::parse(s, Topology::Circular).unwrap()
    }

    fn lin(s: &str) -> Dna {
        Dna::parse(s, Topology::Linear).unwrap()
    }

    fn bases(s: &str) -> Vec<Nuc> {
        lin(s).bases().to_vec()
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
        circ(&Rng(seed).dna(n))
    }

    // ------------------------------------------------------------ edits --

    #[test]
    fn edits_apply_in_coordinate_order() {
        let s = lin("AAAACCCCGGGGTTTT");
        // Substitution.
        let t = apply_edits(&s, &[Edit { start: 4, end: 8, replacement: bases("TTTT") }]).unwrap();
        assert_eq!(t.to_string_upper(), "AAAATTTTGGGGTTTT");
        // Deletion.
        let d = apply_edits(&s, &[Edit { start: 4, end: 8, replacement: vec![] }]).unwrap();
        assert_eq!(d.to_string_upper(), "AAAAGGGGTTTT");
        // Insertion.
        let i = apply_edits(&s, &[Edit { start: 4, end: 4, replacement: bases("GG") }]).unwrap();
        assert_eq!(i.to_string_upper(), "AAAAGGCCCCGGGGTTTT");
        // Two edits at once stay correctly positioned.
        let two = apply_edits(
            &s,
            &[
                Edit { start: 0, end: 0, replacement: bases("TT") },
                Edit { start: 12, end: 16, replacement: bases("AA") },
            ],
        )
        .unwrap();
        assert_eq!(two.to_string_upper(), "TTAAAACCCCGGGGAA");
    }

    #[test]
    fn overlapping_or_out_of_range_edits_are_refused() {
        let s = lin("AAAACCCCGGGG");
        assert_eq!(
            apply_edits(&s, &[
                Edit { start: 0, end: 6, replacement: vec![] },
                Edit { start: 4, end: 8, replacement: vec![] },
            ]),
            Err(PlanError::OverlappingEdits)
        );
        assert_eq!(
            apply_edits(&s, &[Edit { start: 0, end: 99, replacement: vec![] }]),
            Err(PlanError::EditOutOfRange)
        );
        assert_eq!(
            apply_edits(&s, &[Edit { start: 0, end: 12, replacement: vec![] }]),
            Err(PlanError::EmptyProduct)
        );
    }

    // -------------------------------------------------------------- SDM --

    /// The defining property: collapsing the amplicon's terminal repeat must
    /// give back exactly the intended target.
    #[test]
    fn sdm_amplicon_circularises_to_the_intended_target() {
        let source = plasmid(0xA1, 2400);
        let k = CloningParams::default();
        let edit = Edit {
            start: 1200,
            end: 1203,
            replacement: bases("TTT"),
        };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        assert_eq!(plan.method, Method::Sdm);
        assert_eq!(plan.status, PlanStatus::Complete);

        let target = plan.product.clone().unwrap();
        let amp = &plan.fragments[0].amplified;
        let ov = k.sdm_overlap_bp;

        // Length is the target plus the duplicated overlap.
        assert_eq!(amp.len(), target.len() + ov, "amplicon length");
        // Terminal direct repeat.
        assert_eq!(&amp[..ov], &amp[amp.len() - ov..], "terminal repeat");
        // Collapsing it reproduces the target, up to rotation.
        let collapsed = Dna::new(amp[..amp.len() - ov].to_vec(), Topology::Circular);
        assert!(
            collapsed.same_molecule(&target),
            "collapsed amplicon is not the target"
        );
        // And the target really is the source with the edit applied.
        let expected = apply_edits(&source, &[edit]).unwrap();
        assert!(target.same_molecule(&expected), "target is not source+edit");
        assert_eq!(target.len(), source.len(), "a 3-for-3 substitution keeps length");
    }

    /// Both SDM primer cores must anneal to the **source**, since that is the
    /// template in the tube. A core that only matches the mutated target would
    /// have nothing to prime on in cycle 1.
    #[test]
    fn sdm_cores_anneal_to_the_unmutated_source() {
        let source = plasmid(0xB2, 2000);
        let k = CloningParams::default();
        let plan = plan_sdm(
            &source,
            &[Edit { start: 900, end: 902, replacement: bases("GC") }],
            &k,
        )
        .unwrap();

        for id in ["SDM_F", "SDM_R"] {
            let p = &plan.primer(id).unwrap().primer;
            let hits = specificity::find_hits(&p.core, &source, &specificity::SearchParams::exact());
            assert!(
                hits.iter().any(|h| h.strand == p.strand),
                "{id} core does not anneal to the source"
            );
            // The tail is the overlap and carries the mutation; it must not
            // be counted as annealing.
            assert_eq!(p.tail.len(), k.sdm_overlap_bp, "{id} tail is the overlap");
        }
    }

    /// The two tails are reverse complements of each other: that complementary
    /// overlap is what circularises the product.
    #[test]
    fn sdm_primer_tails_are_complementary_over_the_overlap() {
        let source = plasmid(0xC3, 1800);
        let k = CloningParams::default();
        let plan = plan_sdm(
            &source,
            &[Edit { start: 800, end: 801, replacement: bases("A") }],
            &k,
        )
        .unwrap();
        let f = &plan.primer("SDM_F").unwrap().primer;
        let r = &plan.primer("SDM_R").unwrap().primer;
        assert_eq!(f.tail, revcomp(&r.tail), "tails must be complementary");
        assert_eq!(plan.junctions.len(), 1);
        assert_eq!(plan.junctions[0].overlap_bp(), k.sdm_overlap_bp);
    }

    #[test]
    fn sdm_handles_insertions_and_deletions_that_fit_the_overlap() {
        let source = plasmid(0xD4, 2000);
        let k = CloningParams::default();

        let ins = plan_sdm(
            &source,
            &[Edit { start: 1000, end: 1000, replacement: bases("ACGTAC") }],
            &k,
        )
        .unwrap();
        assert_eq!(ins.product.as_ref().unwrap().len(), source.len() + 6);

        let del = plan_sdm(
            &source,
            &[Edit { start: 1000, end: 1009, replacement: vec![] }],
            &k,
        )
        .unwrap();
        assert_eq!(del.product.as_ref().unwrap().len(), source.len() - 9);
        // Deletions still round-trip through the terminal repeat.
        let amp = &del.fragments[0].amplified;
        let ov = k.sdm_overlap_bp;
        assert_eq!(&amp[..ov], &amp[amp.len() - ov..]);
    }

    /// An edit too large for the overlap must be refused with a reason, not
    /// silently truncated or widened.
    #[test]
    fn sdm_refuses_an_edit_larger_than_the_overlap() {
        let source = plasmid(0xE5, 2000);
        let k = CloningParams::default();
        let big = bases("ACGTACGTACGTACGTACGTACGT"); // 24 nt into a 15 bp overlap
        assert_eq!(
            plan_sdm(&source, &[Edit { start: 1000, end: 1000, replacement: big }], &k),
            Err(PlanError::EditLargerThanOverlap)
        );
        // Widening the overlap makes the same edit feasible.
        let wide = CloningParams { sdm_overlap_bp: 30, ..CloningParams::default() };
        assert!(plan_sdm(
            &source,
            &[Edit {
                start: 1000,
                end: 1000,
                replacement: bases("ACGTACGTACGTACGTACGTACGT")
            }],
            &wide
        )
        .is_ok());
    }

    #[test]
    fn sdm_requires_a_circular_template() {
        let linear = lin(&Rng(0xF6).dna(2000));
        assert_eq!(
            plan_sdm(&linear, &[Edit { start: 900, end: 901, replacement: bases("A") }], &CloningParams::default()),
            Err(PlanError::NeedsCircularTemplate)
        );
    }

    /// An edit next to the origin must work exactly as one in the middle:
    /// re-centring removes the wrap-around case entirely.
    #[test]
    fn sdm_works_for_an_edit_at_the_origin() {
        let source = plasmid(0x17, 2000);
        let k = CloningParams::default();
        for position in [0usize, 1, 3, 1999, 1000] {
            let edit = Edit {
                start: position,
                end: position + 1,
                replacement: bases("A"),
            };
            if position + 1 > source.len() {
                continue;
            }
            let plan = plan_sdm(&source, &[edit.clone()], &k)
                .unwrap_or_else(|e| panic!("position {position}: {e}"));
            let expected = apply_edits(&source, &[edit]).unwrap();
            assert!(
                plan.product.as_ref().unwrap().same_molecule(&expected),
                "position {position} produced the wrong target"
            );
        }
    }

    // -------------------------------------------------------- In-Fusion --

    fn insert_from(seed: u64, len: usize, id: &str) -> InsertSpec {
        let donor = lin(&Rng(seed).dna(len + 400));
        InsertSpec {
            source_id: id.into(),
            source: donor,
            start: 200,
            end: 200 + len,
            orientation: Strand::Plus,
        }
    }

    /// PRD METHOD-V16-002: N inserts give N+1 fragments and N+1 junctions.
    #[test]
    fn infusion_fragment_and_junction_counts_follow_the_insert_count() {
        let vector = plasmid(0x21, 3000);
        let k = CloningParams::default();
        let prep = VectorPreparation::RestrictionDigest {
            enzyme: "EcoRI".into(),
            cut_at: 1500,
        };
        for n in 1..=3usize {
            let inserts: Vec<InsertSpec> = (0..n)
                .map(|i| insert_from(0x300 + i as u64, 600, &format!("donor{i}")))
                .collect();
            let plan = plan_infusion(&vector, &prep, &inserts, &k).unwrap();
            assert_eq!(plan.fragment_count(), n + 1, "{n} inserts -> fragments");
            assert_eq!(plan.junction_count(), n + 1, "{n} inserts -> junctions");
            assert_eq!(plan.primers.len(), 2 * n, "two primers per insert");
            assert_eq!(plan.method, Method::InFusion);
        }
    }

    /// Four inserts in one round is out of range; the caller must split it
    /// across rounds rather than have the tool silently accept it.
    #[test]
    fn infusion_refuses_more_than_three_inserts_in_one_round() {
        let vector = plasmid(0x22, 3000);
        let k = CloningParams::default();
        let prep = VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 100 };
        let four: Vec<InsertSpec> = (0..4)
            .map(|i| insert_from(0x400 + i as u64, 400, &format!("d{i}")))
            .collect();
        assert_eq!(
            plan_infusion(&vector, &prep, &four, &k),
            Err(PlanError::InsertCountOutOfRange { got: 4 })
        );
        assert_eq!(
            plan_infusion(&vector, &prep, &[], &k),
            Err(PlanError::InsertCountOutOfRange { got: 0 })
        );
    }

    /// The homology arms collapse: the product is exactly the bodies joined,
    /// with no duplicated overlap left behind.
    #[test]
    fn infusion_product_is_the_bodies_joined_with_overlaps_collapsed() {
        let vector = plasmid(0x23, 3000);
        let k = CloningParams::default();
        let prep = VectorPreparation::RestrictionDigest { enzyme: "BamHI".into(), cut_at: 900 };
        let inserts = vec![insert_from(0x501, 600, "donorA"), insert_from(0x502, 450, "donorB")];
        let plan = plan_infusion(&vector, &prep, &inserts, &k).unwrap();

        let product = plan.product.as_ref().unwrap();
        assert_eq!(product.topology(), Topology::Circular);
        let expected_len: usize = plan.fragments.iter().map(|f| f.body_len()).sum();
        assert_eq!(product.len(), expected_len, "overlaps must not add length");
        assert_eq!(product.len(), 3000 + 600 + 450);

        // Each junction's homology really is the end of its upstream body and
        // the start of the amplified downstream fragment.
        let ov = k.overlap_for_inserts(2);
        assert_eq!(ov, 20, "multi-fragment assemblies prefer a 20 bp arm");
        let last = plan.junctions.len() - 1;
        for (i, j) in plan.junctions.iter().enumerate() {
            assert_eq!(j.overlap_bp(), ov);
            if i == last {
                // The closing junction runs back into the backbone, which is
                // not amplified, so its homology is the backbone's own start.
                let backbone = &plan.fragments[0].body;
                assert_eq!(&backbone[..ov], &j.overlap[..], "closing junction");
            } else {
                let up = &plan.fragments[j.upstream].body;
                assert_eq!(&up[up.len() - ov..], &j.overlap[..], "junction {i}");
            }
        }
        // The enzyme-cut backbone carries no arm. Each insert carries one on
        // its 5' end; only the last also carries one on its 3' end, closing
        // the circle back into the backbone.
        assert_eq!(plan.fragments[0].amplified.len(), plan.fragments[0].body.len());
        let inserts_n = plan.fragments.len() - 1;
        for (i, f) in plan.fragments[1..].iter().enumerate() {
            let arms = if i + 1 == inserts_n { 2 } else { 1 };
            assert_eq!(
                f.amplified.len(),
                f.body.len() + arms * ov,
                "insert {} carries {arms} homology arm(s)",
                i + 1
            );
        }
    }

    /// Both backbone preparations are allowed, and neither becomes a method of
    /// its own (PRD METHOD-V16-004).
    #[test]
    fn both_vector_preparations_are_accepted_and_stay_internal() {
        let vector = plasmid(0x24, 3000);
        let k = CloningParams::default();
        let inserts = vec![insert_from(0x601, 500, "donor")];

        let cut = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest { enzyme: "EcoRV".into(), cut_at: 1200 },
            &inserts,
            &k,
        )
        .unwrap();
        assert_eq!(cut.product.as_ref().unwrap().len(), 3000 + 500);
        assert_eq!(cut.method, Method::InFusion, "still In-Fusion, not 'RE cloning'");

        // Inverse-PCR linearisation that also deletes 400 bp.
        let inv = plan_infusion(
            &vector,
            &VectorPreparation::InversePcr { removed_start: 1000, removed_end: 1400 },
            &inserts,
            &k,
        )
        .unwrap();
        assert_eq!(inv.product.as_ref().unwrap().len(), 3000 - 400 + 500);
        assert_eq!(inv.method, Method::InFusion);
        assert!(inv.notes.iter().any(|n| n.contains("inverse PCR")));
    }

    /// A flipped insert must appear reverse-complemented in the product.
    #[test]
    fn a_minus_strand_insert_is_reverse_complemented_in_the_product() {
        let vector = plasmid(0x25, 2000);
        let k = CloningParams::default();
        let prep = VectorPreparation::RestrictionDigest { enzyme: "EcoRI".into(), cut_at: 500 };

        let mut ins = insert_from(0x701, 400, "donor");
        let forward_body = ins.body().unwrap();
        ins.orientation = Strand::Minus;
        let flipped_body = ins.body().unwrap();

        assert_eq!(flipped_body, revcomp(&forward_body));
        let plan = plan_infusion(&vector, &prep, &[ins], &k).unwrap();
        assert_eq!(plan.fragments[1].body, flipped_body);
        // Same length, different sequence: an orientation error is not a
        // length error, which is exactly why Gate 3 compares bases.
        assert_eq!(plan.product.as_ref().unwrap().len(), 2000 + 400);
    }

    // ------------------------------------------------------ Inverse PCR --

    /// Without a recircularization route the result is a linear product, and
    /// claiming a circular plasmid is refused outright.
    #[test]
    fn inverse_pcr_alone_is_linear_and_cannot_claim_a_circle() {
        let template = plasmid(0x31, 2500);
        let k = CloningParams::default();

        let linear = plan_inverse_pcr(&template, 1000, 1300, &Recircularization::None, false, &k)
            .unwrap();
        assert_eq!(linear.status, PlanStatus::LinearProductOnly);
        let product = linear.product.as_ref().unwrap();
        assert_eq!(product.topology(), Topology::Linear);
        assert_eq!(product.len(), 2500 - 300);
        assert!(linear.status.is_offerable(), "a linear product is a real result");

        // PRD T28: asking for a circular plasmid without a route is blocked.
        let blocked = plan_inverse_pcr(&template, 1000, 1300, &Recircularization::None, true, &k)
            .unwrap();
        assert_eq!(blocked.status, PlanStatus::NoAssemblyRoute);
        assert!(blocked.product.is_none(), "no product may be claimed");
        assert!(!blocked.status.is_offerable());
        let why = blocked.notes.join(" ");
        assert!(why.contains("T4 ligation is not supported"), "{why}");
    }

    /// With an explicit In-Fusion closure the circle is produced, and it is
    /// the template minus the removed span.
    #[test]
    fn inverse_pcr_closes_only_through_an_explicit_assembly_step() {
        let template = plasmid(0x32, 2500);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(
            &template,
            1000,
            1300,
            &Recircularization::InFusionOverlap { bp: 20 },
            true,
            &k,
        )
        .unwrap();
        assert_eq!(plan.status, PlanStatus::Complete);
        let product = plan.product.as_ref().unwrap();
        assert_eq!(product.topology(), Topology::Circular);
        assert_eq!(product.len(), 2200);

        // The circle really is the template with that span deleted.
        let expected = apply_edits(
            &template,
            &[Edit { start: 1000, end: 1300, replacement: vec![] }],
        )
        .unwrap();
        assert!(product.same_molecule(&expected));

        // The amplicon carries the terminal repeat that closes it.
        let amp = &plan.fragments[0].amplified;
        assert_eq!(amp.len(), 2200 + 20);
        assert_eq!(&amp[..20], &amp[amp.len() - 20..]);
        assert_eq!(plan.junctions.len(), 1);
    }

    #[test]
    fn inverse_pcr_validates_its_interval_and_topology() {
        let k = CloningParams::default();
        let template = plasmid(0x33, 2000);
        for (a, b) in [(500usize, 500usize), (900, 100), (0, 9999)] {
            assert_eq!(
                plan_inverse_pcr(&template, a, b, &Recircularization::None, false, &k),
                Err(PlanError::BadInterval),
                "interval {a}..{b}"
            );
        }
        let linear = lin(&Rng(0x34).dna(2000));
        assert_eq!(
            plan_inverse_pcr(&linear, 100, 200, &Recircularization::None, false, &k),
            Err(PlanError::NeedsCircularTemplate)
        );
    }

    // ------------------------------------------------------- the registry --

    /// Exactly three top-level methods, and the retired route resolves to
    /// nothing rather than to a substitute.
    #[test]
    fn only_three_methods_exist_and_t4_ligation_is_not_one_of_them() {
        assert_eq!(Method::parse("SDM"), Some(Method::Sdm));
        assert_eq!(Method::parse("INFUSION"), Some(Method::InFusion));
        assert_eq!(Method::parse("inverse_pcr"), Some(Method::InversePcr));

        for retired in ["RE_T4_LIGATION", "T4_LIGATION", "KLD", "re_ligation"] {
            assert!(Method::is_retired(retired), "{retired}");
            assert_eq!(Method::parse(retired), None, "{retired} must not map to a method");
        }
        assert_eq!(Method::parse("GOLDEN_GATE"), None);
        assert!(!Method::is_retired("SDM"));
    }

    /// A legacy project must stop and ask, not be converted behind the user's
    /// back (PRD METHOD-007, METHOD-V16-011).
    #[test]
    fn a_retired_method_blocks_rather_than_being_rewritten() {
        let plan = unsupported_method_plan("RE_T4_LIGATION");
        assert_eq!(plan.status, PlanStatus::UnsupportedMethod);
        assert!(!plan.status.is_offerable());
        assert!(plan.product.is_none());
        assert!(plan.primers.is_empty(), "no primers may be carried over");
        let note = plan.notes.join(" ");
        assert!(note.contains("not supported"));
        assert!(note.contains("revalidated"), "{note}");
    }

    /// Re-centring preserves the molecule and reports where the position moved
    /// to; for a linear molecule it does nothing.
    #[test]
    fn centring_preserves_the_molecule() {
        let p = plasmid(0x41, 1000);
        let (centred, pos) = centre_on(&p, 20);
        assert!(centred.same_molecule(&p));
        assert_eq!(pos, 500);
        assert_eq!(centred.bases()[pos], p.bases()[20], "position tracks the base");

        let l = lin("ATGCATGC");
        let (same, pos2) = centre_on(&l, 3);
        assert_eq!(same, l, "a linear molecule must not be rotated");
        assert_eq!(pos2, 3);
    }
}

#[cfg(test)]
mod registry_tests {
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

    /// The registry's whole purpose is the top-level / preparation split, so
    /// exactly the three planned methods may be top level.
    #[test]
    fn exactly_three_entries_are_top_level() {
        let ids: Vec<&str> = registry()
            .into_iter()
            .filter(|e| e.level == Level::TopLevel)
            .map(|e| e.id)
            .collect();
        assert_eq!(ids, vec!["SDM", "INFUSION", "INVERSE_PCR"]);
        // And every top-level id is one the planner actually accepts.
        for id in &ids {
            assert!(Method::parse(id).is_some(), "{id} must parse as a method");
        }
    }

    /// Every id appears once: a duplicate would print twice in sheet 18 and
    /// could carry two different levels.
    #[test]
    fn registry_ids_are_unique() {
        let mut ids: Vec<&str> = registry().into_iter().map(|e| e.id).collect();
        let total = ids.len();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), total, "duplicate registry id");
    }

    /// A preparation step must never be presentable as a route.
    #[test]
    fn vector_preparation_and_dpni_are_not_methods() {
        for id in ["RESTRICTION_DIGEST", "VECTOR_INVERSE_PCR", "DPNI"] {
            let entry = registry().into_iter().find(|e| e.id == id).unwrap();
            assert_eq!(entry.level, Level::Preparation, "{id}");
            assert!(Method::parse(id).is_none(), "{id} must not parse as a method");
        }
    }

    /// Every retired name in the registry is also refused by the parser, and
    /// every name the parser refuses as retired appears in the registry. A
    /// name in one and not the other is how a retired method slips through.
    #[test]
    fn the_retired_list_and_the_parser_agree() {
        for entry in registry().iter().filter(|e| e.level == Level::Retired) {
            assert!(
                Method::is_retired(entry.id),
                "{} is listed as retired but the parser does not know it",
                entry.id
            );
            assert!(Method::parse(entry.id).is_none(), "{} must not parse", entry.id);
        }
        for name in ["RE_T4_LIGATION", "T4_LIGATION", "RE_LIGATION", "KLD"] {
            assert!(
                registry().iter().any(|e| e.id == name && e.level == Level::Retired),
                "{name} is refused by the parser but missing from the registry"
            );
        }
    }

    #[test]
    fn sdm_steps_digest_the_parent_before_circularising() {
        let source = plasmid(0x71, 2400);
        let k = CloningParams::default();
        let edit = Edit {
            start: 1200,
            end: 1203,
            replacement: bases("TTT"),
        };
        let plan = plan_sdm(&source, &[edit], &k).unwrap();
        let steps = post_pcr_steps(&plan);
        let stages: Vec<&str> = steps.iter().map(|s| s.stage).collect();
        assert_eq!(
            stages,
            vec![
                "DpnI digest",
                "Cleanup",
                "Circularisation",
                "Transformation",
                "Colony PCR",
                "Sanger"
            ]
        );
        // The digest carries the reason it matters, not just the instruction.
        assert!(steps[0].caution.as_ref().unwrap().contains("unedited"));
        // The overlap length is the plan's, not a guess.
        assert!(steps[2]
            .detail
            .contains(&format!("{} bp", plan.junctions[0].overlap_bp())));
        // No step invents a volume or an incubation time. Checked on whole
        // words, since "ter-min-al" contains "min".
        for s in &steps {
            for word in s.detail.split(|c: char| !c.is_ascii_alphanumeric()) {
                assert!(
                    !matches!(
                        word.to_ascii_lowercase().as_str(),
                        "ul" | "µl" | "min" | "mins" | "minutes" | "hour" | "hours" | "h"
                    ),
                    "step {:?} states a quantity the app has not been told",
                    s
                );
            }
        }
    }

    /// An inverse PCR that does not close must not print a transformation.
    #[test]
    fn a_linear_only_plan_stops_before_transformation() {
        let source = plasmid(0x72, 3000);
        let k = CloningParams::default();
        let plan =
            plan_inverse_pcr(&source, 1000, 1100, &Recircularization::None, false, &k).unwrap();
        assert_eq!(plan.status, PlanStatus::LinearProductOnly);
        let steps = post_pcr_steps(&plan);
        let stages: Vec<&str> = steps.iter().map(|s| s.stage).collect();
        assert!(stages.contains(&"Stop"), "{stages:?}");
        assert!(
            !stages.contains(&"Transformation"),
            "a linear product has nothing to transform: {stages:?}"
        );
        let stop = steps.iter().find(|s| s.stage == "Stop").unwrap();
        assert!(
            stop.caution.as_ref().unwrap().contains("ligation"),
            "the refusal must name the substitute it is refusing"
        );
    }

    /// With a validated closure the same method does reach transformation.
    #[test]
    fn an_inverse_pcr_that_closes_reaches_transformation() {
        let source = plasmid(0x73, 3000);
        let k = CloningParams::default();
        let plan = plan_inverse_pcr(
            &source,
            1000,
            1100,
            &Recircularization::InFusionOverlap { bp: 20 },
            true,
            &k,
        )
        .unwrap();
        let stages: Vec<&str> = post_pcr_steps(&plan).iter().map(|s| s.stage).collect();
        assert!(stages.contains(&"Circularisation"), "{stages:?}");
        assert!(stages.contains(&"Transformation"), "{stages:?}");
    }

    #[test]
    fn an_unsupported_method_has_no_protocol_at_all() {
        let plan = unsupported_method_plan("RE_T4_LIGATION");
        let steps = post_pcr_steps(&plan);
        assert_eq!(steps.len(), 1);
        assert_eq!(steps[0].stage, "Blocked");
        assert!(steps[0].caution.as_ref().unwrap().contains("recalculate"));
    }

    #[test]
    fn infusion_steps_name_the_ratio_as_a_bench_figure() {
        let vector = plasmid(0x74, 3000);
        let donor = plasmid(0x75, 1500);
        let k = CloningParams::default();
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest {
                enzyme: "EcoRI".into(),
                cut_at: 500,
            },
            &[InsertSpec {
                source_id: "donor".into(),
                source: donor,
                start: 100,
                end: 700,
                orientation: Strand::Plus,
            }],
            &k,
        )
        .unwrap();
        let steps = post_pcr_steps(&plan);
        let assembly = steps.iter().find(|s| s.stage == "Assembly").unwrap();
        assert!(
            assembly.caution.as_ref().unwrap().contains("not computed here"),
            "the molar ratio must be marked as a bench figure: {assembly:?}"
        );
        assert!(assembly.detail.contains("2 junctions"), "{assembly:?}");
    }
}

#[cfg(test)]
mod junction_position_tests {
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
            (0..n)
                .map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char)
                .collect()
        }
    }

    fn plasmid(seed: u64, n: usize) -> Dna {
        Dna::parse(&Rng(seed).dna(n), Topology::Circular).unwrap()
    }

    /// A self-circularising amplicon has one junction, and it closes at the
    /// origin of the product rather than at its end.
    #[test]
    fn a_self_circularising_plan_has_its_junction_at_the_origin() {
        let source = plasmid(0x81, 2400);
        let k = CloningParams::default();
        let edit = Edit {
            start: 1200,
            end: 1203,
            replacement: Dna::parse("TTT", Topology::Linear).unwrap().bases().to_vec(),
        };
        let plan = plan_sdm(&source, &[edit], &k).unwrap();
        assert_eq!(plan.junction_positions(), vec![0]);
    }

    /// With inserts, each junction must land on the boundary between the
    /// bodies it joins.
    #[test]
    fn infusion_junctions_land_on_the_body_boundaries() {
        let vector = plasmid(0x82, 3000);
        let donor = plasmid(0x83, 2000);
        let k = CloningParams::default();
        let inserts: Vec<InsertSpec> = [(100usize, 700usize), (900, 1300)]
            .iter()
            .map(|(a, b)| InsertSpec {
                source_id: "donor".into(),
                source: donor.clone(),
                start: *a,
                end: *b,
                orientation: Strand::Plus,
            })
            .collect();
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest {
                enzyme: "EcoRI".into(),
                cut_at: 500,
            },
            &inserts,
            &k,
        )
        .unwrap();

        let positions = plan.junction_positions();
        assert_eq!(positions.len(), plan.junction_count());
        let product = plan.product.as_ref().unwrap();

        // Each position is a cumulative body boundary, and the last one wraps
        // to the origin because the product is a circle.
        let mut cumulative = 0usize;
        let mut expected = Vec::new();
        for f in &plan.fragments {
            cumulative += f.body_len();
            expected.push(cumulative % product.len());
        }
        assert_eq!(positions, expected);
        assert_eq!(*positions.last().unwrap(), 0, "the circle closes at 0");
        assert!(
            positions.iter().all(|&p| p < product.len()),
            "every position must be inside the product: {positions:?}"
        );
    }
}

#[cfg(test)]
mod amplicon_tests {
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
            (0..n)
                .map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char)
                .collect()
        }
    }

    fn plasmid(seed: u64, n: usize) -> Dna {
        Dna::parse(&Rng(seed).dna(n), Topology::Circular).unwrap()
    }

    fn one_insert(seed: u64) -> Vec<InsertSpec> {
        vec![InsertSpec {
            source_id: "donor".into(),
            source: Dna::parse(&Rng(seed).dna(1000), Topology::Linear).unwrap(),
            start: 200,
            end: 800,
            orientation: Strand::Plus,
        }]
    }

    /// A digested backbone is prepared, not amplified. It is also the largest
    /// piece in the plan, so treating it as an amplicon makes In-Fusion look
    /// like it runs a 3 kb PCR that nobody runs.
    #[test]
    fn a_digested_backbone_is_not_a_pcr_product() {
        let vector = plasmid(0xA1, 3000);
        let k = CloningParams::default();
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest {
                enzyme: "EcoRI".into(),
                cut_at: 1000,
            },
            &one_insert(0xA2),
            &k,
        )
        .unwrap();

        let backbone = &plan.fragments[0];
        assert_eq!(backbone.id, "backbone");
        assert!(!backbone.pcr_amplified);
        assert_eq!(backbone.amplicon_bp(), None);
        assert_eq!(backbone.body_len(), 3000, "it is still the largest piece");

        // Only the insert is amplified, so the long-PCR burden is the insert.
        let amplified: Vec<&str> = plan
            .amplified_fragments()
            .map(|f| f.id.as_str())
            .collect();
        assert_eq!(amplified, vec!["insert_1"]);
        assert!(
            plan.longest_amplicon_bp() < 1000,
            "the longest amplicon is the 600 bp insert plus tails, not the 3 kb \
             backbone: got {}",
            plan.longest_amplicon_bp()
        );
        // One primer pair, one PCR.
        assert_eq!(plan.primers.len(), 2);
    }

    /// A backbone opened by inverse PCR is physically a PCR product, but this
    /// planner does not design its divergent pair -- so the plan must not
    /// claim the reaction, and must say why.
    #[test]
    fn an_inverse_pcr_backbone_is_declared_as_a_gap_not_as_a_reaction() {
        let vector = plasmid(0xA3, 3000);
        let k = CloningParams::default();
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::InversePcr {
                removed_start: 1000,
                removed_end: 1200,
            },
            &one_insert(0xA4),
            &k,
        )
        .unwrap();

        let backbone = &plan.fragments[0];
        assert!(
            !backbone.pcr_amplified,
            "the plan designs no primers for it, so it is not one of this plan's \
             PCR products"
        );
        assert_eq!(backbone.amplicon_bp(), None);
        assert_eq!(plan.amplified_fragments().count(), 1, "only the insert");

        // The gap is stated rather than left for a reader to notice.
        let note = plan
            .notes
            .iter()
            .find(|n| n.contains("divergent primer pair is not designed here"))
            .unwrap_or_else(|| panic!("the gap must be declared: {:?}", plan.notes));
        assert!(note.contains("counts neither the reaction nor its amplicon"));

        // And a digested backbone carries no such note, because there is no
        // missing reaction to declare.
        let digested = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest {
                enzyme: "EcoRI".into(),
                cut_at: 1000,
            },
            &one_insert(0xA4),
            &k,
        )
        .unwrap();
        assert!(digested
            .notes
            .iter()
            .all(|n| !n.contains("divergent primer pair")));
    }

    #[test]
    fn an_sdm_amplicon_is_the_product_plus_its_terminal_repeat() {
        let source = plasmid(0xA5, 2400);
        let k = CloningParams::default();
        let edit = Edit {
            start: 1200,
            end: 1203,
            replacement: Dna::parse("TTT", Topology::Linear).unwrap().bases().to_vec(),
        };
        let plan = plan_sdm(&source, &[edit], &k).unwrap();
        assert_eq!(plan.amplified_fragments().count(), 1);
        // The real PCR product is longer than the plasmid it circularises to.
        assert_eq!(plan.longest_amplicon_bp(), 2400 + k.sdm_overlap_bp);
        assert!(plan.longest_amplicon_bp() > plan.product.as_ref().unwrap().len());
    }
}

#[cfg(test)]
mod pcr_count_invariant {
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
            (0..n)
                .map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char)
                .collect()
        }
    }

    fn plasmid(seed: u64, n: usize) -> Dna {
        Dna::parse(&Rng(seed).dna(n), Topology::Circular).unwrap()
    }

    fn inserts(count: usize, seed: u64) -> Vec<InsertSpec> {
        (0..count)
            .map(|i| InsertSpec {
                source_id: format!("donor_{i}"),
                source: Dna::parse(&Rng(seed + i as u64).dna(1000), Topology::Linear).unwrap(),
                start: 200,
                end: 700 + i * 50,
                orientation: Strand::Plus,
            })
            .collect()
    }

    /// One amplified fragment, one primer pair.
    ///
    /// Two things depend on this agreeing. Gate 1 indexes `gate1_templates` by
    /// primer pair while Gate 2 indexes by fragment, and the strategy ranking
    /// counts reactions from the amplified fragments. If a plan ever had an
    /// amplified fragment without a pair, or a pair without an amplified
    /// fragment, one of the two would be reading the wrong column.
    #[test]
    fn every_amplified_fragment_has_exactly_one_primer_pair() {
        let k = CloningParams::default();
        let mut plans = Vec::new();

        let source = plasmid(0xB1, 2400);
        plans.push(
            plan_sdm(
                &source,
                &[Edit {
                    start: 1200,
                    end: 1203,
                    replacement: Dna::parse("TTT", Topology::Linear).unwrap().bases().to_vec(),
                }],
                &k,
            )
            .unwrap(),
        );

        plans.push(
            plan_inverse_pcr(
                &plasmid(0xB2, 3000),
                1000,
                1100,
                &Recircularization::InFusionOverlap { bp: 20 },
                true,
                &k,
            )
            .unwrap(),
        );

        for count in 1..=3 {
            let vector = plasmid(0xB3, 3000);
            plans.push(
                plan_infusion(
                    &vector,
                    &VectorPreparation::RestrictionDigest {
                        enzyme: "EcoRI".into(),
                        cut_at: 1000,
                    },
                    &inserts(count, 0xB4),
                    &k,
                )
                .unwrap(),
            );
            plans.push(
                plan_infusion(
                    &vector,
                    &VectorPreparation::InversePcr {
                        removed_start: 1000,
                        removed_end: 1200,
                    },
                    &inserts(count, 0xB5),
                    &k,
                )
                .unwrap(),
            );
        }

        for plan in &plans {
            assert_eq!(
                plan.amplified_fragments().count() * 2,
                plan.primers.len(),
                "{:?} with {} fragments: {} amplified but {} primers",
                plan.method,
                plan.fragment_count(),
                plan.amplified_fragments().count(),
                plan.primers.len()
            );
            // And every amplified fragment reports an amplicon length.
            for f in plan.amplified_fragments() {
                assert!(f.amplicon_bp().is_some(), "{}", f.id);
            }
        }
    }
}
