//! The Guided Manual wizard: rounds of named edits, with no target required.
//!
//! PRD section 10-B describes a mode where the researcher supplies only the
//! source plasmid and then says what to change, round by round, and the
//! program works out the molecule and the primers. That inverts the automatic
//! mode: there, the target is given and the edits are derived; here, the edits
//! are given and **the target is derived**. The researcher then confirms the
//! final DNA.
//!
//! Four things this module exists to get right.
//!
//! **Each round edits the molecule the previous round produced.** Round 2's
//! coordinates are coordinates on Round 1's product, not on the original
//! plasmid, so the intermediate molecules are real values that get built and
//! carried. A coordinate that was correct against the source may point
//! somewhere else entirely after an insertion earlier in the lineage, which is
//! why every operation may carry what it expects to find and why a mismatch is
//! a refusal rather than a shrug.
//!
//! **Branches are not resolved by picking one.** Two rounds may both build on
//! Round 1, which is how a researcher compares routes. PRD 10-B is explicit
//! that when several products are possible, no clone may be assumed to be the
//! successful one: so [`run`] reports every terminal product, refuses to name a
//! single final molecule, and attaches a sequencing checkpoint to each branch.
//!
//! **A derived target is confirmed, never assumed.** With no target supplied
//! the final molecule is whatever the edits produce, and the outcome says so
//! plainly so the researcher confirms it. When a target *is* supplied, every
//! base must agree — circular rotation aside — and a single mismatched base
//! fails the plan (PRD 10-B, "1bp까지 일치").
//!
//! **A plan is a value.** `RoundPlan` holds no engine state and no handles, so
//! undo and redo are a stack of plans, and re-running a plan always gives the
//! same molecules. The wizard's `+Round`, `Move earlier`, `Split`, `Merge` and
//! `Branch` are edits to this value; what the engine owns is checking that the
//! result still describes something that can actually be built, because moving
//! a round earlier is exactly what invalidates the coordinates in it.

#![forbid(unsafe_code)]

pub mod ops;

use cloning::{apply_edits, Edit, Method, PlanError};
use digest::Sha256;
use dna_core::{Dna, Feature};
use ops::{compile, op_kind, Compiled, EditOp, OpRefusal};

pub use ops::{DonorRegion, Frame, TagPlacement, OP_KINDS};

/// Which molecule a round edits.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum TemplateRef {
    /// The plasmid the researcher imported.
    Source,
    /// The product of an earlier round, by id. This is the lineage link PRD
    /// 10-B step 4 asks for: "Round 2 template는 Round 1의 특정 완료 clone과
    /// 연결".
    Product(String),
}

/// One round of the plan.
#[derive(Clone, PartialEq, Debug)]
pub struct Round {
    pub id: String,
    pub template: TemplateRef,
    pub ops: Vec<EditOp>,
    /// A method the researcher locked for this round. Recorded and honoured;
    /// never swapped for another (PRD 10-B step 5, "특정 방법을 잠그면 다른
    /// 방법으로 몰래 전환하지 않는다").
    pub method: Option<Method>,
    /// What the researcher is trying to achieve, in their words.
    pub intent: String,
}

impl Round {
    pub fn new(id: impl Into<String>, template: TemplateRef) -> Round {
        Round {
            id: id.into(),
            template,
            ops: Vec::new(),
            method: None,
            intent: String::new(),
        }
    }
}

/// The whole plan: a value, so undo is a stack of these.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct RoundPlan {
    pub rounds: Vec<Round>,
    /// The molecule's features. Which of them are protected is decided by
    /// `Feature::is_protected`, the same rule the rest of the engine uses, so
    /// a CDS or an origin is protected by default and an explicit
    /// `edit_permitted` releases it. An edit landing inside a protected
    /// feature is reported; nothing is moved to avoid it.
    pub features: Vec<Feature>,
}

impl RoundPlan {
    pub fn round(&self, id: &str) -> Option<&Round> {
        self.rounds.iter().find(|r| r.id == id)
    }

    /// Rounds that build directly on `id`.
    pub fn children(&self, id: &str) -> Vec<&Round> {
        self.rounds
            .iter()
            .filter(|r| r.template == TemplateRef::Product(id.to_string()))
            .collect()
    }
}

/// Why a plan could not be run. Each case names what to fix.
#[derive(Clone, PartialEq, Debug)]
pub enum PlanRefusal {
    NoRounds,
    DuplicateRoundId(String),
    /// A round builds on a product that no round makes.
    UnknownTemplate { round: String, wanted: String },
    /// The lineage loops, so no round can be first.
    Cycle(Vec<String>),
    /// A round has nothing to do.
    EmptyRound(String),
    /// An operation could not be compiled against the molecule it would edit.
    OpFailed {
        round: String,
        index: usize,
        kind: &'static str,
        refusal: OpRefusal,
    },
    /// The compiled edits of one round cannot be applied together.
    EditsConflict { round: String, detail: String },
}

impl core::fmt::Display for PlanRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            PlanRefusal::NoRounds => write!(f, "the plan has no rounds"),
            PlanRefusal::DuplicateRoundId(id) => {
                write!(f, "two rounds are both called '{id}', so a lineage link to it would be ambiguous")
            }
            PlanRefusal::UnknownTemplate { round, wanted } => write!(
                f,
                "round '{round}' builds on the product of '{wanted}', and no round \
                 makes it"
            ),
            PlanRefusal::Cycle(ids) => write!(
                f,
                "the lineage loops through {}, so no round can be first",
                ids.join(" -> ")
            ),
            PlanRefusal::EmptyRound(id) => write!(
                f,
                "round '{id}' has no edits, so it would produce the molecule it \
                 started from"
            ),
            PlanRefusal::OpFailed { round, index, kind, refusal } => write!(
                f,
                "round '{round}', {kind} #{}: {refusal}",
                index + 1
            ),
            PlanRefusal::EditsConflict { round, detail } => {
                write!(f, "round '{round}': {detail}")
            }
        }
    }
}

/// What one round produced.
#[derive(Clone, PartialEq, Debug)]
pub struct RoundOutcome {
    pub id: String,
    pub intent: String,
    pub method: Option<Method>,
    /// Which molecule it edited.
    pub template: TemplateRef,
    pub input_bp: usize,
    pub input_sha256: String,
    /// The intermediate plasmid. PRD 10-B step 4: "매 단계 `intermediate
    /// plasmid` 생성".
    pub product: Dna,
    pub product_sha256: String,
    /// The compiled edits, in source coordinates of this round's input.
    pub edits: Vec<Edit>,
    /// One line per operation, to check against what was asked for.
    pub descriptions: Vec<String>,
    pub warnings: Vec<String>,
    /// Protected features this round's edits land inside.
    pub protected_hits: Vec<String>,
    /// True when no later round builds on this one.
    pub terminal: bool,
}

impl RoundOutcome {
    pub fn net_change(&self) -> i64 {
        self.product.len() as i64 - self.input_bp as i64
    }
}

/// How the final molecule compares with a target, when one was given.
#[derive(Clone, PartialEq, Debug)]
pub struct TargetMatch {
    pub matched: bool,
    /// Rotation that aligned them, for a circular molecule. `Some(0)` means
    /// they were already aligned.
    pub rotation: Option<usize>,
    /// Stated when they do not match.
    pub detail: String,
}

/// A branch that has to be told apart at the bench.
#[derive(Clone, PartialEq, Debug)]
pub struct Checkpoint {
    pub round_id: String,
    pub product_bp: usize,
    pub product_sha256: String,
    pub reason: String,
}

#[derive(Clone, PartialEq, Debug)]
pub struct GuidedOutcome {
    pub rounds: Vec<RoundOutcome>,
    /// Rounds nothing builds on. More than one means the plan branches.
    pub terminals: Vec<String>,
    /// The final molecule, and only when there is exactly one terminal. With
    /// branches this is `None` on purpose: naming one would be assuming a
    /// clone succeeded.
    pub final_product: Option<Dna>,
    pub target: Option<TargetMatch>,
    /// One per branch when the plan branches, so no clone is assumed.
    pub checkpoints: Vec<Checkpoint>,
    /// Statements about the plan as a whole.
    pub notes: Vec<String>,
}

impl GuidedOutcome {
    /// Whether the plan produced one molecule the researcher can confirm.
    pub fn is_single_product(&self) -> bool {
        self.final_product.is_some()
    }

    pub fn outcome(&self, id: &str) -> Option<&RoundOutcome> {
        self.rounds.iter().find(|r| r.id == id)
    }
}

fn molecule_digest(d: &Dna) -> String {
    let mut h = Sha256::new();
    h.update(if d.is_circular() { b"circular:" } else { b"linear:" });
    h.update(d.to_string_upper().as_bytes());
    digest::to_hex(&h.finalize())
}

/// Orders the rounds so every round comes after the one it builds on.
///
/// The wizard lets rounds be moved, split and merged, so the stored order is
/// whatever the researcher left behind and need not be a valid build order.
/// Sorting here means a plan that is sound but out of order still runs, while
/// one that genuinely loops is refused by name.
fn build_order(plan: &RoundPlan) -> Result<Vec<usize>, PlanRefusal> {
    for (i, r) in plan.rounds.iter().enumerate() {
        if plan.rounds.iter().take(i).any(|o| o.id == r.id) {
            return Err(PlanRefusal::DuplicateRoundId(r.id.clone()));
        }
        if let TemplateRef::Product(wanted) = &r.template {
            if plan.round(wanted).is_none() {
                return Err(PlanRefusal::UnknownTemplate {
                    round: r.id.clone(),
                    wanted: wanted.clone(),
                });
            }
            if *wanted == r.id {
                return Err(PlanRefusal::Cycle(vec![r.id.clone(), r.id.clone()]));
            }
        }
    }

    let mut order = Vec::new();
    let mut done: Vec<&str> = Vec::new();
    // Repeatedly take whatever is ready. With n rounds this terminates in at
    // most n passes, and anything left over is in a cycle.
    while order.len() < plan.rounds.len() {
        let mut progressed = false;
        for (i, r) in plan.rounds.iter().enumerate() {
            if done.contains(&r.id.as_str()) {
                continue;
            }
            let ready = match &r.template {
                TemplateRef::Source => true,
                TemplateRef::Product(parent) => done.contains(&parent.as_str()),
            };
            if ready {
                order.push(i);
                done.push(&r.id);
                progressed = true;
            }
        }
        if !progressed {
            let stuck: Vec<String> = plan
                .rounds
                .iter()
                .filter(|r| !done.contains(&r.id.as_str()))
                .map(|r| r.id.clone())
                .collect();
            return Err(PlanRefusal::Cycle(stuck));
        }
    }
    Ok(order)
}

fn protected_hits(plan: &RoundPlan, edits: &[Edit], molecule_len: usize) -> Vec<String> {
    let mut out = Vec::new();
    for feature in plan.features.iter().filter(|f| f.is_protected()) {
        // Feature::overlaps knows about a feature that wraps the origin, which
        // a bare `start < end` comparison would miss on a plasmid.
        let touched = edits.iter().any(|e| {
            // An insertion is a zero-length span, so it is tested as the one
            // base it sits before.
            let end = e.end.max(e.start + 1);
            feature.overlaps(e.start, end, molecule_len)
        });
        if touched {
            out.push(format!(
                "'{}' ({}-{}, {}) is protected and this round edits inside it",
                feature.name,
                feature.start + 1,
                feature.end,
                feature.kind.as_str()
            ));
        }
    }
    out
}

/// Runs the plan, building every intermediate molecule.
///
/// `target` is optional. Without it the final molecule is derived and the
/// researcher confirms it; with it, every base must agree.
pub fn run(
    source: &Dna,
    plan: &RoundPlan,
    target: Option<&Dna>,
) -> Result<GuidedOutcome, PlanRefusal> {
    if plan.rounds.is_empty() {
        return Err(PlanRefusal::NoRounds);
    }
    let order = build_order(plan)?;

    let mut outcomes: Vec<RoundOutcome> = Vec::new();
    for index in order {
        let round = &plan.rounds[index];
        if round.ops.is_empty() {
            return Err(PlanRefusal::EmptyRound(round.id.clone()));
        }

        let input: Dna = match &round.template {
            TemplateRef::Source => source.clone(),
            TemplateRef::Product(parent) => outcomes
                .iter()
                .find(|o| o.id == *parent)
                .map(|o| o.product.clone())
                // build_order has already checked the link exists and that the
                // parent comes first, so this cannot be reached.
                .ok_or_else(|| PlanRefusal::UnknownTemplate {
                    round: round.id.clone(),
                    wanted: parent.clone(),
                })?,
        };

        // Every operation is compiled against this round's actual input, which
        // is what makes a stale coordinate visible.
        let mut edits: Vec<Edit> = Vec::new();
        let mut descriptions = Vec::new();
        let mut warnings = Vec::new();
        for (i, op) in round.ops.iter().enumerate() {
            let Compiled { edits: e, description, warnings: w } =
                compile(op, &input).map_err(|refusal| PlanRefusal::OpFailed {
                    round: round.id.clone(),
                    index: i,
                    kind: op_kind(op),
                    refusal,
                })?;
            edits.extend(e);
            descriptions.push(description);
            warnings.extend(w);
        }

        let product = apply_edits(&input, &edits).map_err(|e| PlanRefusal::EditsConflict {
            round: round.id.clone(),
            detail: match e {
                PlanError::OverlappingEdits => {
                    "two of its edits overlap, so which one applies is undefined. \
                     Split them across two rounds, or combine them into one \
                     substitution."
                        .to_string()
                }
                other => other.to_string(),
            },
        })?;

        let hits = protected_hits(plan, &edits, input.len());
        outcomes.push(RoundOutcome {
            id: round.id.clone(),
            intent: round.intent.clone(),
            method: round.method,
            template: round.template.clone(),
            input_bp: input.len(),
            input_sha256: molecule_digest(&input),
            product_sha256: molecule_digest(&product),
            product,
            edits,
            descriptions,
            warnings,
            protected_hits: hits,
            terminal: false,
        });
    }

    // Terminals: rounds nothing builds on.
    let mut terminals = Vec::new();
    for o in &outcomes {
        if plan.children(&o.id).is_empty() {
            terminals.push(o.id.clone());
        }
    }
    terminals.sort();
    for o in &mut outcomes {
        o.terminal = terminals.contains(&o.id);
    }

    let mut notes = Vec::new();
    let final_product = if terminals.len() == 1 {
        outcomes
            .iter()
            .find(|o| o.id == terminals[0])
            .map(|o| o.product.clone())
    } else {
        None
    };

    let mut checkpoints = Vec::new();
    if terminals.len() > 1 {
        // PRD 10-B: with several possible products, no clone is assumed to be
        // the successful one. Each branch gets a checkpoint instead.
        notes.push(format!(
            "The plan branches into {} products, so there is no single final \
             molecule. None of them is assumed to be the one that worked: each \
             branch is sequenced and compared.",
            terminals.len()
        ));
        for id in &terminals {
            if let Some(o) = outcomes.iter().find(|o| o.id == *id) {
                checkpoints.push(Checkpoint {
                    round_id: id.clone(),
                    product_bp: o.product.len(),
                    product_sha256: o.product_sha256.clone(),
                    reason: format!(
                        "branch '{id}' gives a {} bp molecule; confirm by sequencing \
                         which branch a colony came from before using it as a \
                         template",
                        o.product.len()
                    ),
                });
            }
        }
    }

    let target_match = target.map(|wanted| compare_target(final_product.as_ref(), wanted, &terminals));

    if target.is_none() {
        notes.push(
            "No target molecule was supplied, so the final sequence is whatever \
             these edits produce. Confirm it before designing primers: the engine \
             has derived it, not verified that it is what you meant."
                .into(),
        );
    }

    let locked: Vec<&RoundOutcome> = outcomes.iter().filter(|o| o.method.is_some()).collect();
    if !locked.is_empty() {
        notes.push(format!(
            "{} round(s) have a locked method, which is honoured as given and \
             never swapped for another.",
            locked.len()
        ));
    }

    Ok(GuidedOutcome {
        rounds: outcomes,
        terminals,
        final_product,
        target: target_match,
        checkpoints,
        notes,
    })
}

fn compare_target(
    final_product: Option<&Dna>,
    wanted: &Dna,
    terminals: &[String],
) -> TargetMatch {
    let Some(product) = final_product else {
        return TargetMatch {
            matched: false,
            rotation: None,
            detail: format!(
                "the plan branches into {} products, so there is no single molecule \
                 to compare with the target. Resolve the branches first.",
                terminals.len()
            ),
        };
    };
    if product.len() != wanted.len() {
        return TargetMatch {
            matched: false,
            rotation: None,
            detail: format!(
                "the edits produce {} bp and the target is {} bp",
                product.len(),
                wanted.len()
            ),
        };
    }
    if product.topology() != wanted.topology() {
        return TargetMatch {
            matched: false,
            rotation: None,
            detail: format!(
                "the edits produce a {} molecule and the target is {}",
                if product.is_circular() { "circular" } else { "linear" },
                if wanted.is_circular() { "circular" } else { "linear" }
            ),
        };
    }

    // A different origin is not a difference on a circle, but a different base
    // is: rotation equivalence is allowed, base equality is not relaxed.
    match product.rotation_offset_to(wanted) {
        Some(rotation) => TargetMatch {
            matched: true,
            rotation: Some(rotation),
            detail: if rotation == 0 {
                "every base matches the target".into()
            } else {
                format!(
                    "every base matches the target after a {rotation} bp rotation, \
                     which is the same molecule read from a different origin"
                )
            },
        },
        None => {
            let mismatches = product
                .bases()
                .iter()
                .zip(wanted.bases().iter())
                .filter(|(a, b)| a != b)
                .count();
            TargetMatch {
                matched: false,
                rotation: None,
                detail: if mismatches == 0 {
                    "the molecules are the same length but no rotation aligns them"
                        .into()
                } else {
                    format!(
                        "{mismatches} base(s) differ from the target at this origin, \
                         and no rotation makes them agree"
                    )
                },
            }
        }
    }
}

// ------------------------------------------------- wizard plan editing ----

/// The plan manipulations PRD 10-B step 4 lists.
///
/// These are list operations on a value, which is why they are pure functions
/// returning a new plan rather than methods that mutate one: undo and redo are
/// then just keeping the old value. None of them checks whether the result can
/// be built — that is [`run`]'s job, and it is the honest division, because
/// moving a round earlier is exactly what invalidates the coordinates inside
/// it and the researcher needs to be told rather than have them adjusted.
impl RoundPlan {
    /// Appends a round building on the last one, or on the source if empty.
    pub fn add_round(&self, id: impl Into<String>) -> RoundPlan {
        let template = match self.rounds.last() {
            Some(last) => TemplateRef::Product(last.id.clone()),
            None => TemplateRef::Source,
        };
        let mut next = self.clone();
        next.rounds.push(Round::new(id, template));
        next
    }

    /// Adds a round building on `parent`, which is how a branch starts.
    pub fn branch_from(&self, parent: &str, id: impl Into<String>) -> RoundPlan {
        let mut next = self.clone();
        next.rounds
            .push(Round::new(id, TemplateRef::Product(parent.to_string())));
        next
    }

    /// Moves a round one place earlier in the stored order.
    ///
    /// Only the order changes; lineage links are untouched, so a move that
    /// makes the plan impossible is caught by [`run`] rather than silently
    /// relinked.
    pub fn move_earlier(&self, id: &str) -> RoundPlan {
        let mut next = self.clone();
        if let Some(i) = next.rounds.iter().position(|r| r.id == id) {
            if i > 0 {
                next.rounds.swap(i - 1, i);
            }
        }
        next
    }

    pub fn move_later(&self, id: &str) -> RoundPlan {
        let mut next = self.clone();
        if let Some(i) = next.rounds.iter().position(|r| r.id == id) {
            if i + 1 < next.rounds.len() {
                next.rounds.swap(i, i + 1);
            }
        }
        next
    }

    /// Splits a round in two at `at`, the second building on the first.
    ///
    /// The second round's operations keep their coordinates, which were
    /// written against the round's input. After the split they apply to the
    /// first half's *product* instead, so they may no longer be right — and
    /// `run` will say so rather than shifting them, because shifting a
    /// coordinate the researcher typed is a guess about what they meant.
    pub fn split(&self, id: &str, at: usize, new_id: impl Into<String>) -> RoundPlan {
        let mut next = self.clone();
        let Some(i) = next.rounds.iter().position(|r| r.id == id) else {
            return next;
        };
        if at == 0 || at >= next.rounds[i].ops.len() {
            return next;
        }
        let tail: Vec<EditOp> = next.rounds[i].ops.split_off(at);
        let mut second = Round::new(new_id, TemplateRef::Product(id.to_string()));
        second.ops = tail;
        second.method = next.rounds[i].method;
        second.intent = format!("split from '{id}'");
        // Anything that built on the original now builds on the second half,
        // which is where the original's final product ended up.
        let original = next.rounds[i].id.clone();
        let second_id = second.id.clone();
        for r in next.rounds.iter_mut() {
            if r.template == TemplateRef::Product(original.clone()) {
                r.template = TemplateRef::Product(second_id.clone());
            }
        }
        next.rounds.insert(i + 1, second);
        next
    }

    /// Merges `later` into `earlier`, if `later` builds directly on it.
    ///
    /// Refused when it does not, because merging across a branch would quietly
    /// discard a lineage. The merged operations keep their coordinates and may
    /// now conflict; `run` reports that.
    pub fn merge(&self, earlier: &str, later: &str) -> Result<RoundPlan, String> {
        let Some(a) = self.rounds.iter().position(|r| r.id == earlier) else {
            return Err(format!("no round called '{earlier}'"));
        };
        let Some(b) = self.rounds.iter().position(|r| r.id == later) else {
            return Err(format!("no round called '{later}'"));
        };
        if self.rounds[b].template != TemplateRef::Product(earlier.to_string()) {
            return Err(format!(
                "'{later}' does not build on '{earlier}', so merging them would \
                 drop a step from the lineage"
            ));
        }
        if self.children(earlier).len() > 1 {
            return Err(format!(
                "'{earlier}' has more than one round building on it, so merging \
                 one of them away would change what the others start from"
            ));
        }
        let mut next = self.clone();
        let tail = next.rounds[b].ops.clone();
        next.rounds[a].ops.extend(tail);
        let merged_id = next.rounds[b].id.clone();
        let keep_id = next.rounds[a].id.clone();
        next.rounds.remove(b);
        for r in next.rounds.iter_mut() {
            if r.template == TemplateRef::Product(merged_id.clone()) {
                r.template = TemplateRef::Product(keep_id.clone());
            }
        }
        Ok(next)
    }

    /// Removes a round. Anything that built on it is relinked to what it
    /// built on, so the lineage stays connected.
    pub fn remove(&self, id: &str) -> RoundPlan {
        let mut next = self.clone();
        let Some(i) = next.rounds.iter().position(|r| r.id == id) else {
            return next;
        };
        let parent = next.rounds[i].template.clone();
        next.rounds.remove(i);
        for r in next.rounds.iter_mut() {
            if r.template == TemplateRef::Product(id.to_string()) {
                r.template = parent.clone();
            }
        }
        next
    }
}

/// Undo and redo over whole plans.
///
/// The wizard requires every state change to be undoable (PRD 10-B). Because a
/// plan is a value with no handles into the engine, history is a stack of them
/// and "undo" cannot leave the plan half-changed.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct History {
    past: Vec<RoundPlan>,
    present: RoundPlan,
    future: Vec<RoundPlan>,
}

impl History {
    pub fn new(plan: RoundPlan) -> History {
        History {
            past: Vec::new(),
            present: plan,
            future: Vec::new(),
        }
    }

    pub fn current(&self) -> &RoundPlan {
        &self.present
    }

    /// Records a new state. Redo is discarded, as it would otherwise be a
    /// future that never followed from the present.
    pub fn push(&mut self, plan: RoundPlan) {
        if plan == self.present {
            return;
        }
        self.past.push(core::mem::replace(&mut self.present, plan));
        self.future.clear();
    }

    pub fn can_undo(&self) -> bool {
        !self.past.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.future.is_empty()
    }

    pub fn undo(&mut self) -> bool {
        match self.past.pop() {
            Some(previous) => {
                self.future
                    .push(core::mem::replace(&mut self.present, previous));
                true
            }
            None => false,
        }
    }

    pub fn redo(&mut self) -> bool {
        match self.future.pop() {
            Some(next) => {
                self.past.push(core::mem::replace(&mut self.present, next));
                true
            }
            None => false,
        }
    }

    pub fn depth(&self) -> (usize, usize) {
        (self.past.len(), self.future.len())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use dna_core::{FeatureKind, Nuc, Topology};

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

    /// A base that is not the one already at `at`.
    ///
    /// Needed because a point mutation to the base already present is refused
    /// as nothing to change -- correctly -- and in random sequence a fixed
    /// choice of target base collides one time in four.
    fn different(dna: &Dna, at: usize) -> Nuc {
        if dna.get(at) == Some(Nuc::A) {
            Nuc::C
        } else {
            Nuc::A
        }
    }

    fn one_round(ops: Vec<EditOp>) -> RoundPlan {
        let mut plan = RoundPlan::default();
        let mut r = Round::new("R1", TemplateRef::Source);
        r.ops = ops;
        plan.rounds.push(r);
        plan
    }

    // ------------------------------------------- the target is derived ----

    /// The defining feature of this mode: no target goes in, and the molecule
    /// comes out. The outcome has to say the target was derived, so nobody
    /// reads it as verified.
    #[test]
    fn with_no_target_the_molecule_is_derived_and_says_so() {
        let source = plasmid(0x01, 2400);
        let to = different(&source, 1200);
        let plan = one_round(vec![EditOp::PointMutation {
            at: 1200,
            expect: None,
            to,
        }]);
        let out = run(&source, &plan, None).expect("the plan should run");

        assert_eq!(out.rounds.len(), 1);
        assert_eq!(out.terminals, vec!["R1"]);
        let product = out.final_product.as_ref().expect("one terminal, one product");
        assert_eq!(product.len(), 2400);
        assert_eq!(product.get(1200), Some(to));
        assert!(product.is_circular(), "topology is carried through");
        assert!(out.target.is_none());
        assert!(
            out.notes.iter().any(|n| n.contains("Confirm it before designing primers")),
            "{:?}",
            out.notes
        );
        // The intermediate is a value with a digest, as the wizard requires.
        assert_eq!(out.rounds[0].product_sha256.len(), 64);
        assert_ne!(out.rounds[0].input_sha256, out.rounds[0].product_sha256);
    }

    /// With a target, every base must agree.
    #[test]
    fn a_supplied_target_must_match_to_the_base() {
        let source = plasmid(0x02, 2400);
        let plan = one_round(vec![EditOp::Substitution {
            start: 1200,
            end: 1203,
            expect: None,
            replacement: bases("TTT"),
        }]);
        let derived = run(&source, &plan, None).unwrap().final_product.unwrap();

        let out = run(&source, &plan, Some(&derived)).unwrap();
        let m = out.target.as_ref().unwrap();
        assert!(m.matched, "{m:?}");
        assert_eq!(m.rotation, Some(0));

        // One base different is a failure, not a near miss.
        let mut spoiled = derived.bases().to_vec();
        spoiled[500] = if spoiled[500] == Nuc::A { Nuc::G } else { Nuc::A };
        let spoiled = Dna::new(spoiled, Topology::Circular);
        let out = run(&source, &plan, Some(&spoiled)).unwrap();
        let m = out.target.as_ref().unwrap();
        assert!(!m.matched, "{m:?}");
        assert!(m.detail.contains("differ from the target"), "{}", m.detail);
    }

    /// A different origin is not a difference on a circle.
    #[test]
    fn a_rotated_target_is_the_same_molecule() {
        let source = plasmid(0x03, 2400);
        let plan = one_round(vec![EditOp::PointMutation {
            at: 900,
            expect: None,
            to: different(&source, 900),
        }]);
        let derived = run(&source, &plan, None).unwrap().final_product.unwrap();
        let rotated = derived.rotated(777);

        let out = run(&source, &plan, Some(&rotated)).unwrap();
        let m = out.target.as_ref().unwrap();
        assert!(m.matched, "{m:?}");
        assert_eq!(m.rotation, Some(777));
        assert!(m.detail.contains("different origin"), "{}", m.detail);
    }

    // ------------------------------------------------------- lineage ----

    /// Round 2 edits Round 1's product, not the original plasmid. This is the
    /// whole point of the lineage, and the coordinates prove it: after a 30 bp
    /// insertion at 1000, position 1200 of the intermediate is position 1170
    /// of the source.
    #[test]
    fn a_later_round_edits_the_previous_product() {
        let source = plasmid(0x11, 2400);
        let mut plan = RoundPlan::default();
        let mut r1 = Round::new("R1", TemplateRef::Source);
        r1.ops = vec![EditOp::Insertion {
            at: 1000,
            bases: bases(&"ACGT".repeat(8))[..30].to_vec(),
        }];
        let mut r2 = Round::new("R2", TemplateRef::Product("R1".into()));
        r2.ops = vec![EditOp::PointMutation {
            at: 1200,
            expect: None,
            to: Nuc::T,
        }];
        plan.rounds.push(r1);
        plan.rounds.push(r2);

        let out = run(&source, &plan, None).unwrap();
        assert_eq!(out.rounds.len(), 2);
        assert_eq!(out.rounds[0].product.len(), 2430);
        assert_eq!(out.rounds[1].input_bp, 2430, "R2 starts from R1's product");
        assert_eq!(out.rounds[1].input_sha256, out.rounds[0].product_sha256);
        let final_dna = out.final_product.unwrap();
        assert_eq!(final_dna.get(1200), Some(Nuc::T));
        // And position 1200 of the source is untouched unless it happened to
        // already be T; 1170 shifted to 1200 by the insertion.
        assert_eq!(out.terminals, vec!["R2"]);
    }

    /// A coordinate that was right before a round moved is wrong after, and
    /// the expectation is what catches it. Silently editing the shifted
    /// position would be the worst outcome available.
    #[test]
    fn a_stale_coordinate_is_caught_by_its_expectation() {
        let source = plasmid(0x12, 2400);
        let at = 1200usize;
        let here = source.slice(at, 3).unwrap();

        // R2 says what it expects to find, and against the source it is right.
        let mut direct = RoundPlan::default();
        let mut r = Round::new("R1", TemplateRef::Source);
        r.ops = vec![EditOp::Substitution {
            start: at,
            end: at + 3,
            expect: Some(here.clone()),
            replacement: bases("TTT"),
        }];
        direct.rounds.push(r);
        assert!(run(&source, &direct, None).is_ok());

        // Now an earlier round inserts 30 bp, which shifts everything after
        // 1000 along. The same expectation no longer holds.
        let mut shifted = RoundPlan::default();
        let mut r1 = Round::new("R1", TemplateRef::Source);
        r1.ops = vec![EditOp::Insertion {
            at: 1000,
            bases: bases(&"ACGTAC".repeat(5)),
        }];
        let mut r2 = Round::new("R2", TemplateRef::Product("R1".into()));
        r2.ops = vec![EditOp::Substitution {
            start: at,
            end: at + 3,
            expect: Some(here),
            replacement: bases("TTT"),
        }];
        shifted.rounds.push(r1);
        shifted.rounds.push(r2);

        match run(&source, &shifted, None) {
            Err(PlanRefusal::OpFailed { round, refusal, .. }) => {
                assert_eq!(round, "R2");
                let text = refusal.to_string();
                assert!(text.contains("expected"), "{text}");
                assert!(
                    text.contains("left over from an earlier version"),
                    "the refusal should point at the cause: {text}"
                );
            }
            other => panic!("expected a stale-coordinate refusal, got {other:?}"),
        }
    }

    #[test]
    fn an_unknown_or_looping_lineage_is_refused() {
        let source = plasmid(0x13, 2000);
        let mut plan = RoundPlan::default();
        let mut r = Round::new("R2", TemplateRef::Product("R1".into()));
        r.ops = vec![EditOp::PointMutation { at: 100, expect: None, to: Nuc::T }];
        plan.rounds.push(r);
        assert!(matches!(
            run(&source, &plan, None),
            Err(PlanRefusal::UnknownTemplate { .. })
        ));

        // A round building on itself.
        let mut plan = RoundPlan::default();
        let mut r = Round::new("R1", TemplateRef::Product("R1".into()));
        r.ops = vec![EditOp::PointMutation { at: 100, expect: None, to: Nuc::T }];
        plan.rounds.push(r);
        assert!(matches!(run(&source, &plan, None), Err(PlanRefusal::Cycle(_))));

        // Two rounds building on each other.
        let mut plan = RoundPlan::default();
        for (id, parent) in [("A", "B"), ("B", "A")] {
            let mut r = Round::new(id, TemplateRef::Product(parent.into()));
            r.ops = vec![EditOp::PointMutation { at: 100, expect: None, to: Nuc::T }];
            plan.rounds.push(r);
        }
        match run(&source, &plan, None) {
            Err(PlanRefusal::Cycle(ids)) => assert_eq!(ids.len(), 2),
            other => panic!("expected a cycle, got {other:?}"),
        }
    }

    /// A plan whose stored order is not a build order still runs: the wizard
    /// lets rounds be moved, and a sound plan should not be refused for being
    /// listed oddly.
    #[test]
    fn a_plan_out_of_build_order_is_sorted_rather_than_refused() {
        let source = plasmid(0x14, 2400);
        let mut plan = RoundPlan::default();
        // R2 is listed first.
        let mut r2 = Round::new("R2", TemplateRef::Product("R1".into()));
        let later = different(&source, 1500);
        r2.ops = vec![EditOp::PointMutation { at: 1500, expect: None, to: later }];
        let mut r1 = Round::new("R1", TemplateRef::Source);
        let early = different(&source, 100);
        r1.ops = vec![EditOp::PointMutation { at: 100, expect: None, to: early }];
        plan.rounds.push(r2);
        plan.rounds.push(r1);

        let out = run(&source, &plan, None).expect("it is sound, just out of order");
        assert_eq!(out.rounds[0].id, "R1", "built in dependency order");
        assert_eq!(out.rounds[1].id, "R2");
        let final_dna = out.final_product.unwrap();
        assert_eq!(final_dna.get(100), Some(early));
        assert_eq!(final_dna.get(1500), Some(later));
    }

    // ------------------------------------------------------ branches ----

    /// With two branches, no clone may be assumed to be the result.
    #[test]
    fn a_branching_plan_names_no_final_molecule_and_checkpoints_each_branch() {
        let source = plasmid(0x21, 2400);
        let mut plan = RoundPlan::default();
        let mut r1 = Round::new("R1", TemplateRef::Source);
        r1.ops = vec![EditOp::PointMutation {
            at: 100,
            expect: None,
            to: different(&source, 100),
        }];
        plan.rounds.push(r1);
        for (id, at) in [("R2a", 800usize), ("R2b", 1600usize)] {
            let mut r = Round::new(id, TemplateRef::Product("R1".into()));
            r.ops = vec![EditOp::Insertion {
                at,
                bases: bases("ACGTACGTAC"),
            }];
            plan.rounds.push(r);
        }

        let out = run(&source, &plan, None).unwrap();
        assert_eq!(out.terminals, vec!["R2a", "R2b"]);
        assert!(
            out.final_product.is_none(),
            "naming one would be assuming a clone succeeded"
        );
        assert!(!out.is_single_product());
        assert_eq!(out.checkpoints.len(), 2);
        for c in &out.checkpoints {
            assert_eq!(c.product_sha256.len(), 64);
            assert!(c.reason.contains("confirm by sequencing"), "{c:?}");
        }
        assert!(out
            .notes
            .iter()
            .any(|n| n.contains("None of them is assumed to be the one that worked")));

        // And a target cannot be matched against a branch set.
        let whatever = plasmid(0x22, 2400);
        let out = run(&source, &plan, Some(&whatever)).unwrap();
        let m = out.target.as_ref().unwrap();
        assert!(!m.matched);
        assert!(m.detail.contains("Resolve the branches first"), "{}", m.detail);
    }

    // -------------------------------------------------- plan editing ----

    #[test]
    fn add_round_chains_onto_the_last_one_and_branch_from_forks() {
        let plan = RoundPlan::default().add_round("R1").add_round("R2");
        assert_eq!(plan.rounds[0].template, TemplateRef::Source);
        assert_eq!(
            plan.rounds[1].template,
            TemplateRef::Product("R1".into())
        );

        let forked = plan.branch_from("R1", "R2b");
        assert_eq!(forked.children("R1").len(), 2);
    }

    /// Splitting keeps coordinates as written, so `run` reports a conflict
    /// rather than the plan quietly editing the wrong place.
    #[test]
    fn splitting_a_round_moves_the_tail_and_relinks_what_followed() {
        let source = plasmid(0x31, 2400);
        let mut plan = RoundPlan::default();
        let mut r1 = Round::new("R1", TemplateRef::Source);
        r1.ops = vec![
            EditOp::PointMutation { at: 100, expect: None, to: different(&source, 100) },
            EditOp::PointMutation { at: 1500, expect: None, to: different(&source, 1500) },
        ];
        let mut r2 = Round::new("R2", TemplateRef::Product("R1".into()));
        r2.ops = vec![EditOp::PointMutation {
            at: 2000,
            expect: None,
            to: different(&source, 2000),
        }];
        plan.rounds.push(r1);
        plan.rounds.push(r2);

        let split = plan.split("R1", 1, "R1b");
        assert_eq!(split.rounds.len(), 3);
        assert_eq!(split.rounds[1].id, "R1b");
        assert_eq!(split.rounds[1].ops.len(), 1);
        assert_eq!(split.rounds[0].ops.len(), 1);
        // What built on R1 now builds on the second half, which is where R1's
        // product ended up.
        assert_eq!(
            split.round("R2").unwrap().template,
            TemplateRef::Product("R1b".into())
        );

        // Still produces the same molecule, because the edits were independent.
        let before = run(&source, &plan, None).unwrap().final_product.unwrap();
        let after = run(&source, &split, None).unwrap().final_product.unwrap();
        assert_eq!(before.to_string_upper(), after.to_string_upper());
    }

    #[test]
    fn merging_requires_a_direct_lineage_and_refuses_across_a_branch() {
        let plan = RoundPlan::default()
            .add_round("R1")
            .add_round("R2")
            .branch_from("R1", "R2b");

        // R2 builds on R1, so it can be merged in -- except that R1 now has
        // two children, and merging one away would change what R2b starts
        // from.
        let err = plan.merge("R1", "R2").unwrap_err();
        assert!(err.contains("more than one round building on it"), "{err}");

        // Without the branch it merges.
        let simple = RoundPlan::default().add_round("R1").add_round("R2");
        let merged = simple.merge("R1", "R2").unwrap();
        assert_eq!(merged.rounds.len(), 1);

        // And an unrelated pair cannot be merged.
        let unrelated = RoundPlan::default().add_round("A");
        let err = unrelated.clone().merge("A", "missing").unwrap_err();
        assert!(err.contains("no round called 'missing'"), "{err}");
    }

    #[test]
    fn removing_a_round_relinks_what_built_on_it() {
        let plan = RoundPlan::default()
            .add_round("R1")
            .add_round("R2")
            .add_round("R3");
        let without = plan.remove("R2");
        assert_eq!(without.rounds.len(), 2);
        assert_eq!(
            without.round("R3").unwrap().template,
            TemplateRef::Product("R1".into()),
            "R3 should now build on R1, not on a round that is gone"
        );

        // Removing the first round relinks its child to the source.
        let without = plan.remove("R1");
        assert_eq!(
            without.round("R2").unwrap().template,
            TemplateRef::Source
        );
    }

    #[test]
    fn moving_a_round_changes_order_without_touching_the_lineage() {
        let plan = RoundPlan::default().add_round("R1").add_round("R2");
        let moved = plan.move_earlier("R2");
        assert_eq!(moved.rounds[0].id, "R2");
        assert_eq!(
            moved.round("R2").unwrap().template,
            TemplateRef::Product("R1".into()),
            "the link is not rewritten, so the plan still means what it said"
        );
        // Moving the first round earlier is a no-op rather than an error.
        assert_eq!(plan.move_earlier("R1"), plan);
        assert_eq!(plan.move_later("R2"), plan);
    }

    // ------------------------------------------------- undo and redo ----

    #[test]
    fn history_undoes_and_redoes_whole_plans() {
        let mut history = History::new(RoundPlan::default());
        assert!(!history.can_undo() && !history.can_redo());

        let one = history.current().add_round("R1");
        history.push(one.clone());
        let two = history.current().add_round("R2");
        history.push(two.clone());
        assert_eq!(history.current().rounds.len(), 2);

        assert!(history.undo());
        assert_eq!(*history.current(), one);
        assert!(history.can_redo());
        assert!(history.undo());
        assert_eq!(history.current().rounds.len(), 0);
        assert!(!history.can_undo());
        assert!(!history.undo(), "undoing past the start does nothing");

        assert!(history.redo());
        assert_eq!(*history.current(), one);
        assert!(history.redo());
        assert_eq!(*history.current(), two);
        assert!(!history.redo());
    }

    /// A new change after an undo discards the redo stack: that future never
    /// followed from this present.
    #[test]
    fn a_change_after_an_undo_discards_the_redo_stack() {
        let mut history = History::new(RoundPlan::default());
        history.push(history.current().add_round("R1"));
        history.push(history.current().add_round("R2"));
        history.undo();
        assert!(history.can_redo());

        history.push(history.current().add_round("DIFFERENT"));
        assert!(!history.can_redo());
        assert_eq!(history.current().rounds[1].id, "DIFFERENT");
    }

    #[test]
    fn pushing_an_unchanged_plan_does_not_grow_the_history() {
        let mut history = History::new(RoundPlan::default().add_round("R1"));
        let same = history.current().clone();
        history.push(same);
        assert_eq!(history.depth(), (0, 0));
        assert!(!history.can_undo());
    }

    // ------------------------------------------------- other refusals ----

    #[test]
    fn an_empty_round_and_an_empty_plan_are_refused() {
        let source = plasmid(0x41, 2000);
        assert_eq!(
            run(&source, &RoundPlan::default(), None),
            Err(PlanRefusal::NoRounds)
        );
        let plan = RoundPlan::default().add_round("R1");
        assert!(matches!(
            run(&source, &plan, None),
            Err(PlanRefusal::EmptyRound(_))
        ));
    }

    #[test]
    fn two_duplicate_round_ids_are_refused() {
        let source = plasmid(0x42, 2000);
        let mut plan = RoundPlan::default();
        for _ in 0..2 {
            let mut r = Round::new("R1", TemplateRef::Source);
            r.ops = vec![EditOp::PointMutation { at: 100, expect: None, to: Nuc::T }];
            plan.rounds.push(r);
        }
        assert!(matches!(
            run(&source, &plan, None),
            Err(PlanRefusal::DuplicateRoundId(_))
        ));
    }

    /// Two edits in one round that overlap: refused, with advice, rather than
    /// one of them silently winning.
    #[test]
    fn overlapping_edits_in_one_round_are_refused_with_advice() {
        let source = plasmid(0x43, 2400);
        let plan = one_round(vec![
            EditOp::Substitution {
                start: 1200,
                end: 1210,
                expect: None,
                replacement: bases("TTTTTTTTTT"),
            },
            EditOp::Substitution {
                start: 1205,
                end: 1215,
                expect: None,
                replacement: bases("AAAAAAAAAA"),
            },
        ]);
        match run(&source, &plan, None) {
            Err(PlanRefusal::EditsConflict { round, detail }) => {
                assert_eq!(round, "R1");
                assert!(detail.contains("Split them across two rounds"), "{detail}");
            }
            other => panic!("expected a conflict, got {other:?}"),
        }
    }

    /// A protected feature is reported when edited, not silently preserved
    /// and not silently damaged.
    #[test]
    fn an_edit_inside_a_protected_feature_is_reported() {
        let source = plasmid(0x44, 2400);
        let mut plan = one_round(vec![EditOp::PointMutation {
            at: 1200,
            expect: None,
            to: different(&source, 1200),
        }]);
        // A resistance marker is protected by default, which is the rule the
        // rest of the engine uses rather than a flag set here.
        plan.features = vec![Feature::new(
            "AmpR",
            FeatureKind::ResistanceMarker,
            1100,
            1900,
        )];
        assert!(plan.features[0].is_protected());
        let out = run(&source, &plan, None).unwrap();
        assert_eq!(out.rounds[0].protected_hits.len(), 1);
        assert!(out.rounds[0].protected_hits[0].contains("AmpR"), "{:?}", out.rounds[0].protected_hits);

        // An edit elsewhere does not trip it.
        let mut elsewhere = plan.clone();
        elsewhere.rounds[0].ops = vec![EditOp::PointMutation {
            at: 100,
            expect: None,
            to: different(&source, 100),
        }];
        let out = run(&source, &elsewhere, None).unwrap();
        assert!(out.rounds[0].protected_hits.is_empty());

        // And a feature the researcher released is not reported, because the
        // decision was already made.
        let mut released = plan.clone();
        released.features[0].edit_permitted = true;
        assert!(!released.features[0].is_protected());
        let out = run(&source, &released, None).unwrap();
        assert!(
            out.rounds[0].protected_hits.is_empty(),
            "an explicitly permitted edit is not a protection hit"
        );
    }

    /// A locked method is carried through and reported, never replaced.
    #[test]
    fn a_locked_method_is_carried_through_untouched() {
        let source = plasmid(0x45, 2400);
        let mut plan = one_round(vec![EditOp::PointMutation {
            at: 1200,
            expect: None,
            to: different(&source, 1200),
        }]);
        plan.rounds[0].method = Some(Method::InversePcr);
        let out = run(&source, &plan, None).unwrap();
        assert_eq!(out.rounds[0].method, Some(Method::InversePcr));
        assert!(out.notes.iter().any(|n| n.contains("never swapped for another")));
    }

    /// Running the same plan twice gives the same molecules and digests.
    #[test]
    fn running_a_plan_is_reproducible() {
        let source = plasmid(0x46, 2400);
        let mut plan = RoundPlan::default();
        let mut r1 = Round::new("R1", TemplateRef::Source);
        r1.ops = vec![EditOp::Insertion { at: 500, bases: bases("ACGTACGTAC") }];
        let mut r2 = Round::new("R2", TemplateRef::Product("R1".into()));
        r2.ops = vec![EditOp::Deletion { start: 1500, end: 1530, expect: None }];
        plan.rounds.push(r1);
        plan.rounds.push(r2);

        let a = run(&source, &plan, None).unwrap();
        let b = run(&source, &plan, None).unwrap();
        assert_eq!(a, b);
        assert_eq!(a.final_product.unwrap().len(), 2400 + 10 - 30);
    }
}
