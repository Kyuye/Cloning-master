//! Ranking strategies against each other.
//!
//! PRD section 10 specifies the shape of this precisely, and the specification
//! is mostly a list of things ranking must *not* do. Four of them matter
//! enough to state before any code.
//!
//! **Hard constraints are not scores.** A strategy that would not produce the
//! approved molecule, or that needs a plasmid the lab does not have, or whose
//! primers do not pass all three gates, is *excluded with its reason* — never
//! given a bad score and left in the list where a hurried reader might pick
//! it. [`rank`] returns `feasible` and `excluded` as separate lists, and
//! nothing in `excluded` can win anything.
//!
//! **The rank is a Pareto front, not a league table.** The axes PRD 10 names
//! trade against each other: fewer PCRs usually means longer ones, and less
//! synthesis usually means more junctions. Collapsing them into one number
//! would hide that and would smuggle in a weighting nobody chose. So the
//! engine reports which strategies are not beaten on every axis at once, and
//! then answers three specific questions — cheapest, most likely to work,
//! fastest — because "here is a Pareto front" is not an answer at the bench.
//!
//! **Cost is money only when someone supplied prices.** PRD 10 allows cost to
//! be quantified "only where there is input evidence". Without a
//! [`CostProfile`] the cheapest pick ranks by synthesis and oligo length and
//! says in so many words that it is a proxy, not a price.
//!
//! **A pin is never quietly overridden.** If the researcher fixed a primer or
//! a junction, a strategy that violates it is excluded and the exclusion says
//! which pin and why, rather than the engine adjusting the pin to fit (PRD 10,
//! "고정한 것에 대해 ... 자동으로 수정하지 않는다").
//!
//! Ranking also never changes a verdict. It reads the gate results and orders
//! what it is given; there is no path here that turns a block into a pass.

#![forbid(unsafe_code)]

use cloning::{post_pcr_steps, Plan, PlanStatus};
use pipeline::Combined;
use primer_design::Tier;
use repeat_analysis::RepeatReport;

// ----------------------------------------------------------------- input ----

/// Prices, if the lab supplied them. Without this, cost is not money.
#[derive(Clone, PartialEq, Debug)]
pub struct CostProfile {
    /// Written through to the output so a figure is never a bare number.
    pub currency: String,
    pub per_synthetic_bp: f64,
    pub per_oligo_base: f64,
    pub per_oligo_fixed: f64,
    pub per_pcr_reaction: f64,
}

/// A computed cost, with the arithmetic shown.
#[derive(Clone, PartialEq, Debug)]
pub struct Cost {
    pub currency: String,
    pub total: f64,
    pub breakdown: Vec<(String, f64)>,
}

/// Something the researcher fixed and the engine may not change.
#[derive(Clone, PartialEq, Debug)]
pub enum Pin {
    /// This exact oligo must appear in the plan, 5'->3'.
    PrimerSequence(String),
    /// A primer with this id must be present.
    PrimerId(String),
    /// A junction must sit at this 0-based product position.
    JunctionAt(usize),
    /// The design must use this method.
    Method(String),
    /// No more than this many rounds.
    MaxRounds(usize),
    /// Tm grade may not be relaxed past this tier.
    MaxTier(Tier),
}

impl Pin {
    fn describe(&self) -> String {
        match self {
            Pin::PrimerSequence(s) => format!("the fixed oligo {s}"),
            Pin::PrimerId(id) => format!("the fixed primer '{id}'"),
            Pin::JunctionAt(p) => format!("a junction fixed at position {}", p + 1),
            Pin::Method(m) => format!("the fixed method {m}"),
            Pin::MaxRounds(n) => format!("the limit of {n} round(s)"),
            Pin::MaxTier(t) => format!("the Tm grade limit {}", t.as_str()),
        }
    }
}

/// How much the engine is allowed to decide.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Mode {
    /// Rank and recommend.
    Auto,
    /// Rank, and recommend nothing. The researcher is choosing; measurements
    /// are useful, a recommendation would be the engine deciding anyway.
    Manual,
    /// Rank and recommend, but only within what the pins allow.
    Mixed,
}

/// What the lab is optimising for, when it has a preference.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Objective {
    /// Fewest competing products and least repeat exposure.
    Specificity,
    ReagentCost,
    ShortPrimers,
    RepeatStability,
    FewestSteps,
    Fastest,
}

impl Objective {
    pub fn as_str(self) -> &'static str {
        match self {
            Objective::Specificity => "SPECIFICITY",
            Objective::ReagentCost => "REAGENT_COST",
            Objective::ShortPrimers => "SHORT_PRIMERS",
            Objective::RepeatStability => "REPEAT_STABILITY",
            Objective::FewestSteps => "FEWEST_STEPS",
            Objective::Fastest => "FASTEST",
        }
    }
}

#[derive(Clone, PartialEq, Debug)]
pub struct RankRequest {
    pub mode: Mode,
    pub objective: Option<Objective>,
    pub pins: Vec<Pin>,
    pub cost: Option<CostProfile>,
    /// Recorded so a recommendation can be reproduced (PRD 10).
    pub ruleset_version: String,
    pub engine_version: String,
}

impl Default for RankRequest {
    fn default() -> RankRequest {
        RankRequest {
            mode: Mode::Auto,
            objective: None,
            pins: Vec::new(),
            cost: None,
            ruleset_version: String::new(),
            engine_version: String::new(),
        }
    }
}

/// One strategy to be measured, as the engine produced it.
///
/// Everything here comes from a real plan and a real gate run. The ranking
/// code derives its numbers from these rather than accepting metrics, so a
/// caller cannot hand in a flattering score.
pub struct CandidateInput<'a> {
    pub id: String,
    pub plan: &'a Plan,
    pub gates: &'a Combined,
    /// Repeat annotation of the product, used for the misassembly axis. When
    /// absent that axis is recorded as not assessed rather than as zero.
    pub product_repeats: Option<&'a RepeatReport>,
    pub rounds: usize,
    /// Sequence that has to be ordered as synthetic DNA, as the researcher
    /// stated it. Not guessed from the plan: whether a 300 bp insert is
    /// synthesised or amplified from a plasmid on the shelf is a fact about
    /// the lab.
    pub synthetic_fragments: usize,
    pub synthetic_bp: usize,
    /// Source molecules the plan needs that the lab does not have. Any entry
    /// is a hard-constraint failure.
    pub missing_sources: Vec<String>,
}

// --------------------------------------------------------------- metrics ----

/// The measured axes. Every field is "lower is better", so comparison needs no
/// per-field direction table and cannot get one backwards.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct Metrics {
    pub pcr_count: usize,
    pub fragment_count: usize,
    pub junction_count: usize,
    /// Longest single amplicon, the long-PCR burden.
    pub longest_amplicon_bp: usize,
    pub synthetic_fragments: usize,
    pub synthetic_bp: usize,
    pub primer_count: usize,
    pub total_primer_nt: usize,
    pub longest_primer_nt: usize,
    /// Products the reaction could make that were not intended.
    pub competing_products: usize,
    /// Junction overlaps that also match somewhere else in the product.
    pub repeat_misassembly_sites: usize,
    /// Regions that have to be read to confirm the construct. Regions, not
    /// reads: read length is a property of the sequencing instrument, which
    /// the app has not been told.
    pub sequencing_regions: usize,
    pub rounds: usize,
    /// Bench steps after the PCR, plus the PCRs themselves.
    pub hands_on_steps: usize,
    /// 0 for grade A, 1 for B, 2 for C. Grade D is a hard-constraint failure
    /// and never reaches here.
    pub tier_penalty: usize,
}

/// The eight axes PRD 10 names, in its order. Sub-metrics are aggregated so
/// the front stays meaningful: with fifteen axes almost nothing is dominated.
pub const AXIS_NAMES: [&str; 8] = [
    "specificity and repeat risk",
    "PCR count",
    "fragment count",
    "long-PCR burden",
    "synthesis",
    "primer burden",
    "sequencing burden",
    "lab effort",
];

impl Metrics {
    pub fn axes(&self) -> [usize; 8] {
        [
            self.competing_products + self.repeat_misassembly_sites,
            self.pcr_count,
            self.fragment_count,
            self.longest_amplicon_bp,
            self.synthetic_bp,
            self.total_primer_nt,
            self.sequencing_regions,
            self.hands_on_steps,
        ]
    }

    /// Whether `self` is at least as good on every axis and better on one.
    fn dominates(&self, other: &Metrics) -> bool {
        let a = self.axes();
        let b = other.axes();
        a.iter().zip(b.iter()).all(|(x, y)| x <= y)
            && a.iter().zip(b.iter()).any(|(x, y)| x < y)
    }
}

// ------------------------------------------------------------- candidate ----

/// Why a strategy was excluded. Each case names what would have to change.
#[derive(Clone, PartialEq, Debug)]
pub enum Exclusion {
    /// A gate did not pass.
    GateFailed(Vec<String>),
    /// The method is retired, or the plan reaches no assembly route.
    NoRoute(String),
    /// Grade D: outside every Tm window.
    TierReplan,
    /// A molecule the plan needs is not available.
    MissingSource(String),
    /// A fixed primer, junction or method is not honoured by this strategy.
    PinViolated { pin: String, detail: String },
}

impl core::fmt::Display for Exclusion {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Exclusion::GateFailed(reasons) => {
                write!(f, "re-verification did not pass: {}", reasons.join("; "))
            }
            Exclusion::NoRoute(status) => write!(
                f,
                "there is no assembly route from this plan ({status}), so it cannot \
                 make the approved molecule"
            ),
            Exclusion::TierReplan => write!(
                f,
                "the primer pair falls outside every Tm window, which is not \
                 order-ready at any grade"
            ),
            Exclusion::MissingSource(id) => write!(
                f,
                "'{id}' is needed and the lab does not have it; nothing in the \
                 ranking can substitute a molecule"
            ),
            Exclusion::PinViolated { pin, detail } => {
                write!(f, "{pin} is not honoured: {detail}")
            }
        }
    }
}

/// A measured strategy, feasible or not.
#[derive(Clone, PartialEq, Debug)]
pub struct Candidate {
    pub id: String,
    pub method: String,
    pub metrics: Metrics,
    pub tier: Tier,
    pub cost: Option<Cost>,
    /// Empty when the strategy is feasible.
    pub exclusions: Vec<Exclusion>,

    // The five things PRD 10 requires of every recommendation. Derived from
    // the plan, so they describe the strategy that was actually measured.
    /// Which target coordinates change.
    pub edits: Vec<String>,
    /// Where each primer binds.
    pub primer_sites: Vec<String>,
    /// What the expected final molecule is.
    pub product_summary: String,
    /// What the build and the QC are.
    pub build_and_qc: Vec<String>,
    /// Anything measured that the reader should weigh.
    pub notes: Vec<String>,
}

impl Candidate {
    pub fn is_feasible(&self) -> bool {
        self.exclusions.is_empty()
    }
}

fn tier_penalty(tier: Tier) -> usize {
    match tier {
        Tier::Preferred => 0,
        Tier::Fallback => 1,
        Tier::Conditional => 2,
        // Grade D never reaches the metrics: it is a hard-constraint failure.
        Tier::Replan => 3,
    }
}

/// The worst tier across the plan's pairs, which is what the design is.
fn worst_tier(gates: &Combined) -> Tier {
    gates
        .gate1
        .pairs
        .iter()
        .map(|p| p.tier)
        .max()
        .unwrap_or(Tier::Replan)
}

fn measure(input: &CandidateInput<'_>) -> Metrics {
    let plan = input.plan;
    let gates = input.gates;

    // A fragment with no primers is not a PCR: an enzyme-cut backbone is
    // prepared, not amplified. Counting it would charge In-Fusion for a
    // reaction nobody runs, and -- because a cut backbone is the largest piece
    // in the plan -- for the longest amplicon in it too. The plan records
    // which fragments a PCR makes, so neither is inferred here.
    let pcr_count = plan.amplified_fragments().count();
    let longest_amplicon_bp = plan.longest_amplicon_bp();

    let total_primer_nt: usize = plan.primers.iter().map(|p| p.primer.len()).sum();
    let longest_primer_nt = plan.primers.iter().map(|p| p.primer.len()).max().unwrap_or(0);

    let competing_products = gates.gate2.competing().count();

    // Each junction overlap checked against the repeat map of the product. An
    // overlap that also matches elsewhere is how an insert goes in backwards
    // or a fragment drops out.
    let repeat_misassembly_sites = match input.product_repeats {
        None => 0,
        Some(report) => {
            let positions = plan.junction_positions();
            positions
                .iter()
                .enumerate()
                .map(|(i, &p)| {
                    let ov = plan.junctions.get(i).map(|j| j.overlap_bp()).unwrap_or(0);
                    report.hits_for(p.saturating_sub(ov), ov * 2).len()
                })
                .sum()
        }
    };

    // Every junction has to be read across, and so does the edited region.
    let sequencing_regions = plan.junction_count() + 1;

    let hands_on_steps = pcr_count + post_pcr_steps(plan).len();

    Metrics {
        pcr_count,
        fragment_count: plan.fragment_count(),
        junction_count: plan.junction_count(),
        longest_amplicon_bp,
        synthetic_fragments: input.synthetic_fragments,
        synthetic_bp: input.synthetic_bp,
        primer_count: plan.primers.len(),
        total_primer_nt,
        longest_primer_nt,
        competing_products,
        repeat_misassembly_sites,
        sequencing_regions,
        rounds: input.rounds.max(1),
        hands_on_steps,
        tier_penalty: tier_penalty(worst_tier(gates)),
    }
}

fn price(metrics: &Metrics, profile: &CostProfile) -> Cost {
    let synthesis = metrics.synthetic_bp as f64 * profile.per_synthetic_bp;
    let oligos = metrics.total_primer_nt as f64 * profile.per_oligo_base
        + metrics.primer_count as f64 * profile.per_oligo_fixed;
    let reactions = metrics.pcr_count as f64 * profile.per_pcr_reaction;
    Cost {
        currency: profile.currency.clone(),
        total: synthesis + oligos + reactions,
        breakdown: vec![
            (format!("{} bp synthetic DNA", metrics.synthetic_bp), synthesis),
            (
                format!("{} oligos, {} nt total", metrics.primer_count, metrics.total_primer_nt),
                oligos,
            ),
            (format!("{} PCR reaction(s)", metrics.pcr_count), reactions),
        ],
    }
}

/// Checks the hard constraints. PRD 10: these come first, and they exclude
/// rather than penalise.
fn hard_constraints(input: &CandidateInput<'_>, pins: &[Pin]) -> Vec<Exclusion> {
    let plan = input.plan;
    let gates = input.gates;
    let mut out = Vec::new();

    match plan.status {
        PlanStatus::UnsupportedMethod => {
            out.push(Exclusion::NoRoute("UNSUPPORTED_METHOD".into()));
        }
        PlanStatus::NoAssemblyRoute => {
            out.push(Exclusion::NoRoute("NO_ASSEMBLY_ROUTE".into()));
        }
        _ => {}
    }

    // The approved molecule, correct 3' priming, and a route-specific
    // assembly that works: all three gates, with no partial credit.
    if !gates.order_ready() {
        out.push(Exclusion::GateFailed(gates.failures()));
    }

    if worst_tier(gates) == Tier::Replan {
        out.push(Exclusion::TierReplan);
    }

    for id in &input.missing_sources {
        out.push(Exclusion::MissingSource(id.clone()));
    }

    // Pins. A violation is reported against the pin, never repaired.
    let positions = plan.junction_positions();
    for pin in pins {
        let violated = match pin {
            Pin::PrimerSequence(wanted) => {
                let want = wanted.trim().to_ascii_uppercase();
                if plan
                    .primers
                    .iter()
                    .any(|p| p.primer.sequence().eq_ignore_ascii_case(&want))
                {
                    None
                } else {
                    Some(format!(
                        "no primer in this strategy has that sequence, and the \
                         engine will not alter the oligo to make it fit"
                    ))
                }
            }
            Pin::PrimerId(id) => {
                if plan.primer(id).is_some() {
                    None
                } else {
                    Some(format!("this strategy has no primer called '{id}'"))
                }
            }
            Pin::JunctionAt(pos) => {
                if positions.contains(pos) {
                    None
                } else {
                    Some(format!(
                        "its junctions are at {}",
                        if positions.is_empty() {
                            "no position at all".to_string()
                        } else {
                            positions
                                .iter()
                                .map(|p| (p + 1).to_string())
                                .collect::<Vec<_>>()
                                .join(", ")
                        }
                    ))
                }
            }
            Pin::Method(m) => {
                if plan.method.as_str().eq_ignore_ascii_case(m.trim()) {
                    None
                } else {
                    Some(format!("this strategy is {}", plan.method.as_str()))
                }
            }
            Pin::MaxRounds(n) => {
                if input.rounds.max(1) <= *n {
                    None
                } else {
                    Some(format!("it needs {} round(s)", input.rounds.max(1)))
                }
            }
            Pin::MaxTier(limit) => {
                let tier = worst_tier(gates);
                if tier <= *limit {
                    None
                } else {
                    Some(format!(
                        "its pair is grade {}, and the engine does not relax a \
                         locked grade on its own",
                        tier.as_str()
                    ))
                }
            }
        };
        if let Some(detail) = violated {
            out.push(Exclusion::PinViolated {
                pin: pin.describe(),
                detail,
            });
        }
    }
    out
}

/// Describes and measures one strategy.
pub fn describe(input: &CandidateInput<'_>, request: &RankRequest) -> Candidate {
    let plan = input.plan;
    let metrics = measure(input);
    let tier = worst_tier(input.gates);

    let product_summary = match plan.product.as_ref() {
        Some(p) => format!(
            "{} bp {}, from {} fragment(s) joined at {} junction(s)",
            p.len(),
            if p.is_circular() { "circular" } else { "linear" },
            plan.fragment_count(),
            plan.junction_count()
        ),
        None => "no product: this strategy does not reach a molecule".to_string(),
    };

    // Which coordinates change: taken from the plan's own notes, which the
    // planners write as they build, plus the junction positions.
    let mut edits: Vec<String> = plan.notes.clone();
    let positions = plan.junction_positions();
    for (i, j) in plan.junctions.iter().enumerate() {
        edits.push(format!(
            "junction {} at product position {}, {} bp homology",
            i + 1,
            positions.get(i).map(|p| p + 1).unwrap_or(0),
            j.overlap_bp()
        ));
    }

    let primer_sites = plan
        .primers
        .iter()
        .map(|p| {
            format!(
                "{} ({}): {} nt, core binds {}-{} on the {} strand, core Tm {:.1} C{}",
                p.id,
                p.role,
                p.primer.len(),
                p.primer.core_start + 1,
                p.primer.core_end,
                match p.primer.strand {
                    dna_core::Strand::Plus => "plus",
                    dna_core::Strand::Minus => "minus",
                },
                p.primer.tm_core,
                if p.primer.tail.is_empty() {
                    String::new()
                } else {
                    format!(", {} nt 5' tail", p.primer.tail.len())
                }
            )
        })
        .collect();

    let mut build_and_qc: Vec<String> = post_pcr_steps(plan)
        .iter()
        .map(|s| match &s.caution {
            Some(c) => format!("{}: {} (caution: {})", s.stage, s.detail, c),
            None => format!("{}: {}", s.stage, s.detail),
        })
        .collect();
    build_and_qc.push(format!(
        "sequencing: {} region(s) to read, every junction plus the edited region",
        metrics.sequencing_regions
    ));

    let mut notes = Vec::new();
    if input.product_repeats.is_none() {
        notes.push(
            "repeat misassembly was not assessed for this strategy, so that axis \
             reads 0 because nothing looked, not because nothing is there"
                .into(),
        );
    } else if metrics.repeat_misassembly_sites > 0 {
        notes.push(format!(
            "{} junction overlap site(s) also match elsewhere in the product",
            metrics.repeat_misassembly_sites
        ));
    }
    if metrics.competing_products > 0 {
        notes.push(format!(
            "{} competing product(s) are predicted; a clean gel is not evidence \
             they are absent",
            metrics.competing_products
        ));
    }
    if tier.requires_explicit_approval() {
        notes.push(
            "grade C needs a recorded exception approval, which is a separate \
             axis from the three gates"
                .into(),
        );
    }
    if metrics.synthetic_bp > 0 && request.cost.is_none() {
        notes.push(format!(
            "{} bp of synthetic DNA is counted but not priced: no price profile \
             was supplied",
            metrics.synthetic_bp
        ));
    }

    Candidate {
        id: input.id.clone(),
        method: plan.method.as_str().to_string(),
        metrics,
        tier,
        cost: request.cost.as_ref().map(|p| price(&metrics, p)),
        exclusions: hard_constraints(input, &request.pins),
        edits,
        primer_sites,
        product_summary,
        build_and_qc,
        notes,
    }
}

// ------------------------------------------------------------ the answer ----

/// One of the three questions PRD 10 asks to be answered in parallel.
#[derive(Clone, PartialEq, Debug)]
pub struct Recommendation {
    /// "most likely to succeed", "cheapest", "fastest", or the objective.
    pub question: String,
    pub candidate_id: String,
    /// Why this one won.
    pub because: Vec<String>,
    /// What it gives up against the others, so the pick can be argued with.
    pub tradeoffs: Vec<String>,
    /// Set when the answer is ranked by a proxy rather than the thing asked
    /// for, which happens to cost when no prices were supplied.
    pub proxy: Option<String>,
    /// Other strategies that scored exactly the same on this question.
    ///
    /// The winner among equals is chosen by name so the result is
    /// reproducible, and that is precisely why this field exists: presenting
    /// an alphabetical coin-toss as "the fastest" would be a recommendation
    /// the measurement does not support. A tie is a finding -- it means the
    /// question does not separate these strategies and something else should
    /// decide.
    pub tied_with: Vec<String>,
}

impl Recommendation {
    pub fn is_tied(&self) -> bool {
        !self.tied_with.is_empty()
    }
}

#[derive(Clone, PartialEq, Debug)]
pub struct Ranking {
    pub feasible: Vec<Candidate>,
    pub excluded: Vec<Candidate>,
    /// Ids on the Pareto front: not beaten on every axis by any other
    /// feasible strategy.
    pub pareto_front: Vec<String>,
    /// Empty in [`Mode::Manual`], where the researcher is choosing.
    pub recommendations: Vec<Recommendation>,
    pub mode: Mode,
    pub objective: Option<Objective>,
    pub ruleset_version: String,
    pub engine_version: String,
    /// Statements about the ranking itself that a reader needs.
    pub notes: Vec<String>,
}

impl Ranking {
    /// The recommendation for one question, if it was answered.
    pub fn for_question(&self, question: &str) -> Option<&Recommendation> {
        self.recommendations.iter().find(|r| r.question == question)
    }
}

/// Picks the best candidate by a key, with the id as the final tie-break so
/// the result is a function of the input and not of vector order.
///
/// Also returns everything that tied on the key itself, because a tie broken
/// by name is not a preference the measurement expressed.
fn best_by<'a, K: Ord>(
    candidates: &'a [Candidate],
    key: impl Fn(&Candidate) -> K,
) -> Option<(&'a Candidate, Vec<String>)> {
    let pick = candidates
        .iter()
        .min_by(|a, b| key(a).cmp(&key(b)).then_with(|| a.id.cmp(&b.id)))?;
    let best = key(pick);
    let tied = candidates
        .iter()
        .filter(|c| c.id != pick.id && key(c) == best)
        .map(|c| c.id.clone())
        .collect();
    Some((pick, tied))
}

/// Cost as an integer in the smallest unit, so it can take part in an `Ord`
/// key without comparing floats.
fn cost_key(c: &Candidate) -> usize {
    c.cost
        .as_ref()
        .map(|x| (x.total.max(0.0) * 100.0).round() as usize)
        .unwrap_or(usize::MAX)
}

fn tradeoffs_against(pick: &Candidate, others: &[Candidate]) -> Vec<String> {
    let mut out = Vec::new();
    for (i, name) in AXIS_NAMES.iter().enumerate() {
        let mine = pick.metrics.axes()[i];
        let best = others
            .iter()
            .filter(|c| c.id != pick.id)
            .map(|c| c.metrics.axes()[i])
            .min();
        if let Some(best) = best {
            if best < mine {
                let who: Vec<&str> = others
                    .iter()
                    .filter(|c| c.id != pick.id && c.metrics.axes()[i] == best)
                    .map(|c| c.id.as_str())
                    .collect();
                out.push(format!(
                    "{name}: {mine} here, {best} for {}",
                    who.join(" and ")
                ));
            }
        }
    }
    out
}

/// Ranks the measured strategies.
///
/// The order of operations is the specification's: hard constraints, then a
/// Pareto front, then the three questions. Nothing feasible is dropped and
/// nothing excluded can be recommended.
pub fn rank(candidates: Vec<Candidate>, request: &RankRequest) -> Ranking {
    let mut feasible: Vec<Candidate> = Vec::new();
    let mut excluded: Vec<Candidate> = Vec::new();
    for c in candidates {
        if c.is_feasible() {
            feasible.push(c);
        } else {
            excluded.push(c);
        }
    }
    feasible.sort_by(|a, b| a.id.cmp(&b.id));
    excluded.sort_by(|a, b| a.id.cmp(&b.id));

    let pareto_front: Vec<String> = feasible
        .iter()
        .filter(|c| {
            !feasible
                .iter()
                .any(|other| other.id != c.id && other.metrics.dominates(&c.metrics))
        })
        .map(|c| c.id.clone())
        .collect();

    let mut notes = Vec::new();
    notes.push(format!(
        "Pareto front over {} axes: {}. A strategy on the front is not beaten on \
         every axis at once; it is not 'the best'.",
        AXIS_NAMES.len(),
        AXIS_NAMES.join(", ")
    ));
    notes.push(
        "Hard constraints excluded strategies rather than scoring them down: \
         nothing in the excluded list can be recommended, whatever its numbers."
            .into(),
    );
    if !excluded.is_empty() {
        notes.push(format!(
            "{} strategy(ies) were excluded, each with its reason.",
            excluded.len()
        ));
    }

    let mut recommendations = Vec::new();
    if request.mode == Mode::Manual {
        notes.push(
            "Manual mode: the measurements are reported and no recommendation is \
             made, because choosing is what manual mode reserves to the researcher."
                .into(),
        );
    } else if feasible.is_empty() {
        notes.push(
            "No strategy passed the hard constraints, so there is nothing to \
             recommend. The exclusions say what would have to change."
                .into(),
        );
    } else {
        // Most likely to succeed. PRD 10's stated priority order is safety and
        // specificity first, then method feasibility, then Tm grade, then
        // convenience -- so risk leads and the tier is third, not first. This
        // is also why grade A is never forced: a structurally risky A loses to
        // a clean B here.
        if let Some((pick, tied)) = best_by(&feasible, |c| {
            (
                c.metrics.competing_products + c.metrics.repeat_misassembly_sites,
                c.metrics.junction_count,
                c.metrics.tier_penalty,
                c.metrics.hands_on_steps,
            )
        }) {
            let mut because = vec![format!(
                "fewest ways to go wrong: {} competing product(s) and {} repeat \
                 misassembly site(s)",
                pick.metrics.competing_products, pick.metrics.repeat_misassembly_sites
            )];
            because.push(format!(
                "{} junction(s) to get right, Tm grade {}",
                pick.metrics.junction_count,
                pick.tier.as_str()
            ));
            because.push(
                "ranked specificity first and Tm grade third, so a clean grade-B \
                 strategy beats a risky grade-A one"
                    .into(),
            );
            if !tied.is_empty() {
                because.push(format!(
                    "tied with {}: this question does not separate them, and the \
                     name broke the tie",
                    tied.join(", ")
                ));
            }
            recommendations.push(Recommendation {
                question: "most likely to succeed".into(),
                candidate_id: pick.id.clone(),
                because,
                tradeoffs: tradeoffs_against(pick, &feasible),
                proxy: None,
                tied_with: tied,
            });
        }

        // Cheapest. Money only if prices were given.
        let priced = request.cost.is_some();
        if let Some((pick, tied)) = best_by(&feasible, |c| {
            if priced {
                (cost_key(c), 0usize, 0usize)
            } else {
                (c.metrics.synthetic_bp, c.metrics.total_primer_nt, c.metrics.pcr_count)
            }
        }) {
            let mut because = Vec::new();
            match (&pick.cost, priced) {
                (Some(cost), true) => {
                    because.push(format!("{:.2} {}", cost.total, cost.currency));
                    for (what, amount) in &cost.breakdown {
                        because.push(format!("  {what}: {amount:.2} {}", cost.currency));
                    }
                }
                _ => {
                    because.push(format!(
                        "{} bp synthetic DNA, {} oligo nt, {} PCR(s)",
                        pick.metrics.synthetic_bp,
                        pick.metrics.total_primer_nt,
                        pick.metrics.pcr_count
                    ));
                }
            }
            recommendations.push(Recommendation {
                question: "cheapest".into(),
                candidate_id: pick.id.clone(),
                because,
                tradeoffs: tradeoffs_against(pick, &feasible),
                proxy: if priced {
                    None
                } else {
                    Some(
                        "ranked by synthesis length, oligo length and reaction count, \
                         not by money: no price profile was supplied, and the engine \
                         does not invent prices"
                            .into(),
                    )
                },
                tied_with: tied,
            });
        }

        // Fastest: rounds dominate, because a round is a day.
        if let Some((pick, tied)) = best_by(&feasible, |c| {
            (
                c.metrics.rounds,
                c.metrics.synthetic_fragments,
                c.metrics.hands_on_steps,
                c.metrics.pcr_count,
            )
        }) {
            let mut because = vec![format!(
                "{} round(s), {} bench step(s), {} PCR(s)",
                pick.metrics.rounds, pick.metrics.hands_on_steps, pick.metrics.pcr_count
            )];
            if pick.metrics.synthetic_fragments > 0 {
                because.push(format!(
                    "{} synthetic fragment(s) to order, which is lead time the app \
                     cannot estimate",
                    pick.metrics.synthetic_fragments
                ));
            } else {
                because.push("nothing to order and wait for".into());
            }
            recommendations.push(Recommendation {
                question: "fastest".into(),
                candidate_id: pick.id.clone(),
                because,
                tradeoffs: tradeoffs_against(pick, &feasible),
                proxy: Some(
                    "ranked by rounds, synthetic orders and bench steps. Elapsed \
                     time is not computed: it depends on the lab's schedule and a \
                     vendor's lead time, neither of which the app knows"
                        .into(),
                ),
                tied_with: tied,
            });
        }

        // The lab's own objective, if it stated one.
        if let Some(objective) = request.objective {
            let pick = match objective {
                Objective::Specificity => best_by(&feasible, |c| {
                    (c.metrics.competing_products, c.metrics.repeat_misassembly_sites)
                }),
                Objective::ReagentCost => best_by(&feasible, |c| {
                    (cost_key(c), c.metrics.synthetic_bp, c.metrics.total_primer_nt)
                }),
                Objective::ShortPrimers => best_by(&feasible, |c| {
                    (c.metrics.longest_primer_nt, c.metrics.total_primer_nt)
                }),
                Objective::RepeatStability => best_by(&feasible, |c| {
                    (c.metrics.repeat_misassembly_sites, c.metrics.junction_count)
                }),
                Objective::FewestSteps => {
                    best_by(&feasible, |c| (c.metrics.hands_on_steps, c.metrics.pcr_count))
                }
                Objective::Fastest => {
                    best_by(&feasible, |c| (c.metrics.rounds, c.metrics.hands_on_steps))
                }
            };
            if let Some((pick, tied)) = pick {
                recommendations.push(Recommendation {
                    question: format!("the lab's objective: {}", objective.as_str()),
                    candidate_id: pick.id.clone(),
                    because: vec![format!(
                        "best on {} among the {} feasible strategy(ies)",
                        objective.as_str(),
                        feasible.len()
                    )],
                    tradeoffs: tradeoffs_against(pick, &feasible),
                    proxy: match objective {
                        Objective::ReagentCost if request.cost.is_none() => Some(
                            "no price profile was supplied, so this is synthesis and \
                             oligo length rather than money"
                                .into(),
                        ),
                        _ => None,
                    },
                    tied_with: tied,
                });
            }
        }

        notes.push(
            "A recommendation orders what the gates already passed. It never \
             upgrades a verdict, and the researcher remains the approver."
                .into(),
        );
    }

    Ranking {
        feasible,
        excluded,
        pareto_front,
        recommendations,
        mode: request.mode,
        objective: request.objective,
        ruleset_version: request.ruleset_version.clone(),
        engine_version: request.engine_version.clone(),
        notes,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cloning::{
        apply_edits, plan_infusion, plan_inverse_pcr, plan_sdm, unsupported_method_plan,
        CloningParams, Edit, InsertSpec, Recircularization, VectorPreparation,
    };
    use dna_core::{Dna, Nuc, Strand, Topology};
    use pipeline::run_all_gates;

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

    /// An SDM strategy and its gate run, as the engine would produce them.
    struct Built {
        plan: Plan,
        gates: Combined,
    }

    fn build_sdm(seed: u64, at: usize) -> Built {
        let source = plasmid(seed, 2400);
        let k = CloningParams::default();
        let edit = Edit {
            start: at,
            end: at + 3,
            replacement: bases("TTT"),
        };
        let plan = plan_sdm(&source, &[edit.clone()], &k).unwrap();
        let target = apply_edits(&source, &[edit]).unwrap();
        let templates = vec![Some(source.clone())];
        let gates = run_all_gates(
            &plan,
            &templates,
            &templates,
            Some(&target),
            &[],
            Some(&source),
            &k.constraints,
        );
        Built { plan, gates }
    }

    fn build_infusion(inserts: usize) -> Built {
        let vector = plasmid(0x02, 3000);
        let k = CloningParams::default();
        let specs: Vec<InsertSpec> = (0..inserts)
            .map(|i| InsertSpec {
                source_id: format!("donor_{i}"),
                source: Dna::parse(&Rng(0x201 + i as u64).dna(1000), Topology::Linear).unwrap(),
                start: 200,
                end: if i == 0 { 800 } else { 650 },
                orientation: Strand::Plus,
            })
            .collect();
        let plan = plan_infusion(
            &vector,
            &VectorPreparation::RestrictionDigest {
                enzyme: "EcoRI".into(),
                cut_at: 1000,
            },
            &specs,
            &k,
        )
        .unwrap();
        let target = plan.product.clone().unwrap();
        let by_pair: Vec<Option<Dna>> = specs.iter().map(|s| Some(s.source.clone())).collect();
        let mut by_fragment: Vec<Option<Dna>> = vec![None];
        by_fragment.extend(specs.iter().map(|s| Some(s.source.clone())));
        let gates = run_all_gates(
            &plan,
            &by_pair,
            &by_fragment,
            Some(&target),
            &[],
            Some(&vector),
            &k.constraints,
        );
        Built { plan, gates }
    }

    fn input<'a>(id: &str, built: &'a Built) -> CandidateInput<'a> {
        CandidateInput {
            id: id.into(),
            plan: &built.plan,
            gates: &built.gates,
            product_repeats: None,
            rounds: 1,
            synthetic_fragments: 0,
            synthetic_bp: 0,
            missing_sources: Vec::new(),
        }
    }

    // ------------------------------------------- hard constraints first ----

    /// The central rule: a strategy that fails a hard constraint is excluded
    /// with its reason, not scored down and left in the running. A plan with
    /// beautiful numbers and a failed gate must not be recommendable.
    #[test]
    fn a_failed_hard_constraint_excludes_rather_than_penalises() {
        let good = build_sdm(0x11, 1200);
        let mut broken = build_sdm(0x12, 1200);
        // Break a primer so Gate 1 and Gate 2 object, while leaving the plan
        // looking cheap: one PCR, two primers, one junction.
        broken.plan.primers[0].primer.core = bases("GGGGGGGGGGGGGGGGGGGG");
        broken.plan.primers[0].primer.full = broken.plan.primers[0].primer.core.clone();
        let k = CloningParams::default();
        let source = plasmid(0x12, 2400);
        let templates = vec![Some(source.clone())];
        broken.gates = run_all_gates(
            &broken.plan,
            &templates,
            &templates,
            broken.plan.product.as_ref(),
            &[],
            Some(&source),
            &k.constraints,
        );

        let req = RankRequest::default();
        let a = describe(&input("GOOD", &good), &req);
        let b = describe(&input("BROKEN", &broken), &req);
        assert!(a.is_feasible(), "{:?}", a.exclusions);
        assert!(!b.is_feasible(), "the broken strategy must not be feasible");

        let r = rank(vec![a, b], &req);
        assert_eq!(r.feasible.len(), 1);
        assert_eq!(r.excluded.len(), 1);
        assert_eq!(r.excluded[0].id, "BROKEN");
        // Nothing excluded may win any question.
        for rec in &r.recommendations {
            assert_ne!(rec.candidate_id, "BROKEN", "{rec:?}");
        }
        assert!(!r.pareto_front.contains(&"BROKEN".to_string()));
        // And the exclusion says what went wrong.
        let reason = r.excluded[0].exclusions[0].to_string();
        assert!(reason.contains("re-verification did not pass"), "{reason}");
    }

    #[test]
    fn a_retired_method_and_a_missing_molecule_are_both_hard_failures() {
        let req = RankRequest::default();
        let retired_plan = unsupported_method_plan("RE_T4_LIGATION");
        let empty: Vec<Option<Dna>> = Vec::new();
        let gates = run_all_gates(
            &retired_plan,
            &empty,
            &empty,
            None,
            &[],
            None,
            &CloningParams::default().constraints,
        );
        let retired = describe(
            &CandidateInput {
                id: "RETIRED".into(),
                plan: &retired_plan,
                gates: &gates,
                product_repeats: None,
                rounds: 1,
                synthetic_fragments: 0,
                synthetic_bp: 0,
                missing_sources: Vec::new(),
            },
            &req,
        );
        assert!(retired
            .exclusions
            .iter()
            .any(|e| matches!(e, Exclusion::NoRoute(_))));

        let built = build_sdm(0x13, 1200);
        let mut with_missing = input("NEEDS_DONOR", &built);
        with_missing.missing_sources = vec!["pDonor-7".into()];
        let c = describe(&with_missing, &req);
        assert!(!c.is_feasible());
        let text = c.exclusions[0].to_string();
        assert!(text.contains("pDonor-7"), "{text}");
        assert!(
            text.contains("nothing in the ranking can substitute a molecule"),
            "{text}"
        );
    }

    /// Grade D is not a bad score, it is not order-ready at all.
    #[test]
    fn grade_d_is_a_hard_failure_not_a_penalty() {
        let mut built = build_sdm(0x14, 1200);
        // Force the recorded tier to D without touching anything else.
        for pair in &mut built.gates.gate1.pairs {
            pair.tier = Tier::Replan;
        }
        let c = describe(&input("D_GRADE", &built), &RankRequest::default());
        assert!(c.exclusions.contains(&Exclusion::TierReplan), "{:?}", c.exclusions);
        assert!(c.exclusions[0]
            .to_string()
            .contains("not order-ready at any grade"));
    }

    // ------------------------------------------------------------- pins ----

    /// A pin is never repaired. The strategy is excluded and the exclusion
    /// names the pin.
    #[test]
    fn a_violated_pin_excludes_the_strategy_and_is_never_adjusted() {
        let built = build_sdm(0x15, 1200);
        let actual = built.plan.primers[0].primer.sequence();

        // Pinning the primer the plan already has is satisfied.
        let ok = RankRequest {
            pins: vec![Pin::PrimerSequence(actual.clone())],
            ..Default::default()
        };
        assert!(describe(&input("S", &built), &ok).is_feasible());

        // Pinning a different oligo is not, and the engine does not change the
        // plan to match.
        let bad = RankRequest {
            pins: vec![Pin::PrimerSequence("ACGTACGTACGTACGTACGT".into())],
            ..Default::default()
        };
        let c = describe(&input("S", &built), &bad);
        assert!(!c.is_feasible());
        match &c.exclusions[0] {
            Exclusion::PinViolated { pin, detail } => {
                assert!(pin.contains("ACGTACGTACGTACGTACGT"), "{pin}");
                assert!(detail.contains("will not alter the oligo"), "{detail}");
            }
            other => panic!("expected a pin violation, got {other:?}"),
        }
        // The plan itself is untouched.
        assert_eq!(built.plan.primers[0].primer.sequence(), actual);
    }

    #[test]
    fn a_pinned_method_round_limit_and_tier_limit_are_each_enforced() {
        let built = build_sdm(0x16, 1200);

        let wrong_method = RankRequest {
            pins: vec![Pin::Method("INFUSION".into())],
            ..Default::default()
        };
        let c = describe(&input("S", &built), &wrong_method);
        assert!(c.exclusions[0].to_string().contains("this strategy is SDM"));

        let too_many_rounds = RankRequest {
            pins: vec![Pin::MaxRounds(1)],
            ..Default::default()
        };
        let mut two_rounds = input("S", &built);
        two_rounds.rounds = 2;
        let c = describe(&two_rounds, &too_many_rounds);
        assert!(c.exclusions[0].to_string().contains("it needs 2 round(s)"));

        // A locked grade is not relaxed to make a strategy fit.
        let a_only = RankRequest {
            pins: vec![Pin::MaxTier(Tier::Preferred)],
            ..Default::default()
        };
        let mut relaxed = build_sdm(0x17, 1200);
        for pair in &mut relaxed.gates.gate1.pairs {
            pair.tier = Tier::Conditional;
        }
        let c = describe(&input("S", &relaxed), &a_only);
        let text = c.exclusions[0].to_string();
        assert!(text.contains("C_CONDITIONAL"), "{text}");
        assert!(text.contains("does not relax a locked grade"), "{text}");
    }

    #[test]
    fn a_pinned_junction_position_is_checked_against_the_real_positions() {
        let built = build_infusion(2);
        let positions = built.plan.junction_positions();
        let wanted = positions[0];

        let honoured = RankRequest {
            pins: vec![Pin::JunctionAt(wanted)],
            ..Default::default()
        };
        assert!(describe(&input("I", &built), &honoured).is_feasible());

        let not_honoured = RankRequest {
            pins: vec![Pin::JunctionAt(wanted + 7)],
            ..Default::default()
        };
        let c = describe(&input("I", &built), &not_honoured);
        assert!(!c.is_feasible());
        assert!(c.exclusions[0]
            .to_string()
            .contains(&(wanted + 1).to_string()));
    }

    // ----------------------------------------------------------- pareto ----

    /// A dominated strategy is off the front; one that wins on any axis stays
    /// on it even if it loses on every other.
    #[test]
    fn domination_requires_being_no_worse_on_every_axis() {
        let mut cheap = Metrics {
            pcr_count: 1,
            fragment_count: 1,
            longest_amplicon_bp: 2400,
            total_primer_nt: 80,
            sequencing_regions: 2,
            hands_on_steps: 7,
            ..Default::default()
        };
        let worse_everywhere = Metrics {
            pcr_count: 2,
            fragment_count: 2,
            longest_amplicon_bp: 3000,
            total_primer_nt: 160,
            sequencing_regions: 3,
            hands_on_steps: 9,
            ..Default::default()
        };
        assert!(cheap.dominates(&worse_everywhere));
        assert!(!worse_everywhere.dominates(&cheap));

        // Equal on everything: neither dominates, so neither is dropped.
        assert!(!cheap.dominates(&cheap.clone()));

        // Better on one axis only: still not dominated.
        cheap.longest_amplicon_bp = 9000;
        assert!(
            !worse_everywhere.dominates(&cheap),
            "a strategy that wins the long-PCR axis is not dominated"
        );
        assert!(!cheap.dominates(&worse_everywhere));
    }

    #[test]
    fn the_front_keeps_a_strategy_that_wins_one_axis_and_loses_the_rest() {
        let sdm = build_sdm(0x21, 1200);
        let infusion = build_infusion(2);
        let req = RankRequest::default();
        let a = describe(&input("SDM", &sdm), &req);
        let b = describe(&input("INFUSION", &infusion), &req);
        assert!(a.is_feasible() && b.is_feasible(), "{:?} {:?}", a.exclusions, b.exclusions);

        let r = rank(vec![a.clone(), b.clone()], &req);
        // SDM is one PCR and one junction; In-Fusion is three PCRs and three
        // junctions but a shorter longest amplicon. Neither dominates.
        assert!(a.metrics.pcr_count < b.metrics.pcr_count);
        assert!(b.metrics.longest_amplicon_bp < a.metrics.longest_amplicon_bp);
        assert_eq!(
            r.pareto_front.len(),
            2,
            "neither should dominate: {:?} vs {:?}",
            a.metrics.axes(),
            b.metrics.axes()
        );
    }

    // -------------------------------------------- the three questions ----

    #[test]
    fn the_three_questions_are_each_answered_with_a_reason() {
        let sdm = build_sdm(0x31, 1200);
        let infusion = build_infusion(2);
        let req = RankRequest::default();
        let r = rank(
            vec![
                describe(&input("SDM", &sdm), &req),
                describe(&input("INFUSION", &infusion), &req),
            ],
            &req,
        );
        for question in ["most likely to succeed", "cheapest", "fastest"] {
            let rec = r
                .for_question(question)
                .unwrap_or_else(|| panic!("'{question}' was not answered"));
            assert!(!rec.because.is_empty(), "{question} gave no reason");
            assert!(
                r.feasible.iter().any(|c| c.id == rec.candidate_id),
                "{question} picked something not in the feasible list"
            );
        }
    }

    /// Cost is money only when prices were supplied, and says so otherwise.
    #[test]
    fn cost_is_a_proxy_until_prices_are_supplied() {
        let sdm = build_sdm(0x32, 1200);
        let bare = RankRequest::default();
        let r = rank(vec![describe(&input("SDM", &sdm), &bare)], &bare);
        let cheapest = r.for_question("cheapest").unwrap();
        let proxy = cheapest.proxy.as_ref().expect("the proxy must be declared");
        assert!(proxy.contains("not by money"), "{proxy}");
        assert!(proxy.contains("does not invent prices"), "{proxy}");
        assert!(r.feasible[0].cost.is_none());

        let priced = RankRequest {
            cost: Some(CostProfile {
                currency: "KRW".into(),
                per_synthetic_bp: 90.0,
                per_oligo_base: 300.0,
                per_oligo_fixed: 2000.0,
                per_pcr_reaction: 1500.0,
            }),
            ..Default::default()
        };
        let r = rank(vec![describe(&input("SDM", &sdm), &priced)], &priced);
        let cheapest = r.for_question("cheapest").unwrap();
        assert!(cheapest.proxy.is_none(), "with prices it is not a proxy");
        let cost = r.feasible[0].cost.as_ref().expect("a cost was computed");
        assert_eq!(cost.currency, "KRW");
        // 2 oligos: 80 nt total here, so the arithmetic is checkable.
        let m = &r.feasible[0].metrics;
        let expected = m.total_primer_nt as f64 * 300.0
            + m.primer_count as f64 * 2000.0
            + m.pcr_count as f64 * 1500.0
            + m.synthetic_bp as f64 * 90.0;
        assert!((cost.total - expected).abs() < 1e-6, "{cost:?}");
        assert_eq!(cost.breakdown.len(), 3, "the arithmetic must be shown");
    }

    /// Elapsed time is not computed, because the app knows neither the lab's
    /// schedule nor a vendor's lead time.
    #[test]
    fn the_fastest_answer_does_not_claim_a_duration() {
        let sdm = build_sdm(0x33, 1200);
        let req = RankRequest::default();
        let r = rank(vec![describe(&input("SDM", &sdm), &req)], &req);
        let fastest = r.for_question("fastest").unwrap();
        let proxy = fastest.proxy.as_ref().expect("the proxy must be declared");
        assert!(proxy.contains("Elapsed time is not computed"), "{proxy}");
        let all = format!("{:?}", fastest);
        for unit in ["hour", "day", "minute"] {
            assert!(!all.contains(unit), "a duration leaked in: {all}");
        }
    }

    /// PRD 10: specificity outranks the Tm grade, so grade A is not forced
    /// when it is the riskier molecule.
    #[test]
    fn a_clean_grade_b_beats_a_risky_grade_a() {
        let mut risky_a = build_sdm(0x41, 1200);
        let mut clean_b = build_sdm(0x42, 1200);
        for pair in &mut risky_a.gates.gate1.pairs {
            pair.tier = Tier::Preferred;
        }
        for pair in &mut clean_b.gates.gate1.pairs {
            pair.tier = Tier::Fallback;
        }
        // Give the grade-A strategy a competing product.
        risky_a.gates.gate2.products.push(reaction_sim_product());

        let req = RankRequest::default();
        let a = describe(&input("GRADE_A_RISKY", &risky_a), &req);
        let b = describe(&input("GRADE_B_CLEAN", &clean_b), &req);
        assert_eq!(a.tier, Tier::Preferred);
        assert_eq!(b.tier, Tier::Fallback);
        assert!(a.metrics.competing_products > b.metrics.competing_products);

        let r = rank(vec![a, b], &req);
        let pick = r.for_question("most likely to succeed").unwrap();
        assert_eq!(
            pick.candidate_id, "GRADE_B_CLEAN",
            "specificity must outrank the Tm grade: {:?}",
            pick
        );
        assert!(pick
            .because
            .iter()
            .any(|b| b.contains("Tm grade third")));
    }

    fn reaction_sim_product() -> reaction_sim::SimulatedProduct {
        reaction_sim::SimulatedProduct {
            label: "off-target band".into(),
            length_bp: 900,
            template_bp: 2400,
            intended: false,
            mismatches: 1,
            spans_origin: false,
        }
    }

    // ------------------------------------------------------------ modes ----

    /// Manual mode measures and recommends nothing: choosing is what it
    /// reserves to the researcher.
    #[test]
    fn manual_mode_measures_but_does_not_recommend() {
        let sdm = build_sdm(0x51, 1200);
        let infusion = build_infusion(1);
        let req = RankRequest {
            mode: Mode::Manual,
            ..Default::default()
        };
        let r = rank(
            vec![
                describe(&input("SDM", &sdm), &req),
                describe(&input("INFUSION", &infusion), &req),
            ],
            &req,
        );
        assert!(r.recommendations.is_empty());
        assert_eq!(r.feasible.len(), 2, "but both are still measured");
        assert!(!r.pareto_front.is_empty(), "and still ranked");
        assert!(r
            .notes
            .iter()
            .any(|n| n.contains("no recommendation is made")));
    }

    #[test]
    fn a_stated_objective_is_answered_alongside_the_three_questions() {
        let sdm = build_sdm(0x52, 1200);
        let infusion = build_infusion(2);
        let req = RankRequest {
            objective: Some(Objective::ShortPrimers),
            ..Default::default()
        };
        let r = rank(
            vec![
                describe(&input("SDM", &sdm), &req),
                describe(&input("INFUSION", &infusion), &req),
            ],
            &req,
        );
        assert_eq!(r.recommendations.len(), 4, "three questions plus the objective");
        let rec = r
            .for_question("the lab's objective: SHORT_PRIMERS")
            .expect("the objective must be answered");
        let picked = r.feasible.iter().find(|c| c.id == rec.candidate_id).unwrap();
        let shortest = r
            .feasible
            .iter()
            .map(|c| c.metrics.longest_primer_nt)
            .min()
            .unwrap();
        assert_eq!(picked.metrics.longest_primer_nt, shortest);
    }

    /// Asking for the cheapest by objective without prices must also declare
    /// the proxy, not just the "cheapest" question.
    #[test]
    fn the_cost_objective_declares_the_proxy_too() {
        let sdm = build_sdm(0x53, 1200);
        let req = RankRequest {
            objective: Some(Objective::ReagentCost),
            ..Default::default()
        };
        let r = rank(vec![describe(&input("SDM", &sdm), &req)], &req);
        let rec = r.for_question("the lab's objective: REAGENT_COST").unwrap();
        assert!(rec.proxy.is_some(), "{rec:?}");
    }

    // ------------------------------------------------- the explanations ----

    /// PRD 10 requires five things of each recommendation. They are derived
    /// from the plan, so they describe what was measured.
    #[test]
    fn every_candidate_explains_itself_in_the_five_required_ways() {
        let built = build_infusion(2);
        let c = describe(&input("INFUSION", &built), &RankRequest::default());

        // why it was chosen is on the Recommendation; the rest are here.
        assert!(!c.edits.is_empty(), "which coordinates change");
        assert!(
            c.edits.iter().any(|e| e.contains("junction 1 at product position")),
            "{:?}",
            c.edits
        );
        assert!(!c.primer_sites.is_empty(), "where the primers bind");
        assert!(
            c.primer_sites.iter().all(|s| s.contains("core binds")),
            "{:?}",
            c.primer_sites
        );
        assert!(
            c.primer_sites.iter().any(|s| s.contains("5' tail")),
            "an In-Fusion primer carries a homology tail: {:?}",
            c.primer_sites
        );
        assert!(c.product_summary.contains("circular"), "{}", c.product_summary);
        assert!(!c.build_and_qc.is_empty(), "what the build and QC are");
        assert!(
            c.build_and_qc.iter().any(|s| s.starts_with("Assembly:")),
            "{:?}",
            c.build_and_qc
        );
        assert!(
            c.build_and_qc.iter().any(|s| s.contains("sequencing:")),
            "{:?}",
            c.build_and_qc
        );
    }

    /// An unassessed axis must not read as a good score.
    #[test]
    fn an_unassessed_repeat_axis_says_so_rather_than_scoring_zero() {
        let built = build_sdm(0x61, 1200);
        let c = describe(&input("SDM", &built), &RankRequest::default());
        assert_eq!(c.metrics.repeat_misassembly_sites, 0);
        assert!(
            c.notes
                .iter()
                .any(|n| n.contains("because nothing looked, not because nothing is there")),
            "{:?}",
            c.notes
        );

        // With a report, the note is about what was found instead.
        let target = built.plan.product.clone().unwrap();
        let report = repeat_analysis::analyse(&target, &repeat_analysis::Params::default());
        let mut with = input("SDM", &built);
        with.product_repeats = Some(&report);
        let c = describe(&with, &RankRequest::default());
        assert!(
            !c.notes
                .iter()
                .any(|n| n.contains("because nothing looked")),
            "{:?}",
            c.notes
        );
    }

    /// With nothing feasible there is no recommendation, and the ranking says
    /// what would have to change rather than offering the least-bad option.
    #[test]
    fn nothing_feasible_means_no_recommendation() {
        let built = build_sdm(0x62, 1200);
        let req = RankRequest {
            pins: vec![Pin::Method("INVERSE_PCR".into())],
            ..Default::default()
        };
        let r = rank(vec![describe(&input("SDM", &built), &req)], &req);
        assert!(r.feasible.is_empty());
        assert!(r.recommendations.is_empty());
        assert!(r.pareto_front.is_empty());
        assert!(r
            .notes
            .iter()
            .any(|n| n.contains("nothing to recommend")));
    }

    /// An inverse PCR that does not close is excluded: it never makes the
    /// molecule, whatever its numbers look like.
    #[test]
    fn a_linear_only_strategy_cannot_be_recommended_for_a_circular_target() {
        let source = plasmid(0x63, 3000);
        let k = CloningParams::default();
        let plan =
            plan_inverse_pcr(&source, 1000, 1100, &Recircularization::None, true, &k).unwrap();
        assert_eq!(plan.status, PlanStatus::NoAssemblyRoute);
        let templates = vec![Some(source.clone())];
        let gates = run_all_gates(
            &plan,
            &templates,
            &templates,
            None,
            &[],
            Some(&source),
            &k.constraints,
        );
        let req = RankRequest::default();
        let c = describe(
            &CandidateInput {
                id: "INVERSE".into(),
                plan: &plan,
                gates: &gates,
                product_repeats: None,
                rounds: 1,
                synthetic_fragments: 0,
                synthetic_bp: 0,
                missing_sources: Vec::new(),
            },
            &req,
        );
        assert!(!c.is_feasible());
        assert!(c
            .exclusions
            .iter()
            .any(|e| e.to_string().contains("no assembly route")));
        let r = rank(vec![c], &req);
        assert!(r.recommendations.is_empty());
    }

    // ---------------------------------------------------- determinism ----

    /// A tie broken by name is reported as a tie.
    ///
    /// Determinism and honesty are not the same thing. Two strategies that
    /// score identically on "fastest" are separated here by their names so
    /// the answer is reproducible, and presenting that alphabetical coin-toss
    /// as a preference the measurement expressed would be the ranking
    /// claiming more than it found.
    #[test]
    fn a_tie_is_declared_rather_than_hidden_behind_the_name_tie_break() {
        let a = build_sdm(0x91, 1200);
        let b = build_sdm(0x91, 1200); // identical measurements
        let req = RankRequest::default();
        let r = rank(
            vec![
                describe(&input("ALPHA", &a), &req),
                describe(&input("ZEBRA", &b), &req),
            ],
            &req,
        );
        for rec in &r.recommendations {
            assert!(
                rec.is_tied(),
                "identical strategies must come out tied on {}: {rec:?}",
                rec.question
            );
            assert_eq!(rec.tied_with, vec!["ZEBRA".to_string()]);
        }
        let likely = r.for_question("most likely to succeed").unwrap();
        assert!(
            likely.because.iter().any(|x| x.contains("does not separate them")),
            "{:?}",
            likely.because
        );

        // And a genuine difference is not reported as a tie.
        let sdm = build_sdm(0x92, 1200);
        let infusion = build_infusion(2);
        let r = rank(
            vec![
                describe(&input("SDM", &sdm), &req),
                describe(&input("INFUSION", &infusion), &req),
            ],
            &req,
        );
        let cheapest = r.for_question("cheapest").unwrap();
        assert!(
            !cheapest.is_tied(),
            "these differ on oligo length, so the pick is real: {cheapest:?}"
        );
    }

    /// The ranking must be a function of its input. Ties are broken by id, so
    /// two identical strategies cannot swap places between runs.
    #[test]
    fn the_ranking_is_deterministic_and_ties_break_on_the_id() {
        let a = build_sdm(0x71, 1200);
        let b = build_sdm(0x71, 1200); // identical
        let req = RankRequest::default();
        let first = rank(
            vec![
                describe(&input("ZEBRA", &a), &req),
                describe(&input("ALPHA", &b), &req),
            ],
            &req,
        );
        // Identical metrics, so the alphabetically first id wins every question.
        for rec in &first.recommendations {
            assert_eq!(rec.candidate_id, "ALPHA", "{rec:?}");
        }
        // And the order of the input does not change the answer.
        let second = rank(
            vec![
                describe(&input("ALPHA", &b), &req),
                describe(&input("ZEBRA", &a), &req),
            ],
            &req,
        );
        assert_eq!(first, second);
    }

    #[test]
    fn the_ruleset_and_engine_versions_are_carried_through() {
        let built = build_sdm(0x72, 1200);
        let req = RankRequest {
            ruleset_version: "lab-rev2-v1.6".into(),
            engine_version: "0.1.0".into(),
            ..Default::default()
        };
        let r = rank(vec![describe(&input("SDM", &built), &req)], &req);
        assert_eq!(r.ruleset_version, "lab-rev2-v1.6");
        assert_eq!(r.engine_version, "0.1.0");
    }

    /// The tradeoff list is what lets a reader argue with the pick.
    #[test]
    fn a_recommendation_lists_what_it_gives_up() {
        let sdm = build_sdm(0x81, 1200);
        let infusion = build_infusion(2);
        let req = RankRequest::default();
        let r = rank(
            vec![
                describe(&input("SDM", &sdm), &req),
                describe(&input("INFUSION", &infusion), &req),
            ],
            &req,
        );
        let fastest = r.for_question("fastest").unwrap();
        assert!(
            !fastest.tradeoffs.is_empty(),
            "SDM wins on steps but loses the long-PCR axis, so there is a tradeoff \
             to state: {fastest:?}"
        );
        // Each tradeoff names an axis and who does better.
        for t in &fastest.tradeoffs {
            assert!(
                AXIS_NAMES.iter().any(|a| t.starts_with(a)),
                "tradeoff should name an axis: {t}"
            );
        }
    }
}
