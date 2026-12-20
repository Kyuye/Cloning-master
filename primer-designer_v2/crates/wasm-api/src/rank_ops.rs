//! `rank_strategies`: measuring several strategies against each other.
//!
//! Each strategy in the request is rebuilt and re-gated here, exactly as
//! `design_cloning` would, and the metrics are derived from that. The page
//! cannot send in a score: it sends in designs, and the engine measures them.
//!
//! The response keeps `feasible` and `excluded` apart, carries the Pareto
//! front, and answers the three questions PRD 10 asks in parallel. A
//! recommendation is an ordering of what the gates already passed; nothing
//! here can turn a block into a pass.

use dna_core::Dna;
use jsonio::{arr, b, n, num_usize, s, Value};
use pipeline::{run_all_gates, Combined};
use primer_design::Tier;
use repeat_analysis::RepeatReport;
use strategy::{
    describe, rank, Candidate, CandidateInput, CostProfile, Mode, Objective, Pin, RankRequest,
    AXIS_NAMES,
};

use crate::{fail, ok, round2, ENGINE_VERSION, RULESET_VERSION};

fn mode_of(request: &Value) -> Mode {
    match request.str_or("mode", "auto").to_ascii_uppercase().as_str() {
        "MANUAL" => Mode::Manual,
        "MIXED" => Mode::Mixed,
        _ => Mode::Auto,
    }
}

fn objective_of(request: &Value) -> Option<Objective> {
    match request.get("objective").and_then(|v| v.as_str()) {
        None | Some("") => None,
        Some(name) => match name.to_ascii_uppercase().as_str() {
            "SPECIFICITY" => Some(Objective::Specificity),
            "REAGENT_COST" => Some(Objective::ReagentCost),
            "SHORT_PRIMERS" => Some(Objective::ShortPrimers),
            "REPEAT_STABILITY" => Some(Objective::RepeatStability),
            "FEWEST_STEPS" => Some(Objective::FewestSteps),
            "FASTEST" => Some(Objective::Fastest),
            _ => None,
        },
    }
}

fn tier_of(name: &str) -> Option<Tier> {
    match name.to_ascii_uppercase().as_str() {
        "A" | "A_PREFERRED" | "PREFERRED" => Some(Tier::Preferred),
        "B" | "B_FALLBACK" | "FALLBACK" => Some(Tier::Fallback),
        "C" | "C_CONDITIONAL" | "CONDITIONAL" => Some(Tier::Conditional),
        _ => None,
    }
}

/// Reads the pins. An unrecognised pin is an error rather than a pin that is
/// silently not applied: a researcher who fixed something and was not told it
/// was ignored would be worse off than one who got a refusal.
fn pins_of(request: &Value) -> Result<Vec<Pin>, Value> {
    let Some(items) = request.get("pins").and_then(|v| v.as_array()) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for p in items {
        let kind = p.str_or("kind", "").to_ascii_uppercase();
        let pin = match kind.as_str() {
            "PRIMER_SEQUENCE" => Pin::PrimerSequence(p.str_or("value", "")),
            "PRIMER_ID" => Pin::PrimerId(p.str_or("value", "")),
            "JUNCTION_AT" => {
                // 1-based in, like every coordinate at this boundary.
                let at = p.usize_or("value", 0);
                if at == 0 {
                    return Err(fail(
                        "BAD_PIN",
                        "a pinned junction position is 1-based, so 0 is not one",
                    ));
                }
                Pin::JunctionAt(at - 1)
            }
            "METHOD" => Pin::Method(p.str_or("value", "")),
            "MAX_ROUNDS" => Pin::MaxRounds(p.usize_or("value", 1).max(1)),
            "MAX_TIER" => match tier_of(&p.str_or("value", "")) {
                Some(t) => Pin::MaxTier(t),
                None => {
                    return Err(fail(
                        "BAD_PIN",
                        "a pinned Tm grade must be A, B or C; D is not order-ready \
                         at all, so pinning it would pin a refusal",
                    ))
                }
            },
            other => {
                return Err(fail(
                    "BAD_PIN",
                    format!(
                        "'{other}' is not a kind of pin. A pin that cannot be \
                         applied is refused rather than ignored."
                    ),
                ))
            }
        };
        out.push(pin);
    }
    Ok(out)
}

fn cost_of(request: &Value) -> Option<CostProfile> {
    let p = request.get("cost_profile")?;
    // A profile with no currency is not a profile: a bare number is not money.
    let currency = p.str_or("currency", "");
    if currency.trim().is_empty() {
        return None;
    }
    Some(CostProfile {
        currency,
        per_synthetic_bp: p.f64_or("per_synthetic_bp", 0.0),
        per_oligo_base: p.f64_or("per_oligo_base", 0.0),
        per_oligo_fixed: p.f64_or("per_oligo_fixed", 0.0),
        per_pcr_reaction: p.f64_or("per_pcr_reaction", 0.0),
    })
}

/// One strategy, rebuilt and re-gated. Owns its molecules so the borrows in
/// `CandidateInput` have somewhere to point.
struct Built {
    id: String,
    plan: cloning::Plan,
    gates: Combined,
    repeats: Option<RepeatReport>,
    rounds: usize,
    synthetic_fragments: usize,
    synthetic_bp: usize,
    missing_sources: Vec<String>,
}

fn build_one(spec: &Value, index: usize) -> Result<Built, Value> {
    let (plan, by_pair, by_fragment, target, template, k) =
        crate::cloning_ops::rebuild_plan(spec)?;
    let gates = run_all_gates(
        &plan,
        &by_pair,
        &by_fragment,
        target.as_ref(),
        &[],
        Some(&template),
        &k.constraints,
    );
    // The repeat map of the molecule the strategy would produce, computed here
    // rather than accepted from the page.
    let repeats = plan
        .product
        .as_ref()
        .or(target.as_ref())
        .map(|p: &Dna| repeat_analysis::analyse(p, &repeat_analysis::Params::default()));

    Ok(Built {
        id: spec.str_or("id", &format!("S{}", index + 1)),
        plan,
        gates,
        repeats,
        rounds: spec.usize_or("rounds", 1).max(1),
        synthetic_fragments: spec.usize_or("synthetic_fragments", 0),
        synthetic_bp: spec.usize_or("synthetic_bp", 0),
        missing_sources: spec
            .get("missing_sources")
            .and_then(|v| v.as_array())
            .map(|v| v.iter().filter_map(|x| x.as_str().map(String::from)).collect())
            .unwrap_or_default(),
    })
}

fn metrics_json(m: &strategy::Metrics) -> Value {
    let mut v = Value::obj();
    v.set("pcr_count", num_usize(m.pcr_count))
        .set("fragment_count", num_usize(m.fragment_count))
        .set("junction_count", num_usize(m.junction_count))
        .set("longest_amplicon_bp", num_usize(m.longest_amplicon_bp))
        .set("synthetic_fragments", num_usize(m.synthetic_fragments))
        .set("synthetic_bp", num_usize(m.synthetic_bp))
        .set("primer_count", num_usize(m.primer_count))
        .set("total_primer_nt", num_usize(m.total_primer_nt))
        .set("longest_primer_nt", num_usize(m.longest_primer_nt))
        .set("competing_products", num_usize(m.competing_products))
        .set("repeat_misassembly_sites", num_usize(m.repeat_misassembly_sites))
        .set("sequencing_regions", num_usize(m.sequencing_regions))
        .set("rounds", num_usize(m.rounds))
        .set("hands_on_steps", num_usize(m.hands_on_steps))
        .set("tier_penalty", num_usize(m.tier_penalty))
        .set(
            "axes",
            arr(m.axes().iter().map(|x| num_usize(*x)).collect()),
        );
    v
}

fn candidate_json(c: &Candidate) -> Value {
    let mut v = Value::obj();
    v.set("id", s(c.id.clone()))
        .set("method", s(c.method.clone()))
        .set("tier", s(c.tier.as_str()))
        .set("feasible", b(c.is_feasible()))
        .set("metrics", metrics_json(&c.metrics))
        .set(
            "exclusions",
            arr(c.exclusions.iter().map(|e| s(e.to_string())).collect()),
        )
        .set("edits", arr(c.edits.iter().map(|x| s(x.clone())).collect()))
        .set(
            "primer_sites",
            arr(c.primer_sites.iter().map(|x| s(x.clone())).collect()),
        )
        .set("product_summary", s(c.product_summary.clone()))
        .set(
            "build_and_qc",
            arr(c.build_and_qc.iter().map(|x| s(x.clone())).collect()),
        )
        .set("notes", arr(c.notes.iter().map(|x| s(x.clone())).collect()));
    match &c.cost {
        Some(cost) => {
            let mut o = Value::obj();
            o.set("currency", s(cost.currency.clone()))
                .set("total", n(round2(cost.total)))
                .set(
                    "breakdown",
                    arr(cost
                        .breakdown
                        .iter()
                        .map(|(what, amount)| {
                            let mut x = Value::obj();
                            x.set("what", s(what.clone()))
                                .set("amount", n(round2(*amount)));
                            x
                        })
                        .collect()),
                );
            v.set("cost", o);
        }
        None => {
            v.set("cost", Value::Null);
        }
    }
    v
}

/// Rebuilds, re-gates and ranks the strategies in the request.
///
/// Shared with the workbook export, so the comparison written into sheet 12 is
/// the same computation the Design panel showed rather than a second one that
/// could disagree with it.
pub fn compute(request: &Value) -> Result<strategy::Ranking, Value> {
    let Some(specs) = request.get("strategies").and_then(|v| v.as_array()) else {
        return Err(fail(
            "MISSING_STRATEGIES",
            "'strategies' must be an array of designs to compare",
        ));
    };
    if specs.is_empty() {
        return Err(fail("MISSING_STRATEGIES", "there is nothing to rank"));
    }
    if specs.len() > 12 {
        return Err(fail(
            "TOO_MANY_STRATEGIES",
            "at most 12 strategies can be compared in one call",
        ));
    }

    let pins = pins_of(request)?;
    let rank_request = RankRequest {
        mode: mode_of(request),
        objective: objective_of(request),
        pins,
        cost: cost_of(request),
        ruleset_version: RULESET_VERSION.into(),
        engine_version: ENGINE_VERSION.into(),
    };

    let mut built = Vec::new();
    for (i, spec) in specs.iter().enumerate() {
        built.push(build_one(spec, i)?);
    }
    // Duplicate ids would make the answer ambiguous: two candidates could win
    // the same question and a reader could not tell which.
    for (i, a) in built.iter().enumerate() {
        if built.iter().take(i).any(|b| b.id == a.id) {
            return Err(fail(
                "DUPLICATE_STRATEGY_ID",
                format!("two strategies are both called '{}'", a.id),
            ));
        }
    }

    let candidates: Vec<Candidate> = built
        .iter()
        .map(|x| {
            describe(
                &CandidateInput {
                    id: x.id.clone(),
                    plan: &x.plan,
                    gates: &x.gates,
                    product_repeats: x.repeats.as_ref(),
                    rounds: x.rounds,
                    synthetic_fragments: x.synthetic_fragments,
                    synthetic_bp: x.synthetic_bp,
                    missing_sources: x.missing_sources.clone(),
                },
                &rank_request,
            )
        })
        .collect();

    Ok(rank(candidates, &rank_request))
}

pub fn op_rank_strategies(request: &Value) -> Value {
    let ranking = match compute(request) {
        Ok(r) => r,
        Err(e) => return e,
    };
    ok(ranking_json(&ranking))
}

fn ranking_json(ranking: &strategy::Ranking) -> Value {
    let mut v = Value::obj();
    v.set("mode", s(match ranking.mode {
        Mode::Auto => "AUTO",
        Mode::Manual => "MANUAL",
        Mode::Mixed => "MIXED",
    }))
    .set(
        "objective",
        ranking.objective.map(|o| s(o.as_str())).unwrap_or(Value::Null),
    )
    .set(
        "axis_names",
        arr(AXIS_NAMES.iter().map(|a| s(*a)).collect()),
    )
    .set(
        "feasible",
        arr(ranking.feasible.iter().map(candidate_json).collect()),
    )
    .set(
        "excluded",
        arr(ranking.excluded.iter().map(candidate_json).collect()),
    )
    .set(
        "pareto_front",
        arr(ranking.pareto_front.iter().map(|x| s(x.clone())).collect()),
    )
    .set(
        "recommendations",
        arr(ranking
            .recommendations
            .iter()
            .map(|r| {
                let mut o = Value::obj();
                o.set("question", s(r.question.clone()))
                    .set("candidate_id", s(r.candidate_id.clone()))
                    .set("because", arr(r.because.iter().map(|x| s(x.clone())).collect()))
                    .set(
                        "tradeoffs",
                        arr(r.tradeoffs.iter().map(|x| s(x.clone())).collect()),
                    )
                    .set("proxy", r.proxy.clone().map(s).unwrap_or(Value::Null))
                    .set("tied", b(r.is_tied()))
                    .set(
                        "tied_with",
                        arr(r.tied_with.iter().map(|x| s(x.clone())).collect()),
                    );
                o
            })
            .collect()),
    )
    .set("notes", arr(ranking.notes.iter().map(|x| s(x.clone())).collect()))
    .set("ruleset_version", s(ranking.ruleset_version.clone()))
    .set("engine_version", s(ranking.engine_version.clone()));
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call;
    use jsonio::parse;

    fn rng_dna(seed: u64, n: usize) -> String {
        let mut st = seed;
        (0..n)
            .map(|_| {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                "ACGT".as_bytes()[(st % 4) as usize] as char
            })
            .collect()
    }

    fn call_ok(req: &str) -> Value {
        let text = call(req);
        let v = parse(&text).expect("valid JSON");
        assert!(v.bool_or("ok", false), "request failed: {text}");
        v
    }

    /// Two strategies for the same edit: SDM, and In-Fusion with one insert.
    fn two_strategies(extra: &str) -> String {
        let t = rng_dna(0xA1, 2400);
        let donor = rng_dna(0xB2, 1200);
        format!(
            r#"{{"op":"rank_strategies"{extra},"strategies":[
                {{"id":"SDM","method":"SDM","template":"{t}","topology":"circular",
                  "edits":[{{"start":1201,"length":3,"replacement":"TTT"}}]}},
                {{"id":"INFUSION","method":"INFUSION","template":"{t}","topology":"circular",
                  "linearization":"restriction","enzyme":"EcoRI","cut_at":1000,
                  "inserts":[{{"source":"{donor}","source_topology":"linear",
                               "source_id":"donor","start":201,"end":800,
                               "orientation":"plus"}}]}}
            ]}}"#
        )
    }

    #[test]
    fn two_strategies_are_measured_and_the_three_questions_answered() {
        let v = call_ok(&two_strategies(""));
        assert_eq!(v.str_or("mode", ""), "AUTO");
        let feasible = v.get("feasible").unwrap().as_array().unwrap();
        let excluded = v.get("excluded").unwrap().as_array().unwrap();
        assert!(
            !feasible.is_empty(),
            "at least one strategy should be feasible; excluded: {}",
            v.to_json()
        );

        // Every candidate explains itself.
        for c in feasible {
            assert!(!c.get("edits").unwrap().as_array().unwrap().is_empty());
            assert!(!c.get("primer_sites").unwrap().as_array().unwrap().is_empty());
            assert!(!c.str_or("product_summary", "").is_empty());
            assert!(!c.get("build_and_qc").unwrap().as_array().unwrap().is_empty());
            assert_eq!(c.get("metrics").unwrap().get("axes").unwrap().as_array().unwrap().len(), 8);
        }
        // Nothing excluded may be recommended.
        let excluded_ids: Vec<String> = excluded.iter().map(|c| c.str_or("id", "")).collect();
        let recs = v.get("recommendations").unwrap().as_array().unwrap();
        assert!(!recs.is_empty());
        for r in recs {
            let id = r.str_or("candidate_id", "");
            assert!(!excluded_ids.contains(&id), "{id} was excluded");
            assert!(!r.get("because").unwrap().as_array().unwrap().is_empty());
        }
        let questions: Vec<String> = recs.iter().map(|r| r.str_or("question", "")).collect();
        for q in ["most likely to succeed", "cheapest", "fastest"] {
            assert!(questions.contains(&q.to_string()), "{q} missing: {questions:?}");
        }
        assert_eq!(v.str_or("ruleset_version", ""), RULESET_VERSION);
    }

    /// Without prices the cheapest answer must declare its proxy.
    #[test]
    fn cost_is_only_money_when_prices_are_supplied() {
        let bare = call_ok(&two_strategies(""));
        let cheapest = bare
            .get("recommendations")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r.str_or("question", "") == "cheapest")
            .unwrap()
            .clone();
        let proxy = cheapest.str_or("proxy", "");
        assert!(proxy.contains("not by money"), "{proxy}");
        for c in bare.get("feasible").unwrap().as_array().unwrap() {
            assert!(c.get("cost").unwrap().as_str().is_none(), "no cost without prices");
        }

        let priced = call_ok(&two_strategies(
            r#","cost_profile":{"currency":"KRW","per_synthetic_bp":90,
                 "per_oligo_base":300,"per_oligo_fixed":2000,"per_pcr_reaction":1500}"#,
        ));
        let first = &priced.get("feasible").unwrap().as_array().unwrap()[0];
        let cost = first.get("cost").unwrap();
        assert_eq!(cost.str_or("currency", ""), "KRW");
        assert!(cost.f64_or("total", 0.0) > 0.0);
        assert_eq!(cost.get("breakdown").unwrap().as_array().unwrap().len(), 3);
    }

    /// A pin the engine cannot apply is refused, never silently dropped.
    #[test]
    fn an_unknown_pin_is_refused_rather_than_ignored() {
        let req = two_strategies(r#","pins":[{"kind":"PRIMER_COLOUR","value":"blue"}]"#);
        let v = parse(&call(&req)).unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "BAD_PIN");
        assert!(v.str_or("detail", "").contains("refused rather than ignored"));

        // Grade D cannot be pinned: it is not order-ready at all.
        let req = two_strategies(r#","pins":[{"kind":"MAX_TIER","value":"D"}]"#);
        let v = parse(&call(&req)).unwrap();
        assert_eq!(v.str_or("error", ""), "BAD_PIN");
        assert!(v.str_or("detail", "").contains("pin a refusal"));
    }

    /// A pinned method excludes everything else, with the reason given.
    #[test]
    fn a_pinned_method_excludes_the_others_and_says_why() {
        let v = call_ok(&two_strategies(
            r#","pins":[{"kind":"METHOD","value":"SDM"}]"#,
        ));
        let excluded = v.get("excluded").unwrap().as_array().unwrap();
        let infusion = excluded
            .iter()
            .find(|c| c.str_or("id", "") == "INFUSION")
            .unwrap_or_else(|| panic!("In-Fusion should be excluded: {}", v.to_json()));
        let reasons: Vec<String> = infusion
            .get("exclusions")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert!(
            reasons.iter().any(|r| r.contains("the fixed method SDM")),
            "{reasons:?}"
        );
        for r in v.get("recommendations").unwrap().as_array().unwrap() {
            assert_eq!(r.str_or("candidate_id", ""), "SDM");
        }
    }

    #[test]
    fn manual_mode_measures_and_recommends_nothing() {
        let v = call_ok(&two_strategies(r#","mode":"manual""#));
        assert_eq!(v.str_or("mode", ""), "MANUAL");
        assert!(v.get("recommendations").unwrap().as_array().unwrap().is_empty());
        assert!(!v.get("feasible").unwrap().as_array().unwrap().is_empty());
        let notes: Vec<String> = v
            .get("notes")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert!(notes.iter().any(|x| x.contains("no recommendation is made")));
    }

    #[test]
    fn a_stated_objective_is_answered_as_well() {
        let v = call_ok(&two_strategies(r#","objective":"short_primers""#));
        assert_eq!(v.str_or("objective", ""), "SHORT_PRIMERS");
        let questions: Vec<String> = v
            .get("recommendations")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .map(|r| r.str_or("question", ""))
            .collect();
        assert!(
            questions.iter().any(|q| q.contains("SHORT_PRIMERS")),
            "{questions:?}"
        );
    }

    #[test]
    fn duplicate_ids_and_an_empty_list_are_refused() {
        let t = rng_dna(0xC1, 2000);
        let dup = format!(
            r#"{{"op":"rank_strategies","strategies":[
                {{"id":"X","method":"SDM","template":"{t}","topology":"circular",
                  "edits":[{{"start":1001,"length":3,"replacement":"TTT"}}]}},
                {{"id":"X","method":"SDM","template":"{t}","topology":"circular",
                  "edits":[{{"start":1201,"length":3,"replacement":"TTT"}}]}}]}}"#
        );
        let v = parse(&call(&dup)).unwrap();
        assert_eq!(v.str_or("error", ""), "DUPLICATE_STRATEGY_ID");

        let v = parse(&call(r#"{"op":"rank_strategies","strategies":[]}"#)).unwrap();
        assert_eq!(v.str_or("error", ""), "MISSING_STRATEGIES");

        let v = parse(&call(r#"{"op":"rank_strategies"}"#)).unwrap();
        assert_eq!(v.str_or("error", ""), "MISSING_STRATEGIES");
    }

    /// The response must not contain a verdict word that ranking could be
    /// mistaken for producing.
    #[test]
    fn ranking_never_reports_a_gate_verdict_of_its_own() {
        let text = call(&two_strategies(""));
        assert!(!text.contains("PASS_3X"), "{text}");
        assert!(text.contains("never upgrades a verdict"));
    }

    /// A repeat-rich product raises the misassembly axis, and the axis is
    /// computed by the engine rather than sent in.
    #[test]
    fn the_repeat_axis_is_computed_from_the_product() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let t = format!(
            "{}{}{}",
            rng_dna(0xD1, 600),
            motif.repeat(9),
            rng_dna(0xD2, 1600)
        );
        let req = format!(
            r#"{{"op":"rank_strategies","strategies":[
                {{"id":"SDM","method":"SDM","template":"{t}","topology":"circular",
                  "edits":[{{"start":1501,"length":3,"replacement":"TTT"}}]}}]}}"#
        );
        let v = call_ok(&req);
        let all = v.get("feasible").unwrap().as_array().unwrap();
        assert!(!all.is_empty(), "{}", v.to_json());
        // The axis exists and was assessed, so no "nothing looked" note.
        let notes: Vec<String> = all[0]
            .get("notes")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert!(
            !notes.iter().any(|x| x.contains("because nothing looked")),
            "the engine computes the repeat map itself: {notes:?}"
        );
    }
}
