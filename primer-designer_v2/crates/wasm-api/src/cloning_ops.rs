//! The `design_cloning` operation: pick a method, build the plan, run all
//! three gates, and report each verdict separately.
//!
//! The three verdicts are never merged into one number. A caller has to be
//! able to see *which* gate objected and why, because the remedies are
//! different: Gate 1 means redesign the oligos, Gate 2 means the reaction
//! would misbehave, Gate 3 means the construct would be the wrong molecule.

use cloning::{
    apply_edits, plan_infusion, plan_inverse_pcr, plan_sdm, unsupported_method_plan,
    CloningParams, Edit, InsertSpec, Method, Plan, PlanStatus, Recircularization,
    VectorPreparation,
};
use dna_core::{Dna, Nuc, Strand, Topology};
use jsonio::{arr, b, num_usize, s, Value};
use pipeline::{run_all_gates, Combined};

use crate::{fail, ok, round2, ENGINE_VERSION, RULESET_VERSION};

fn parse_dna(text: &str, topology: Topology) -> Result<Dna, Value> {
    Dna::parse(text, topology).map_err(|e| fail("BAD_SEQUENCE", e.to_string()))
}

fn topology_of(v: &Value, key: &str) -> Topology {
    if v.str_or(key, "circular") == "linear" {
        Topology::Linear
    } else {
        Topology::Circular
    }
}

fn bases_of(text: &str) -> Result<Vec<Nuc>, Value> {
    if text.is_empty() {
        return Ok(Vec::new());
    }
    Ok(parse_dna(text, Topology::Linear)?.bases().to_vec())
}

/// Reads the edit list for SDM, converting 1-based inclusive UI coordinates to
/// the internal 0-based half-open form.
fn edits_of(request: &Value) -> Result<Vec<Edit>, Value> {
    let Some(items) = request.get("edits").and_then(|v| v.as_array()) else {
        return Err(fail("MISSING_EDITS", "no edits were given for an SDM design"));
    };
    let mut out = Vec::new();
    for e in items {
        // `start` is the first base changed; `end` the last. An insertion sets
        // end = start - 1, which the UI expresses as length 0.
        let start_1 = e.usize_or("start", 0);
        if start_1 == 0 {
            return Err(fail("BAD_EDIT", "edit coordinates are 1-based"));
        }
        let length = e.usize_or("length", 0);
        let replacement = bases_of(&e.str_or("replacement", ""))?;
        if length == 0 && replacement.is_empty() {
            return Err(fail("BAD_EDIT", "an edit must change something"));
        }
        out.push(Edit {
            start: start_1 - 1,
            end: start_1 - 1 + length,
            replacement,
        });
    }
    if out.is_empty() {
        return Err(fail("MISSING_EDITS", "the edit list is empty"));
    }
    Ok(out)
}

fn inserts_of(request: &Value) -> Result<Vec<InsertSpec>, Value> {
    let Some(items) = request.get("inserts").and_then(|v| v.as_array()) else {
        return Err(fail("MISSING_INSERTS", "no inserts were given for In-Fusion"));
    };
    let mut out = Vec::new();
    for (i, it) in items.iter().enumerate() {
        let source = parse_dna(&it.str_or("source", ""), topology_of(it, "source_topology"))?;
        let start_1 = it.usize_or("start", 1).max(1);
        let end_1 = it.usize_or("end", source.len());
        if end_1 < start_1 || end_1 > source.len() {
            return Err(fail(
                "BAD_INSERT",
                format!("insert {} has an interval outside its donor", i + 1),
            ));
        }
        out.push(InsertSpec {
            source_id: it.str_or("source_id", &format!("donor_{}", i + 1)),
            source,
            start: start_1 - 1,
            end: end_1,
            orientation: if it.str_or("orientation", "plus") == "minus" {
                Strand::Minus
            } else {
                Strand::Plus
            },
        });
    }
    Ok(out)
}

/// Builds the plan and the per-gate template lists for the chosen method.
#[allow(clippy::type_complexity)]
fn build_plan(
    request: &Value,
    template: &Dna,
    k: &CloningParams,
) -> Result<(Plan, Vec<Option<Dna>>, Vec<Option<Dna>>, Option<Dna>), Value> {
    let raw = request.str_or("method", "");
    if Method::is_retired(&raw) {
        // A retired route stops here and asks the user to choose again. It is
        // never rewritten into one of the supported methods.
        return Ok((unsupported_method_plan(&raw), Vec::new(), Vec::new(), None));
    }
    let Some(method) = Method::parse(&raw) else {
        return Err(fail(
            "UNKNOWN_METHOD",
            format!("'{raw}' is not one of SDM, INFUSION or INVERSE_PCR"),
        ));
    };

    match method {
        Method::Sdm => {
            let edits = edits_of(request)?;
            let target =
                apply_edits(template, &edits).map_err(|e| fail("BAD_EDIT", e.to_string()))?;
            let plan = plan_sdm(template, &edits, k)
                .map_err(|e| fail("PLAN_FAILED", e.to_string()))?;
            let t = vec![Some(template.clone())];
            Ok((plan, t.clone(), t, Some(target)))
        }
        Method::InFusion => {
            let inserts = inserts_of(request)?;
            let prep = match request.str_or("vector_linearization", "RE_DIGEST").as_str() {
                "INVERSE_PCR" => VectorPreparation::InversePcr {
                    removed_start: request.usize_or("removed_start", 1).max(1) - 1,
                    removed_end: request.usize_or("removed_end", 1),
                },
                _ => VectorPreparation::RestrictionDigest {
                    enzyme: request.str_or("enzyme", "unspecified enzyme"),
                    cut_at: request.usize_or("cut_at", 1).max(1) - 1,
                },
            };
            let plan = plan_infusion(template, &prep, &inserts, k)
                .map_err(|e| fail("PLAN_FAILED", e.to_string()))?;
            let by_pair: Vec<Option<Dna>> =
                inserts.iter().map(|i| Some(i.source.clone())).collect();
            let mut by_fragment = vec![None];
            by_fragment.extend(by_pair.clone());
            let target = plan.product.clone();
            Ok((plan, by_pair, by_fragment, target))
        }
        Method::InversePcr => {
            let removed_start = request.usize_or("removed_start", 1).max(1) - 1;
            let removed_end = request.usize_or("removed_end", 1);
            let want_circular = request.bool_or("want_circular_product", true);
            let route = match request.get("recircularization").map(|r| r.str_or("kind", "")) {
                Some(kind) if kind == "IN_FUSION_OVERLAP" => Recircularization::InFusionOverlap {
                    bp: request
                        .get("recircularization")
                        .map(|r| r.usize_or("bp", 20))
                        .unwrap_or(20),
                },
                _ => Recircularization::None,
            };
            let plan = plan_inverse_pcr(
                template,
                removed_start,
                removed_end,
                &route,
                want_circular,
                k,
            )
            .map_err(|e| fail("PLAN_FAILED", e.to_string()))?;
            let t = vec![Some(template.clone())];
            let target = plan.product.clone();
            Ok((plan, t.clone(), t, target))
        }
    }
}

/// Rebuilds the plan and its gate templates from a request.
///
/// Shared with `freeze_ops` so freezing re-derives the design from the same
/// inputs rather than trusting a plan assembled in the page.
#[allow(clippy::type_complexity)]
pub fn rebuild_plan(
    request: &Value,
) -> Result<(Plan, Vec<Option<Dna>>, Vec<Option<Dna>>, Option<Dna>, Dna, CloningParams), Value> {
    let topology = topology_of(request, "topology");
    let template = parse_dna(&request.str_or("template", ""), topology)?;
    let k = CloningParams {
        sdm_overlap_bp: request.usize_or("sdm_overlap_bp", 15).clamp(10, 60),
        infusion_overlap_bp: request.usize_or("infusion_overlap_bp", 15).clamp(10, 60),
        constraints: crate::constraints_of(request),
    };
    let (plan, by_pair, by_fragment, target) = build_plan(request, &template, &k)?;
    Ok((plan, by_pair, by_fragment, target, template, k))
}

pub fn op_design_cloning(request: &Value) -> Value {
    let topology = topology_of(request, "topology");
    let template = match parse_dna(&request.str_or("template", ""), topology) {
        Ok(t) => t,
        Err(e) => return e,
    };
    let k = CloningParams {
        sdm_overlap_bp: request.usize_or("sdm_overlap_bp", 15).clamp(10, 60),
        infusion_overlap_bp: request.usize_or("infusion_overlap_bp", 15).clamp(10, 60),
        constraints: crate::constraints_of(request),
    };

    let (plan, by_pair, by_fragment, target) = match build_plan(request, &template, &k) {
        Ok(v) => v,
        Err(e) => return e,
    };

    let combined = run_all_gates(
        &plan,
        &by_pair,
        &by_fragment,
        target.as_ref(),
        &[],
        Some(&template),
        &k.constraints,
    );

    let mut v = Value::obj();
    v.set("engine_version", s(ENGINE_VERSION))
        .set("ruleset_version", s(RULESET_VERSION))
        .set("method", s(plan.method.as_str()))
        .set("plan_status", s(plan_status_name(&plan.status)))
        .set("status", s(combined.status))
        .set("order_ready", b(combined.order_ready()))
        .set(
            "failures",
            arr(combined.failures().into_iter().map(s).collect()),
        )
        .set("plan", plan_json(&plan))
        .set("gates", gates_json(&combined));
    ok(v)
}

fn plan_status_name(status: &PlanStatus) -> &'static str {
    match status {
        PlanStatus::Complete => "COMPLETE",
        PlanStatus::LinearProductOnly => "LINEAR_PRODUCT_ONLY",
        PlanStatus::NoAssemblyRoute => "NO_ASSEMBLY_ROUTE",
        PlanStatus::UnsupportedMethod => "UNSUPPORTED_METHOD",
    }
}

fn plan_json(plan: &Plan) -> Value {
    let mut v = Value::obj();
    v.set("fragment_count", num_usize(plan.fragment_count()))
        .set("junction_count", num_usize(plan.junction_count()))
        .set(
            "product_bp",
            plan.product
                .as_ref()
                .map(|p| num_usize(p.len()))
                .unwrap_or(Value::Null),
        )
        .set(
            "product_topology",
            plan.product
                .as_ref()
                .map(|p| s(if p.is_circular() { "circular" } else { "linear" }))
                .unwrap_or(Value::Null),
        )
        .set(
            "fragments",
            arr(plan
                .fragments
                .iter()
                .map(|f| {
                    let mut o = Value::obj();
                    o.set("id", s(f.id.clone()))
                        .set("source_id", s(f.source_id.clone()))
                        .set("body_bp", num_usize(f.body_len()))
                        .set("amplified_bp", num_usize(f.amplified.len()));
                    o
                })
                .collect()),
        )
        .set(
            "junctions",
            arr(plan
                .junctions
                .iter()
                .map(|j| {
                    let mut o = Value::obj();
                    o.set("upstream", s(plan.fragments[j.upstream].id.clone()))
                        .set("downstream", s(plan.fragments[j.downstream].id.clone()))
                        .set("overlap_bp", num_usize(j.overlap_bp()));
                    o
                })
                .collect()),
        )
        .set(
            "primers",
            arr(plan
                .primers
                .iter()
                .map(|p| {
                    let mut o = Value::obj();
                    o.set("id", s(p.id.clone()))
                        .set("role", s(p.role.clone()))
                        .set("sequence_5to3", s(p.primer.sequence()))
                        .set("length", num_usize(p.primer.len()))
                        .set("core_5to3", s(p.primer.core_sequence()))
                        .set("tail_5to3", s(p.primer.tail_sequence()))
                        // The tier-deciding number is the core's Tm, never the
                        // whole oligo's.
                        .set("tm_core", jsonio::n(round2(p.primer.tm_core)))
                        .set("gc_percent", jsonio::n(round2(p.primer.gc_core * 100.0)));
                    o
                })
                .collect()),
        )
        .set("notes", arr(plan.notes.iter().map(|n| s(n.clone())).collect()));
    v
}

fn gates_json(c: &Combined) -> Value {
    let mut g1 = Value::obj();
    g1.set("passed", b(c.gate1.passed))
        .set("pairs_checked", num_usize(c.gate1.pairs.len()))
        .set("hard_failures", num_usize(c.gate1.hard_failures()))
        .set(
            "findings",
            arr(c
                .gate1
                .pairs
                .iter()
                .flat_map(|p| p.findings.iter())
                .map(|f| {
                    let mut o = Value::obj();
                    o.set(
                        "severity",
                        s(if f.severity == primer_design::Severity::Hard {
                            "hard"
                        } else {
                            "soft"
                        }),
                    )
                    .set("code", s(f.code))
                    .set("detail", s(f.detail.clone()));
                    o
                })
                .collect()),
        );

    let mut g2 = Value::obj();
    g2.set("assessment", s(c.gate2.assessment.as_str()))
        .set("passed", b(c.gate2.assessment.is_pass()))
        .set("product_count", num_usize(c.gate2.products.len()))
        .set("competing_count", num_usize(c.gate2.competing().count()))
        .set(
            "products",
            arr(c
                .gate2
                .products
                .iter()
                .map(|p| {
                    let mut o = Value::obj();
                    o.set("bp", num_usize(p.length_bp))
                        .set("template_bp", num_usize(p.template_bp))
                        .set("intended", b(p.intended))
                        .set("mismatches", num_usize(p.mismatches))
                        .set("spans_origin", b(p.spans_origin));
                    o
                })
                .collect()),
        )
        .set(
            "observations",
            arr(c
                .gate2
                .observations
                .iter()
                .map(|o| {
                    let mut x = Value::obj();
                    x.set(
                        "severity",
                        s(match o.severity {
                            reaction_sim::Severity::Blocking => "blocking",
                            reaction_sim::Severity::Warning => "warning",
                            reaction_sim::Severity::Info => "info",
                        }),
                    )
                    .set("code", s(o.code))
                    .set("detail", s(o.detail.clone()));
                    x
                })
                .collect()),
        );

    let mut g3 = Value::obj();
    g3.set("verdict", s(c.gate3.verdict.as_str()))
        .set("passed", b(c.gate3.is_pass()))
        .set(
            "reconstructed_bp",
            c.gate3
                .reconstructed
                .as_ref()
                .map(|d| num_usize(d.len()))
                .unwrap_or(Value::Null),
        )
        .set(
            "rotation",
            c.gate3.rotation.map(num_usize).unwrap_or(Value::Null),
        )
        .set(
            "differences",
            arr(c.gate3.differences.iter().map(|d| s(d.to_string())).collect()),
        )
        .set("notes", arr(c.gate3.notes.iter().map(|n| s(n.clone())).collect()));

    let mut v = Value::obj();
    v.set("gate1_sequence_and_rules", g1)
        .set("gate2_reaction_simulation", g2)
        .set("gate3_target_reconstruction", g3);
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

    #[test]
    fn sdm_through_the_boundary_passes_all_three_gates() {
        let t = rng_dna(0xA1, 2400);
        let req = format!(
            r#"{{"op":"design_cloning","method":"SDM","template":"{t}",
                "topology":"circular",
                "edits":[{{"start":1201,"length":3,"replacement":"TTT"}}]}}"#
        );
        let v = call_ok(&req);
        assert_eq!(v.str_or("method", ""), "SDM");
        assert_eq!(v.str_or("status", ""), "PASS_3X_IN_SILICO");
        assert!(v.bool_or("order_ready", false), "{}", v.to_json());

        let gates = v.get("gates").unwrap();
        for key in [
            "gate1_sequence_and_rules",
            "gate2_reaction_simulation",
            "gate3_target_reconstruction",
        ] {
            assert!(
                gates.get(key).unwrap().bool_or("passed", false),
                "{key} did not pass"
            );
        }
        // Each gate reports separately, so a caller can see which objected.
        assert_eq!(
            gates.get("gate3_target_reconstruction").unwrap().str_or("verdict", ""),
            "EXACT_MATCH"
        );

        let plan = v.get("plan").unwrap();
        assert_eq!(plan.usize_or("fragment_count", 0), 1);
        assert_eq!(plan.usize_or("product_bp", 0), 2400);
        let primers = plan.get("primers").unwrap().as_array().unwrap();
        assert_eq!(primers.len(), 2);
        for p in primers {
            assert_eq!(p.str_or("tail_5to3", "").len(), 15, "the 15 bp overlap");
            let tm = p.f64_or("tm_core", 0.0);
            assert!((50.0..75.0).contains(&tm), "core Tm {tm}");
        }
    }

    #[test]
    fn infusion_reports_fragment_and_junction_counts() {
        let v = rng_dna(0xB1, 3000);
        let d1 = rng_dna(0xB2, 1200);
        let d2 = rng_dna(0xB3, 1100);
        let req = format!(
            r#"{{"op":"design_cloning","method":"INFUSION","template":"{v}",
                "topology":"circular","vector_linearization":"RE_DIGEST",
                "enzyme":"EcoRI","cut_at":1000,
                "inserts":[
                  {{"source":"{d1}","source_topology":"linear","start":201,"end":800,"source_id":"dA"}},
                  {{"source":"{d2}","source_topology":"linear","start":201,"end":650,"source_id":"dB"}}
                ]}}"#
        );
        let r = call_ok(&req);
        assert_eq!(r.str_or("method", ""), "INFUSION");
        assert!(r.bool_or("order_ready", false), "{:?}", r.get("failures"));
        let plan = r.get("plan").unwrap();
        // 2 inserts -> 3 fragments, 3 junctions.
        assert_eq!(plan.usize_or("fragment_count", 0), 3);
        assert_eq!(plan.usize_or("junction_count", 0), 3);
        assert_eq!(plan.usize_or("product_bp", 0), 3000 + 600 + 450);
        assert_eq!(plan.str_or("product_topology", ""), "circular");
        // Multi-fragment assemblies use the wider 20 bp arm.
        for j in plan.get("junctions").unwrap().as_array().unwrap() {
            assert_eq!(j.usize_or("overlap_bp", 0), 20);
        }
    }

    /// T28 through the boundary: a circular claim with no route is refused.
    #[test]
    fn inverse_pcr_without_a_route_is_reported_as_no_assembly_route() {
        let t = rng_dna(0xC1, 2500);
        let req = format!(
            r#"{{"op":"design_cloning","method":"INVERSE_PCR","template":"{t}",
                "topology":"circular","removed_start":1001,"removed_end":1300,
                "want_circular_product":true}}"#
        );
        let v = call_ok(&req);
        assert_eq!(v.str_or("status", ""), "NO_ASSEMBLY_ROUTE");
        assert_eq!(v.str_or("plan_status", ""), "NO_ASSEMBLY_ROUTE");
        assert!(!v.bool_or("order_ready", true));
        assert_eq!(v.get("plan").unwrap().get("product_bp").unwrap(), &Value::Null);

        // The same design, asked for as a linear product, is a valid result.
        let linear = call_ok(&req.replace("\"want_circular_product\":true", "\"want_circular_product\":false"));
        assert_eq!(linear.str_or("status", ""), "PASS_3X_LINEAR_PRODUCT_ONLY");
        assert!(linear.bool_or("order_ready", false));
        assert_eq!(linear.get("plan").unwrap().str_or("product_topology", ""), "linear");
    }

    #[test]
    fn inverse_pcr_with_an_explicit_closure_is_order_ready() {
        let t = rng_dna(0xC2, 2500);
        let req = format!(
            r#"{{"op":"design_cloning","method":"INVERSE_PCR","template":"{t}",
                "topology":"circular","removed_start":1001,"removed_end":1300,
                "want_circular_product":true,
                "recircularization":{{"kind":"IN_FUSION_OVERLAP","bp":20}}}}"#
        );
        let v = call_ok(&req);
        assert_eq!(v.str_or("status", ""), "PASS_3X_IN_SILICO");
        assert!(v.bool_or("order_ready", false));
        assert_eq!(v.get("plan").unwrap().usize_or("product_bp", 0), 2200);
    }

    /// A retired method is refused and the user is told to choose again.
    #[test]
    fn t4_ligation_is_refused_and_not_converted() {
        let t = rng_dna(0xD1, 2000);
        let req = format!(
            r#"{{"op":"design_cloning","method":"RE_T4_LIGATION","template":"{t}",
                "topology":"circular"}}"#
        );
        let v = call_ok(&req);
        assert_eq!(v.str_or("status", ""), "UNSUPPORTED_METHOD");
        assert!(!v.bool_or("order_ready", true));
        // No primers were carried over from the retired design.
        assert_eq!(v.get("plan").unwrap().get("primers").unwrap().as_array().unwrap().len(), 0);
        let notes = v.get("plan").unwrap().get("notes").unwrap().as_array().unwrap();
        let joined: String = notes.iter().filter_map(|n| n.as_str()).collect();
        assert!(joined.contains("SDM"), "{joined}");
        assert!(joined.contains("Inverse PCR"), "{joined}");
    }

    #[test]
    fn bad_requests_are_reported_with_a_reason() {
        let t = rng_dna(0xE1, 2000);
        for (extra, code) in [
            (r#""method":"GOLDEN_GATE""#, "UNKNOWN_METHOD"),
            (r#""method":"SDM""#, "MISSING_EDITS"),
            (r#""method":"INFUSION""#, "MISSING_INSERTS"),
        ] {
            let req = format!(
                r#"{{"op":"design_cloning","template":"{t}","topology":"circular",{extra}}}"#
            );
            let v = parse(&call(&req)).unwrap();
            assert_eq!(v.bool_or("ok", true), false, "{extra}");
            assert_eq!(v.str_or("error", ""), code, "{extra}");
        }
    }

    /// An edit too large for the overlap is refused with an actionable reason
    /// rather than being silently accommodated.
    #[test]
    fn an_oversized_sdm_edit_is_refused_with_advice() {
        let t = rng_dna(0xF1, 2000);
        let req = format!(
            r#"{{"op":"design_cloning","method":"SDM","template":"{t}",
                "topology":"circular",
                "edits":[{{"start":901,"length":0,"replacement":"ACGTACGTACGTACGTACGTACGT"}}]}}"#
        );
        let v = parse(&call(&req)).unwrap();
        assert_eq!(v.bool_or("ok", true), false);
        assert_eq!(v.str_or("error", ""), "PLAN_FAILED");
        let detail = v.str_or("detail", "");
        assert!(detail.contains("overlap"), "{detail}");
        assert!(detail.contains("In-Fusion"), "{detail}");
    }
}
