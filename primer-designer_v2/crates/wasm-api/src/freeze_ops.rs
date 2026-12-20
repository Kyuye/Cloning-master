//! `freeze_design` and `export_workbook`.
//!
//! Freezing re-runs all three gates here, inside the engine. The page cannot
//! hand in a verdict and have it believed: `freeze` takes inputs, not results.
//!
//! The workbook is returned as base64 because the WASM boundary moves bytes,
//! and the page turns it into a download with a Blob. It never leaves the tab.

use cloning::{CloningParams, Method, Plan};
use dna_core::Dna;
use freeze::{
    draft_workbook, freeze, workbook, AlternativeRecord, Approval, ChangeRecord, DesignStageQc,
    FreezeRefusal, FreezeRequest, FrozenDesignSnapshot, ReagentRecord, RepeatRecord, RoundRecord,
    SourceRecord, WorkbookExtras,
};
use jsonio::{arr, b, num_usize, s, Value};
use protocol::{CycleProfile, ExtensionPolicy, Polymerase, ReactionInput};

use crate::{fail, ok, round2, ENGINE_VERSION, RULESET_VERSION};

/// Rebuilds the plan from the request, exactly as `design_cloning` would.
/// Freezing re-derives everything rather than trusting a plan sent in from the
/// page, which could have been edited in the browser.
fn rebuild(request: &Value) -> Result<(Plan, Vec<Option<Dna>>, Vec<Option<Dna>>, Option<Dna>, Dna, CloningParams), Value> {
    crate::cloning_ops::rebuild_plan(request)
}

fn reactions_of(request: &Value) -> Result<Vec<ReactionInput>, Value> {
    let Some(items) = request.get("reactions").and_then(|v| v.as_array()) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for (i, r) in items.iter().enumerate() {
        let polymerase = match r.get("polymerase").and_then(|p| p.as_str()) {
            None | Some("") => None,
            Some(name) => match Polymerase::parse(name) {
                Some(p) => Some(p),
                None => {
                    return Err(fail(
                        "UNKNOWN_POLYMERASE",
                        format!(
                            "'{name}' is not a stocked polymerase; the lab profile \
                             covers SuperFi II and KOD Hot Start"
                        ),
                    ))
                }
            },
        };
        let cycles = match r.str_or("cycle_profile", "SDM").to_ascii_uppercase().as_str() {
            "SDM" => CycleProfile::Sdm,
            "VECTOR_INVERSE" => CycleProfile::VectorInverse,
            _ => match polymerase {
                Some(p) => CycleProfile::General(p),
                None => CycleProfile::Sdm,
            },
        };
        let extension = if r.str_or("extension", "").to_ascii_uppercase().contains("HARD") {
            ExtensionPolicy::HardTemplate
        } else {
            ExtensionPolicy::LabDefault
        };
        out.push(ReactionInput {
            id: r.str_or("id", &format!("PCR-{}", i + 1)),
            polymerase,
            sku_confirmed: r.bool_or("sku_confirmed", false),
            amplicon_bp: r.usize_or("amplicon_bp", 1000),
            cycles,
            extension,
            cycler_increment_s: r.usize_or("cycler_increment_s", 10).clamp(1, 60) as u32,
            template_ul: r.f64_or("template_ul", 1.0),
            template_stock_ng_per_ul: r.get("template_stock_ng_per_ul").and_then(|x| x.as_f64()),
            primer_stock_um: r.get("primer_stock_um").and_then(|x| x.as_f64()),
            reactions: r.usize_or("reactions", 1).clamp(1, 384),
            overage: r.f64_or("overage", 0.10),
        });
    }
    Ok(out)
}

fn approvals_of(request: &Value) -> Vec<Approval> {
    request
        .get("approvals")
        .and_then(|v| v.as_array())
        .map(|items| {
            items
                .iter()
                .map(|a| Approval {
                    code: a.str_or("code", "EXCEPTION"),
                    reason: a.str_or("reason", ""),
                    approved_by: a.str_or("approved_by", ""),
                })
                .collect()
        })
        .unwrap_or_default()
}

fn build_request(request: &Value) -> Result<(FreezeRequest, Plan), Value> {
    let (plan, by_pair, by_fragment, target, template, k) = rebuild(request)?;
    let reactions = reactions_of(request)?;
    Ok((
        FreezeRequest {
            design_id: request.str_or("design_id", ""),
            project_id: request.str_or("project_id", ""),
            revision: request.usize_or("revision", 1) as u32,
            experiment_date_local: request.str_or("experiment_date_local", ""),
            subject: request.str_or("subject", ""),
            owner: request.str_or("owner", ""),
            plan: plan.clone(),
            gate1_templates: by_pair,
            gate2_templates: by_fragment,
            approved_target: target,
            protected: Vec::new(),
            source: Some(template),
            constraints: k.constraints,
            reactions,
            approvals: approvals_of(request),
            include_sequences: request.bool_or("include_sequences", false),
        },
        plan,
    ))
}

pub fn op_freeze_design(request: &Value) -> Value {
    let (req, plan) = match build_request(request) {
        Ok(v) => v,
        Err(e) => return e,
    };
    match freeze(&req) {
        Err(refusal) => refusal_json(&refusal, &plan),
        Ok((snapshot, _)) => {
            let mut v = Value::obj();
            v.set("frozen", b(true))
                .set("snapshot", snapshot_json(&snapshot));
            ok(v)
        }
    }
}

fn refusal_json(refusal: &FreezeRefusal, plan: &Plan) -> Value {
    let code = match refusal {
        FreezeRefusal::GateFailed { .. } => "REVERIFY_FAILED",
        FreezeRefusal::NoProduct { .. } => "NO_CONFIRMED_PRODUCT",
        FreezeRefusal::UnsupportedMethod => "UNSUPPORTED_METHOD",
        FreezeRefusal::ReactionImpossible { .. } => "PROTOCOL_IMPOSSIBLE",
        FreezeRefusal::MissingField(_) => "MISSING_FIELD",
    };
    let mut v = Value::obj();
    v.set("ok", b(true))
        .set("frozen", b(false))
        .set("refusal", s(code))
        .set("detail", s(refusal.to_string()))
        // A refusal still allows a draft, so the user can see the design
        // without it being mistaken for something orderable.
        .set("draft_available", b(!plan.primers.is_empty()));
    if let FreezeRefusal::GateFailed { summary } = refusal {
        v.set("failures", arr(summary.iter().map(|x| s(x.clone())).collect()));
    }
    v
}

fn snapshot_json(snap: &FrozenDesignSnapshot) -> Value {
    let mut v = Value::obj();
    v.set("design_id", s(snap.design_id.clone()))
        .set("project_id", s(snap.project_id.clone()))
        .set("revision", num_usize(snap.revision as usize))
        .set("experiment_date_local", s(snap.experiment_date_local.clone()))
        .set("subject", s(snap.subject.clone()))
        .set("owner", s(snap.owner.clone()))
        .set("method", s(snap.method.clone()))
        .set("status", s(snap.status.as_str()))
        .set("wet_lab_ready", b(snap.status.wet_lab_ready()))
        .set("primers_orderable", b(snap.status.primers_orderable()))
        .set("product_bp", num_usize(snap.product_bp))
        .set("product_topology", s(snap.product_topology))
        .set("fragment_count", num_usize(snap.fragment_count))
        .set("junction_count", num_usize(snap.junction_count))
        .set("gate1", s(snap.gate1.clone()))
        .set("gate2", s(snap.gate2.clone()))
        .set("gate3", s(snap.gate3.clone()))
        .set("pipeline_status", s(snap.pipeline_status.clone()))
        .set("snapshot_sha256", s(snap.canonical_payload_sha256.clone()))
        .set("target_sha256", s(snap.target_sha256.clone()))
        .set(
            "source_sha256",
            snap.source_sha256.clone().map(s).unwrap_or(Value::Null),
        )
        .set("ruleset_version", s(snap.ruleset_version.clone()))
        .set("engine_version", s(snap.engine_version.clone()))
        .set(
            "primers",
            arr(snap
                .primers
                .iter()
                .map(|p| {
                    let mut o = Value::obj();
                    o.set("id", s(p.id.clone()))
                        .set("role", s(p.role.clone()))
                        .set("sequence_5to3", s(p.sequence_5to3.clone()))
                        .set("tail_5to3", s(p.tail_5to3.clone()))
                        .set("core_5to3", s(p.core_5to3.clone()))
                        .set("length", num_usize(p.length))
                        .set("tm_core", jsonio::n(round2(p.tm_core)))
                        .set("gc_percent", jsonio::n(round2(p.gc_percent)))
                        .set("strand", s(p.strand));
                    o
                })
                .collect()),
        )
        .set(
            "reactions",
            arr(snap
                .reactions
                .iter()
                .map(|r| {
                    let mut o = Value::obj();
                    o.set("id", s(r.id.clone()))
                        .set("total_ul", jsonio::n(r.total_ul))
                        .set("water_ul", jsonio::n(r.water_ul))
                        .set("readiness", s(r.readiness.as_str()))
                        .set(
                            "components",
                            arr(r
                                .components
                                .iter()
                                .map(|c| {
                                    let mut x = Value::obj();
                                    x.set("name", s(c.name.clone()))
                                        .set("volume_ul", jsonio::n(c.volume_ul))
                                        .set(
                                            "stock",
                                            c.stock.clone().map(s).unwrap_or(Value::Null),
                                        )
                                        .set(
                                            "final",
                                            c.final_concentration
                                                .clone()
                                                .map(s)
                                                .unwrap_or(Value::Null),
                                        );
                                    x
                                })
                                .collect()),
                        )
                        .set(
                            "thermal",
                            arr(r
                                .thermal
                                .iter()
                                .map(|t| {
                                    let mut x = Value::obj();
                                    x.set("name", s(t.name.clone()))
                                        .set("temperature_c", jsonio::n(t.temperature_c))
                                        .set("seconds", num_usize(t.seconds as usize))
                                        .set("cycles", num_usize(t.cycles as usize));
                                    x
                                })
                                .collect()),
                        )
                        .set(
                            "missing",
                            arr(r.missing.iter().map(|m| s(m.to_string())).collect()),
                        )
                        .set(
                            "warnings",
                            arr(r.warnings.iter().map(|w| s(w.clone())).collect()),
                        );
                    o
                })
                .collect()),
        );
    v
}

const B64: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

fn base64(data: &[u8]) -> String {
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for chunk in data.chunks(3) {
        let b = [
            chunk[0],
            *chunk.get(1).unwrap_or(&0),
            *chunk.get(2).unwrap_or(&0),
        ];
        let n = ((b[0] as u32) << 16) | ((b[1] as u32) << 8) | b[2] as u32;
        out.push(B64[(n >> 18) as usize & 63] as char);
        out.push(B64[(n >> 12) as usize & 63] as char);
        out.push(if chunk.len() > 1 {
            B64[(n >> 6) as usize & 63] as char
        } else {
            '='
        });
        out.push(if chunk.len() > 2 {
            B64[n as usize & 63] as char
        } else {
            '='
        });
    }
    out
}

/// Builds the bench-supplied half of the workbook from the request.
///
/// Every field is optional and nothing is defaulted to a plausible value: a
/// reagent nobody entered stays absent, and the sheet says so. The repeat
/// annotation is the exception -- it is computed here rather than accepted
/// from the page, because it is derived from sequence and the engine is the
/// only thing that should be deriving it.
fn extras_of(request: &Value, source: Option<&Dna>, product: Option<&Dna>) -> WorkbookExtras {
    let array = |key: &str| -> Vec<Value> {
        request
            .get(key)
            .and_then(|v| v.as_array())
            .map(|v| v.to_vec())
            .unwrap_or_default()
    };

    let reagents = array("reagents")
        .iter()
        .map(|r| ReagentRecord {
            name: r.str_or("name", ""),
            vendor: r.str_or("vendor", ""),
            sku: r.str_or("sku", ""),
            lot: r.str_or("lot", ""),
            stock: r.str_or("stock", ""),
            source_document: r.str_or("source_document", ""),
            sop_revision: r.str_or("sop_revision", ""),
            confirmed_by: r.str_or("confirmed_by", ""),
            confirmed: r.bool_or("confirmed", false),
        })
        .collect();

    let change_log = array("change_log")
        .iter()
        .map(|c| ChangeRecord {
            date_local: c.str_or("date_local", ""),
            user: c.str_or("user", ""),
            change: c.str_or("change", ""),
            before: c.str_or("before", ""),
            after: c.str_or("after", ""),
            reason: c.str_or("reason", ""),
            revalidated: c.bool_or("revalidated", false),
            approved_by: c.str_or("approved_by", ""),
        })
        .collect();

    let alternatives = array("alternatives")
        .iter()
        .map(|a| AlternativeRecord {
            id: a.str_or("id", ""),
            method: a.str_or("method", ""),
            selected: a.bool_or("selected", false),
            rationale: a.str_or("rationale", ""),
            blockers: a
                .get("blockers")
                .and_then(|v| v.as_array())
                .map(|v| v.iter().filter_map(|x| x.as_str().map(String::from)).collect())
                .unwrap_or_default(),
            steps: a.usize_or("steps", 0),
            primer_count: a.usize_or("primer_count", 0),
            approved_by: a.str_or("approved_by", ""),
        })
        .collect();

    let sources = array("sources")
        .iter()
        .map(|s| SourceRecord {
            id: s.str_or("id", ""),
            role: s.str_or("role", ""),
            length_bp: s.usize_or("length_bp", 0),
            circular: s.bool_or("circular", false),
            sha256: s.str_or("sha256", ""),
            file_version: s.str_or("file_version", ""),
            used_from: s.get("used_from").and_then(|x| x.as_f64()).map(|x| x as usize),
            used_to: s.get("used_to").and_then(|x| x.as_f64()).map(|x| x as usize),
            orientation: s.str_or("orientation", ""),
        })
        .collect();

    let rounds = array("rounds")
        .iter()
        .enumerate()
        .map(|(i, r)| RoundRecord {
            round: r.usize_or("round", i + 1) as u32,
            template_id: r.str_or("template_id", ""),
            edit_summary: r.str_or("edit_summary", ""),
            method: r.str_or("method", ""),
            expected_bp: r.usize_or("expected_bp", 0),
            depends_on: r.str_or("depends_on", ""),
            qc: r.str_or("qc", ""),
        })
        .collect();

    let design_stage = request.get("design_stage").map(|d| DesignStageQc {
        date_local: d.str_or("date_local", ""),
        gate1: d.str_or("gate1", ""),
        gate2: d.str_or("gate2", ""),
        gate3: d.str_or("gate3", ""),
        pipeline_status: d.str_or("pipeline_status", ""),
        notes: d
            .get("notes")
            .and_then(|v| v.as_array())
            .map(|v| v.iter().filter_map(|x| x.as_str().map(String::from)).collect())
            .unwrap_or_default(),
    });

    // Computed, not supplied. The product's map is the one the sequencing plan
    // reads, so it is labelled "product" exactly.
    let params = repeat_analysis::Params::default();
    let mut repeats = Vec::new();
    if let Some(p) = product {
        repeats.push(RepeatRecord {
            molecule: "product".into(),
            report: repeat_analysis::analyse(p, &params),
        });
    }
    if let Some(src) = source {
        repeats.push(RepeatRecord {
            molecule: "source".into(),
            report: repeat_analysis::analyse(src, &params),
        });
    }

    // When the request carries the strategies that were compared, the
    // comparison is recomputed here rather than accepted as a result, and it
    // is the same function the Design panel called. A request without them
    // leaves sheet 12 saying no comparison was run.
    let ranking = match request.get("strategies") {
        Some(_) => crate::rank_ops::compute(request).ok(),
        None => None,
    };

    WorkbookExtras {
        rounds,
        design_stage,
        ranking,
        reagents,
        change_log,
        sources,
        alternatives,
        repeats,
        lab_sop_revision: request.str_or("lab_sop_revision", ""),
        notes: request
            .get("notes")
            .and_then(|v| v.as_array())
            .map(|v| v.iter().filter_map(|x| x.as_str().map(String::from)).collect())
            .unwrap_or_default(),
    }
}

/// Produces the workbook. A design that will not freeze yields a draft that
/// says so, never an order-ready file.
pub fn op_export_workbook(request: &Value) -> Value {
    let (req, plan) = match build_request(request) {
        Ok(v) => v,
        Err(e) => return e,
    };

    let (sheets, kind, filename_part) = match freeze(&req) {
        Ok((snapshot, gates)) => {
            let name = format!(
                "{}_{}_{}",
                req.experiment_date_local.replace('-', ""),
                safe(&req.project_id),
                safe(&req.subject)
            );
            // The gate report passed here is the one this freeze produced, so
            // the tiers and predicted bands in sheet 15 belong to the design
            // the manifest digests and not to some earlier run.
            let extras = extras_of(
                request,
                req.source.as_ref(),
                req.approved_target.as_ref().or(plan.product.as_ref()),
            );
            (
                workbook(&snapshot, &plan, Some(&gates), &extras),
                "FROZEN",
                name,
            )
        }
        Err(refusal) => (
            draft_workbook(&plan, &refusal.to_string()),
            "DRAFT",
            format!("DRAFT_{}", safe(&req.design_id)),
        ),
    };

    match xlsx::write_workbook(&sheets) {
        Err(e) => fail("WORKBOOK_FAILED", e),
        Ok(bytes) => {
            let mut v = Value::obj();
            v.set("kind", s(kind))
                .set(
                    "filename",
                    s(format!("{filename_part}_Primer_and_Cloning_Plan.xlsx")),
                )
                .set("bytes", num_usize(bytes.len()))
                .set("sha256", s(digest::Sha256::hex(&bytes)))
                .set("base64", s(base64(&bytes)))
                .set("engine_version", s(ENGINE_VERSION))
                .set("ruleset_version", s(RULESET_VERSION));
            ok(v)
        }
    }
}

/// Makes a string safe for a filename without losing its meaning.
fn safe(text: &str) -> String {
    let cleaned: String = text
        .chars()
        .map(|c| if c.is_alphanumeric() || c == '-' { c } else { '_' })
        .collect();
    let trimmed = cleaned.trim_matches('_').to_string();
    if trimmed.is_empty() {
        "design".into()
    } else {
        trimmed.chars().take(40).collect()
    }
}

/// Exposed so the page can show which methods exist without hard-coding them.
pub fn op_methods() -> Value {
    let mut v = Value::obj();
    v.set(
        "methods",
        arr(vec![Method::Sdm, Method::InFusion, Method::InversePcr]
            .into_iter()
            .map(|m| {
                let mut o = Value::obj();
                o.set("id", s(m.as_str())).set(
                    "label",
                    s(match m {
                        Method::Sdm => "SDM",
                        Method::InFusion => "In-Fusion",
                        Method::InversePcr => "Inverse PCR",
                    }),
                );
                o
            })
            .collect()),
    )
    // Stated so the UI never has to decide this for itself.
    .set("order_is_not_priority", b(true))
    .set(
        "retired",
        arr(vec![s("RE_T4_LIGATION"), s("T4_LIGATION"), s("KLD")]),
    );
    ok(v)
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

    fn sdm_request(extra: &str) -> String {
        let t = rng_dna(0xA1, 2400);
        format!(
            r#"{{"op":"OP","method":"SDM","template":"{t}","topology":"circular",
                "edits":[{{"start":1201,"length":3,"replacement":"TTT"}}],
                "design_id":"D-001","project_id":"P-01","revision":1,
                "experiment_date_local":"2026-10-28","subject":"tag swap",
                "owner":"researcher"{extra}}}"#
        )
    }

    const COMPLETE_REACTION: &str = r#","reactions":[{"id":"PCR-1","polymerase":"SuperFi II",
        "sku_confirmed":true,"amplicon_bp":2415,"cycle_profile":"SDM",
        "primer_stock_um":10,"template_stock_ng_per_ul":5,"template_ul":1}]"#;

    #[test]
    fn a_complete_design_freezes_and_reports_its_digest() {
        let v = call_ok(&sdm_request(COMPLETE_REACTION).replace("\"op\":\"OP\"", "\"op\":\"freeze_design\""));
        assert!(v.bool_or("frozen", false), "{}", v.to_json());
        let snap = v.get("snapshot").unwrap();
        assert_eq!(snap.str_or("status", ""), "FROZEN");
        assert!(snap.bool_or("wet_lab_ready", false));
        assert_eq!(snap.str_or("gate3", ""), "EXACT_MATCH");
        assert_eq!(snap.str_or("snapshot_sha256", "").len(), 64);
        assert_eq!(snap.usize_or("product_bp", 0), 2400);
        assert_eq!(snap.get("primers").unwrap().as_array().unwrap().len(), 2);

        // The reaction really is the locked composition.
        let r = &snap.get("reactions").unwrap().as_array().unwrap()[0];
        assert_eq!(r.f64_or("total_ul", 0.0), 50.0);
        assert_eq!(r.f64_or("water_ul", 0.0), 20.0);
        assert_eq!(r.str_or("readiness", ""), "WET_LAB_READY_AFTER_USER_CONFIRMATION");
    }

    /// Without reagent figures the design still freezes, but on hold.
    #[test]
    fn missing_stocks_freeze_with_a_protocol_hold() {
        let reaction = r#","reactions":[{"id":"PCR-1","polymerase":"SuperFi II",
            "sku_confirmed":true,"amplicon_bp":2415,"template_ul":1}]"#;
        let v = call_ok(&sdm_request(reaction).replace("\"op\":\"OP\"", "\"op\":\"freeze_design\""));
        assert!(v.bool_or("frozen", false));
        let snap = v.get("snapshot").unwrap();
        assert_eq!(snap.str_or("status", ""), "FROZEN_WITH_PROTOCOL_HOLD");
        assert!(!snap.bool_or("wet_lab_ready", true));
        assert!(snap.bool_or("primers_orderable", false), "oligos are still fixed");
        let r = &snap.get("reactions").unwrap().as_array().unwrap()[0];
        assert!(!r.get("missing").unwrap().as_array().unwrap().is_empty());
    }

    /// Required identity fields are enforced at the boundary too.
    #[test]
    fn a_missing_owner_refuses_the_freeze() {
        let req = sdm_request(COMPLETE_REACTION)
            .replace("\"op\":\"OP\"", "\"op\":\"freeze_design\"")
            .replace(r#""owner":"researcher""#, r#""owner":"""#);
        let v = call_ok(&req);
        assert!(!v.bool_or("frozen", true));
        assert_eq!(v.str_or("refusal", ""), "MISSING_FIELD");
        assert!(v.str_or("detail", "").contains("owner"));
    }

    /// A retired method cannot be frozen and is not converted.
    #[test]
    fn a_retired_method_refuses_the_freeze() {
        let t = rng_dna(0xB1, 2000);
        let req = format!(
            r#"{{"op":"freeze_design","method":"RE_T4_LIGATION","template":"{t}",
                "topology":"circular","design_id":"D","experiment_date_local":"2026-10-28",
                "owner":"me"}}"#
        );
        let v = call_ok(&req);
        assert!(!v.bool_or("frozen", true));
        assert_eq!(v.str_or("refusal", ""), "UNSUPPORTED_METHOD");
    }

    /// The exported workbook is a real xlsx and carries the manifest digest.
    #[test]
    fn the_workbook_export_is_a_frozen_file_with_a_manifest() {
        let v = call_ok(&sdm_request(COMPLETE_REACTION).replace("\"op\":\"OP\"", "\"op\":\"export_workbook\""));
        assert_eq!(v.str_or("kind", ""), "FROZEN");
        assert!(v.str_or("filename", "").ends_with("_Primer_and_Cloning_Plan.xlsx"));
        assert!(v.str_or("filename", "").starts_with("20261028_"));
        assert!(v.usize_or("bytes", 0) > 1000);
        assert_eq!(v.str_or("sha256", "").len(), 64);

        // Base64 decodes to a ZIP.
        let encoded = v.str_or("base64", "");
        assert!(!encoded.is_empty());
        let decoded = decode_b64(&encoded);
        assert_eq!(&decoded[..2], b"PK", "not a ZIP container");
        assert_eq!(decoded.len(), v.usize_or("bytes", 0));
        assert_eq!(digest::Sha256::hex(&decoded), v.str_or("sha256", ""));
    }

    /// LOCK-001: a design that will not freeze exports a draft, never an
    /// order-ready workbook.
    #[test]
    fn a_design_that_cannot_freeze_exports_a_draft() {
        let req = sdm_request(COMPLETE_REACTION)
            .replace("\"op\":\"OP\"", "\"op\":\"export_workbook\"")
            .replace(r#""owner":"researcher""#, r#""owner":"""#);
        let v = call_ok(&req);
        assert_eq!(v.str_or("kind", ""), "DRAFT");
        assert!(v.str_or("filename", "").starts_with("DRAFT_"));
        let decoded = decode_b64(&v.str_or("base64", ""));
        let text = String::from_utf8_lossy(&decoded);
        assert!(text.contains("DRAFT - NOT FOR ORDER"));
        assert!(!text.contains("16_Freeze_Manifest"));
    }

    fn decode_b64(text: &str) -> Vec<u8> {
        let table = |c: u8| -> i32 {
            match c {
                b'A'..=b'Z' => (c - b'A') as i32,
                b'a'..=b'z' => (c - b'a') as i32 + 26,
                b'0'..=b'9' => (c - b'0') as i32 + 52,
                b'+' => 62,
                b'/' => 63,
                _ => -1,
            }
        };
        let mut out = Vec::new();
        let bytes: Vec<u8> = text.bytes().filter(|c| !c.is_ascii_whitespace()).collect();
        for chunk in bytes.chunks(4) {
            let mut n = 0u32;
            let mut count: usize = 0;
            for &c in chunk {
                if c == b'=' {
                    n <<= 6;
                } else {
                    n = (n << 6) | table(c) as u32;
                    count += 1;
                }
            }
            let decoded = [(n >> 16) as u8, (n >> 8) as u8, n as u8];
            out.extend_from_slice(&decoded[..count.saturating_sub(1)]);
        }
        out
    }

    #[test]
    fn base64_round_trips_arbitrary_bytes() {
        for len in [0usize, 1, 2, 3, 4, 5, 255, 256, 1000] {
            let data: Vec<u8> = (0..len).map(|i| (i * 7 % 256) as u8).collect();
            assert_eq!(decode_b64(&base64(&data)), data, "length {len}");
        }
    }

    #[test]
    fn the_method_registry_lists_exactly_three_and_names_the_retired_ones() {
        let v = call_ok(r#"{"op":"methods"}"#);
        let methods = v.get("methods").unwrap().as_array().unwrap();
        assert_eq!(methods.len(), 3);
        let ids: Vec<String> = methods.iter().map(|m| m.str_or("id", "")).collect();
        assert_eq!(ids, vec!["SDM", "INFUSION", "INVERSE_PCR"]);
        assert!(v.bool_or("order_is_not_priority", false));
        let retired: Vec<String> = v
            .get("retired")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert!(retired.contains(&"RE_T4_LIGATION".to_string()));
    }

    #[test]
    fn unknown_polymerases_are_refused_rather_than_assumed() {
        let reaction = r#","reactions":[{"id":"PCR-1","polymerase":"Taq","amplicon_bp":2415}]"#;
        let req = sdm_request(reaction).replace("\"op\":\"OP\"", "\"op\":\"freeze_design\"");
        let v = parse(&call(&req)).unwrap();
        assert_eq!(v.bool_or("ok", true), false);
        assert_eq!(v.str_or("error", ""), "UNKNOWN_POLYMERASE");
    }

    /// The exported file has to be the whole PRD template, not the subset the
    /// engine finds convenient.
    #[test]
    fn the_exported_workbook_contains_all_twenty_sheets() {
        let v = call_ok(
            &sdm_request(COMPLETE_REACTION).replace("\"op\":\"OP\"", "\"op\":\"export_workbook\""),
        );
        assert_eq!(v.str_or("kind", ""), "FROZEN");
        let text = String::from_utf8_lossy(&decode_b64(&v.str_or("base64", ""))).to_string();
        for name in [
            "00_Overview",
            "01_Primer_Order",
            "02_Round_Plan",
            "03_PCR_Setup",
            "04_Thermocycler",
            "05_Protocol",
            "06_InSilico_QC",
            "07_Sequencing",
            "08_Reagents",
            "09_Change_Log",
            "10_Lab_PCR_Profile",
            "11_Source_Plasmids",
            "12_Alternatives",
            "13_Final_Record",
            "14_Cloning_Protocol",
            "15_PostSelection_QC",
            "16_Freeze_Manifest",
            "17_Round_PCRs",
            "18_Method_Registry",
            "19_InFusion_Inserts",
        ] {
            assert!(text.contains(name), "missing sheet {name}");
        }
    }

    /// Bench records sent with the request reach the file; ones that were not
    /// sent leave a sheet that says nothing was recorded, never a blank.
    #[test]
    fn bench_records_reach_the_file_and_their_absence_is_stated() {
        let extra = format!(
            "{COMPLETE_REACTION}{}",
            r#","lab_sop_revision":"rev.2",
               "reagents":[{"name":"DpnI","vendor":"vendor","sku":"R0176","lot":"L-77",
                            "stock":"20 U/uL","confirmed":true,"confirmed_by":"researcher"}],
               "alternatives":[{"id":"ALT-1","method":"SDM","selected":true,
                                "rationale":"fewest steps","steps":1,"primer_count":2}]"#
        );
        let v = call_ok(&sdm_request(&extra).replace("\"op\":\"OP\"", "\"op\":\"export_workbook\""));
        let text = String::from_utf8_lossy(&decode_b64(&v.str_or("base64", ""))).to_string();
        assert!(text.contains("R0176"), "the reagent SKU should be in the file");
        assert!(text.contains("L-77"));
        assert!(text.contains("rev.2"));
        assert!(text.contains("ALT-1"));
        assert!(text.contains("fewest steps"));
        // Nothing was sent for the change log, so that sheet says so.
        assert!(text.contains("NOT RECORDED"));
    }

    /// The repeat map in the workbook is computed by the engine, not accepted
    /// from the page, so it is present without being asked for.
    #[test]
    fn the_workbook_carries_a_repeat_map_the_engine_computed_itself() {
        let v = call_ok(
            &sdm_request(COMPLETE_REACTION).replace("\"op\":\"OP\"", "\"op\":\"export_workbook\""),
        );
        let text = String::from_utf8_lossy(&decode_b64(&v.str_or("base64", ""))).to_string();
        assert!(
            text.contains("Repeats in product"),
            "the product's repeat map should be in sheet 06"
        );
        assert!(text.contains("Repeats in source"));
        // A synthetic random plasmid has no repeats, and that is a finding too.
        assert!(text.contains("NO REPEATS FOUND") || text.contains("REPEATS PRESENT"));
        assert!(!text.contains("NOT ASSESSED"), "it was assessed");
    }

    /// When the compared strategies come with the export, sheet 12 carries the
    /// measured comparison rather than only what was typed in.
    #[test]
    fn a_strategy_comparison_sent_with_the_export_reaches_sheet_12() {
        let t = rng_dna(0xA1, 2400);
        let extra = format!(
            r#"{COMPLETE_REACTION},"strategies":[
                {{"id":"SDM_DIRECT","method":"SDM","template":"{t}","topology":"circular",
                  "edits":[{{"start":1201,"length":3,"replacement":"TTT"}}]}},
                {{"id":"SDM_LATER","method":"SDM","template":"{t}","topology":"circular",
                  "rounds":2,
                  "edits":[{{"start":1201,"length":3,"replacement":"TTT"}}]}}
            ]"#
        );
        let v = call_ok(&sdm_request(&extra).replace("\"op\":\"OP\"", "\"op\":\"export_workbook\""));
        assert_eq!(v.str_or("kind", ""), "FROZEN");
        let text = String::from_utf8_lossy(&decode_b64(&v.str_or("base64", ""))).to_string();

        assert!(text.contains("Measured comparison"), "sheet 12 should carry it");
        assert!(text.contains("SDM_DIRECT"));
        assert!(text.contains("SDM_LATER"));
        assert!(text.contains("Pareto front"));
        assert!(text.contains("most likely to succeed"));
        // The one-round strategy wins "fastest"; the sheet must say what the
        // answer is ranked by rather than implying a duration.
        assert!(text.contains("Elapsed time is not computed"));
        assert!(!text.contains("no comparison was run"));
    }

    /// Without them, the sheet declares itself empty rather than inventing a
    /// comparison from the single design being exported.
    #[test]
    fn an_export_without_strategies_says_no_comparison_was_run() {
        let v = call_ok(
            &sdm_request(COMPLETE_REACTION).replace("\"op\":\"OP\"", "\"op\":\"export_workbook\""),
        );
        let text = String::from_utf8_lossy(&decode_b64(&v.str_or("base64", ""))).to_string();
        assert!(text.contains("no comparison was run"), "{}", &text[..200]);
        assert!(!text.contains("Measured comparison"));
    }

    #[test]
    fn filenames_are_made_safe_without_losing_meaning() {
        assert_eq!(safe("P-01"), "P-01");
        assert_eq!(safe("tag swap/v2"), "tag_swap_v2");
        assert_eq!(safe("  "), "design");
        assert_eq!(safe(""), "design");
        assert!(safe(&"x".repeat(100)).len() <= 40);
    }
}
