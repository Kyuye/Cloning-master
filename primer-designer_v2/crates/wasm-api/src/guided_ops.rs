//! `guided_plan` and `guided_ops`: the Guided Manual wizard's engine side.
//!
//! The page sends the source plasmid and a list of rounds, each holding named
//! operations. The engine compiles every operation against the molecule that
//! round will actually edit, builds each intermediate plasmid, and returns
//! them with their digests.
//!
//! The division of labour matters. The page could compute replacement bases
//! itself and send plain spans, and then every request would be a splice the
//! engine could carry out — including the ones that are not actually decidable,
//! like changing the copy count of a near-exact repeat. Sending the *named*
//! operation is what lets the engine refuse.
//!
//! Undo and redo are not here. A plan is a value, so the page keeps a stack of
//! them; there is no session state in the engine to roll back, which is also
//! why re-running a plan always gives the same molecules.

use dna_core::{Dna, Feature, FeatureKind, Nuc, Strand, Topology};
use guided::{
    run, DonorRegion, Frame, GuidedOutcome, PlanRefusal, Round, RoundPlan, TagPlacement,
    TemplateRef, OP_KINDS,
};
use guided::ops::{EditOp, OpRefusal};
use jsonio::{arr, b, num_usize, s, Value};

use crate::{fail, ok};

fn parse_dna(text: &str, topology: Topology) -> Result<Dna, Value> {
    Dna::parse(text, topology).map_err(|e| fail("BAD_SEQUENCE", e.to_string()))
}

fn topology_of(v: &Value, key: &str) -> Topology {
    if v.str_or(key, "circular").eq_ignore_ascii_case("linear") {
        Topology::Linear
    } else {
        Topology::Circular
    }
}

fn one_base(text: &str) -> Result<Nuc, Value> {
    let bytes = text.trim().as_bytes();
    if bytes.len() != 1 {
        return Err(fail(
            "BAD_BASE",
            format!("'{text}' is not a single base"),
        ));
    }
    Nuc::from_ascii(bytes[0]).ok_or_else(|| fail("BAD_BASE", format!("'{text}' is not a base")))
}

fn bases_of(text: &str) -> Result<Vec<Nuc>, Value> {
    if text.trim().is_empty() {
        return Ok(Vec::new());
    }
    Ok(parse_dna(text, Topology::Linear)?.bases().to_vec())
}

/// Coordinates arrive 1-based inclusive, as everywhere else at this boundary,
/// and become 0-based half-open inside.
fn start_of(v: &Value, key: &str) -> Result<usize, Value> {
    let raw = v.usize_or(key, 0);
    if raw == 0 {
        return Err(fail(
            "BAD_COORDINATE",
            format!("'{key}' is 1-based, so 0 is not a position"),
        ));
    }
    Ok(raw - 1)
}

/// The exclusive end of a region, from either `end` or `length`.
///
/// `design_cloning` takes a span as `start` plus `length`, so a caller that
/// already builds edits that way would otherwise have to switch shape for the
/// wizard and would be one base out when they forgot. Both are accepted, and
/// giving both is refused rather than one quietly winning.
fn end_of(v: &Value, start: usize) -> Result<usize, Value> {
    let has_end = v.get("end").is_some();
    let has_length = v.get("length").is_some();
    match (has_end, has_length) {
        (true, true) => Err(fail(
            "BAD_COORDINATE",
            "give either 'end' (1-based inclusive) or 'length', not both",
        )),
        (false, true) => {
            let length = v.usize_or("length", 0);
            if length == 0 {
                return Err(fail("BAD_COORDINATE", "'length' must be at least 1"));
            }
            Ok(start + length)
        }
        (true, false) => {
            let end = v.usize_or("end", 0);
            if end <= start {
                return Err(fail(
                    "BAD_COORDINATE",
                    format!(
                        "'end' is 1-based inclusive, so it cannot be before the start                          ({} here)",
                        start + 1
                    ),
                ));
            }
            Ok(end)
        }
        (false, false) => Err(fail(
            "BAD_COORDINATE",
            "the region needs an 'end' (1-based inclusive) or a 'length'",
        )),
    }
}

fn donor_of(v: &Value) -> Result<DonorRegion, Value> {
    let Some(d) = v.get("donor") else {
        return Err(fail("MISSING_DONOR", "this operation needs a donor region"));
    };
    let source = parse_dna(&d.str_or("source", ""), topology_of(d, "source_topology"))?;
    let start = start_of(d, "start")?;
    let end = d.usize_or("end", 0);
    if end <= start {
        return Err(fail(
            "BAD_DONOR_REGION",
            "the donor region ends before it starts",
        ));
    }
    Ok(DonorRegion {
        source_id: d.str_or("source_id", "donor"),
        source,
        start,
        end,
        orientation: if d.str_or("orientation", "plus").eq_ignore_ascii_case("minus") {
            Strand::Minus
        } else {
            Strand::Plus
        },
    })
}

fn frame_of(v: &Value) -> Result<Option<Frame>, Value> {
    let Some(f) = v.get("frame") else { return Ok(None) };
    if f.as_str() == Some("") {
        return Ok(None);
    }
    let start = start_of(f, "start")?;
    let end = f.usize_or("end", 0);
    if end <= start {
        return Err(fail("BAD_FRAME", "the reading frame ends before it starts"));
    }
    if (end - start) % 3 != 0 {
        return Err(fail(
            "BAD_FRAME",
            format!(
                "a reading frame is a whole number of codons, and {}-{} is {} bp",
                start + 1,
                end,
                end - start
            ),
        ));
    }
    Ok(Some(Frame { start, end }))
}

fn op_of(v: &Value) -> Result<EditOp, Value> {
    let kind = v.str_or("kind", "").to_ascii_uppercase();
    let expect = match v.get("expect").and_then(|x| x.as_str()) {
        None | Some("") => None,
        Some(text) => Some(bases_of(text)?),
    };
    match kind.as_str() {
        "POINT_MUTATION" => Ok(EditOp::PointMutation {
            at: start_of(v, "at")?,
            expect: match expect {
                Some(b) if b.len() == 1 => Some(b[0]),
                Some(_) => {
                    return Err(fail(
                        "BAD_EXPECTATION",
                        "a point mutation expects a single base",
                    ))
                }
                None => None,
            },
            to: one_base(&v.str_or("to", ""))?,
        }),
        "INSERTION" => Ok(EditOp::Insertion {
            at: start_of(v, "at")?,
            bases: bases_of(&v.str_or("bases", ""))?,
        }),
        "SUBSTITUTION" => {
            let start = start_of(v, "start")?;
            Ok(EditOp::Substitution {
                start,
                end: end_of(v, start)?,
                expect,
                replacement: bases_of(&v.str_or("replacement", ""))?,
            })
        }
        "DELETION" => {
            let start = start_of(v, "start")?;
            Ok(EditOp::Deletion {
                start,
                end: end_of(v, start)?,
                expect,
            })
        }
        "INVERSION" => {
            let start = start_of(v, "start")?;
            Ok(EditOp::Inversion {
                start,
                end: end_of(v, start)?,
            })
        }
        "DOMAIN_SWAP" => {
            let start = start_of(v, "start")?;
            Ok(EditOp::DomainSwap {
                start,
                end: end_of(v, start)?,
                expect,
                donor: donor_of(v)?,
            })
        }
        "FUSION" => Ok(EditOp::Fusion {
            at: start_of(v, "at")?,
            donor: donor_of(v)?,
            linker: bases_of(&v.str_or("linker", ""))?,
            frame: frame_of(v)?,
        }),
        "REPEAT_COPY_CHANGE" => Ok(EditOp::RepeatCopyChange {
            inside: start_of(v, "inside")?,
            target_copies: v.usize_or("target_copies", 0),
        }),
        "ADD_TAG" => {
            let placement = match v.str_or("placement", "INTERNAL").to_ascii_uppercase().as_str() {
                "N_TERMINAL" | "N" => TagPlacement::NTerminal,
                "C_TERMINAL" | "C" => TagPlacement::CTerminal,
                "INTERNAL" => TagPlacement::Internal,
                other => {
                    return Err(fail(
                        "BAD_PLACEMENT",
                        format!("'{other}' is not N_TERMINAL, C_TERMINAL or INTERNAL"),
                    ))
                }
            };
            Ok(EditOp::AddTag {
                // Ignored for the terminal placements, which the engine
                // derives from the frame.
                at: match placement {
                    TagPlacement::Internal => start_of(v, "at")?,
                    _ => 0,
                },
                tag: bases_of(&v.str_or("tag", ""))?,
                placement,
                linker: bases_of(&v.str_or("linker", ""))?,
                frame: frame_of(v)?,
            })
        }
        other => Err(fail(
            "UNKNOWN_OPERATION",
            format!(
                "'{other}' is not one of the wizard's operations: {}",
                OP_KINDS.join(", ")
            ),
        )),
    }
}

fn features_of(request: &Value) -> Vec<Feature> {
    request
        .get("features")
        .and_then(|v| v.as_array())
        .map(|items| {
            items
                .iter()
                .filter_map(|f| {
                    let start = f.usize_or("start", 0);
                    if start == 0 {
                        return None;
                    }
                    let mut feature = Feature::new(
                        f.str_or("name", "feature"),
                        FeatureKind::from_genbank_key(&f.str_or("kind", "other")),
                        start - 1,
                        f.usize_or("end", start),
                    );
                    feature.edit_permitted = f.bool_or("edit_permitted", false);
                    Some(feature)
                })
                .collect()
        })
        .unwrap_or_default()
}

fn plan_of(request: &Value) -> Result<RoundPlan, Value> {
    let Some(items) = request.get("rounds").and_then(|v| v.as_array()) else {
        return Err(fail(
            "MISSING_ROUNDS",
            "'rounds' must be an array; a guided plan is at least one round of edits",
        ));
    };
    if items.is_empty() {
        return Err(fail("MISSING_ROUNDS", "the plan has no rounds"));
    }
    if items.len() > 24 {
        return Err(fail("TOO_MANY_ROUNDS", "at most 24 rounds per plan"));
    }

    let mut plan = RoundPlan {
        features: features_of(request),
        ..Default::default()
    };
    for (i, r) in items.iter().enumerate() {
        let id = r.str_or("id", &format!("R{}", i + 1));
        let template = match r.get("template").and_then(|x| x.as_str()) {
            None | Some("") | Some("SOURCE") | Some("source") => TemplateRef::Source,
            Some(parent) => TemplateRef::Product(parent.to_string()),
        };
        let mut round = Round::new(id, template);
        round.intent = r.str_or("intent", "");
        round.method = match r.get("method").and_then(|x| x.as_str()) {
            None | Some("") => None,
            Some(name) => match cloning::Method::parse(name) {
                Some(m) => Some(m),
                None => {
                    // A locked method that is not supported must be refused by
                    // name, never replaced with one that is.
                    return Err(fail(
                        if cloning::Method::is_retired(name) {
                            "UNSUPPORTED_METHOD"
                        } else {
                            "UNKNOWN_METHOD"
                        },
                        format!(
                            "round '{}' locks the method '{name}', which v1.6 does \
                             not support. A locked method is never swapped for \
                             another.",
                            round.id
                        ),
                    ))
                }
            },
        };
        let Some(ops) = r.get("ops").and_then(|v| v.as_array()) else {
            return Err(fail(
                "MISSING_OPS",
                format!("round '{}' has no 'ops' array", round.id),
            ));
        };
        for op in ops {
            round.ops.push(op_of(op)?);
        }
        plan.rounds.push(round);
    }
    Ok(plan)
}

fn refusal_code(refusal: &PlanRefusal) -> &'static str {
    match refusal {
        PlanRefusal::NoRounds => "NO_ROUNDS",
        PlanRefusal::DuplicateRoundId(_) => "DUPLICATE_ROUND_ID",
        PlanRefusal::UnknownTemplate { .. } => "UNKNOWN_TEMPLATE",
        PlanRefusal::Cycle(_) => "LINEAGE_CYCLE",
        PlanRefusal::EmptyRound(_) => "EMPTY_ROUND",
        PlanRefusal::OpFailed { refusal, .. } => match refusal {
            OpRefusal::ExpectationFailed { .. } => "STALE_COORDINATE",
            OpRefusal::NothingToChange(_) => "NOTHING_TO_CHANGE",
            OpRefusal::AmbiguousArray { .. } => "AMBIGUOUS_TARGET_POSITION",
            OpRefusal::NoArrayHere(_) => "NO_ARRAY_HERE",
            OpRefusal::FrameBroken(_) => "FRAME_BROKEN",
            OpRefusal::FrameRequired(_) => "FRAME_REQUIRED",
            OpRefusal::BadDonor(_) => "BAD_DONOR",
            OpRefusal::OutOfRange { .. } => "OUT_OF_RANGE",
            OpRefusal::EmptyRegion => "EMPTY_REGION",
        },
        PlanRefusal::EditsConflict { .. } => "EDITS_CONFLICT",
    }
}

fn outcome_json(outcome: &GuidedOutcome, include_sequences: bool) -> Value {
    let mut v = Value::obj();
    v.set(
        "rounds",
        arr(outcome
            .rounds
            .iter()
            .map(|r| {
                let mut o = Value::obj();
                o.set("id", s(r.id.clone()))
                    .set("intent", s(r.intent.clone()))
                    .set(
                        "method",
                        r.method.map(|m| s(m.as_str())).unwrap_or(Value::Null),
                    )
                    .set(
                        "template",
                        s(match &r.template {
                            TemplateRef::Source => "SOURCE".to_string(),
                            TemplateRef::Product(id) => id.clone(),
                        }),
                    )
                    .set("input_bp", num_usize(r.input_bp))
                    .set("input_sha256", s(r.input_sha256.clone()))
                    .set("product_bp", num_usize(r.product.len()))
                    .set("product_sha256", s(r.product_sha256.clone()))
                    .set("net_change_bp", jsonio::n(r.net_change() as f64))
                    .set("terminal", b(r.terminal))
                    .set(
                        "edits",
                        arr(r
                            .edits
                            .iter()
                            .map(|e| {
                                let mut x = Value::obj();
                                x.set("start", num_usize(e.start + 1))
                                    .set("end", num_usize(e.end))
                                    .set("replacement_bp", num_usize(e.replacement.len()));
                                x
                            })
                            .collect()),
                    )
                    .set(
                        "descriptions",
                        arr(r.descriptions.iter().map(|x| s(x.clone())).collect()),
                    )
                    .set(
                        "warnings",
                        arr(r.warnings.iter().map(|x| s(x.clone())).collect()),
                    )
                    .set(
                        "protected_hits",
                        arr(r.protected_hits.iter().map(|x| s(x.clone())).collect()),
                    );
                // The intermediate plasmid's sequence only when asked for. It
                // is the researcher's sequence and there is no reason to move
                // it across the boundary by default.
                if include_sequences {
                    o.set("product", s(r.product.to_string_upper()));
                }
                o
            })
            .collect()),
    )
    .set(
        "terminals",
        arr(outcome.terminals.iter().map(|x| s(x.clone())).collect()),
    )
    .set("single_product", b(outcome.is_single_product()))
    .set(
        "final_bp",
        outcome
            .final_product
            .as_ref()
            .map(|p| num_usize(p.len()))
            .unwrap_or(Value::Null),
    )
    .set(
        "final_topology",
        outcome
            .final_product
            .as_ref()
            .map(|p| s(if p.is_circular() { "circular" } else { "linear" }))
            .unwrap_or(Value::Null),
    )
    .set(
        "checkpoints",
        arr(outcome
            .checkpoints
            .iter()
            .map(|c| {
                let mut o = Value::obj();
                o.set("round_id", s(c.round_id.clone()))
                    .set("product_bp", num_usize(c.product_bp))
                    .set("product_sha256", s(c.product_sha256.clone()))
                    .set("reason", s(c.reason.clone()));
                o
            })
            .collect()),
    )
    .set(
        "target",
        match &outcome.target {
            Some(m) => {
                let mut o = Value::obj();
                o.set("matched", b(m.matched))
                    .set(
                        "rotation",
                        m.rotation.map(num_usize).unwrap_or(Value::Null),
                    )
                    .set("detail", s(m.detail.clone()));
                o
            }
            None => Value::Null,
        },
    )
    .set("notes", arr(outcome.notes.iter().map(|x| s(x.clone())).collect()));

    if include_sequences {
        if let Some(p) = &outcome.final_product {
            v.set("final_product", s(p.to_string_upper()));
        }
    }
    v
}

pub fn op_guided_plan(request: &Value) -> Value {
    let source = match parse_dna(
        &request.str_or("source", ""),
        topology_of(request, "topology"),
    ) {
        Ok(d) => d,
        Err(e) => return e,
    };
    let plan = match plan_of(request) {
        Ok(p) => p,
        Err(e) => return e,
    };
    let target = match request.get("target").and_then(|x| x.as_str()) {
        None | Some("") => None,
        Some(text) => match parse_dna(text, topology_of(request, "target_topology")) {
            Ok(d) => Some(d),
            Err(e) => return e,
        },
    };

    match run(&source, &plan, target.as_ref()) {
        Ok(outcome) => {
            let mut v = outcome_json(&outcome, request.bool_or("include_sequences", false));
            v.set("planned", b(true));
            ok(v)
        }
        Err(refusal) => {
            let mut v = Value::obj();
            v.set("ok", b(true))
                .set("planned", b(false))
                .set("refusal", s(refusal_code(&refusal)))
                .set("detail", s(refusal.to_string()));
            if let PlanRefusal::OpFailed { round, index, kind, .. } = &refusal {
                v.set("round", s(round.clone()))
                    .set("op_index", num_usize(*index))
                    .set("op_kind", s(*kind));
            }
            v
        }
    }
}

/// The wizard's menu, so the page does not hard-code the operation list.
pub fn op_guided_ops() -> Value {
    let mut v = Value::obj();
    v.set("ops", arr(OP_KINDS.iter().map(|k| s(*k)).collect()))
        .set(
            "note",
            s("A named operation is compiled against the molecule the round \
               actually edits. Sending a plain span instead would make every \
               request a splice the engine could carry out, including the ones \
               that are not decidable."),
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

    /// The mode's defining behaviour at the boundary: source in, edits in, a
    /// molecule out, with no target supplied.
    #[test]
    fn a_source_and_edits_produce_a_molecule_with_no_target_supplied() {
        let t = rng_dna(0xA1, 2400);
        let req = format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular",
                 "include_sequences":true,
                 "rounds":[{{"id":"R1","intent":"tag the ORF","ops":[
                   {{"kind":"INSERTION","at":1201,"bases":"CATCATCATCATCATCAT"}}]}}]}}"#
        );
        let v = call_ok(&req);
        assert!(v.bool_or("planned", false), "{}", v.to_json());
        assert!(v.bool_or("single_product", false));
        assert_eq!(v.usize_or("final_bp", 0), 2418);
        assert_eq!(v.str_or("final_topology", ""), "circular");
        assert_eq!(v.get("target").unwrap().as_str(), None);

        let rounds = v.get("rounds").unwrap().as_array().unwrap();
        assert_eq!(rounds.len(), 1);
        let r = &rounds[0];
        assert_eq!(r.str_or("template", ""), "SOURCE");
        assert_eq!(r.usize_or("input_bp", 0), 2400);
        assert_eq!(r.usize_or("product_bp", 0), 2418);
        assert_eq!(r.str_or("product_sha256", "").len(), 64);
        assert!(r.bool_or("terminal", false));
        assert!(!r.get("descriptions").unwrap().as_array().unwrap().is_empty());

        // The note has to say the molecule is derived, not verified.
        let notes: Vec<String> = v
            .get("notes")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert!(
            notes.iter().any(|n| n.contains("Confirm it")),
            "{notes:?}"
        );
    }

    /// Sequences stay out of the response unless asked for: they are the
    /// researcher's sequence and there is no reason to move them by default.
    #[test]
    fn intermediate_sequences_are_withheld_unless_requested() {
        let t = rng_dna(0xA2, 1200);
        let req = format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular",
                 "rounds":[{{"id":"R1","ops":[
                   {{"kind":"DELETION","start":601,"end":630}}]}}]}}"#
        );
        let v = call_ok(&req);
        assert!(v.bool_or("planned", false));
        assert!(v.get("final_product").is_none());
        let r = &v.get("rounds").unwrap().as_array().unwrap()[0];
        assert!(r.get("product").is_none(), "no sequence by default");
        // But the digest and the length are there, which is what a lineage
        // needs.
        assert_eq!(r.str_or("product_sha256", "").len(), 64);
        // 601..630 is 1-based inclusive, so it is 30 bases, not 29.
        assert_eq!(r.usize_or("product_bp", 0), 1170);
    }

    #[test]
    fn a_later_round_edits_the_previous_product() {
        let t = rng_dna(0xA3, 2400);
        let req = format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"INSERTION","at":1001,"bases":"ACGTACGTACGTACGTACGTACGTACGTAC"}}]}},
                 {{"id":"R2","template":"R1","ops":[{{"kind":"DELETION","start":1501,"end":1510}}]}}]}}"#
        );
        let v = call_ok(&req);
        assert!(v.bool_or("planned", false), "{}", v.to_json());
        let rounds = v.get("rounds").unwrap().as_array().unwrap();
        assert_eq!(rounds[1].str_or("template", ""), "R1");
        assert_eq!(rounds[1].usize_or("input_bp", 0), 2430);
        assert_eq!(
            rounds[1].str_or("input_sha256", ""),
            rounds[0].str_or("product_sha256", ""),
            "R2 starts from exactly the molecule R1 produced"
        );
        // 2400 + 30 inserted - 10 deleted (1501..1510 inclusive).
        assert_eq!(v.usize_or("final_bp", 0), 2420);
    }

    /// A stale coordinate is the error this mode is most prone to, and the
    /// expectation is what catches it.
    #[test]
    fn a_stale_coordinate_is_refused_with_its_own_code() {
        let t = rng_dna(0xA4, 2400);
        let here = &t[1200..1203];
        let req = format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"INSERTION","at":1001,"bases":"ACGTACGTACGTACGTACGTACGTACGTAC"}}]}},
                 {{"id":"R2","template":"R1","ops":[
                   {{"kind":"SUBSTITUTION","start":1201,"end":1203,"expect":"{here}","replacement":"TTT"}}]}}]}}"#
        );
        let v = call_ok(&req);
        assert!(!v.bool_or("planned", true));
        assert_eq!(v.str_or("refusal", ""), "STALE_COORDINATE");
        assert_eq!(v.str_or("round", ""), "R2");
        assert_eq!(v.str_or("op_kind", ""), "SUBSTITUTION");
        assert!(v.str_or("detail", "").contains("left over from an earlier version"));
    }

    /// A branching plan names no final molecule and checkpoints each branch.
    #[test]
    fn branches_get_checkpoints_and_no_final_molecule_is_named() {
        let t = rng_dna(0xA5, 2400);
        let req = format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"DELETION","start":101,"end":110}}]}},
                 {{"id":"R2a","template":"R1","ops":[{{"kind":"INSERTION","at":801,"bases":"ACGTACGTAC"}}]}},
                 {{"id":"R2b","template":"R1","ops":[{{"kind":"INSERTION","at":1601,"bases":"ACGTACGTACGTAC"}}]}}]}}"#
        );
        let v = call_ok(&req);
        assert!(v.bool_or("planned", false), "{}", v.to_json());
        assert!(!v.bool_or("single_product", true));
        assert_eq!(v.get("final_bp").unwrap().as_str(), None);
        let terminals: Vec<String> = v
            .get("terminals")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert_eq!(terminals, vec!["R2a", "R2b"]);
        let checkpoints = v.get("checkpoints").unwrap().as_array().unwrap();
        assert_eq!(checkpoints.len(), 2);
        for c in checkpoints {
            assert!(c.str_or("reason", "").contains("confirm by sequencing"));
        }
    }

    /// With a target, a single differing base fails the plan.
    #[test]
    fn a_target_must_match_to_the_base() {
        let t = rng_dna(0xA6, 1200);
        let plan_rounds = r#""rounds":[{"id":"R1","ops":[
            {"kind":"SUBSTITUTION","start":601,"end":603,"replacement":"TTT"}]}]"#;
        // Derive the target, then feed it back.
        let derived = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular",
                 "include_sequences":true,{plan_rounds}}}"#
        ));
        let target = derived.str_or("final_product", "");
        assert!(!target.is_empty());

        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular",
                 "target":"{target}","target_topology":"circular",{plan_rounds}}}"#
        ));
        let m = v.get("target").unwrap();
        assert!(m.bool_or("matched", false), "{}", v.to_json());
        assert_eq!(m.usize_or("rotation", 99), 0);

        // One base changed, and it fails.
        let mut spoiled: Vec<char> = target.chars().collect();
        spoiled[300] = if spoiled[300] == 'A' { 'G' } else { 'A' };
        let spoiled: String = spoiled.into_iter().collect();
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular",
                 "target":"{spoiled}","target_topology":"circular",{plan_rounds}}}"#
        ));
        let m = v.get("target").unwrap();
        assert!(!m.bool_or("matched", true));
        assert!(m.str_or("detail", "").contains("differ from the target"));
    }

    /// The repeat copy change is the operation the page could not do itself.
    #[test]
    fn a_repeat_copy_change_is_computed_and_ambiguity_is_refused() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let clean = format!("{}{}{}", rng_dna(0xB1, 400), motif.repeat(9), rng_dna(0xB2, 400));
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{clean}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"REPEAT_COPY_CHANGE","inside":441,"target_copies":7}}]}}]}}"#
        ));
        assert!(v.bool_or("planned", false), "{}", v.to_json());
        let r = &v.get("rounds").unwrap().as_array().unwrap()[0];
        assert_eq!(
            r.usize_or("product_bp", 0),
            clean.len() - 2 * motif.len()
        );
        assert!(r.get("descriptions").unwrap().as_array().unwrap()[0]
            .as_str()
            .unwrap()
            .contains("from 9 to 7 copies"));

        // A near-exact array is not decidable, and that is the refusal the
        // named operation exists to make possible.
        let mut array = motif.repeat(9);
        let spoil = 4 * motif.len() + 7;
        array.replace_range(spoil..spoil + 1, "G");
        let messy = format!("{}{}{}", rng_dna(0xB3, 400), array, rng_dna(0xB4, 400));
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{messy}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"REPEAT_COPY_CHANGE","inside":441,"target_copies":7}}]}}]}}"#
        ));
        assert!(!v.bool_or("planned", true));
        assert_eq!(v.str_or("refusal", ""), "AMBIGUOUS_TARGET_POSITION");
        assert!(v.str_or("detail", "").contains("explicit substitution"));
    }

    /// A tag that would shift the frame is refused when the frame is known.
    #[test]
    fn an_out_of_frame_tag_is_refused_and_a_terminal_tag_needs_a_frame() {
        let t = rng_dna(0xC1, 1200);
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"ADD_TAG","at":601,"tag":"CATCATCATCATCATCATCA",
                    "placement":"INTERNAL","frame":{{"start":301,"end":900}}}}]}}]}}"#
        ));
        assert!(!v.bool_or("planned", true));
        assert_eq!(v.str_or("refusal", ""), "FRAME_BROKEN");

        // A terminal tag needs the frame, because the engine will not guess
        // where the protein starts.
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"ADD_TAG","tag":"CATCATCATCATCATCAT",
                    "placement":"N_TERMINAL"}}]}}]}}"#
        ));
        assert!(!v.bool_or("planned", true));
        assert_eq!(v.str_or("refusal", ""), "FRAME_REQUIRED");

        // In frame, it goes in and the position comes from the frame.
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"ADD_TAG","tag":"CATCATCATCATCATCAT",
                    "placement":"N_TERMINAL","frame":{{"start":301,"end":900}}}}]}}]}}"#
        ));
        assert!(v.bool_or("planned", false), "{}", v.to_json());
        let r = &v.get("rounds").unwrap().as_array().unwrap()[0];
        let described = r.get("descriptions").unwrap().as_array().unwrap()[0]
            .as_str()
            .unwrap()
            .to_string();
        assert!(described.contains("at 304"), "{described}");
    }

    /// A protected feature is reported when edited.
    #[test]
    fn an_edit_inside_a_protected_feature_is_reported() {
        let t = rng_dna(0xD1, 2400);
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular",
                 "features":[{{"name":"AmpR","kind":"CDS","start":1101,"end":1900}}],
                 "rounds":[{{"id":"R1","ops":[
                   {{"kind":"DELETION","start":1201,"end":1230}}]}}]}}"#
        ));
        assert!(v.bool_or("planned", false), "{}", v.to_json());
        let hits = v.get("rounds").unwrap().as_array().unwrap()[0]
            .get("protected_hits")
            .unwrap()
            .as_array()
            .unwrap();
        assert_eq!(hits.len(), 1);
        assert!(hits[0].as_str().unwrap().contains("AmpR"));
    }

    /// A locked method that v1.6 does not support is refused by name, never
    /// swapped for one that is.
    #[test]
    fn a_retired_locked_method_is_refused_rather_than_replaced() {
        let t = rng_dna(0xD2, 1200);
        let text = call(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","method":"RE_T4_LIGATION","ops":[
                   {{"kind":"DELETION","start":101,"end":110}}]}}]}}"#
        ));
        let v = parse(&text).unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "UNSUPPORTED_METHOD");
        assert!(v.str_or("detail", "").contains("never swapped for another"));
    }

    #[test]
    fn a_looping_lineage_and_an_unknown_template_are_refused() {
        let t = rng_dna(0xD3, 1200);
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R2","template":"R1","ops":[{{"kind":"DELETION","start":101,"end":110}}]}}]}}"#
        ));
        assert_eq!(v.str_or("refusal", ""), "UNKNOWN_TEMPLATE");

        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"A","template":"B","ops":[{{"kind":"DELETION","start":101,"end":110}}]}},
                 {{"id":"B","template":"A","ops":[{{"kind":"DELETION","start":201,"end":210}}]}}]}}"#
        ));
        assert_eq!(v.str_or("refusal", ""), "LINEAGE_CYCLE");
    }

    /// A span may be given as `end` or as `length`, matching the shape
    /// `design_cloning` already uses, and the two must agree.
    #[test]
    fn a_span_can_be_given_as_an_end_or_a_length() {
        let t = rng_dna(0xF1, 1200);
        let by_end = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"DELETION","start":601,"end":630}}]}}]}}"#
        ));
        let by_length = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"DELETION","start":601,"length":30}}]}}]}}"#
        ));
        assert_eq!(by_end.usize_or("final_bp", 0), 1170);
        assert_eq!(
            by_end.get("rounds").unwrap().as_array().unwrap()[0].str_or("product_sha256", ""),
            by_length.get("rounds").unwrap().as_array().unwrap()[0].str_or("product_sha256", ""),
            "the two shapes must describe the same region"
        );

        // Both at once is refused rather than one silently winning.
        let v = parse(&call(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"DELETION","start":601,"end":630,"length":5}}]}}]}}"#
        )))
        .unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "BAD_COORDINATE");
        assert!(v.str_or("detail", "").contains("not both"));

        // And neither is refused too.
        let v = parse(&call(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"DELETION","start":601}}]}}]}}"#
        )))
        .unwrap();
        assert_eq!(v.str_or("error", ""), "BAD_COORDINATE");
    }

    #[test]
    fn coordinates_are_one_based_and_zero_is_refused() {
        let t = rng_dna(0xD4, 1200);
        let text = call(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"POINT_MUTATION","at":0,"to":"T"}}]}}]}}"#
        ));
        let v = parse(&text).unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "BAD_COORDINATE");
        assert!(v.str_or("detail", "").contains("1-based"));
    }

    #[test]
    fn an_unknown_operation_lists_the_ones_that_exist() {
        let t = rng_dna(0xD5, 600);
        let text = call(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"RECODE_EVERYTHING"}}]}}]}}"#
        ));
        let v = parse(&text).unwrap();
        assert_eq!(v.str_or("error", ""), "UNKNOWN_OPERATION");
        for kind in ["POINT_MUTATION", "REPEAT_COPY_CHANGE", "ADD_TAG"] {
            assert!(v.str_or("detail", "").contains(kind));
        }
    }

    #[test]
    fn the_menu_lists_all_nine_operations() {
        let v = call_ok(r#"{"op":"guided_ops"}"#);
        let ops: Vec<String> = v
            .get("ops")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert_eq!(ops.len(), 9);
        assert!(ops.contains(&"DOMAIN_SWAP".to_string()));
        assert!(v.str_or("note", "").contains("not decidable"));
    }

    /// Running the same plan twice gives the same digests.
    #[test]
    fn the_same_plan_gives_the_same_digests() {
        let t = rng_dna(0xE1, 2400);
        let req = format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"INSERTION","at":501,"bases":"ACGTACGTAC"}}]}},
                 {{"id":"R2","template":"R1","ops":[{{"kind":"DELETION","start":1501,"end":1531}}]}}]}}"#
        );
        assert_eq!(call(&req), call(&req));
    }

    /// Nothing-to-change is a refusal, not a round that did nothing.
    #[test]
    fn an_operation_that_changes_nothing_is_refused() {
        let t = rng_dna(0xE2, 1200);
        let here = &t[600..601];
        let v = call_ok(&format!(
            r#"{{"op":"guided_plan","source":"{t}","topology":"circular","rounds":[
                 {{"id":"R1","ops":[{{"kind":"POINT_MUTATION","at":601,"to":"{here}"}}]}}]}}"#
        ));
        assert!(!v.bool_or("planned", true));
        assert_eq!(v.str_or("refusal", ""), "NOTHING_TO_CHANGE");
    }
}
