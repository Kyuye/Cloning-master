//! `diversify_codons`, `approve_target` and `enzymes`.
//!
//! The boundary has to preserve the one property the crate is built around: a
//! recoded sequence is a **proposal**, not a target. So `diversify_codons`
//! returns the proposal's digest, the changes and the evaluation, and
//! **withholds the sequence by default**. Getting the sequence takes a second
//! call, `approve_target`, which echoes the digest and records who approved it
//! and why.
//!
//! That is `LOCK-007` at the boundary: the page cannot stumble into using a
//! diversified molecule as the project's target, because the one call that
//! yields it is the one that records the decision.

use codon::{
    diversify, enzyme, enzyme_names, ApprovalRefusal, CodingRegion, DiversifyParams,
    DiversifyRefusal, Goal, TargetApproval, UsageTable, TARGET_CHANGE_REQUIRED,
};
use dna_core::{Dna, Nuc, Topology};
use jsonio::{arr, b, n, num_usize, s, Value};
use std::collections::BTreeMap;

use crate::{fail, ok, round2};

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

fn bases_of(text: &str) -> Result<Vec<Nuc>, Value> {
    if text.trim().is_empty() {
        return Ok(Vec::new());
    }
    Ok(parse_dna(text, Topology::Linear)?.bases().to_vec())
}

fn region_of(request: &Value) -> Result<CodingRegion, Value> {
    let start = request.usize_or("start", 0);
    if start == 0 {
        return Err(fail(
            "BAD_COORDINATE",
            "'start' is 1-based, so 0 is not a position",
        ));
    }
    let end = match (request.get("end"), request.get("length")) {
        (Some(_), Some(_)) => {
            return Err(fail(
                "BAD_COORDINATE",
                "give either 'end' (1-based inclusive) or 'length', not both",
            ))
        }
        (None, Some(_)) => start - 1 + request.usize_or("length", 0),
        (Some(_), None) => request.usize_or("end", 0),
        (None, None) => {
            return Err(fail(
                "BAD_COORDINATE",
                "the coding region needs an 'end' (1-based inclusive) or a 'length'",
            ))
        }
    };
    if end <= start - 1 {
        return Err(fail("BAD_COORDINATE", "the region ends before it starts"));
    }
    Ok(CodingRegion { start: start - 1, end })
}

fn usage_of(request: &Value) -> Option<UsageTable> {
    let table = request.get("usage_table")?;
    let source = table.str_or("source", "");
    let entries = table.get("weights")?;
    let mut weights = BTreeMap::new();
    // An object of codon -> weight. Keys are uppercased so a lower-case table
    // is not silently ignored.
    if let Some(pairs) = entries.as_object() {
        for (codon, weight) in pairs {
            if let Some(w) = weight.as_f64() {
                weights.insert(codon.to_ascii_uppercase(), w);
            }
        }
    }
    if weights.is_empty() {
        return None;
    }
    Some(UsageTable { source, weights })
}

fn goal_of(request: &Value) -> Result<Goal, Value> {
    match request.str_or("goal", "").to_ascii_uppercase().as_str() {
        "REMOVE_SITE" => {
            // Either a named enzyme or an explicit recognition sequence.
            let name = request.str_or("enzyme", "");
            if !name.trim().is_empty() {
                let Some((canonical, recognition)) = enzyme(&name) else {
                    return Err(fail(
                        "UNKNOWN_ENZYME",
                        format!(
                            "'{name}' is not in the bundled enzyme list. Give its \
                             recognition sequence as 'recognition' instead, or pick \
                             one of: {}",
                            enzyme_names().join(", ")
                        ),
                    ));
                };
                return Ok(Goal::RemoveSite {
                    name: canonical.to_string(),
                    recognition,
                });
            }
            let recognition = bases_of(&request.str_or("recognition", ""))?;
            if recognition.is_empty() {
                return Err(fail(
                    "MISSING_RECOGNITION",
                    "removing a site needs an 'enzyme' name or a 'recognition' \
                     sequence",
                ));
            }
            Ok(Goal::RemoveSite {
                name: request.str_or("site_name", "the given site"),
                recognition,
            })
        }
        "BREAK_REPEAT" => Ok(Goal::BreakRepeat {
            max_identity: request.usize_or("max_identity", 15),
        }),
        "REDUCE_STRUCTURE" => Ok(Goal::ReduceStructure),
        "IMPROVE_USAGE" => Ok(Goal::ImproveUsage),
        other => Err(fail(
            "UNKNOWN_GOAL",
            format!(
                "'{other}' is not a recoding goal. Recoding changes the molecule the \
                 project is aiming at, so it is only done for a stated purpose: \
                 REMOVE_SITE, BREAK_REPEAT, REDUCE_STRUCTURE or IMPROVE_USAGE."
            ),
        )),
    }
}

fn params_of(request: &Value) -> DiversifyParams {
    let d = DiversifyParams::default();
    DiversifyParams {
        max_homopolymer: request.usize_or("max_homopolymer", d.max_homopolymer).clamp(3, 40),
        max_changed_codons: request
            .usize_or("max_changed_codons", d.max_changed_codons)
            .clamp(1, 2000),
        max_gc_drift: request.f64_or("max_gc_drift", d.max_gc_drift).clamp(0.5, 50.0),
        ..d
    }
}

fn refusal_code(refusal: &DiversifyRefusal) -> &'static str {
    match refusal {
        DiversifyRefusal::NotCodonAligned { .. } => "NOT_CODON_ALIGNED",
        DiversifyRefusal::EmptyRegion => "EMPTY_REGION",
        DiversifyRefusal::OutOfRange { .. } => "OUT_OF_RANGE",
        DiversifyRefusal::AmbiguousBases(_) => "AMBIGUOUS_BASES",
        DiversifyRefusal::NoSynonymsAvailable => "NO_SYNONYMS_AVAILABLE",
        DiversifyRefusal::AlreadyMet(_) => "NOTHING_TO_CHANGE",
        DiversifyRefusal::Unreachable { .. } => "GOAL_UNREACHABLE",
        DiversifyRefusal::BudgetExceeded { .. } => "BUDGET_EXCEEDED",
        DiversifyRefusal::UsageTableRequired => "USAGE_TABLE_REQUIRED",
        DiversifyRefusal::InternalStop(_) => "INTERNAL_STOP",
    }
}

pub fn op_diversify_codons(request: &Value) -> Value {
    let molecule = match parse_dna(
        &request.str_or("sequence", ""),
        topology_of(request, "topology"),
    ) {
        Ok(d) => d,
        Err(e) => return e,
    };
    let region = match region_of(request) {
        Ok(r) => r,
        Err(e) => return e,
    };
    let goal = match goal_of(request) {
        Ok(g) => g,
        Err(e) => return e,
    };
    let usage = usage_of(request);
    let params = params_of(request);
    let id = request.str_or("id", "ALT-1");

    let alternate = match diversify(
        &molecule,
        region,
        &goal,
        usage.as_ref(),
        &params,
        id,
    ) {
        Ok(a) => a,
        Err(refusal) => {
            let mut v = Value::obj();
            v.set("ok", b(true))
                .set("proposed", b(false))
                .set("refusal", s(refusal_code(&refusal)))
                .set("detail", s(refusal.to_string()));
            return v;
        }
    };

    let e = &alternate.evaluation;
    let labels = |items: &[String]| arr(items.iter().map(|x| s(x.clone())).collect());

    let mut evaluation = Value::obj();
    evaluation
        .set("protein_identical", b(e.protein_identical))
        .set("protein", s(e.protein.clone()))
        .set("sites_removed", labels(&e.sites_removed))
        .set("sites_introduced", labels(&e.sites_introduced))
        .set("motifs_removed", labels(&e.motifs_removed))
        .set("motifs_introduced", labels(&e.motifs_introduced))
        .set("splice_removed", labels(&e.splice_removed))
        .set("splice_introduced", labels(&e.splice_introduced))
        .set("gc_before", n(round2(e.gc_before)))
        .set("gc_after", n(round2(e.gc_after)))
        .set("longest_homopolymer_before", num_usize(e.longest_homopolymer_before))
        .set("longest_homopolymer_after", num_usize(e.longest_homopolymer_after))
        .set("inverted_repeats_before", num_usize(e.inverted_repeats_before))
        .set("inverted_repeats_after", num_usize(e.inverted_repeats_after))
        .set("longest_exact_repeat_before", num_usize(e.longest_exact_repeat_before))
        .set("longest_exact_repeat_after", num_usize(e.longest_exact_repeat_after))
        .set("longest_tandem_array_before", num_usize(e.longest_tandem_array_before))
        .set("longest_tandem_array_after", num_usize(e.longest_tandem_array_after))
        .set(
            "usage_before",
            e.usage_before.map(|x| n(round2(x))).unwrap_or(Value::Null),
        )
        .set(
            "usage_after",
            e.usage_after.map(|x| n(round2(x))).unwrap_or(Value::Null),
        )
        .set(
            "usage_source",
            e.usage_source.clone().map(s).unwrap_or(Value::Null),
        )
        .set("warnings", labels(&e.warnings))
        .set("caveat", s(e.caveat));

    let mut v = Value::obj();
    v.set("proposed", b(true))
        .set("id", s(alternate.id.clone()))
        .set("goal", s(alternate.goal.clone()))
        .set("status", s(alternate.status))
        .set("original_sha256", s(alternate.original_sha256.clone()))
        .set("proposed_sha256", s(alternate.proposed_sha256.clone()))
        .set("proposed_bp", num_usize(alternate.proposed_bp()))
        .set(
            "region",
            {
                let mut o = Value::obj();
                o.set("start", num_usize(alternate.region.start + 1))
                    .set("end", num_usize(alternate.region.end))
                    .set("codons", num_usize(alternate.region.codon_count()));
                o
            },
        )
        .set(
            "changes",
            arr(alternate
                .changes
                .iter()
                .map(|c| {
                    let mut o = Value::obj();
                    o.set("at", num_usize(c.at + 1))
                        .set("codon_index", num_usize(c.codon_index + 1))
                        .set("amino_acid", s(c.amino_acid.to_string()))
                        .set("from", s(c.from.clone()))
                        .set("to", s(c.to.clone()))
                        .set("bases_changed", num_usize(c.bases_changed))
                        .set(
                            "usage_before",
                            c.usage_before.map(|x| n(round2(x))).unwrap_or(Value::Null),
                        )
                        .set(
                            "usage_after",
                            c.usage_after.map(|x| n(round2(x))).unwrap_or(Value::Null),
                        );
                    o
                })
                .collect()),
        )
        .set("evaluation", evaluation)
        // The sequence is deliberately not here. It is a proposal, and the
        // only call that yields the molecule is the one that records who
        // accepted it as the project's new target.
        .set(
            "note",
            s("This is an alternate target, not the target. The protein is \
               unchanged and the DNA is not, so it cannot pass against the \
               original target and must not be treated as if it had. Call \
               approve_target with this proposed_sha256, an approver and a \
               reason to adopt it."),
        );
    ok(v)
}

/// Adopts a proposal as the project's target.
///
/// The recoding is recomputed here from the same inputs rather than the page
/// sending a sequence to be rubber-stamped: an approval has to be for what the
/// engine produces, and the digest is checked against it.
pub fn op_approve_target(request: &Value) -> Value {
    let molecule = match parse_dna(
        &request.str_or("sequence", ""),
        topology_of(request, "topology"),
    ) {
        Ok(d) => d,
        Err(e) => return e,
    };
    let region = match region_of(request) {
        Ok(r) => r,
        Err(e) => return e,
    };
    let goal = match goal_of(request) {
        Ok(g) => g,
        Err(e) => return e,
    };
    let usage = usage_of(request);
    let params = params_of(request);

    let alternate = match diversify(
        &molecule,
        region,
        &goal,
        usage.as_ref(),
        &params,
        request.str_or("id", "ALT-1"),
    ) {
        Ok(a) => a,
        Err(refusal) => {
            return fail(
                refusal_code(&refusal),
                format!(
                    "the recoding could not be reproduced, so there is nothing to \
                     approve: {refusal}"
                ),
            )
        }
    };

    let approval = TargetApproval {
        approved_sha256: request.str_or("approved_sha256", ""),
        approved_by: request.str_or("approved_by", ""),
        reason: request.str_or("reason", ""),
        date_local: request.str_or("date_local", ""),
    };

    match alternate.approve(approval) {
        Ok(approved) => {
            let mut v = Value::obj();
            v.set("approved", b(true))
                .set("alternate_id", s(approved.alternate_id.clone()))
                .set("derived_from_sha256", s(approved.derived_from_sha256.clone()))
                .set("target_sha256", s(approved.approval.approved_sha256.clone()))
                .set("approved_by", s(approved.approval.approved_by.clone()))
                .set("reason", s(approved.approval.reason.clone()))
                .set("date_local", s(approved.approval.date_local.clone()))
                .set("target_bp", num_usize(approved.sequence.len()))
                .set(
                    "target_topology",
                    s(if approved.sequence.is_circular() {
                        "circular"
                    } else {
                        "linear"
                    }),
                )
                // Now, and only now, the sequence.
                .set("target", s(approved.sequence.to_string_upper()))
                .set(
                    "note",
                    s("This is now a new project target, recorded against the \
                       approver and the reason. The design must be re-verified \
                       against it: a pass against the previous target says nothing \
                       about this molecule."),
                );
            ok(v)
        }
        Err(refusal) => {
            let code = match refusal {
                ApprovalRefusal::DigestMismatch { .. } => "DIGEST_MISMATCH",
                ApprovalRefusal::MissingField(_) => "MISSING_FIELD",
            };
            fail(code, refusal.to_string())
        }
    }
}

/// The bundled enzyme list, so the page need not hard-code it.
pub fn op_enzymes() -> Value {
    let mut v = Value::obj();
    v.set("enzymes", arr(enzyme_names().into_iter().map(s).collect()))
        .set("status_when_proposed", s(TARGET_CHANGE_REQUIRED))
        .set("caveat", s(codon::DISCLAIMER));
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

    /// A plasmid whose coding region carries an EcoRI site.
    fn with_site() -> (String, usize, usize) {
        let region = "ATGAAAGAATTCAAAGGGTTTCCCAAAGGG";
        assert_eq!(region.len() % 3, 0);
        let left = rng_dna(0xA1, 300);
        let right = rng_dna(0xA2, 300);
        let sequence = format!("{left}{region}{right}");
        (sequence, 301, 300 + region.len())
    }

    /// The defining behaviour: a proposal, and no sequence with it.
    #[test]
    fn a_proposal_withholds_the_sequence_and_says_it_is_not_the_target() {
        let (sequence, start, end) = with_site();
        let v = call_ok(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"REMOVE_SITE","enzyme":"EcoRI"}}"#
        ));
        assert!(v.bool_or("proposed", false), "{}", v.to_json());
        assert_eq!(v.str_or("status", ""), "TARGET_CHANGE_REQUIRED");
        assert_eq!(v.str_or("proposed_sha256", "").len(), 64);
        assert_ne!(
            v.str_or("proposed_sha256", ""),
            v.str_or("original_sha256", "")
        );

        // No sequence anywhere in the response.
        assert!(v.get("target").is_none());
        assert!(v.get("sequence").is_none());
        assert!(v.get("proposed_sequence").is_none());
        assert!(v.str_or("note", "").contains("not the target"));
        assert!(v.str_or("note", "").contains("cannot pass against the original"));

        // The protein is reported as unchanged, and the change list is small.
        let e = v.get("evaluation").unwrap();
        assert!(e.bool_or("protein_identical", false));
        assert!(!e.str_or("protein", "").is_empty());
        let removed = e.get("sites_removed").unwrap().as_array().unwrap();
        assert!(
            removed.iter().any(|x| x.as_str().unwrap().contains("EcoRI")),
            "{removed:?}"
        );
        let changes = v.get("changes").unwrap().as_array().unwrap();
        assert!(!changes.is_empty() && changes.len() <= 2);
        for c in changes {
            assert_eq!(c.str_or("from", "").len(), 3);
            assert_eq!(c.str_or("to", "").len(), 3);
            assert_ne!(c.str_or("from", ""), c.str_or("to", ""));
        }
        assert!(e.str_or("caveat", "").contains("not exhaustive"));
    }

    /// Approval is the only route to the sequence, and it needs the digest.
    #[test]
    fn only_an_approval_yields_the_sequence() {
        let (sequence, start, end) = with_site();
        let common = format!(
            r#""sequence":"{sequence}","topology":"circular","start":{start},
               "end":{end},"goal":"REMOVE_SITE","enzyme":"EcoRI""#
        );
        let proposal = call_ok(&format!(r#"{{"op":"diversify_codons",{common}}}"#));
        let digest = proposal.str_or("proposed_sha256", "");

        // A wrong digest is refused.
        let v = parse(&call(&format!(
            r#"{{"op":"approve_target",{common},"approved_sha256":"{}",
                 "approved_by":"researcher","reason":"the digest blocks the plan",
                 "date_local":"2026-10-28"}}"#,
            proposal.str_or("original_sha256", "")
        )))
        .unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "DIGEST_MISMATCH");
        assert!(v.str_or("detail", "").contains("sequence that was reviewed"));

        // No approver, no reason, no date: each refused.
        for (field, value) in [
            ("approved_by", ""),
            ("reason", ""),
            ("date_local", ""),
        ] {
            let v = parse(&call(&format!(
                r#"{{"op":"approve_target",{common},"approved_sha256":"{digest}",
                     "approved_by":"{}","reason":"{}","date_local":"{}"}}"#,
                if field == "approved_by" { value } else { "researcher" },
                if field == "reason" { value } else { "a reason" },
                if field == "date_local" { value } else { "2026-10-28" },
            )))
            .unwrap();
            assert_eq!(v.str_or("error", ""), "MISSING_FIELD", "{field} should be required");
        }

        // With everything right, the sequence comes back.
        let v = call_ok(&format!(
            r#"{{"op":"approve_target",{common},"approved_sha256":"{digest}",
                 "approved_by":"researcher","reason":"EcoRI is needed for the digest",
                 "date_local":"2026-10-28"}}"#
        ));
        assert!(v.bool_or("approved", false));
        let target = v.str_or("target", "");
        assert_eq!(target.len(), sequence.len());
        assert_ne!(target, sequence, "it really is a different molecule");
        assert_eq!(v.str_or("target_sha256", ""), digest);
        assert_eq!(v.str_or("approved_by", ""), "researcher");
        assert!(v.str_or("note", "").contains("must be re-verified"));
        assert!(v.str_or("note", "").contains("says nothing about this molecule"));
    }

    /// A recoding has to be for a purpose: diversification without one is
    /// churn, and every changed base costs money and sequencing.
    #[test]
    fn a_recoding_without_a_goal_is_refused() {
        let (sequence, start, end) = with_site();
        let v = parse(&call(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end}}}"#
        )))
        .unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "UNKNOWN_GOAL");
        assert!(v.str_or("detail", "").contains("only done for a stated purpose"));
    }

    #[test]
    fn an_unknown_enzyme_lists_the_ones_that_are_known() {
        let (sequence, start, end) = with_site();
        let v = parse(&call(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"REMOVE_SITE","enzyme":"FooRI"}}"#
        )))
        .unwrap();
        assert_eq!(v.str_or("error", ""), "UNKNOWN_ENZYME");
        assert!(v.str_or("detail", "").contains("EcoRI"));
        assert!(v.str_or("detail", "").contains("recognition"));
    }

    /// An explicit recognition sequence works without a named enzyme.
    #[test]
    fn a_recognition_sequence_can_be_given_directly() {
        let (sequence, start, end) = with_site();
        let v = call_ok(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"REMOVE_SITE",
                 "recognition":"GAATTC","site_name":"my site"}}"#
        ));
        assert!(v.bool_or("proposed", false), "{}", v.to_json());
    }

    #[test]
    fn improving_usage_needs_a_table_and_uses_it_when_given() {
        let region = format!("ATG{}", "AAA".repeat(10));
        let sequence = format!("{}{region}{}", rng_dna(0xB1, 300), rng_dna(0xB2, 300));
        let start = 301;
        let end = 300 + region.len();

        let v = call_ok(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"IMPROVE_USAGE"}}"#
        ));
        assert!(!v.bool_or("proposed", true));
        assert_eq!(v.str_or("refusal", ""), "USAGE_TABLE_REQUIRED");
        assert!(v.str_or("detail", "").contains("not evidence about yours"));

        let v = call_ok(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"IMPROVE_USAGE",
                 "usage_table":{{"source":"lab 2026-09",
                   "weights":{{"AAA":0.2,"AAG":0.8,"ATG":1.0}}}}}}"#
        ));
        assert!(v.bool_or("proposed", false), "{}", v.to_json());
        let e = v.get("evaluation").unwrap();
        assert_eq!(e.str_or("usage_source", ""), "lab 2026-09");
        assert!(e.f64_or("usage_after", 0.0) > e.f64_or("usage_before", 1.0));
        let changes = v.get("changes").unwrap().as_array().unwrap();
        assert_eq!(changes.len(), 10);
        assert_eq!(changes[0].str_or("from", ""), "AAA");
        assert_eq!(changes[0].str_or("to", ""), "AAG");
        assert_eq!(changes[0].str_or("amino_acid", ""), "K");
    }

    #[test]
    fn a_region_that_is_not_whole_codons_is_refused() {
        let (sequence, start, _) = with_site();
        let v = call_ok(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"length":20,"goal":"REDUCE_STRUCTURE"}}"#
        ));
        assert!(!v.bool_or("proposed", true));
        assert_eq!(v.str_or("refusal", ""), "NOT_CODON_ALIGNED");
    }

    #[test]
    fn asking_to_remove_a_site_that_is_absent_is_refused() {
        let (sequence, start, end) = with_site();
        let v = call_ok(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"REMOVE_SITE","enzyme":"NotI"}}"#
        ));
        assert!(!v.bool_or("proposed", true));
        assert_eq!(v.str_or("refusal", ""), "NOTHING_TO_CHANGE");
        assert!(v.str_or("detail", "").contains("no NotI site"));
    }

    /// Met and Trp have one codon each, so a region of them cannot be recoded.
    #[test]
    fn a_region_with_no_synonyms_is_refused() {
        let region = "ATGTGG".repeat(8);
        let sequence = format!("{}{region}{}", rng_dna(0xC1, 300), rng_dna(0xC2, 300));
        let v = call_ok(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":301,"end":{},"goal":"REDUCE_STRUCTURE"}}"#,
            300 + region.len()
        ));
        assert!(!v.bool_or("proposed", true));
        assert_eq!(v.str_or("refusal", ""), "NO_SYNONYMS_AVAILABLE");
    }

    #[test]
    fn the_enzyme_list_is_exposed_with_the_caveat() {
        let v = call_ok(r#"{"op":"enzymes"}"#);
        let names: Vec<String> = v
            .get("enzymes")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect();
        assert!(names.len() >= 20);
        assert!(names.contains(&"EcoRI".to_string()));
        assert_eq!(v.str_or("status_when_proposed", ""), "TARGET_CHANGE_REQUIRED");
        assert!(v.str_or("caveat", "").contains("not exhaustive"));
    }

    /// Nothing in the proposal response can be mistaken for a gate verdict.
    #[test]
    fn a_proposal_carries_no_verdict() {
        let (sequence, start, end) = with_site();
        let text = call(&format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"REMOVE_SITE","enzyme":"EcoRI"}}"#
        ));
        assert!(!text.contains("PASS"), "{text}");
        assert!(!text.contains("\"verdict\""));
        assert!(!text.contains("order_ready"));
    }

    /// The same request twice gives the same proposal, digest included.
    #[test]
    fn a_proposal_is_reproducible() {
        let (sequence, start, end) = with_site();
        let req = format!(
            r#"{{"op":"diversify_codons","sequence":"{sequence}","topology":"circular",
                 "start":{start},"end":{end},"goal":"REMOVE_SITE","enzyme":"EcoRI"}}"#
        );
        assert_eq!(call(&req), call(&req));
    }
}
