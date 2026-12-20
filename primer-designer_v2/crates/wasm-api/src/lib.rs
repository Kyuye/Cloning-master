//! The WASM boundary: a JSON-in, JSON-out call interface.
//!
//! There is no `wasm-bindgen` here, and no generated JavaScript glue. The
//! module exports four C functions and the host copies bytes in and out of the
//! WASM linear memory itself. That keeps the workspace free of third-party code
//! and makes the entire boundary auditable by reading this file plus the small
//! loader in `web/`.
//!
//! The only `unsafe` in the workspace lives here, confined to turning a
//! host-supplied `(pointer, length)` into a slice. Everything that touches
//! sequence data is safe, `#![forbid(unsafe_code)]` Rust in the other crates.
//!
//! **This module never performs I/O.** It has no network, filesystem, clock or
//! randomness access, by construction: `wasm32-unknown-unknown` provides no
//! syscalls, and nothing is imported. A design is a pure function of its
//! request, which is what makes the results reproducible and what guarantees a
//! sequence cannot leave the page.

mod cloning_ops;
mod diff_ops;
mod freeze_ops;
mod codon_ops;
mod guided_ops;
mod rank_ops;
mod repeat_ops;

use std::cell::RefCell;

use dna_core::{Dna, Strand, Topology};
use fileio::import_auto;
use jsonio::{arr, b, num_usize, parse, s, Value};
use primer_design::{
    build_primer, design_pairs, evaluate_pair, Constraints, Pair, Primer, Severity,
};
use primer_thermo::Conditions;

pub const ENGINE_VERSION: &str = "0.1.0";
/// Identifies the rule set these results were produced under, so a design can
/// be reproduced later (PRD section 10).
pub const RULESET_VERSION: &str = "lab-rev2-v1.6";

thread_local! {
    /// Buffer holding the most recent response. The host reads it via
    /// [`response_ptr`] immediately after a call, before making another.
    static RESPONSE: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Reserves `len` bytes for the host to write a request into.
#[no_mangle]
pub extern "C" fn allocate(len: usize) -> *mut u8 {
    let mut buf = Vec::<u8>::with_capacity(len);
    let ptr = buf.as_mut_ptr();
    // Ownership passes to the host until it calls `deallocate`.
    core::mem::forget(buf);
    ptr
}

/// Releases a buffer previously returned by [`allocate`].
///
/// # Safety
/// `ptr` must come from [`allocate`] with the same `len`, and must not have
/// been released already.
#[no_mangle]
pub unsafe extern "C" fn deallocate(ptr: *mut u8, len: usize) {
    if !ptr.is_null() && len > 0 {
        drop(Vec::from_raw_parts(ptr, 0, len));
    }
}

/// Handles one request and returns the response length in bytes.
///
/// # Safety
/// `ptr` must point to `len` initialised bytes inside this module's memory.
#[no_mangle]
pub unsafe extern "C" fn handle(ptr: *const u8, len: usize) -> usize {
    let request = if ptr.is_null() || len == 0 {
        &[][..]
    } else {
        core::slice::from_raw_parts(ptr, len)
    };
    let text = core::str::from_utf8(request).unwrap_or("");
    let response = dispatch(text).to_json();
    RESPONSE.with(|r| {
        let mut r = r.borrow_mut();
        r.clear();
        r.extend_from_slice(response.as_bytes());
        r.len()
    })
}

/// Pointer to the response written by the last [`handle`] call.
#[no_mangle]
pub extern "C" fn response_ptr() -> *const u8 {
    RESPONSE.with(|r| r.borrow().as_ptr())
}

/// Routes a request. Unknown operations are reported, never guessed at.
fn dispatch(text: &str) -> Value {
    let request = match parse(text) {
        Ok(v) => v,
        Err(e) => return fail("BAD_REQUEST", e.to_string()),
    };
    match request.str_or("op", "").as_str() {
        "version" => version(),
        "import" => op_import(&request),
        "design_pcr" => op_design_pcr(&request),
        "evaluate_pair" => op_evaluate_pair(&request),
        "design_cloning" => cloning_ops::op_design_cloning(&request),
        "compare_sequences" => diff_ops::op_compare_sequences(&request),
        "freeze_design" => freeze_ops::op_freeze_design(&request),
        "export_workbook" => freeze_ops::op_export_workbook(&request),
        "methods" => freeze_ops::op_methods(),
        "analyse_repeats" => repeat_ops::op_analyse_repeats(&request),
        "rank_strategies" => rank_ops::op_rank_strategies(&request),
        "guided_plan" => guided_ops::op_guided_plan(&request),
        "guided_ops" => guided_ops::op_guided_ops(),
        "diversify_codons" => codon_ops::op_diversify_codons(&request),
        "approve_target" => codon_ops::op_approve_target(&request),
        "enzymes" => codon_ops::op_enzymes(),
        other => fail("UNKNOWN_OP", format!("unsupported operation '{other}'")),
    }
}

pub(crate) fn ok(mut body: Value) -> Value {
    body.set("ok", b(true));
    body
}

pub(crate) fn fail(code: &str, detail: impl Into<String>) -> Value {
    let mut v = Value::obj();
    v.set("ok", b(false))
        .set("error", s(code))
        .set("detail", s(detail.into()));
    v
}

fn version() -> Value {
    let mut v = Value::obj();
    v.set("engine_version", s(ENGINE_VERSION))
        .set("ruleset_version", s(RULESET_VERSION))
        // Stated so the UI can show it, and asserted by the offline test suite.
        .set("network_access", b(false));
    ok(v)
}

fn topology_of(request: &Value, key: &str) -> Option<Topology> {
    match request.str_or(key, "").as_str() {
        "circular" => Some(Topology::Circular),
        "linear" => Some(Topology::Linear),
        _ => None,
    }
}

fn op_import(request: &Value) -> Value {
    let text = request.str_or("text", "");
    match import_auto(&text, topology_of(request, "topology")) {
        Err(e) => fail("IMPORT_FAILED", e.to_string()),
        Ok(imported) => {
            let mut v = Value::obj();
            v.set("name", s(imported.name))
                .set("length", num_usize(imported.dna.len()))
                .set(
                    "topology",
                    s(if imported.dna.is_circular() { "circular" } else { "linear" }),
                )
                .set("sequence", s(imported.dna.to_string_upper()))
                .set("gc_percent", jsonio::n(imported.dna.gc_fraction() * 100.0))
                .set("has_ambiguity", b(imported.dna.has_ambiguity()))
                .set(
                    "features",
                    arr(imported
                        .features
                        .iter()
                        .map(|f| {
                            let mut o = Value::obj();
                            // Converted to 1-based inclusive for display, per
                            // PRD section 2.
                            o.set("name", s(f.name.clone()))
                                .set("kind", s(f.kind.as_str()))
                                .set("start", num_usize(f.start + 1))
                                .set("end", num_usize(f.end))
                                .set("strand", s(strand_name(f.strand)))
                                .set("protected", b(f.is_protected()));
                            o
                        })
                        .collect()),
                )
                .set(
                    "warnings",
                    arr(imported.warnings.iter().map(|w| s(w.to_string())).collect()),
                );
            ok(v)
        }
    }
}

fn strand_name(st: Strand) -> &'static str {
    match st {
        Strand::Plus => "plus",
        Strand::Minus => "minus",
    }
}

/// Reads the optional constraint overrides, falling back to the lab defaults.
pub(crate) fn constraints_of(request: &Value) -> Constraints {
    let d = Constraints::default();
    let Some(c) = request.get("constraints") else {
        return d;
    };
    let cond = Conditions {
        monovalent_mm: c.f64_or("monovalent_mm", d.conditions.monovalent_mm),
        divalent_mm: c.f64_or("divalent_mm", d.conditions.divalent_mm),
        dntp_mm: c.f64_or("dntp_mm", d.conditions.dntp_mm),
        primer_nm: c.f64_or("primer_nm", d.conditions.primer_nm),
    };
    Constraints {
        core_len_min: c.usize_or("core_len_min", d.core_len_min).clamp(8, 60),
        core_len_max: c.usize_or("core_len_max", d.core_len_max).clamp(8, 60),
        tm_preferred: (
            c.f64_or("tm_preferred_min", d.tm_preferred.0),
            c.f64_or("tm_preferred_max", d.tm_preferred.1),
        ),
        tm_fallback: (
            c.f64_or("tm_fallback_min", d.tm_fallback.0),
            c.f64_or("tm_fallback_max", d.tm_fallback.1),
        ),
        tm_conditional: (
            c.f64_or("tm_conditional_min", d.tm_conditional.0),
            c.f64_or("tm_conditional_max", d.tm_conditional.1),
        ),
        delta_preferred: c.f64_or("delta_preferred", d.delta_preferred),
        delta_fallback: c.f64_or("delta_fallback", d.delta_fallback),
        delta_conditional: c.f64_or("delta_conditional", d.delta_conditional),
        gc_min: c.f64_or("gc_min", d.gc_min),
        gc_max: c.f64_or("gc_max", d.gc_max),
        max_hairpin_tm: c.f64_or("max_hairpin_tm", d.max_hairpin_tm),
        min_dimer_dg: c.f64_or("min_dimer_dg", d.min_dimer_dg),
        max_oligo_len: c.usize_or("max_oligo_len", d.max_oligo_len),
        conditions: cond,
    }
}

fn template_of(request: &Value) -> Result<Dna, Value> {
    let text = request.str_or("template", "");
    let topology = topology_of(request, "topology").unwrap_or(Topology::Linear);
    Dna::parse(&text, topology).map_err(|e| fail("BAD_TEMPLATE", e.to_string()))
}

fn op_design_pcr(request: &Value) -> Value {
    let template = match template_of(request) {
        Ok(t) => t,
        Err(e) => return e,
    };
    // The UI speaks 1-based inclusive; internals are 0-based half-open.
    let start_1 = request.usize_or("region_start", 1).max(1);
    let end_1 = request.usize_or("region_end", template.len());
    if end_1 < start_1 {
        return fail(
            "BAD_REGION",
            "the region end is before its start; check the coordinates",
        );
    }
    let (start, end) = (start_1 - 1, end_1);
    if end > template.len() {
        return fail(
            "BAD_REGION",
            format!(
                "region ends at {end_1} but the template is {} bp",
                template.len()
            ),
        );
    }
    let k = constraints_of(request);
    if k.core_len_min > k.core_len_max {
        return fail("BAD_CONSTRAINTS", "minimum core length exceeds the maximum");
    }
    let shift = request.usize_or("shift", 5).min(40);
    let want = request.usize_or("max_results", 10).clamp(1, 60);

    let pairs = design_pairs(&template, start, end, shift, &k, want);
    let passing = pairs.iter().filter(|p| p.passes_gate1()).count();

    let mut v = Value::obj();
    v.set("engine_version", s(ENGINE_VERSION))
        .set("ruleset_version", s(RULESET_VERSION))
        .set("template_length", num_usize(template.len()))
        .set("requested_bp", num_usize(end - start))
        .set("candidate_count", num_usize(pairs.len()))
        .set("gate1_passing", num_usize(passing))
        .set(
            "candidates",
            arr(pairs.iter().map(|p| pair_json(p, &template)).collect()),
        );
    // When nothing passes, say so explicitly rather than letting the UI infer
    // success from a non-empty list (PRD section 17.3).
    if passing == 0 {
        v.set("status", s("NO_FEASIBLE_CANDIDATE")).set(
            "status_detail",
            s("No candidate passed Gate 1. Widen the search window, move the \
               region boundaries, or choose a different cloning route; the \
               findings on each candidate state why it failed."),
        );
    } else {
        v.set("status", s("CANDIDATES_PRECHECKED"));
    }
    ok(v)
}

fn op_evaluate_pair(request: &Value) -> Value {
    let template = match template_of(request) {
        Ok(t) => t,
        Err(e) => return e,
    };
    let k = constraints_of(request);

    let fwd = match user_primer(request, "forward", &template, Strand::Plus, &k) {
        Ok(p) => p,
        Err(e) => return e,
    };
    let rev = match user_primer(request, "reverse", &template, Strand::Minus, &k) {
        Ok(p) => p,
        Err(e) => return e,
    };
    let intended = request.get("intended_bp").and_then(|x| x.as_usize());

    let pair = evaluate_pair(fwd, rev, &template, intended, &k);
    let mut v = Value::obj();
    v.set("engine_version", s(ENGINE_VERSION))
        .set("ruleset_version", s(RULESET_VERSION))
        .set("candidate", pair_json(&pair, &template))
        // A user-supplied primer is re-checked from scratch; being hand-entered
        // never exempts it from validation (PRD section 10-B).
        .set("revalidated_from_sequence", b(true));
    ok(v)
}

/// Builds a primer from a user-entered oligo sequence.
///
/// The oligo is split into a 3' core that matches the template and a 5' tail
/// that does not, by finding the longest 3' suffix with an exact template site.
/// This is what lets a tailed In-Fusion or SDM primer be graded on its
/// annealing core rather than on the whole oligo.
fn user_primer(
    request: &Value,
    key: &str,
    template: &Dna,
    strand: Strand,
    k: &Constraints,
) -> Result<Primer, Value> {
    let text = request.str_or(key, "");
    if text.trim().is_empty() {
        return Err(fail("MISSING_PRIMER", format!("no {key} primer sequence given")));
    }
    let oligo = Dna::parse(&text, Topology::Linear)
        .map_err(|e| fail("BAD_PRIMER", format!("{key} primer: {e}")))?;
    let bases = oligo.bases();

    // Longest 3' suffix that has an exact site on the template, searched from
    // the longest down so a tail is never mistaken for part of the core.
    let min_core = 10usize.min(bases.len());
    for core_len in (min_core..=bases.len()).rev() {
        let core = &bases[bases.len() - core_len..];
        let sites = specificity::find_hits(core, template, &specificity::SearchParams::exact());
        let Some(site) = sites.iter().find(|h| h.strand == strand) else {
            continue;
        };
        let tail = &bases[..bases.len() - core_len];
        if let Some(mut p) = build_primer(
            template,
            site.start,
            core_len,
            strand,
            tail,
            &k.conditions,
        ) {
            // Preserve exactly what the user typed, in case normalisation
            // differed.
            p.full = bases.to_vec();
            return Ok(p);
        }
    }
    Err(fail(
        "PRIMER_NOT_ON_TEMPLATE",
        format!(
            "the {key} primer has no exact annealing site on this template in the \
             {} orientation; check the sequence and its direction",
            strand_name(strand)
        ),
    ))
}

fn pair_json(p: &Pair, template: &Dna) -> Value {
    let mut v = Value::obj();
    v.set("tier", s(p.tier.as_str()))
        .set("delta_tm", jsonio::n(round2(p.delta_tm)))
        .set("passes_gate1", b(p.passes_gate1()))
        .set("requires_approval", b(p.tier.requires_explicit_approval()))
        .set("order_ready_possible", b(p.tier.can_be_order_ready()))
        .set("forward", primer_json(&p.forward, template))
        .set("reverse", primer_json(&p.reverse, template))
        .set("heterodimer_dg", jsonio::n(round2(p.heterodimer.dg)))
        .set(
            "heterodimer_three_prime_pairs",
            num_usize(p.heterodimer.three_prime_pairs),
        )
        .set(
            "intended_bp",
            p.intended_bp.map(num_usize).unwrap_or(Value::Null),
        )
        .set(
            "products",
            arr(p
                .products
                .iter()
                .map(|pr| {
                    let mut o = Value::obj();
                    o.set("bp", num_usize(pr.template_bp))
                        .set("start", num_usize(pr.start + 1))
                        .set("spans_origin", b(pr.spans_origin))
                        .set("mismatches", num_usize(pr.total_mismatches()))
                        .set(
                            "intended",
                            b(p.intended_bp == Some(pr.template_bp)),
                        );
                    o
                })
                .collect()),
        )
        .set(
            "findings",
            arr(p
                .findings
                .iter()
                .map(|f| {
                    let mut o = Value::obj();
                    o.set(
                        "severity",
                        s(match f.severity {
                            Severity::Hard => "hard",
                            Severity::Soft => "soft",
                        }),
                    )
                    .set("code", s(f.code))
                    .set("detail", s(f.detail.clone()));
                    o
                })
                .collect()),
        );
    v
}

fn primer_json(p: &Primer, template: &Dna) -> Value {
    let sites = specificity::find_hits(&p.core, template, &specificity::SearchParams::exact());
    let mut v = Value::obj();
    v.set("sequence_5to3", s(p.sequence()))
        .set("length", num_usize(p.len()))
        .set("core_5to3", s(p.core_sequence()))
        .set("core_length", num_usize(p.core.len()))
        .set("tail_5to3", s(p.tail_sequence()))
        .set("tail_length", num_usize(p.tail.len()))
        // The number that decides the tier: the core's Tm, not the oligo's.
        .set("tm_core", jsonio::n(round2(p.tm_core)))
        .set("gc_percent", jsonio::n(round1(p.gc_core * 100.0)))
        .set("gc_clamp", num_usize(p.gc_clamp))
        .set("strand", s(strand_name(p.strand)))
        .set("binding_start", num_usize(p.core_start + 1))
        .set("binding_end", num_usize(p.core_end))
        .set("exact_site_count", num_usize(sites.len()))
        .set("hairpin_dg", jsonio::n(round2(p.hairpin.dg)))
        .set(
            "hairpin_tm",
            p.hairpin.tm.map(|t| jsonio::n(round2(t))).unwrap_or(Value::Null),
        )
        .set("homodimer_dg", jsonio::n(round2(p.homodimer.dg)))
        .set(
            "homodimer_three_prime_pairs",
            num_usize(p.homodimer.three_prime_pairs),
        );
    v
}

fn round1(x: f64) -> f64 {
    (x * 10.0).round() / 10.0
}

pub(crate) fn round2(x: f64) -> f64 {
    (x * 100.0).round() / 100.0
}

/// Convenience for native tests and the offline harness: run a request without
/// going through the pointer interface.
pub fn call(request_json: &str) -> String {
    dispatch(request_json).to_json()
}

/// Reverse complement of a sequence string, exposed for the UI's convenience so
/// it never has to implement sequence logic in JavaScript.
pub fn reverse_complement(text: &str) -> Option<String> {
    let d = Dna::parse(text, Topology::Linear).ok()?;
    Some(d.reverse_complement().to_string_upper())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call_ok(req: &str) -> Value {
        let text = call(req);
        let v = parse(&text).expect("response is JSON");
        assert_eq!(
            v.bool_or("ok", false),
            true,
            "request failed: {} -> {}",
            req,
            text
        );
        v
    }

    #[test]
    fn version_reports_engine_ruleset_and_no_network() {
        let v = call_ok(r#"{"op":"version"}"#);
        assert_eq!(v.str_or("engine_version", ""), ENGINE_VERSION);
        assert_eq!(v.str_or("ruleset_version", ""), RULESET_VERSION);
        assert_eq!(v.bool_or("network_access", true), false);
    }

    #[test]
    fn malformed_and_unknown_requests_are_reported_not_guessed() {
        for (req, code) in [
            ("{not json", "BAD_REQUEST"),
            (r#"{"op":"frobnicate"}"#, "UNKNOWN_OP"),
            (r#"{}"#, "UNKNOWN_OP"),
        ] {
            let v = parse(&call(req)).unwrap();
            assert_eq!(v.bool_or("ok", true), false, "{req}");
            assert_eq!(v.str_or("error", ""), code, "{req}");
        }
    }

    /// An error must never carry the sequence back out, because responses are
    /// the one thing that crosses out of the engine.
    #[test]
    fn errors_do_not_echo_the_sequence() {
        let secret = "ATGCGTACGTTGACCTGTAAXX";
        let req = format!(r#"{{"op":"import","text":"{secret}"}}"#);
        let text = call(&req);
        let v = parse(&text).unwrap();
        assert_eq!(v.bool_or("ok", true), false);
        assert!(
            !text.contains("ATGCGTACGT"),
            "the response leaked sequence: {text}"
        );
    }

    #[test]
    fn import_reads_genbank_topology_and_features() {
        let gb = "LOCUS       pX    40 bp  DNA  circular\n\
                  FEATURES             Location/Qualifiers\n\
                  \x20    CDS             6..17\n\
                  \x20                    /label=\"tagA\"\n\
                  ORIGIN\n\
                  \x20       1 atgcgatgca tgcatgcatg catgcatgca tgcatgcatg\n\
                  //\n";
        let req = format!(
            r#"{{"op":"import","text":{}}}"#,
            s(gb.to_string()).to_json()
        );
        let v = call_ok(&req);
        assert_eq!(v.str_or("topology", ""), "circular");
        assert_eq!(v.usize_or("length", 0), 40);
        let features = v.get("features").unwrap().as_array().unwrap();
        assert_eq!(features.len(), 1);
        // Reported 1-based inclusive, so 6..17 stays 6..17 for the user.
        assert_eq!(features[0].usize_or("start", 0), 6);
        assert_eq!(features[0].usize_or("end", 0), 17);
        assert!(features[0].bool_or("protected", false), "a CDS is protected");
    }

    #[test]
    fn import_surfaces_warnings_for_fasta_without_topology() {
        let v = call_ok(r#"{"op":"import","text":">x\nATGCATGCATGCNN\n"}"#);
        let warnings = v.get("warnings").unwrap().as_array().unwrap();
        assert!(!warnings.is_empty());
        let joined = warnings.iter().filter_map(|w| w.as_str()).collect::<Vec<_>>().join("|");
        assert!(joined.contains("circular or linear"), "{joined}");
        assert!(joined.contains("ambiguous"), "{joined}");
        assert!(v.bool_or("has_ambiguity", false));
    }

    fn big_template() -> String {
        // Deterministic pseudo-random template so grade-A primers exist.
        let mut state = 0x51ED_0000_0001u64;
        let mut out = String::new();
        for _ in 0..1200 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            out.push("ACGT".as_bytes()[(state % 4) as usize] as char);
        }
        out
    }

    #[test]
    fn design_returns_graded_candidates_with_full_primer_breakdown() {
        let t = big_template();
        let req = format!(
            r#"{{"op":"design_pcr","template":"{t}","topology":"linear",
                "region_start":201,"region_end":800,"max_results":5}}"#
        );
        let v = call_ok(&req);
        assert_eq!(v.str_or("status", ""), "CANDIDATES_PRECHECKED");
        assert!(v.usize_or("gate1_passing", 0) > 0);
        assert_eq!(v.usize_or("requested_bp", 0), 600);

        let cands = v.get("candidates").unwrap().as_array().unwrap();
        assert!(!cands.is_empty());
        let best = &cands[0];
        assert!(best.bool_or("passes_gate1", false), "{}", best.to_json());
        assert_eq!(best.str_or("tier", ""), "A_PREFERRED");
        assert!(!best.bool_or("requires_approval", true));

        // PRD release condition 3: every primer must expose full, tail, core,
        // core Tm and its template sites.
        for key in ["forward", "reverse"] {
            let p = best.get(key).unwrap();
            for field in [
                "sequence_5to3",
                "core_5to3",
                "tail_5to3",
                "tm_core",
                "binding_start",
                "exact_site_count",
            ] {
                assert!(p.get(field).is_some(), "{key} missing {field}");
            }
            let tm = p.f64_or("tm_core", 0.0);
            assert!((60.0..=65.0).contains(&tm), "{key} core Tm {tm}");
            assert_eq!(p.usize_or("tail_length", 9), 0, "a plain PCR primer has no tail");
            assert_eq!(p.usize_or("exact_site_count", 0), 1, "{key} is unique");
        }
        // The intended product is predicted and flagged as intended.
        let products = best.get("products").unwrap().as_array().unwrap();
        assert!(products.iter().any(|pr| pr.bool_or("intended", false)));
    }

    #[test]
    fn design_rejects_impossible_regions_and_constraints() {
        let t = big_template();
        for (extra, code) in [
            (r#""region_start":900,"region_end":100"#, "BAD_REGION"),
            (r#""region_start":1,"region_end":99999"#, "BAD_REGION"),
            (
                r#""region_start":1,"region_end":500,"constraints":{"core_len_min":30,"core_len_max":20}"#,
                "BAD_CONSTRAINTS",
            ),
        ] {
            let req = format!(
                r#"{{"op":"design_pcr","template":"{t}","topology":"linear",{extra}}}"#
            );
            let v = parse(&call(&req)).unwrap();
            assert_eq!(v.bool_or("ok", true), false, "{extra}");
            assert_eq!(v.str_or("error", ""), code, "{extra}");
        }
    }

    /// When the windows are set so nothing qualifies, the response says so
    /// rather than returning a list the UI could mistake for success.
    #[test]
    fn an_infeasible_search_is_labelled_explicitly() {
        let t = big_template();
        let req = format!(
            r#"{{"op":"design_pcr","template":"{t}","topology":"linear",
                "region_start":201,"region_end":800,
                "constraints":{{"tm_preferred_min":99,"tm_preferred_max":99.5,
                                "tm_fallback_min":99,"tm_fallback_max":99.5,
                                "tm_conditional_min":99,"tm_conditional_max":99.5}}}}"#
        );
        let v = call_ok(&req);
        assert_eq!(v.str_or("status", ""), "NO_FEASIBLE_CANDIDATE");
        assert_eq!(v.usize_or("gate1_passing", 1), 0);
        assert!(v.str_or("status_detail", "").contains("Gate 1"));
    }

    /// A hand-entered tailed primer must be graded on its annealing core, with
    /// the tail split off correctly.
    #[test]
    fn user_entered_primer_is_split_into_tail_and_core() {
        let t = big_template();
        let core: String = t.chars().skip(300).take(22).collect();
        let tail = "GGGGCCCCGGGGCCCCGGGG";
        let fwd = format!("{tail}{core}");
        // A reverse primer from a downstream window.
        let rev_site: String = t.chars().skip(700).take(22).collect();
        let rev: String = rev_site
            .chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'T' => 'A',
                'G' => 'C',
                'C' => 'G',
                x => x,
            })
            .collect();

        let req = format!(
            r#"{{"op":"evaluate_pair","template":"{t}","topology":"linear",
                "forward":"{fwd}","reverse":"{rev}"}}"#
        );
        let v = call_ok(&req);
        assert!(v.bool_or("revalidated_from_sequence", false));
        let c = v.get("candidate").unwrap();
        let f = c.get("forward").unwrap();

        assert_eq!(f.str_or("sequence_5to3", ""), fwd.to_uppercase());
        assert_eq!(f.str_or("tail_5to3", ""), tail);
        assert_eq!(f.str_or("core_5to3", ""), core.to_uppercase());
        assert_eq!(f.usize_or("tail_length", 0), tail.len());
        // The GC-rich tail must not inflate the annealing Tm.
        let bare_req = format!(
            r#"{{"op":"evaluate_pair","template":"{t}","topology":"linear",
                "forward":"{core}","reverse":"{rev}"}}"#
        );
        let bare = call_ok(&bare_req);
        let bare_tm = bare
            .get("candidate")
            .unwrap()
            .get("forward")
            .unwrap()
            .f64_or("tm_core", 0.0);
        assert_eq!(
            f.f64_or("tm_core", -1.0),
            bare_tm,
            "the 5' tail changed the reported annealing Tm"
        );
        assert_eq!(c.get("forward").unwrap().str_or("strand", ""), "plus");
        assert_eq!(c.get("reverse").unwrap().str_or("strand", ""), "minus");
    }

    #[test]
    fn a_primer_absent_from_the_template_is_refused_with_a_clear_reason() {
        let t = big_template();
        let req = format!(
            r#"{{"op":"evaluate_pair","template":"{t}","topology":"linear",
                "forward":"GGGGGGGGGGGGGGGGGGGGGG","reverse":"CCCCCCCCCCCCCCCCCCCCCC"}}"#
        );
        let v = parse(&call(&req)).unwrap();
        assert_eq!(v.bool_or("ok", true), false);
        assert_eq!(v.str_or("error", ""), "PRIMER_NOT_ON_TEMPLATE");
        assert!(v.str_or("detail", "").contains("orientation"));
    }

    #[test]
    fn reverse_complement_helper_matches_the_core_engine() {
        assert_eq!(reverse_complement("ATGC").as_deref(), Some("GCAT"));
        assert_eq!(reverse_complement("atgc").as_deref(), Some("GCAT"));
        assert_eq!(reverse_complement("ATXGC"), None);
    }

    /// The pointer interface must round-trip a request the same way `call`
    /// does, since that is the path the browser actually uses.
    #[test]
    fn the_pointer_interface_matches_the_direct_call() {
        let req = br#"{"op":"version"}"#;
        let len = req.len();
        let ptr = allocate(len);
        let out_len = unsafe {
            core::ptr::copy_nonoverlapping(req.as_ptr(), ptr, len);
            handle(ptr, len)
        };
        let response = unsafe { core::slice::from_raw_parts(response_ptr(), out_len) };
        let text = core::str::from_utf8(response).unwrap();
        assert_eq!(text, call(r#"{"op":"version"}"#));
        unsafe { deallocate(ptr, len) };
    }

    #[test]
    fn a_null_or_empty_request_is_handled_without_panicking() {
        let out_len = unsafe { handle(core::ptr::null(), 0) };
        let response = unsafe { core::slice::from_raw_parts(response_ptr(), out_len) };
        let v = parse(core::str::from_utf8(response).unwrap()).unwrap();
        assert_eq!(v.bool_or("ok", true), false);
    }
}
