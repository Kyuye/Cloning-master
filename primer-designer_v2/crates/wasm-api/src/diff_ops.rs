//! The `compare_sequences` operation: source against target, with the ORF
//! summary and the three method routes.
//!
//! Nothing here consults a model or a service. The comparison is k-mer
//! anchoring and exact base arithmetic, and the engine it compiles into
//! declares zero WASM imports, so a call out is not merely disallowed but
//! absent from the module.

use dna_core::{Dna, Topology};
use jsonio::{arr, b, num_usize, s, Value};
use sequence_diff::{
    describe_block, diff, orf_impacts, routes, DiffReport, EditBlock, OrfImpact, Route,
    DEFAULT_ANCHOR,
};

use crate::{fail, ok, round2, ENGINE_VERSION, RULESET_VERSION};

fn topology_of(v: &Value, key: &str, default: Topology) -> Topology {
    match v.str_or(key, "").as_str() {
        "linear" => Topology::Linear,
        "circular" => Topology::Circular,
        _ => default,
    }
}

pub fn op_compare_sequences(request: &Value) -> Value {
    let source_topology = topology_of(request, "topology", Topology::Circular);
    let target_topology = topology_of(request, "target_topology", source_topology);

    let source = match Dna::parse(&request.str_or("source", ""), source_topology) {
        Ok(d) => d,
        Err(e) => return fail("BAD_SOURCE", e.to_string()),
    };
    let target = match Dna::parse(&request.str_or("target", ""), target_topology) {
        Ok(d) => d,
        Err(e) => return fail("BAD_TARGET", e.to_string()),
    };
    if source.topology() != target.topology() {
        // Comparing a plasmid with a linear fragment is almost always a
        // mistake about one of them, and silently proceeding would produce a
        // confident but meaningless diff.
        return fail(
            "TOPOLOGY_MISMATCH",
            "the source and target have different topologies; confirm whether both \
             are circular before comparing",
        );
    }

    let anchor = request.usize_or("anchor_k", DEFAULT_ANCHOR).clamp(8, 64);
    let min_aa = request.usize_or("min_orf_aa", 80).clamp(10, 1000);
    let sdm_overlap = request.usize_or("sdm_overlap_bp", 15).clamp(10, 60);

    let report = diff(&source, &target, anchor);
    let rotated_source = source.rotated(report.rotation);
    let impacts = orf_impacts(&rotated_source, &target, &report, min_aa);
    let route_list = routes(&report, sdm_overlap, source.len());

    let mut v = Value::obj();
    v.set("engine_version", s(ENGINE_VERSION))
        .set("ruleset_version", s(RULESET_VERSION))
        .set("identical", b(report.identical))
        .set("source_bp", num_usize(source.len()))
        .set("target_bp", num_usize(target.len()))
        .set("rotation", num_usize(report.rotation))
        .set("edit_count", num_usize(report.blocks.len()))
        .set("total_footprint_bp", num_usize(report.total_footprint))
        .set("net_length_change", jsonio::n(report.net_length_change as f64))
        .set("ambiguous", b(report.is_ambiguous()))
        .set("blocks", blocks_json(&report, &impacts))
        .set("orf_impacts", impacts_json(&impacts))
        .set("ambiguous_mappings", ambiguity_json(&report))
        .set("routes", routes_json(&route_list))
        .set("summary", s(summary_line(&report, &impacts)));
    ok(v)
}

/// One sentence a researcher can read before anything else.
fn summary_line(report: &DiffReport, impacts: &[OrfImpact]) -> String {
    if report.identical {
        return "The two sequences are the same molecule.".into();
    }
    let disruptive = impacts
        .iter()
        .filter(|i| i.consequence.is_disruptive())
        .count();
    let mut text = format!(
        "{} change(s) touching {} bp, net {:+} bp.",
        report.blocks.len(),
        report.total_footprint,
        report.net_length_change
    );
    if disruptive > 0 {
        text.push_str(&format!(
            " {disruptive} reading frame(s) disrupted - check before proceeding."
        ));
    }
    if report.is_ambiguous() {
        // Precise rather than alarming: these alternatives are outcome-
        // equivalent by construction, so the construct is not at risk. What
        // the flag really tells the reader is that the neighbourhood repeats,
        // which is where primer placement gets difficult.
        text.push_str(
            " At least one change can be described at more than one position in a \
             repeat. Every alternative gives the same molecule, so the construct is \
             unaffected, but a repetitive region makes unique primer placement \
             harder and Gate 1 checks that separately.",
        );
    }
    text
}

fn blocks_json(report: &DiffReport, impacts: &[OrfImpact]) -> Value {
    arr(report
        .blocks
        .iter()
        .enumerate()
        .map(|(i, blk)| block_json(blk, i, impacts))
        .collect())
}

fn block_json(blk: &EditBlock, index: usize, impacts: &[OrfImpact]) -> Value {
    let mut o = Value::obj();
    o.set("index", num_usize(index))
        .set("kind", s(blk.kind.as_str()))
        // 1-based inclusive for display, as everywhere else in the UI.
        .set("source_start", num_usize(blk.source_start + 1))
        .set("source_end", num_usize(blk.source_end))
        .set("source_bp", num_usize(blk.source_len()))
        .set("target_start", num_usize(blk.target_start + 1))
        .set("target_end", num_usize(blk.target_end))
        .set("target_bp", num_usize(blk.target_len()))
        .set("delta", jsonio::n(blk.delta() as f64))
        .set("footprint_bp", num_usize(blk.footprint()))
        // A long replacement is summarised rather than dumped: the full bases
        // are already in the target the user supplied.
        .set("small_enough_to_show", b(blk.footprint() <= 50))
        .set("description", s(describe_block(blk, impacts, index)));
    if blk.footprint() <= 50 {
        o.set(
            "replacement",
            s(blk
                .replacement
                .iter()
                .map(|n| n.to_ascii() as char)
                .collect::<String>()),
        );
    }
    o
}

fn impacts_json(impacts: &[OrfImpact]) -> Value {
    arr(impacts
        .iter()
        .map(|i| {
            let mut o = Value::obj();
            o.set("source_start", num_usize(i.source_start + 1))
                .set("source_end", num_usize(i.source_end))
                .set("consequence", s(i.consequence.as_str()))
                .set("disruptive", b(i.consequence.is_disruptive()))
                .set("aa_before", num_usize(i.aa_before()))
                .set("aa_after", num_usize(i.aa_after()))
                .set("identity_percent", jsonio::n(round2(i.identity * 100.0)))
                .set("blocks", arr(i.blocks.iter().map(|x| num_usize(*x)).collect()));
            o
        })
        .collect())
}

fn ambiguity_json(report: &DiffReport) -> Value {
    arr(report
        .ambiguous
        .iter()
        .map(|a| {
            let mut o = Value::obj();
            o.set("block_index", num_usize(a.block_index)).set(
                "alternative_starts",
                arr(a
                    .alternative_starts
                    .iter()
                    .map(|p| num_usize(p + 1))
                    .collect()),
            );
            o
        })
        .collect())
}

fn routes_json(list: &[Route]) -> Value {
    arr(list
        .iter()
        .map(|r| {
            let mut o = Value::obj();
            o.set("method", s(r.method.as_str()))
                .set("feasible", b(r.feasible))
                .set("rationale", s(r.rationale.clone()))
                .set("blockers", arr(r.blockers.iter().map(|x| s(x.clone())).collect()))
                .set(
                    "requirements",
                    arr(r.requirements.iter().map(|x| s(x.clone())).collect()),
                );
            o
        })
        .collect())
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

    fn compare(source: &str, target: &str) -> Value {
        call_ok(&format!(
            r#"{{"op":"compare_sequences","source":"{source}","target":"{target}",
                "topology":"circular"}}"#
        ))
    }

    #[test]
    fn identical_sequences_are_reported_as_the_same_molecule() {
        let s = rng_dna(0xA1, 1500);
        let v = compare(&s, &s);
        assert!(v.bool_or("identical", false));
        assert_eq!(v.usize_or("edit_count", 9), 0);
        assert!(v.str_or("summary", "").contains("same molecule"));
    }

    /// A different origin is not a difference.
    #[test]
    fn a_rotated_plasmid_is_identical() {
        let s = rng_dna(0xA2, 1500);
        let rotated = format!("{}{}", &s[600..], &s[..600]);
        let v = compare(&s, &rotated);
        assert!(v.bool_or("identical", false), "{}", v.str_or("summary", ""));
        assert_eq!(v.usize_or("rotation", 0), 600);
    }

    /// A point mutation reads as one, and routes straight to SDM.
    #[test]
    fn a_point_mutation_is_described_plainly_and_routes_to_sdm() {
        let s = rng_dna(0xA3, 1500);
        let mut t: Vec<char> = s.chars().collect();
        t[700] = if t[700] == 'A' { 'C' } else { 'A' };
        let t: String = t.into_iter().collect();

        let v = compare(&s, &t);
        assert_eq!(v.usize_or("edit_count", 0), 1);
        let blocks = v.get("blocks").unwrap().as_array().unwrap();
        assert_eq!(blocks[0].str_or("kind", ""), "substitution");
        assert_eq!(blocks[0].usize_or("source_start", 0), 701, "1-based");
        assert!(blocks[0].bool_or("small_enough_to_show", false));
        assert!(
            blocks[0].str_or("description", "").contains("point mutation"),
            "{}",
            blocks[0].str_or("description", "")
        );
        // The exact replacement base is available for a small change.
        assert_eq!(blocks[0].str_or("replacement", "").len(), 1);

        let routes = v.get("routes").unwrap().as_array().unwrap();
        assert_eq!(routes.len(), 3, "all three methods are always assessed");
        let sdm = routes.iter().find(|r| r.str_or("method", "") == "SDM").unwrap();
        assert!(sdm.bool_or("feasible", false), "{}", sdm.to_json());
    }

    /// A large change is summarised at ORF level rather than dumped as
    /// thousands of base differences.
    #[test]
    fn a_large_replacement_is_summarised_not_dumped() {
        // A construct with a genuine reading frame to talk about.
        let mut body = String::from("ATG");
        let mut st = 0xB1u64;
        for _ in 0..400 {
            loop {
                let c: String = (0..3)
                    .map(|_| {
                        st ^= st << 13;
                        st ^= st >> 7;
                        st ^= st << 17;
                        "ACGT".as_bytes()[(st % 4) as usize] as char
                    })
                    .collect();
                if !matches!(c.as_str(), "TAA" | "TAG" | "TGA") {
                    body.push_str(&c);
                    break;
                }
            }
        }
        body.push_str("TAA");
        let s = format!("{}{}{}", rng_dna(0xB2, 400), body, rng_dna(0xB3, 400));
        // Replace 600 bp inside the coding region.
        let t = format!("{}{}{}", &s[..500], rng_dna(0xB4, 600), &s[1100..]);

        let v = compare(&s, &t);
        assert!(!v.bool_or("identical", true));
        let blocks = v.get("blocks").unwrap().as_array().unwrap();
        let big = blocks
            .iter()
            .max_by_key(|b| b.usize_or("footprint_bp", 0))
            .unwrap();
        assert!(big.usize_or("footprint_bp", 0) > 400);
        // A large block does not carry its raw bases.
        assert!(!big.bool_or("small_enough_to_show", true));
        assert!(big.get("replacement").is_none(), "{}", big.to_json());
        // And it is described structurally.
        let text = big.str_or("description", "");
        assert!(
            text.contains("reading frame") || text.contains("no reading frame affected"),
            "{text}"
        );
        assert!(!text.contains("point mutation"));

        // The ORF layer carries protein-level numbers.
        let impacts = v.get("orf_impacts").unwrap().as_array().unwrap();
        assert!(!impacts.is_empty(), "a coding change must surface an impact");
        let hit = &impacts[0];
        assert!(hit.usize_or("aa_before", 0) > 100);
        assert!(hit.get("identity_percent").is_some());
    }

    /// A one-base insertion in a coding region is flagged as a frameshift,
    /// which is the thing a researcher most needs to see.
    #[test]
    fn a_frameshift_is_flagged_in_the_summary() {
        let mut body = String::from("ATG");
        let mut st = 0xC1u64;
        for _ in 0..300 {
            loop {
                let c: String = (0..3)
                    .map(|_| {
                        st ^= st << 13;
                        st ^= st >> 7;
                        st ^= st << 17;
                        "ACGT".as_bytes()[(st % 4) as usize] as char
                    })
                    .collect();
                if !matches!(c.as_str(), "TAA" | "TAG" | "TGA") {
                    body.push_str(&c);
                    break;
                }
            }
        }
        body.push_str("TAA");
        let s = format!("{}{}{}", rng_dna(0xC2, 400), body, rng_dna(0xC3, 400));
        let t = format!("{}A{}", &s[..700], &s[700..]);

        let v = compare(&s, &t);
        assert_eq!(v.f64_or("net_length_change", 0.0), 1.0);
        let impacts = v.get("orf_impacts").unwrap().as_array().unwrap();
        let shifted = impacts
            .iter()
            .find(|i| i.str_or("consequence", "") == "frameshift")
            .expect("a frameshift must be reported");
        assert!(shifted.bool_or("disruptive", false));
        assert!(
            v.str_or("summary", "").contains("disrupted"),
            "{}",
            v.str_or("summary", "")
        );
    }

    /// An edit inside a repeat is marked ambiguous and the alternatives are
    /// listed, rather than one being chosen silently.
    #[test]
    fn a_repeat_edit_is_marked_ambiguous_with_alternatives() {
        let unit = "ACGTACGTAC";
        let s = format!("{}{}{}", rng_dna(0xD1, 300), unit.repeat(8), rng_dna(0xD2, 300));
        let t = format!("{}{}{}", rng_dna(0xD1, 300), unit.repeat(7), rng_dna(0xD2, 300));

        let v = compare(&s, &t);
        assert!(v.bool_or("ambiguous", false), "{}", v.str_or("summary", ""));
        let mappings = v.get("ambiguous_mappings").unwrap().as_array().unwrap();
        assert!(!mappings.is_empty());
        assert!(!mappings[0]
            .get("alternative_starts")
            .unwrap()
            .as_array()
            .unwrap()
            .is_empty());
        let summary = v.str_or("summary", "");
        assert!(summary.contains("repeat"), "{summary}");
        assert!(
            summary.contains("same molecule"),
            "the summary must say the construct is unaffected: {summary}"
        );
        // Every listed alternative produces the identical molecule, so this is
        // not a correctness risk and must not block the method. It is surfaced
        // as something to check, and the real question -- whether a primer can
        // bind uniquely in a repetitive neighbourhood -- is left to Gate 1,
        // which looks at the actual binding sites.
        let routes = v.get("routes").unwrap().as_array().unwrap();
        let sdm = routes.iter().find(|r| r.str_or("method", "") == "SDM").unwrap();
        let requirements: String = sdm
            .get("requirements")
            .unwrap()
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|x| x.as_str())
            .collect();
        assert!(requirements.contains("repeat"), "{requirements}");
        assert!(
            requirements.contains("same molecule"),
            "the note must say the alternatives are equivalent: {requirements}"
        );
    }

    /// Outcome equivalence, not mere resemblance. A chance copy of the same
    /// motif far away is not an alternative explanation, because deleting it
    /// would give a different molecule.
    #[test]
    fn a_distant_chance_repeat_is_not_treated_as_an_alternative() {
        let motif = "ACGTACGTAC";
        // The motif appears twice, far apart, with unique sequence between.
        let s = format!(
            "{}{motif}{}{motif}{}",
            rng_dna(0x11, 300),
            rng_dna(0x12, 600),
            rng_dna(0x13, 300)
        );
        // Delete the first occurrence only.
        let t = format!("{}{}{motif}{}", rng_dna(0x11, 300), rng_dna(0x12, 600), rng_dna(0x13, 300));

        let v = compare(&s, &t);
        assert!(!v.bool_or("identical", true));
        assert!(
            !v.bool_or("ambiguous", false),
            "a distant copy is not an alternative: {}",
            v.to_json()
        );
    }

    /// T32: when the target already is the source, no method is offered and
    /// no primers are implied.
    #[test]
    fn identical_sequences_offer_no_cloning_route() {
        let s = rng_dna(0x21, 1200);
        let v = compare(&s, &s);
        assert!(v.bool_or("identical", false));
        let routes = v.get("routes").unwrap().as_array().unwrap();
        assert_eq!(routes.len(), 3, "all three are still listed, as unavailable");
        for r in routes {
            assert!(
                !r.bool_or("feasible", true),
                "{} was offered for a no-op design",
                r.str_or("method", "")
            );
            let blockers: String = r
                .get("blockers")
                .unwrap()
                .as_array()
                .unwrap()
                .iter()
                .filter_map(|x| x.as_str())
                .collect();
            assert!(blockers.contains("nothing to change"), "{blockers}");
        }
    }

    /// Every route carries either feasibility or a stated reason, so the user
    /// sees the whole picture instead of a pre-filtered one.
    #[test]
    fn large_insertions_route_away_from_sdm_with_numbers() {
        let s = rng_dna(0xE1, 2000);
        let t = format!("{}{}{}", &s[..900], rng_dna(0xE2, 400), &s[900..]);
        let v = compare(&s, &t);

        let routes = v.get("routes").unwrap().as_array().unwrap();
        assert_eq!(routes.len(), 3);
        for r in routes {
            let feasible = r.bool_or("feasible", false);
            let blockers = r.get("blockers").unwrap().as_array().unwrap();
            assert!(
                feasible || !blockers.is_empty(),
                "{} refused without a reason",
                r.str_or("method", "")
            );
        }
        let sdm = routes.iter().find(|r| r.str_or("method", "") == "SDM").unwrap();
        assert!(!sdm.bool_or("feasible", true));
        let inf = routes
            .iter()
            .find(|r| r.str_or("method", "") == "INFUSION")
            .unwrap();
        assert!(inf.bool_or("feasible", false));
    }

    #[test]
    fn mismatched_topologies_are_refused_rather_than_compared() {
        let s = rng_dna(0xF1, 800);
        let req = format!(
            r#"{{"op":"compare_sequences","source":"{s}","target":"{s}",
                "topology":"circular","target_topology":"linear"}}"#
        );
        let v = parse(&call(&req)).unwrap();
        assert_eq!(v.bool_or("ok", true), false);
        assert_eq!(v.str_or("error", ""), "TOPOLOGY_MISMATCH");
    }

    #[test]
    fn malformed_sequences_are_reported_without_echoing_them() {
        let req = r#"{"op":"compare_sequences","source":"ATGCZZTOP","target":"ATGC","topology":"linear"}"#;
        let text = call(req);
        let v = parse(&text).unwrap();
        assert_eq!(v.bool_or("ok", true), false);
        assert_eq!(v.str_or("error", ""), "BAD_SOURCE");
        assert!(!text.contains("ATGCZZ"), "leaked: {text}");
    }
}
