//! `analyse_repeats`: the repeat map for a molecule.
//!
//! This is annotation, not a verdict. The response never contains a pass or a
//! fail, because a repeat is neither: whether a primer can be placed uniquely
//! is Gate 1's answer, and whether an edit position can be told apart from
//! another copy is reported here as `ambiguous_positions` so the caller has to
//! deal with it rather than read past it.
//!
//! The sequence goes in and a map comes out. Nothing is stored and nothing
//! leaves the module, the same as every other op.

use dna_core::{Dna, Topology};
use jsonio::{arr, b, n, num_usize, s, Value};
use repeat_analysis::{analyse, Params, RepeatReport, UniquenessIndex};

use crate::{fail, ok, round2};

/// Reads the molecule and the thresholds from the request.
fn molecule_of(request: &Value) -> Result<Dna, Value> {
    let text = request.str_or("sequence", "");
    if text.trim().is_empty() {
        return Err(fail("MISSING_SEQUENCE", "'sequence' is required"));
    }
    let topology = if request
        .str_or("topology", "linear")
        .eq_ignore_ascii_case("circular")
    {
        Topology::Circular
    } else {
        Topology::Linear
    };
    Dna::parse(&text, topology).map_err(|e| fail("BAD_SEQUENCE", e.to_string()))
}

fn params_of(request: &Value) -> Params {
    let d = Params::default();
    Params {
        // Clamped rather than trusted: a seed of 2 would index every
        // dinucleotide in the molecule and a seed of 40 would find nothing.
        min_repeat_pair_len: request
            .usize_or("min_repeat_len", d.min_repeat_pair_len)
            .clamp(8, 31),
        min_inverted_arm: request
            .usize_or("min_inverted_arm", d.min_inverted_arm)
            .clamp(6, 31),
        min_homopolymer: request
            .usize_or("min_homopolymer", d.min_homopolymer)
            .clamp(3, 100),
        max_motif_len: request.usize_or("max_motif_len", d.max_motif_len).clamp(1, 200),
        unique_window: request.usize_or("unique_window", d.unique_window).clamp(8, 31),
        ..d
    }
}

pub fn report_json(report: &RepeatReport) -> Value {
    let nlen = report.length;
    let mut v = Value::obj();
    v.set("length", num_usize(nlen))
        .set("circular", b(report.circular))
        // Stated first and plainly: a truncated search is a lower bound, and a
        // caller that ignores this flag would read "no repeats" from a search
        // that simply stopped looking.
        .set("truncated", b(report.truncated))
        .set("clean", b(report.is_clean()))
        .set(
            "homopolymers",
            arr(report
                .homopolymers
                .iter()
                .map(|h| {
                    let mut o = Value::obj();
                    o.set("start", num_usize(h.region.start + 1))
                        .set("end", num_usize(h.region.display_end(nlen)))
                        .set("base", s(h.base.to_string()))
                        .set("run", num_usize(h.run));
                    o
                })
                .collect()),
        )
        .set(
            "tandems",
            arr(report
                .tandems
                .iter()
                .map(|t| {
                    let mut o = Value::obj();
                    o.set("start", num_usize(t.region.start + 1))
                        .set("end", num_usize(t.region.display_end(nlen)))
                        .set("length_bp", num_usize(t.region.len))
                        .set("motif_len", num_usize(t.motif_len))
                        .set("motif", s(t.motif.clone()))
                        .set("copies", n(round2(t.copies)))
                        .set("whole_copies", num_usize(t.whole_copies()))
                        .set("exact", b(t.exact))
                        .set("entropy_bits", n(round2(t.entropy_bits)))
                        .set(
                            "variant_positions",
                            arr(t
                                .variant_positions
                                .iter()
                                .map(|p| num_usize(p + 1))
                                .collect()),
                        );
                    o
                })
                .collect()),
        );

    let pair_json = |p: &repeat_analysis::RepeatPair| {
        let mut o = Value::obj();
        o.set("first_start", num_usize(p.first.start + 1))
            .set("second_start", num_usize(p.second.start + 1))
            .set("length_bp", num_usize(p.len))
            .set("wraps_origin", b(p.first.wraps(nlen) || p.second.wraps(nlen)));
        match p.loop_len {
            Some(l) => {
                o.set("loop_bp", num_usize(l))
                    .set("palindrome", b(p.is_palindrome()));
            }
            None => {
                o.set("loop_bp", Value::Null);
            }
        }
        o
    };
    v.set(
        "direct_repeats",
        arr(report.direct.iter().map(pair_json).collect()),
    )
    .set(
        "inverted_repeats",
        arr(report.inverted.iter().map(pair_json).collect()),
    )
    .set(
        "high_multiplicity",
        arr(report
            .high_multiplicity
            .iter()
            .map(|m| {
                let mut o = Value::obj();
                o.set("motif", s(m.motif.clone()))
                    .set("occurrences", num_usize(m.occurrences));
                o
            })
            .collect()),
    );
    v
}

pub fn op_analyse_repeats(request: &Value) -> Value {
    let dna = match molecule_of(request) {
        Ok(d) => d,
        Err(e) => return e,
    };
    let params = params_of(request);
    let report = analyse(&dna, &params);
    let mut v = report_json(&report);

    // Positions the caller asked about, each answered with the repeats that
    // cover it and whether an edit there could equally be an edit elsewhere.
    if let Some(queries) = request.get("positions").and_then(|x| x.as_array()) {
        let mut out = Vec::new();
        for q in queries {
            // 1-based in, 1-based out: the UI and GenBank coordinate system.
            let start = q.usize_or("start", 1).max(1) - 1;
            let len = q.usize_or("length", 1).max(1);
            let hits = report.hits_for(start, len);
            let ambiguous = report.position_is_ambiguous(start, len);
            let mut o = Value::obj();
            o.set("start", num_usize(start + 1))
                .set("length", num_usize(len))
                .set("ambiguous", b(ambiguous))
                .set(
                    "code",
                    s(if ambiguous {
                        "AMBIGUOUS_TARGET_POSITION"
                    } else {
                        "UNIQUE_ENOUGH"
                    }),
                )
                .set("repeats", arr(hits.into_iter().map(s).collect()));

            // Where the primer search could move to. Only computed when it is
            // needed, because the index is a pass over the molecule.
            if ambiguous {
                let index = UniquenessIndex::build(&dna, params.unique_window);
                let region = repeat_analysis::Region::new(start, len);
                match index.nearest_unique_flank(region, 2000) {
                    Some(f) => {
                        let mut fl = Value::obj();
                        fl.set("start", num_usize(f.start + 1))
                            .set("window", num_usize(f.window))
                            .set("distance_bp", num_usize(f.distance));
                        o.set("nearest_unique_flank", fl);
                    }
                    None => {
                        o.set("nearest_unique_flank", Value::Null).set(
                            "note",
                            s("no unique window was found within 2000 bp, so no primer \
                               binding site in range can identify this position"),
                        );
                    }
                }
            }
            out.push(o);
        }
        v.set("positions", arr(out));
    }

    v.set(
        "note",
        s("A repeat is evidence, not a verdict: it neither passes nor blocks a \
           design on its own. An ambiguous position is never reported as a pass."),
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

    #[test]
    fn a_tandem_array_comes_back_with_its_motif_and_copy_count() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let seq = format!("{}{}{}", rng_dna(0xC1, 200), motif.repeat(9), rng_dna(0xC2, 200));
        let v = call_ok(&format!(
            r#"{{"op":"analyse_repeats","sequence":"{seq}","topology":"circular"}}"#
        ));
        let tandems = v.get("tandems").unwrap().as_array().unwrap();
        let t = tandems
            .iter()
            .find(|t| t.usize_or("motif_len", 0) == motif.len())
            .unwrap_or_else(|| panic!("the array should be found: {}", v.to_json()));
        assert_eq!(t.usize_or("whole_copies", 0), 9);
        assert_eq!(t.str_or("motif", ""), motif);
        assert!(t.bool_or("exact", false));
        // 1-based coordinates at the boundary, like everywhere else in the API.
        assert_eq!(t.usize_or("start", 0), 201);
        assert!(!v.bool_or("clean", true));
        assert!(!v.bool_or("truncated", true));
    }

    #[test]
    fn random_sequence_comes_back_clean() {
        let seq = rng_dna(0xC3, 3000);
        let v = call_ok(&format!(
            r#"{{"op":"analyse_repeats","sequence":"{seq}","topology":"circular"}}"#
        ));
        assert!(v.get("direct_repeats").unwrap().as_array().unwrap().is_empty());
        assert!(!v.bool_or("truncated", true));
    }

    /// The question the op exists to answer: can this edit position be told
    /// apart from the other copies, and if not, where could a primer go?
    #[test]
    fn a_position_inside_a_repeat_is_ambiguous_and_names_a_unique_flank() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let seq = format!("{}{}{}", rng_dna(0xC4, 300), motif.repeat(9), rng_dna(0xC5, 300));
        let inside = 300 + 3 * motif.len() + 1; // 1-based, mid-array
        let v = call_ok(&format!(
            r#"{{"op":"analyse_repeats","sequence":"{seq}","topology":"circular",
                 "positions":[{{"start":{inside},"length":20}},{{"start":60,"length":20}}]}}"#
        ));
        let positions = v.get("positions").unwrap().as_array().unwrap();
        assert_eq!(positions.len(), 2);

        let a = &positions[0];
        assert!(a.bool_or("ambiguous", false), "{}", v.to_json());
        assert_eq!(a.str_or("code", ""), "AMBIGUOUS_TARGET_POSITION");
        assert!(!a.get("repeats").unwrap().as_array().unwrap().is_empty());
        let flank = a.get("nearest_unique_flank").unwrap();
        assert!(flank.get("start").is_some(), "a flank must be offered: {}", v.to_json());

        let b = &positions[1];
        assert!(!b.bool_or("ambiguous", true));
        assert_eq!(b.str_or("code", ""), "UNIQUE_ENOUGH");
        // A unique position gets no flank, because it needs none.
        assert!(b.get("nearest_unique_flank").is_none());
    }

    /// The response must never read as a verdict.
    #[test]
    fn the_response_carries_no_pass_or_fail() {
        let seq = rng_dna(0xC6, 800);
        let text = call(&format!(
            r#"{{"op":"analyse_repeats","sequence":"{seq}","topology":"linear"}}"#
        ));
        assert!(!text.contains("PASS"), "{text}");
        assert!(!text.contains("\"verdict\""), "{text}");
        assert!(text.contains("evidence, not a verdict"));
    }

    #[test]
    fn an_inverted_repeat_is_reported_separately_from_a_direct_one() {
        let arm = "GGCATTACGTCAGCTAAC";
        let rc: String = Dna::parse(arm, Topology::Linear)
            .unwrap()
            .reverse_complement()
            .to_string_upper();
        let seq = format!(
            "{}{}{}{}{}",
            rng_dna(0xC7, 200),
            arm,
            rng_dna(0xC8, 60),
            rc,
            rng_dna(0xC9, 200)
        );
        let v = call_ok(&format!(
            r#"{{"op":"analyse_repeats","sequence":"{seq}","topology":"linear"}}"#
        ));
        let inverted = v.get("inverted_repeats").unwrap().as_array().unwrap();
        assert!(
            inverted.iter().any(|p| p.usize_or("length_bp", 0) >= 18),
            "{}",
            v.to_json()
        );
        assert!(inverted.iter().any(|p| p.usize_or("loop_bp", 0) > 40));
        assert!(v.get("direct_repeats").unwrap().as_array().unwrap().is_empty());
    }

    #[test]
    fn a_missing_or_invalid_sequence_is_refused_rather_than_guessed() {
        let v = parse(&call(r#"{"op":"analyse_repeats"}"#)).unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "MISSING_SEQUENCE");

        let v = parse(&call(r#"{"op":"analyse_repeats","sequence":"ACGTXQ"}"#)).unwrap();
        assert!(!v.bool_or("ok", true));
        assert_eq!(v.str_or("error", ""), "BAD_SEQUENCE");
    }

    /// Thresholds a caller sends are clamped, not trusted: a seed of 2 would
    /// index every dinucleotide in the molecule.
    #[test]
    fn absurd_thresholds_are_clamped() {
        let seq = rng_dna(0xCA, 1200);
        let v = call_ok(&format!(
            r#"{{"op":"analyse_repeats","sequence":"{seq}","min_repeat_len":2,
                 "min_inverted_arm":1,"unique_window":1,"max_motif_len":9999}}"#
        ));
        // It still answers, and it answers quickly rather than enumerating
        // every 2-mer pair in the molecule.
        assert!(v.bool_or("ok", false));
        assert!(v.get("tandems").is_some());
    }
}
