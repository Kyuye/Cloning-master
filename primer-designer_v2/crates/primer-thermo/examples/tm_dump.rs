//! Prints `sequence<TAB>tm` for each sequence on stdin, under the conditions
//! given as arguments. Used by `tools/check_tm_vs_ntthal.sh` to diff this
//! implementation against Primer3's `ntthal` (PRD section 6).
//!
//! Development harness only; not part of the shipped bundle.

use dna_core::{Dna, Topology};
use primer_thermo::{tm, Conditions};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let num = |flag: &str, default: f64| -> f64 {
        args.iter()
            .position(|a| a == flag)
            .and_then(|i| args.get(i + 1))
            .and_then(|v| v.parse().ok())
            .unwrap_or(default)
    };
    let c = Conditions {
        monovalent_mm: num("-mv", 50.0),
        divalent_mm: num("-dv", 1.5),
        dntp_mm: num("-n", 0.8),
        primer_nm: num("-d", 400.0),
    };

    let mut line = String::new();
    while {
        line.clear();
        std::io::stdin().read_line(&mut line).unwrap_or(0) > 0
    } {
        let s = line.trim();
        if s.is_empty() {
            continue;
        }
        let dna = Dna::parse(s, Topology::Linear).expect("fixture must be valid DNA");
        match tm(dna.bases(), &c) {
            Ok(t) => println!("{s}\t{t:.4}"),
            Err(e) => println!("{s}\tERR {e}"),
        }
    }
}
