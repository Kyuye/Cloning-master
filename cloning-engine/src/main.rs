//! Command-line runner for `cloning-engine`.
//! Usage:
//!   cloning-cli edit --plasmid <file|seq> --del-start <0-based> --del-end <0-based> \
//!     --insert <DNA> [--profile mylab|universal] [--max-oligo 65] [--codon-rescue] \
//!     [--export-lean <out.lean>]

#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::process;

use cloning_engine::base::{circular_slice, format_strand, parse_strand};
use cloning_engine::designer::{design_circular_edit, EditRequest};
use cloning_engine::profiles::{LabProfile, MethylSource, PolymerasePreset};
use cloning_engine::thermo::PcrConditions;
use cloning_engine::translation::rescue_codons_for_insert;
use cloning_engine::verifier::{
    certify_edit_candidate, export_lean4_certificate, Assumptions, AssumptionState,
};

fn usage() -> ! {
    eprintln!(
        "Usage:\n  cloning-cli edit --plasmid <seq-or-file> --del-start <idx> --del-end <idx> \\\n    --insert <DNA> [--profile mylab|universal] [--max-oligo 65] [--codon-rescue] [--export-lean <file.lean>]"
    );
    process::exit(2);
}

fn load_seq(arg: &str) -> Result<String, String> {
    if let Ok(content) = fs::read_to_string(arg) {
        let filtered: String = content
            .lines()
            .filter(|l| !l.trim_start().starts_with('>'))
            .collect();
        Ok(filtered)
    } else {
        Ok(arg.to_string())
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 || args[1] != "edit" {
        usage();
    }

    let mut plasmid_arg = None;
    let mut del_start = None;
    let mut del_end = None;
    let mut insert_arg = None;
    let mut profile_name = "mylab".to_string();
    let mut max_oligo = 65usize;
    let mut codon_rescue = false;
    let mut export_lean: Option<String> = None;

    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--plasmid" => {
                i += 1;
                plasmid_arg = args.get(i).cloned();
            }
            "--del-start" => {
                i += 1;
                del_start = args.get(i).and_then(|s| s.parse::<usize>().ok());
            }
            "--del-end" => {
                i += 1;
                del_end = args.get(i).and_then(|s| s.parse::<usize>().ok());
            }
            "--insert" => {
                i += 1;
                insert_arg = args.get(i).cloned();
            }
            "--profile" => {
                i += 1;
                if let Some(p) = args.get(i) {
                    profile_name = p.to_lowercase();
                }
            }
            "--max-oligo" => {
                i += 1;
                if let Some(v) = args.get(i).and_then(|s| s.parse::<usize>().ok()) {
                    max_oligo = v;
                }
            }
            "--codon-rescue" => codon_rescue = true,
            "--export-lean" => {
                i += 1;
                export_lean = args.get(i).cloned();
            }
            _ => usage(),
        }
        i += 1;
    }

    let plasmid_str = load_seq(&plasmid_arg.unwrap_or_else(|| usage())).unwrap_or_else(|e| {
        eprintln!("Error loading plasmid: {e}");
        process::exit(1);
    });
    let plasmid = parse_strand(&plasmid_str).unwrap_or_else(|e| {
        eprintln!("Error parsing plasmid: {e}");
        process::exit(1);
    });
    let d_start = del_start.unwrap_or_else(|| usage());
    let d_end = del_end.unwrap_or_else(|| usage());
    let mut insert = parse_strand(&insert_arg.unwrap_or_else(|| usage())).unwrap_or_else(|e| {
        eprintln!("Error parsing insert: {e}");
        process::exit(1);
    });

    let profile = if profile_name == "universal" {
        LabProfile::universal()
    } else {
        LabProfile::my_lab()
    };
    let cond = PcrConditions::default();

    if codon_rescue && !insert.is_empty() && insert.len() % 3 == 0 {
        let left6 = circular_slice(&plasmid, (d_start + plasmid.len() - 6) % plasmid.len(), 6);
        let right6 = circular_slice(&plasmid, d_end, 6);
        match rescue_codons_for_insert(&insert, &plasmid, &left6, &right6, &cond) {
            Ok(res) => {
                println!(
                    "[Codon Rescue] {} aa | repeat={}bp | plasmidHom={}bp | bestOvTm={:.2}C | no8bpPal={}",
                    res.amino_acids,
                    res.max_internal_repeat_bp,
                    res.max_plasmid_homology_bp,
                    res.best_overlap_tm_c,
                    res.boundary_palindrome_eliminated
                );
                println!("  Rescued DNA: {}", res.rescued_dna);
                insert = parse_strand(&res.rescued_dna).unwrap();
            }
            Err(e) => eprintln!("Codon rescue skipped: {e}"),
        }
    }

    let req = EditRequest {
        plasmid,
        del_start: d_start,
        del_end: d_end,
        insert,
        max_oligo_bp: max_oligo,
        conditions: cond,
    };

    let cands = design_circular_edit(&req, &profile);
    if cands.is_empty() {
        eprintln!("No valid primer design found under profile {}", profile.name);
        process::exit(1);
    }

    let assumptions = Assumptions {
        template_methyl: MethylSource::DamPlusHost,
        polymerase: PolymerasePreset::PlatinumSuperFiII,
        thermocycler_tol_c: 1,
        salt_tol_pct: 5,
        target_approved: AssumptionState::Confirmed,
        repeat_scan_complete: true,
    };

    println!("=== Cloning Engine Results (Profile: {}) ===", profile.name);
    for (idx, c) in cands.iter().enumerate() {
        let report = certify_edit_candidate(&req, c, &profile, &assumptions, None);
        println!(
            "\n[#{}] Route={:?} | Tier={:?} | 3-Gate={:?}",
            idx + 1,
            c.route,
            c.tier,
            report.certification
        );
        println!(
            "  Fwd ({} nt, coreTm={:.2}C, GC={:.1}%): 5'- {}{} -3'",
            c.fwd.full.len(),
            c.fwd.core_tm_c,
            c.fwd.core_gc * 100.0,
            format_strand(&c.fwd.tail5).to_lowercase(),
            format_strand(&c.fwd.core3)
        );
        println!(
            "  Rev ({} nt, coreTm={:.2}C, GC={:.1}%): 5'- {}{} -3'",
            c.rev.full.len(),
            c.rev.core_tm_c,
            c.rev.core_gc * 100.0,
            format_strand(&c.rev.tail5).to_lowercase(),
            format_strand(&c.rev.core3)
        );
        if let Some(m) = c.core_minus_overlap_tm_c {
            println!(
                "  Overlap ({} bp, Tm={:.2}C): {} | Core-Ov Margin={:+.2}C | WorstSlip={:.2} kcal/mol",
                c.overlap_seq.len(),
                c.overlap_tm_c.unwrap_or(0.0),
                format_strand(&c.overlap_seq),
                m,
                c.heterodimer_non_overlap.worst_overall.dg37
            );
        }
        if let Some(rflp) = &report.diagnostic_rflp {
            println!(
                "  Diagnostic RFLP ({}): parent={:?} -> target={:?}",
                rflp.enzyme_name, rflp.source_bands, rflp.target_bands
            );
        }
        if idx == 0 {
            if let Some(out_path) = &export_lean {
                let cert = export_lean4_certificate("AutoVerifiedDesign", &req, c, &profile);
                fs::write(out_path, cert).expect("failed to write Lean 4 certificate");
                println!("  Exported Lean 4 certificate -> {out_path}");
            }
        }
    }
}
