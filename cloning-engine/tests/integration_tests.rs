use cloning_engine::base::{circular_slice, parse_strand, revcomp, Base};
use cloning_engine::designer::{
    audit_existing_split_insert_pair, design_circular_edit, design_t4_insert_primers,
    verify_multi_fragment_ring, EditRequest,
};
use cloning_engine::enzymes::find_enzyme;
use cloning_engine::profiles::{
    CloningRoute, LabProfile, MethylSource, OverlapAssemblyKit, PolymerasePreset, SdmDesignTier,
};
use cloning_engine::thermo::{duplex_thermo_int, PcrConditions, ThermoError, ThermoInt};
use cloning_engine::translation::{rescue_codons_for_insert, translate};
use cloning_engine::verifier::{
    certify_edit_candidate, export_lean4_certificate, AssumptionState, Assumptions, Certification,
    Gate2Verdict, Gate3Verdict,
};

const REAL_PLASMID_7235: &str = "gccaattcaatatggcgtatatggactcatgccaattcaatatggtggatctggacctgtgccaattcaatatggcgtatatggactcgtgccaattcaatatggtggatctggaccccagccaattcaatatggcggacttggcaccatgccaattcaatatggcggacctggcactgtgccaactggggaggggtctacttggcacggtgccaagtttgaggaggggtcttggccctgtgccaagtccgccatattgaattggcatggtgccaataatggcggccatattggctatatgccaggatcaatatataggcaatatccaatatggccctatgccaatatggctattggccaggttcaatactatgtattggccctatgccatatagtattccatatatgggttttcctattgacgtagatagcccctcccaatgggcggtcccatataccatatatggggcttcctaataccgcccatagccactcccccattgacgtcaatggtctctatatatggtctttcctattgacgtcatatgggcggtcctattgacgtatatggcgcctcccccattgacgtcaattacggtaaatggcccgcctggctcaatgcccattgacgtcaataggaccacccaccattgacgtcaatgggatggctcattgcccattcatatccgttctcacgccccctattgacgtcaatgacggtaaatggcccacttggcagtacatcaatatctattaatagtaacttggcaagtacattactattggaagtacgccagggtacattggcagtactcccattgacgtcaatggcggtaaatggcccgcgatggctgccaagtacatccccattgacgtcaatggggaggggcaatgacgcaaatgggcgttccattgacgtaaatgggcggtaggcgtgcctaatgggaggtctatataagcaatgctcgtttagggaaccgccattctgcctggggacgtcggagcaagctttcatttaggtgacactatagaatacaagctacttgttctatggagacagacacactcctgctatgggtactgctgctctgggttccaggttccactggtgacgaacaaaaactcatctcagaagaggatctgaatgctgtgggccaggacacgcaggaggtcatcgtggtgccacactccttgccctttaaggtggtggtgatctcagccatcctggccctggtggtgctcaccatcatctcccttatcatcctcatcatgctttggcagaagaagccacgtgGTGGCTCTGGAGGACTCGAGAAGtccATGTCCAGCATGGTGAGCGATACTAGCTGTACCTTCCCATCATCTGACGGAATCTTCTGGAAGCACTGGATTCAGACTAAGGACGGCCAGTGTGGCAGCCCACTGGTGAGCACACGAGACGGATTCATCGTGGGGATTCACAGCGCCTCCAACTTTACAAACACCAATAACTATTTCACCTCAGTGCCAAAGAACTTTATGGAGCTGCTGACCAACCAGGAGGCCCAGCAGTGGGTGAGCGGGTGGCGCCTGAACGCCGATTCCGTGCTGTGGGGCGGGCACAAGGTGTTTATGACCGCATGcggtggcggtggctctggaggtggtgggtccggaggaggaggtggcggttccggcggaggtgggtctGGTGGAGGTGGATCTGGAGGTGGTGGATCAGGAGGAGGAGGTTCAGGCGGCCGCATGCTTCAACTTCCTCCTCTTGAACGTCTTACTCTCGAAATGGGCGAGAGCCTGTTCAAGGGACCTAGGGACTACAACCCTATCAGTAGCACAATTTGTCACCTGACCAACGAGAGTGATGGCCACACAACAAGCCTGTACGGCATCGGGTTCGGACCCTTTATCATCACCAACAAGCACCTGTTCAGGCGGAATAATGGCACTCTGCTGGTGCAGAGCCTGCACGGGGTGTTCAAAGTGAAGAACACAACCACTCTGCAGCAGCACCTGATCGATGGGCGGGATATGATCATCATTAGGATGCCCAAGGACTTCCCCCCTTTTCCTCAGAAACTGAAGTTCCGAGAGCCCCAGAGAGAGGAGAGAATCTGTCTGGTGACCACAAACTTTCAGGAGCTCATGGATATCAAACTGCTGTGTGATACCGTTGTTGAAAGCGTTCGTGATCTGACCGGCTACGACCGTGTTATGGTGTATAAATTCCACGAAGATGAACATGGTGAAGTTGTTGCAGAAAGCAAACGTGATGACCTGGAACCGTATATTGGTCTGCATTATCCAGCAACCGATATTCCGCAGGCAAGCCGTTTCCTGTTCAAACAGAATCGTGTGCGCATGATTGTTGATTGTAATGCAACACCGGTTCTGGTTGTTCAGGATGATCGTCTGACCCAGAGCATGTGTCTGGTTGGTAGCACCCTGCGTGCACCGCATGGTTGTCATAGCCAGTATATGGCAAATATGGGTAGCATCGCAAGCCTGGCCATGGCGGTGATCATCAATGGTAATGAAGATGATGGTAGCAATGTTGCAAGCGGTCGTAGCAGCATGCGTCTGTGGGGTCTGGTTGTGTGTCATCATACCAGCAGTCGCTGCATTCCGTTTCCGCTGCGTTATGCATGTGAATTTCTGATGCAGGCATTTGGACTGCAGCTGAATATGGAACTGCAACTGGCACTGCAGATGAGCGAAAAACGTATCGATGAATTCTATAGTTGTCCATATGCTGGCTCGGAGTGTGCTGCTGTAGGTGACATTACTTTCCTTGTTGCTCATTTAAGAGATGATCATAAAGTCGATGAAAACCTCTACTTTCAGATGATGCATACTGGATGTACGTTTAATCATCGTTATGTTAAATCTAATCCACGCGAAGTAGAGAACGCTACTTGGATGCTAACGGTGTTTCAATGTTTTGGTCAATACTTTTGTCTTCATTTTGAAGCGTTTCAGCTCGGTATGGCTCCAGTTTACATGGCGTTTCTGAGATTCATGGGCGATGAAGATGACGCACGAAACTATACATACAGTTTAGAAGTTGGAGGCAGTGGGAGAAAACAGACATGGGAAGGGACACCAAGAAGTGTCAGAGATAGTCACAGGAAAGTCAGAGACAGTCATGACGGTCTTATAATCCAAAGAAACATGGCAGGCGGAGGATCCGACTACAAGGATGACGACGATAAGGAATTCACCATGTCTAGATCTAGATTAGATAAAAgtaaagtgattaacagcgcattagagctgcttaatgaggtcggaatcgaaggtttaacaacccgtaaactcgcccagaagctaggtgtagagcagcctacattgtattggcatgtaaaaaataagcgggctttgctcgacgccttagccattgagatgttagataggcaccatactcacttttgccctttagaaggggaaagctggcaagattttttacgtaataacgctaaaagttttagatgtgctttactaagtcatcgcgatggagcaaaagtacatttaggtacacggcctacagaaaaacagtatgaaactctcgaaaatcaattagcctttttatgccaacaaggtttttcactagagaatgcattatatgcactcagcgctgtggggcattttactttaggttgcgtattggaagatcaagagcatcaagtcgctaaagaagaaagggaaacacctactactgatagtatgccgccattattacgacaagctatcgaattatttgatcaccaaggtgcagagccagccttcttattcggccttgaattgatcatatgcggattagaaaaacaacttaaatgtgaaagtgggtccgcgtacagccgcgcgcgtacgaaaaacaattacgggtctaccatcgagggcctgctcgatctcccggacgacgacgcccccgaagaggcggggctggcggctccgcgcctgtcctttctccccgcgggacacacgcgcagactgtcgacggcccccccgaccgatgtcagcctgggggacgagctccacttagacggcgaggacgtggcgatggcgcatgccgacgcgctagacgatttcgatctggacatgttgggggacggggattccccgggtccgggatttaccccccacgactccgccccctacggcgctctggatatggccgacttcgagtttgagcagatgtttaccgatgcccttggaattgacgagtacggtgggtaggctagcctccctatagtgagtcgtattacgtagatccagacatgataagatacattgatgagtttggacaaaccacaactagaatgcagtgaaaaaaatgctttatttgtgaaatttgtgatgctattgctttatttgtaaccattataagctgcaataaacaagttaacaacaacaattgcattcattttatgtttcaggttcagggggaggtgtgggaggttttttaattcgcgtccgcggcgccaatgcattgggcccggtacccagcttttgttccctttagtgagggttaattgcgcgcttggcgtaatcatggtcatagctgtttcctgtgtgaaattgttatccgctcacaattccacacaacatacgagccgggagcataaagtgtaaagcctggggtgcctaatgagtgagctaactcacattaattgcgttgcgctcactgcccgctttccagtcgggaaacctgtcgtgccagctgcattaatgaatcggccaacgcgcggggagaggcggtttgcgtattgggcgctcttccgcttcctcgctcactgactcgctgcgctcggtcgttcggctgcgggagcggtatcagctcactcaaaggcggtaatacggttatccacagaatcaggggataacgcaggaaagaacatgtgagcaaaaggccagcaaaaggccaggaaccgtaaaaaggccgcgttgctggcgtttttccataggctccgcccccctgacgagcatcacaaaaatcgacgctcaagtcagaggtggcgaaacccgacaggactataaagataccaggcgtttccccctggaagctccctcgtgcgctctcctgttccgaccctgccgcttaccggatacctgtccgcctttctcccttcgggaagcgtggcgctttctcatagctcacgctgtaggtatctcagttcggtgtaggtcgttcgctccaagctgggctgtgtgcacgaaccccccgttcagcccgaccgctgcgccttatccggtaactatcgtcttgagtccaacccggtaagacacgacttatcgccactggcagcagccactggtaacaggattagcagagcgaggtatgtaggcggtgctacagagttcttgaagtggtggcctaactacggctacactagaagaacagtatttggtatctgcgctctgctgaagccagttaccttcggaaaaagagttggtagctcttgatccggcaaacaaaccaccgctggtagcggtggtttttttgtttgcaagcagcagattacgcgcagaaaaaaaggatctcaagaagatcctttgatcttttctacggggtctgacgctcagtggaacgaaaactcacgttaagggattttggtcatgagattatcaaaaaggatcttcacctagatccttttaaattaaaaatgaagttttaaatcaatctaaagtatatatgagtaaacttggtctgacagttaccaatgcttaatcagtgaggcacctatctcagcgatctgtctatttcgttcatccatagttgcctgactccccgtcgtgtagataactacgatacgggagggcttaccatctggccccagtgctgcaatgataccgcgagacccacgctcaccggctccagatttatcagcaataaaccagccagccggaagggccgagcgcagaagtggtcctgcaactttatccgcctccatccagtctattaattgttgccgggaagctagagtaagtagttcgccagttaatagtttgcgcaacgttgttgccattgctacaggcatcgtggtgtcacgctcgtcgtttggtatggcttcattcagctccggttcccaacgatcaaggcgagttacatgatcccccatgttgtgcaaaaaagcggttagctccttcggtcctccgatcgttgtcagaagtaagttggccgcagtgttatcactcatggttatggcagcactgcataattctcttactgtcatgccatccgtaagatgcttttctgtgactggtgagtactcaaccaagtcattctgagaatagtgtatgcggcgaccgagttgctcttgcccggcgtcaatacgggataataccgcgccacatagcagaactttaaaagtgctcatcattggaaaacgttcttcggggcgaaaactctcaaggatcttaccgctgttgagatccagttcgatgtaacccactcgtgcacccaactgatcttcagcatcttttactttcaccagcgtttctgggtgagcaaaaacaggaaggcaaaatgccgcaaaaaagggaataagggcgacacggaaatgttgaatactcatactcttcctttttcaatattattgaagcatttatcagggttattgtctcatgagcggatacatatttgaatgtatttagaaaaataaacaaataggggttccgcgcacatttccccgaaaagtgccacctaaattgtaagcgttaatattttgttaaaattcgcgttaaatttttgttaaatcagctcattttttaaccaataggccgaaatcggcaaaatcccttataaatcaaaagaatagaccgagatagggttgagtgttgttccagtttggaacaagagtccactattaaagaacgtggactccaacgtcaaagggcgaaaaaccgtctatcagggcgatggcccactacgtgaaccatcaccctaatcaagttttttggggtcgaggtgccgtaaagcactaaatcggaaccctaaagggagcccccgatttagagcttgacggggaaagccggcgaacgtggcgagaaaggaagggaagaaagcgaaaggagcgggcgctagggcgctggcaagtgtagcggtcacgctgcgcgtaaccaccacacccgccgcgcttaatgcgccgctacagggcgcgtcccattcgccattcaggctgcgcaactgttgggaagggcgatcggtgcgggcctcttcgctattacgccagtcgacc";

const INSERT_GGGGSX3: &str = "GGTGGCGGAGGTAGCGGAGGTGGCGGATCTGGCGGTGGAGGGTCC";

#[test]
fn thermo_fixed_point_matches_lean4_exactly() {
    let fwd28 = parse_strand("ATGGATATCAAACTGCTGTGTGATACCG").unwrap();
    let rev25 = parse_strand("CTGAAAGTTTGTGGTCACCAGACAG").unwrap();
    let ov15 = parse_strand("GATCTGGCGGTGGAG").unwrap();
    assert_eq!(duplex_thermo_int(&fwd28), Ok(ThermoInt { dh10: -2178, ds10: -5931 }));
    assert_eq!(duplex_thermo_int(&rev25), Ok(ThermoInt { dh10: -1962, ds10: -5330 }));
    assert_eq!(duplex_thermo_int(&ov15), Ok(ThermoInt { dh10: -1170, ds10: -3137 }));
    // Exact reverse-complement symmetry
    assert_eq!(duplex_thermo_int(&revcomp(&fwd28)), duplex_thermo_int(&fwd28));
    // Ambiguous IUPAC strictly rejected (PRD T33)
    let ambig = parse_strand("ATGCN").unwrap();
    assert_eq!(duplex_thermo_int(&ambig), Err(ThermoError::AmbiguousBase { at: 4 }));
}

#[test]
fn forensic_audit_catches_real_world_lab_midpoint_sdm_hazards() {
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let insert = parse_strand(INSERT_GGGGSX3).unwrap();
    assert_eq!(plasmid.len(), 7235);
    assert_eq!(insert.len(), 45);

    let req = EditRequest {
        plasmid,
        del_start: 2136,
        del_end: 2142,
        insert,
        max_oligo_bp: 65,
        conditions: PcrConditions::default(),
    };

    let lab_fw = parse_strand("GGAGGTGGCGGATCTGGCGGTGGAGGGTCCATGGATATCAAACTGCTGTGTG").unwrap();
    let lab_rv = parse_strand("AGATCCGCCACCTCCGCTACCTCCGCCACCCTGAAAGTTTGTGGTCACCAG").unwrap();
    let profile = LabProfile::my_lab();

    let audit = audit_existing_split_insert_pair(&req, &lab_fw, &lab_rv, &profile).unwrap();
    assert_eq!(
        audit.tier,
        SdmDesignTier::PassWithCaution("LOW_TM_MARGIN_PRIMER_SEQUESTRATION_RISK")
    );
    assert!(!audit.kit_safe, "39.1 C slippage MUST fail 37 C ELPIS Overlap Cloner gate");
    assert!(audit.core_minus_overlap_tm_c.unwrap() < 2.0);
    assert!(audit.heterodimer_non_overlap.worst_overall.dg37 < -12.0);
    assert_eq!(
        audit.fwd.specificity.max_offsite_tail_repeat_bp, 11,
        "Must detect 11-bp match to existing GS-linker at bp 1659"
    );
}

#[test]
fn my_lab_profile_designs_certified_45bp_edit_and_excludes_kld() {
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let insert = parse_strand(INSERT_GGGGSX3).unwrap();
    let req = EditRequest {
        plasmid,
        del_start: 2136,
        del_end: 2142,
        insert,
        max_oligo_bp: 65,
        conditions: PcrConditions::default(),
    };
    let my_lab = LabProfile::my_lab();
    let cands = design_circular_edit(&req, &my_lab);
    assert!(!cands.is_empty());
    // KLD must NEVER appear under `my_lab`!
    assert!(!cands.iter().any(|c| c.route == CloningRoute::BackToBackKld));

    let best = &cands[0];
    assert_eq!(best.route, CloningRoute::SplitInsertOverlapCloner);
    assert_eq!(best.tier, SdmDesignTier::CertifiedPass);
    assert!(best.kit_safe, "Must pass 37 C ELPIS Overlap Cloner gate");
    assert!(best.core_minus_overlap_tm_c.unwrap() >= 5.0);

    let assumptions = Assumptions {
        template_methyl: MethylSource::DamPlusHost,
        polymerase: PolymerasePreset::PlatinumSuperFiII,
        thermocycler_tol_c: 1,
        salt_tol_pct: 5,
        target_approved: AssumptionState::Confirmed,
        repeat_scan_complete: true,
    };
    let report = certify_edit_candidate(&req, best, &my_lab, &assumptions, Some((1050, 4233)));
    assert_eq!(report.certification, Certification::CertifiedPass);
    assert_eq!(report.simulated_product_len, 7274);
    // Diagnostic SacI shift: [1890, 5345] -> [7274]
    let rflp = report.diagnostic_rflp.expect("Should find SacI diagnostic RFLP");
    assert_eq!(rflp.enzyme_name, "SacI");
    assert_eq!(rflp.source_bands, vec![1890, 5345]);
    assert_eq!(rflp.target_bands, vec![7274]);
}

#[test]
fn universal_profile_enables_kld_and_certifies() {
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let insert = parse_strand(INSERT_GGGGSX3).unwrap();
    let req = EditRequest {
        plasmid,
        del_start: 2136,
        del_end: 2142,
        insert,
        max_oligo_bp: 60,
        conditions: PcrConditions::default(),
    };
    let universal = LabProfile::universal();
    let cands = design_circular_edit(&req, &universal);
    let kld = cands
        .iter()
        .find(|c| c.route == CloningRoute::BackToBackKld)
        .expect("Universal profile must offer BackToBackKld");
    let assumptions = Assumptions {
        template_methyl: MethylSource::DamPlusHost,
        polymerase: PolymerasePreset::KodHotStart,
        thermocycler_tol_c: 1,
        salt_tol_pct: 5,
        target_approved: AssumptionState::Confirmed,
        repeat_scan_complete: true,
    };
    let report = certify_edit_candidate(&req, kld, &universal, &assumptions, Some((1050, 4233)));
    assert_eq!(report.certification, Certification::CertifiedPass);
    assert_eq!(report.simulated_product_len, 7274);
}

#[test]
fn codon_rescue_eliminates_repeats_and_enables_short_60nt_mylab_certified_pass() {
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let orig_insert = parse_strand(INSERT_GGGGSX3).unwrap();
    let left6 = circular_slice(&plasmid, 2136 - 6, 6);
    let right6 = circular_slice(&plasmid, 2142, 6);
    let cond = PcrConditions::default();

    let rescue = rescue_codons_for_insert(&orig_insert, &plasmid, &left6, &right6, &cond).unwrap();
    assert_eq!(rescue.amino_acids, "GGGGSGGGGSGGGGS");
    assert!(rescue.boundary_palindrome_eliminated, "8-bp TCCATGGA boundary palindrome must be eliminated");
    assert!(rescue.max_internal_repeat_bp < 9, "9-bp GGTGGCGGA internal repeat must be eliminated");
    assert!(rescue.max_plasmid_homology_bp < 11, "11-bp existing GS-linker match must be eliminated");

    let rescued_seq = parse_strand(&rescue.rescued_dna).unwrap();
    assert_eq!(translate(&rescued_seq).unwrap(), "GGGGSGGGGSGGGGS");

    let req = EditRequest {
        plasmid,
        del_start: 2136,
        del_end: 2142,
        insert: rescued_seq,
        max_oligo_bp: 60, // Strict <= 60 nt standard desalted oligo cap!
        conditions: cond,
    };
    let my_lab = LabProfile::my_lab();
    let cands = design_circular_edit(&req, &my_lab);
    let best = &cands[0];
    assert!(best.fwd.full.len() <= 60 && best.rev.full.len() <= 60);
    assert_eq!(best.tier, SdmDesignTier::CertifiedPass);
    assert!(best.kit_safe);
    assert!(
        best.core_minus_overlap_tm_c.unwrap() >= 5.0,
        "margin={:.2}C",
        best.core_minus_overlap_tm_c.unwrap()
    );
    println!(
        "Codon Rescue CertifiedPass (<=60nt): rescued={} | F={}nt R={}nt | margin={:+.2}C",
        rescue.rescued_dna,
        best.fwd.full.len(),
        best.rev.full.len(),
        best.core_minus_overlap_tm_c.unwrap()
    );
}

#[test]
fn t4_domestication_and_multi_fragment_elpis_ring_gates() {
    let cond = PcrConditions::default();
    let eco = find_enzyme("EcoRI").unwrap();
    let bam = find_enzyme("BamHI").unwrap();

    // Clean insert passes directional EcoRI/BamHI T4 design
    let clean_insert = parse_strand("ATGAGCGATACTAGCTGTACCTTCCCATCATCTGACGGAATCTTCTGGAAGCACTGGATTCAGACTAAGGAC").unwrap();
    let t4 = design_t4_insert_primers(&clean_insert, &eco, &bam, &cond).unwrap();
    assert!(t4.directional);
    assert!(t4.fwd_primer.contains("GAATTC"));
    assert!(t4.rev_primer.contains("GGATCC"));

    // Internal EcoRI site strictly rejected (domestication axiom)
    let dirty_insert = parse_strand("ATGAGCGATACTGAATTCACCTTCCCATCATCTGACGGAATCTTCTGG").unwrap();
    assert!(design_t4_insert_primers(&dirty_insert, &eco, &bam, &cond).is_err());

    // Multi-fragment ELPIS Overlap Cloner (37 C): valid 3-part ring passes; duplicate fails
    let j1 = parse_strand("GATCTGGCGGTGGAG").unwrap();
    let j2 = parse_strand("CTGAAAGTTTGTGGT").unwrap();
    let j3 = parse_strand("ATGGATATCAAACTG").unwrap();
    assert!(verify_multi_fragment_ring(
        &[j1.clone(), j2.clone(), j3.clone()],
        OverlapAssemblyKit::ElpisOverlapCloner37C,
        &cond
    )
    .is_ok());
    assert!(verify_multi_fragment_ring(
        &[j1.clone(), j1, j3],
        OverlapAssemblyKit::ElpisOverlapCloner37C,
        &cond
    )
    .is_err());
}

#[test]
fn adversarial_corruptions_block_certification() {
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let insert = parse_strand(INSERT_GGGGSX3).unwrap();
    let req = EditRequest {
        plasmid,
        del_start: 2136,
        del_end: 2142,
        insert,
        max_oligo_bp: 65,
        conditions: PcrConditions::default(),
    };
    let my_lab = LabProfile::my_lab();
    let best = design_circular_edit(&req, &my_lab).remove(0);

    // 1. Unmethylated template strictly blocks DpnI clearance (Gate 2)
    let unmethyl = Assumptions {
        template_methyl: MethylSource::InVitroUnmethylated,
        polymerase: PolymerasePreset::PlatinumSuperFiII,
        thermocycler_tol_c: 1,
        salt_tol_pct: 5,
        target_approved: AssumptionState::Confirmed,
        repeat_scan_complete: true,
    };
    let rep_unmethyl = certify_edit_candidate(&req, &best, &my_lab, &unmethyl, None);
    assert!(matches!(rep_unmethyl.gate2, Gate2Verdict::Blocked(_)));
    assert!(matches!(rep_unmethyl.certification, Certification::Blocked(_)));

    // 2. Unknown assumption never certifies (Deep Axiom 6)
    let unconf = Assumptions {
        template_methyl: MethylSource::DamPlusHost,
        polymerase: PolymerasePreset::PlatinumSuperFiII,
        thermocycler_tol_c: 1,
        salt_tol_pct: 5,
        target_approved: AssumptionState::Unknown,
        repeat_scan_complete: true,
    };
    let rep_unconf = certify_edit_candidate(&req, &best, &my_lab, &unconf, None);
    assert!(matches!(rep_unconf.certification, Certification::ConditionalHold(_)));

    // 3. 1-bp corruption in Fwd tail breaks terminal repeat -> caught by Gate 3!
    let mut corrupted = best.clone();
    corrupted.fwd.tail5[0] = match corrupted.fwd.tail5[0] {
        Base::A => Base::G,
        _ => Base::A,
    };
    let ok_assump = Assumptions {
        template_methyl: MethylSource::DamPlusHost,
        polymerase: PolymerasePreset::PlatinumSuperFiII,
        thermocycler_tol_c: 1,
        salt_tol_pct: 5,
        target_approved: AssumptionState::Confirmed,
        repeat_scan_complete: true,
    };
    let rep_corrupt = certify_edit_candidate(&req, &corrupted, &my_lab, &ok_assump, None);
    assert!(matches!(rep_corrupt.gate3, Gate3Verdict::NotReconstructable(_)));
    assert!(matches!(rep_corrupt.certification, Certification::Blocked(_)));
}

#[test]
fn rust_exported_lean4_certificate_verifies_in_lean4_kernel() {
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let insert = parse_strand(INSERT_GGGGSX3).unwrap();
    let req = EditRequest {
        plasmid,
        del_start: 2136,
        del_end: 2142,
        insert,
        max_oligo_bp: 65,
        conditions: PcrConditions::default(),
    };
    let my_lab = LabProfile::my_lab();
    let best = design_circular_edit(&req, &my_lab).remove(0);

    let cert = export_lean4_certificate("RustAutoCert45bp", &req, &best, &my_lab);
    let cert_path = std::env::temp_dir().join("rust_auto_cert_45bp.lean");
    std::fs::write(&cert_path, &cert).expect("write cert");

    // Invoke real Lean 4 kernel if installed (in devbox: ~/.elan/bin/lake)
    let home = std::env::var("HOME").unwrap_or_default();
    let lake_bin = format!("{home}/.elan/bin/lake");
    let lean_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../lean");
    if std::path::Path::new(&lake_bin).exists() && lean_dir.exists() {
        let output = std::process::Command::new(&lake_bin)
            .args(["env", "lean", cert_path.to_str().unwrap()])
            .current_dir(&lean_dir)
            .output()
            .expect("failed to invoke lake env lean");
        assert!(
            output.status.success(),
            "Lean 4 kernel rejected Rust-generated certificate!\nstdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let _ = std::fs::remove_file(&cert_path);
}

#[test]
fn snapgene_dna_binary_parser_and_auto_recommender_verified() {
    use cloning_engine::fileio::parse_plasmid_auto;
    use cloning_engine::recommender::{recommend_cloning_routes, EditAction};

    // Build a genuine binary SnapGene .dna packet stream in memory
    let mut dna_bytes: Vec<u8> = Vec::new();
    // Cookie packet 0x09 (len 14)
    dna_bytes.push(0x09);
    dna_bytes.extend_from_slice(&14u32.to_be_bytes());
    dna_bytes.extend_from_slice(b"SnapGene");
    dna_bytes.extend_from_slice(&[0, 1, 0, 14, 0, 14]);
    // Sequence packet 0x00 (props=0x05 circular+Dam+, seq="ATGGAGCTCATGGATATC")
    let seq_payload = b"\x05ATGGAGCTCATGGATATC";
    dna_bytes.push(0x00);
    dna_bytes.extend_from_slice(&(seq_payload.len() as u32).to_be_bytes());
    dna_bytes.extend_from_slice(seq_payload);
    // Features XML packet 0x0A
    let xml = br##"<Features><Feature name="TEV_Domain" type="CDS" directionality="1"><Segment range="1-18" color="#0d9488"/></Feature></Features>"##;
    dna_bytes.push(0x0A);
    dna_bytes.extend_from_slice(&(xml.len() as u32).to_be_bytes());
    dna_bytes.extend_from_slice(xml);

    let parsed = parse_plasmid_auto(&dna_bytes, "test.dna").expect("parse SnapGene .dna");
    assert_eq!(parsed.format, "SnapGene (.dna)");
    assert_eq!(parsed.sequence.len(), 18);
    assert!(parsed.dam_methylated);
    assert_eq!(parsed.features.len(), 1);
    assert_eq!(parsed.features[0].name, "TEV_Domain");
    assert_eq!(parsed.features[0].start, 0);
    assert_eq!(parsed.features[0].end, 18);

    // Auto-Recommender checks across user actions under `My Lab`
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let my_lab = LabProfile::my_lab();

    let (act_pt, recs_pt) = recommend_cloning_routes(&plasmid, 2136, 2139, 3, &my_lab);
    assert_eq!(act_pt, EditAction::Substitute);
    assert_eq!(recs_pt[0].route, CloningRoute::PointSdmLiuNaismith);

    let (act_45, recs_45) = recommend_cloning_routes(&plasmid, 2136, 2142, 45, &my_lab);
    assert_eq!(act_45, EditAction::Substitute);
    assert_eq!(recs_45[0].route, CloningRoute::SplitInsertOverlapCloner);

    let (act_long, recs_long) = recommend_cloning_routes(&plasmid, 2136, 2142, 400, &my_lab);
    assert_eq!(act_long, EditAction::Subclone);
    assert!(
        recs_long[0].route == CloningRoute::T4RestrictionLigation
            || recs_long[0].route == CloningRoute::MultiFragOverlapCloner
    );
    assert!(recs_long.iter().any(|r| r.route == CloningRoute::T4RestrictionLigation));

    // Protocol generator sanity check (SuperFi II & KOD Hot Start)
    let proto_sf = cloning_engine::protocol::generate_protocol(
        CloningRoute::SplitInsertOverlapCloner,
        PolymerasePreset::PlatinumSuperFiII,
        7289,
        64.1,
        "SacI: [1890, 5345] -> [7274]".into(),
    );
    assert_eq!(proto_sf.gel_guide.agarose_pct, "0.8% Agarose");
    assert_eq!(proto_sf.master_mix_50ul.len(), 5);
    let proto_kod = cloning_engine::protocol::generate_protocol(
        CloningRoute::T4RestrictionLigation,
        PolymerasePreset::KodHotStart,
        1200,
        62.5,
        "EcoRI/BamHI".into(),
    );
    assert_eq!(proto_kod.gel_guide.agarose_pct, "1.0% Agarose");
    assert_eq!(proto_kod.master_mix_50ul.len(), 8);
}

#[test]
fn multi_insert_1_to_4_elpis_assembly_verified() {
    use cloning_engine::designer::design_multi_insert_assembly;
    let plasmid = parse_strand(REAL_PLASMID_7235).unwrap();
    let cond = PcrConditions::default();
    let ins_pool = vec![
        ("Insert 1 (Tag)".to_string(), parse_strand("ATGAGCGATACTAGCTGTACCTTCCCATCATCTGACGGAATCTTCTGGAAGCACTGGATTCAGAC").unwrap()),
        ("Insert 2 (Linker)".to_string(), parse_strand("GGTGGCGGAGGTAGCGGAGGTGGCGGATCTGGCGGTGGAGGGTCCACTAAGGACGGCCAGTGTGG").unwrap()),
        ("Insert 3 (DomainA)".to_string(), parse_strand("CACCACTCTGCAGCAGCACCTGATCGATGGGCGGGATATGATCATCATTAGGATGCCCAAGGACT").unwrap()),
        ("Insert 4 (Reporter)".to_string(), parse_strand("TTTCCGCAGGCAAGCCGTTTCCTGTTCAAACAGAATCGTGTGCGCATGATTGTTGATTGTAATGC").unwrap()),
    ];
    for count in 1..=4 {
        let res = design_multi_insert_assembly(
            &plasmid,
            2136,
            &ins_pool[..count],
            OverlapAssemblyKit::ElpisOverlapCloner37C,
            &cond,
        )
        .expect("1..4 insert ELPIS assembly should pass UniqueRingGraph & 37C gate");
        assert_eq!(res.fragment_count, count + 1);
        assert_eq!(res.insert_primers.len(), count);
        assert_eq!(res.junctions.len(), count + 1);
        assert!(res.unique_ring_verified);
        assert_eq!(res.overlap_bp, if count >= 3 { 20 } else { 18 });
    }
}
