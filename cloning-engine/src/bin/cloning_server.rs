//! Zero-dependency local HTTP API & static web server for `Cloning Studio`.
//! Serves `../web/` static assets and exposes the formally verified Rust `cloning-engine`
//! endpoints:
//!   - `GET  /api/health`
//!   - `POST /api/design` (circular edit primer design + optional Codon Rescue + 3-Gate + RFLP + Lean 4 cert)
//!   - `POST /api/audit`  (forensic audit of existing user-supplied Fwd/Rev primers)

#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};

use cloning_engine::base::{circular_slice, format_strand, parse_strand};
use cloning_engine::designer::{
    audit_existing_split_insert_pair, design_circular_edit, EditDesignCandidate, EditRequest,
};
use cloning_engine::json::{escape_json, json_get_bool, json_get_str, json_get_usize};
use cloning_engine::profiles::{LabProfile, MethylSource, PolymerasePreset, SdmDesignTier};
use cloning_engine::thermo::PcrConditions;
use cloning_engine::translation::rescue_codons_for_insert;
use cloning_engine::verifier::{
    certify_edit_candidate, export_lean4_certificate, AssumptionState, Assumptions, ThreeGateReport,
};

fn candidate_to_json(c: &EditDesignCandidate, rep: &ThreeGateReport, lean_cert: Option<&str>) -> String {
    let tier_str = match &c.tier {
        SdmDesignTier::CertifiedPass => "CertifiedPass".to_string(),
        SdmDesignTier::PassWithCaution(r) => format!("PassWithCaution:{r}"),
        SdmDesignTier::Blocked(r) => format!("Blocked:{r}"),
    };
    let rflp_json = match &rep.diagnostic_rflp {
        Some(r) => format!(
            "{{\"enzyme\":\"{}\",\"sourceBands\":{:?},\"targetBands\":{:?}}}",
            r.enzyme_name, r.source_bands, r.target_bands
        ),
        None => "null".to_string(),
    };
    let cert_json = match lean_cert {
        Some(s) => format!("\"{}\"", escape_json(s)),
        None => "null".to_string(),
    };
    format!(
        "{{\
        \"route\":\"{:?}\",\
        \"tier\":\"{}\",\
        \"kitSafe\":{},\
        \"certification\":\"{}\",\
        \"gate1\":\"{}\",\
        \"gate2\":\"{}\",\
        \"gate3\":\"{}\",\
        \"fwdTail\":\"{}\",\
        \"fwdCore\":\"{}\",\
        \"fwdFull\":\"{}\",\
        \"fwdLen\":{},\
        \"fwdCoreTm\":{:.2},\
        \"fwdCoreGc\":{:.1},\
        \"fwdFullGc\":{:.1},\
        \"fwdHairpinDg\":{:.2},\
        \"fwdHomoDg\":{:.2},\
        \"fwdHomo3pDg\":{:.2},\
        \"fwdOffTargets\":{},\
        \"fwdHits8\":{},\
        \"fwdOffsiteRepeatBp\":{},\
        \"revTail\":\"{}\",\
        \"revCore\":\"{}\",\
        \"revFull\":\"{}\",\
        \"revLen\":{},\
        \"revCoreTm\":{:.2},\
        \"revCoreGc\":{:.1},\
        \"revFullGc\":{:.1},\
        \"revHairpinDg\":{:.2},\
        \"revHomoDg\":{:.2},\
        \"revHomo3pDg\":{:.2},\
        \"revOffTargets\":{},\
        \"revHits8\":{},\
        \"revOffsiteRepeatBp\":{},\
        \"overlapSeq\":\"{}\",\
        \"overlapTm\":{},\
        \"tmDiff\":{:.2},\
        \"coreMinusOverlapTm\":{},\
        \"worstSlippageDg\":{:.2},\
        \"worstSlippageTm\":{},\
        \"worstSlippageMotif\":\"{}\",\
        \"het3pDg\":{:.2},\
        \"ampliconLen\":{},\
        \"productLen\":{},\
        \"dpniSites\":{},\
        \"rflp\":{},\
        \"leanCertificate\":{}\
        }}",
        c.route,
        escape_json(&tier_str),
        c.kit_safe,
        escape_json(&format!("{:?}", rep.certification)),
        escape_json(&format!("{:?}", rep.gate1)),
        escape_json(&format!("{:?}", rep.gate2)),
        escape_json(&format!("{:?}", rep.gate3)),
        format_strand(&c.fwd.tail5).to_lowercase(),
        format_strand(&c.fwd.core3),
        format_strand(&c.fwd.full),
        c.fwd.full.len(),
        c.fwd.core_tm_c,
        c.fwd.core_gc * 100.0,
        c.fwd.full_gc * 100.0,
        c.fwd.hairpin.dg37,
        c.fwd.homodimer.worst_overall.dg37,
        c.fwd.homodimer.worst_three_prime.dg37,
        c.fwd.specificity.off_targets.len(),
        c.fwd.specificity.hits_3p_8mer,
        c.fwd.specificity.max_offsite_tail_repeat_bp,
        format_strand(&c.rev.tail5).to_lowercase(),
        format_strand(&c.rev.core3),
        format_strand(&c.rev.full),
        c.rev.full.len(),
        c.rev.core_tm_c,
        c.rev.core_gc * 100.0,
        c.rev.full_gc * 100.0,
        c.rev.hairpin.dg37,
        c.rev.homodimer.worst_overall.dg37,
        c.rev.homodimer.worst_three_prime.dg37,
        c.rev.specificity.off_targets.len(),
        c.rev.specificity.hits_3p_8mer,
        c.rev.specificity.max_offsite_tail_repeat_bp,
        format_strand(&c.overlap_seq),
        c.overlap_tm_c
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| "null".to_string()),
        c.tm_diff_c,
        c.core_minus_overlap_tm_c
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| "null".to_string()),
        c.heterodimer_non_overlap.worst_overall.dg37,
        c.heterodimer_non_overlap
            .worst_overall
            .tm_c
            .map(|v| format!("{v:.1}"))
            .unwrap_or_else(|| "null".to_string()),
        escape_json(&c.heterodimer_non_overlap.worst_overall.motif),
        c.heterodimer_non_overlap.worst_three_prime.dg37,
        c.expected_amplicon_len,
        c.expected_product_len,
        c.dpni_sites,
        rflp_json,
        cert_json
    )
}

fn handle_design(body: &str) -> (u16, String) {
    let Some(plasmid_str) = json_get_str(body, "plasmid") else {
        return (400, "{\"error\":\"missing plasmid\"}".into());
    };
    let Some(del_start) = json_get_usize(body, "delStart") else {
        return (400, "{\"error\":\"missing delStart\"}".into());
    };
    let Some(del_end) = json_get_usize(body, "delEnd") else {
        return (400, "{\"error\":\"missing delEnd\"}".into());
    };
    let insert_str = json_get_str(body, "insert").unwrap_or_default();
    let profile_str = json_get_str(body, "profile").unwrap_or_else(|| "mylab".into());
    let poly_str = json_get_str(body, "polymerase").unwrap_or_else(|| "superfi".into());
    let max_oligo = json_get_usize(body, "maxOligo").unwrap_or(65);
    let codon_rescue = json_get_bool(body, "codonRescue").unwrap_or(false);

    let plasmid = match parse_strand(&plasmid_str) {
        Ok(s) => s,
        Err(e) => return (400, format!("{{\"error\":\"{}\"}}", escape_json(&e))),
    };
    let mut insert = match parse_strand(&insert_str) {
        Ok(s) => s,
        Err(e) => return (400, format!("{{\"error\":\"{}\"}}", escape_json(&e))),
    };
    if del_end > plasmid.len() || del_start > del_end {
        return (400, "{\"error\":\"invalid delStart/delEnd range\"}".into());
    }

    let profile = if profile_str.eq_ignore_ascii_case("universal") {
        LabProfile::universal()
    } else {
        LabProfile::my_lab()
    };
    let (polymerase, cond) = if poly_str.eq_ignore_ascii_case("kod") {
        (PolymerasePreset::KodHotStart, PcrConditions::kod_hot_start())
    } else if poly_str.eq_ignore_ascii_case("superfi") {
        (PolymerasePreset::PlatinumSuperFiII, PcrConditions::default())
    } else {
        (PolymerasePreset::PlatinumSuperFiII, PcrConditions::default())
    };

    let mut rescue_json = "null".to_string();
    if codon_rescue && !insert.is_empty() && insert.len() % 3 == 0 {
        let n = plasmid.len();
        let left6 = circular_slice(&plasmid, (del_start + n - 6) % n, 6);
        let right6 = circular_slice(&plasmid, del_end, 6);
        if let Ok(res) = rescue_codons_for_insert(&insert, &plasmid, &left6, &right6, &cond) {
            rescue_json = format!(
                "{{\"originalDna\":\"{}\",\"rescuedDna\":\"{}\",\"aminoAcids\":\"{}\",\"maxInternalRepeatBp\":{},\"maxPlasmidHomologyBp\":{},\"bestOverlapTm\":{:.2},\"boundaryPalindromeEliminated\":{}}}",
                res.original_dna,
                res.rescued_dna,
                res.amino_acids,
                res.max_internal_repeat_bp,
                res.max_plasmid_homology_bp,
                res.best_overlap_tm_c,
                res.boundary_palindrome_eliminated
            );
            insert = parse_strand(&res.rescued_dna).unwrap();
        }
    }

    let req = EditRequest {
        plasmid,
        del_start,
        del_end,
        insert,
        max_oligo_bp: max_oligo,
        conditions: cond,
    };
    let cands = design_circular_edit(&req, &profile);
    let assumptions = Assumptions {
        template_methyl: MethylSource::DamPlusHost,
        polymerase,
        thermocycler_tol_c: 1,
        salt_tol_pct: 5,
        target_approved: AssumptionState::Confirmed,
        repeat_scan_complete: true,
    };

    let mut items = Vec::with_capacity(cands.len());
    for (idx, c) in cands.iter().enumerate() {
        let rep = certify_edit_candidate(&req, c, &profile, &assumptions, None);
        let cert = if idx == 0 && !c.overlap_seq.is_empty() {
            Some(export_lean4_certificate("AutoVerifiedDesign", &req, c, &profile))
        } else {
            None
        };
        items.push(candidate_to_json(c, &rep, cert.as_deref()));
    }

    let (action, recs) = cloning_engine::recommender::recommend_cloning_routes(
        &req.plasmid,
        req.del_start,
        req.del_end,
        req.insert.len(),
        &profile,
    );
    let recs_json: Vec<String> = recs
        .iter()
        .map(|r| {
            format!(
                "{{\"rank\":{},\"recommended\":{},\"route\":\"{:?}\",\"title\":\"{}\",\"rationale\":\"{}\"}}",
                r.rank,
                r.recommended,
                r.route,
                escape_json(r.title),
                escape_json(&r.rationale)
            )
        })
        .collect();

    (
        200,
        format!(
            "{{\"profile\":\"{}\",\"action\":\"{:?}\",\"recommendations\":[{}],\"codonRescue\":{},\"candidates\":[{}]}}",
            profile.name,
            action,
            recs_json.join(","),
            rescue_json,
            items.join(",")
        ),
    )
}

fn handle_audit(body: &str) -> (u16, String) {
    let Some(plasmid_str) = json_get_str(body, "plasmid") else {
        return (400, "{\"error\":\"missing plasmid\"}".into());
    };
    let Some(del_start) = json_get_usize(body, "delStart") else {
        return (400, "{\"error\":\"missing delStart\"}".into());
    };
    let Some(del_end) = json_get_usize(body, "delEnd") else {
        return (400, "{\"error\":\"missing delEnd\"}".into());
    };
    let Some(insert_str) = json_get_str(body, "insert") else {
        return (400, "{\"error\":\"missing insert\"}".into());
    };
    let Some(fwd_str) = json_get_str(body, "fwd") else {
        return (400, "{\"error\":\"missing fwd\"}".into());
    };
    let Some(rev_str) = json_get_str(body, "rev") else {
        return (400, "{\"error\":\"missing rev\"}".into());
    };
    let profile_str = json_get_str(body, "profile").unwrap_or_else(|| "mylab".into());

    let plasmid = match parse_strand(&plasmid_str) {
        Ok(s) => s,
        Err(e) => return (400, format!("{{\"error\":\"{}\"}}", escape_json(&e))),
    };
    let insert = match parse_strand(&insert_str) {
        Ok(s) => s,
        Err(e) => return (400, format!("{{\"error\":\"{}\"}}", escape_json(&e))),
    };
    let fwd = match parse_strand(&fwd_str) {
        Ok(s) => s,
        Err(e) => return (400, format!("{{\"error\":\"{}\"}}", escape_json(&e))),
    };
    let rev = match parse_strand(&rev_str) {
        Ok(s) => s,
        Err(e) => return (400, format!("{{\"error\":\"{}\"}}", escape_json(&e))),
    };

    let profile = if profile_str.eq_ignore_ascii_case("universal") {
        LabProfile::universal()
    } else {
        LabProfile::my_lab()
    };
    let req = EditRequest {
        plasmid,
        del_start,
        del_end,
        insert,
        max_oligo_bp: 70,
        conditions: PcrConditions::default(),
    };

    match audit_existing_split_insert_pair(&req, &fwd, &rev, &profile) {
        Ok(cand) => {
            let assumptions = Assumptions {
                template_methyl: MethylSource::DamPlusHost,
                polymerase: PolymerasePreset::PlatinumSuperFiII,
                thermocycler_tol_c: 1,
                salt_tol_pct: 5,
                target_approved: AssumptionState::Confirmed,
                repeat_scan_complete: true,
            };
            let rep = certify_edit_candidate(&req, &cand, &profile, &assumptions, None);
            (200, candidate_to_json(&cand, &rep, None))
        }
        Err(e) => (400, format!("{{\"error\":\"{}\"}}", escape_json(&e))),
    }
}

fn send_response(stream: &mut TcpStream, status: u16, content_type: &str, body: &[u8]) {
    let reason = match status {
        200 => "OK",
        400 => "Bad Request",
        404 => "Not Found",
        405 => "Method Not Allowed",
        _ => "Internal Server Error",
    };
    let header = format!(
        "HTTP/1.1 {status} {reason}\r\n\
        Content-Type: {content_type}\r\n\
        Content-Length: {}\r\n\
        Access-Control-Allow-Origin: *\r\n\
        Access-Control-Allow-Headers: Content-Type\r\n\
        Connection: close\r\n\r\n",
        body.len()
    );
    let _ = stream.write_all(header.as_bytes());
    let _ = stream.write_all(body);
}

fn read_http_request(stream: &mut TcpStream) -> Option<(String, String, String)> {
    let mut buf = Vec::with_capacity(16384);
    let mut chunk = [0u8; 4096];
    let mut header_end = None;
    let mut content_len = 0usize;

    loop {
        let n = stream.read(&mut chunk).ok()?;
        if n == 0 {
            break;
        }
        buf.extend_from_slice(&chunk[..n]);
        if header_end.is_none() {
            if let Some(pos) = buf.windows(4).position(|w| w == b"\r\n\r\n") {
                header_end = Some(pos + 4);
                let hdr = String::from_utf8_lossy(&buf[..pos]);
                for line in hdr.lines() {
                    if let Some(v) = line.strip_prefix("Content-Length:").or_else(|| line.strip_prefix("content-length:")) {
                        content_len = v.trim().parse::<usize>().unwrap_or(0);
                    }
                }
            }
        }
        if let Some(he) = header_end {
            if buf.len() >= he + content_len {
                break;
            }
        }
    }

    let he = header_end?;
    let header_str = String::from_utf8_lossy(&buf[..he]);
    let mut first = header_str.lines().next()?.split_whitespace();
    let method = first.next()?.to_string();
    let path = first.next()?.to_string();
    let body = String::from_utf8_lossy(&buf[he..he + content_len]).to_string();
    Some((method, path, body))
}

fn serve_static(web_dir: &Path, path: &str) -> (u16, &'static str, Vec<u8>) {
    let rel = if path == "/" { "index.html" } else { path.trim_start_matches('/') };
    if rel.contains("..") {
        return (400, "text/plain", b"Bad path".to_vec());
    }
    let full = web_dir.join(rel);
    match fs::read(&full) {
        Ok(bytes) => {
            let ct = if rel.ends_with(".html") {
                "text/html; charset=utf-8"
            } else if rel.ends_with(".css") {
                "text/css; charset=utf-8"
            } else if rel.ends_with(".js") {
                "application/javascript; charset=utf-8"
            } else {
                "application/octet-stream"
            };
            (200, ct, bytes)
        }
        Err(_) => (404, "text/plain", b"Not Found".to_vec()),
    }
}

fn main() {
    let port = env::var("PORT").unwrap_or_else(|_| "8787".to_string());
    let web_dir = env::var("WEB_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../web"));
    let addr = format!("127.0.0.1:{port}");
    let listener = TcpListener::bind(&addr).expect("failed to bind cloning-server");
    println!("cloning-server listening on http://{addr} (web_dir={})", web_dir.display());

    for stream in listener.incoming().flatten() {
        let mut s = stream;
        if let Some((method, path, body)) = read_http_request(&mut s) {
            if method == "OPTIONS" {
                send_response(&mut s, 200, "text/plain", b"");
            } else if method == "GET" && path == "/api/health" {
                send_response(&mut s, 200, "application/json", b"{\"status\":\"ok\",\"engine\":\"cloning-engine-rust\"}");
            } else if method == "POST" && path == "/api/design" {
                let (code, resp) = handle_design(&body);
                send_response(&mut s, code, "application/json; charset=utf-8", resp.as_bytes());
            } else if method == "POST" && path == "/api/audit" {
                let (code, resp) = handle_audit(&body);
                send_response(&mut s, code, "application/json; charset=utf-8", resp.as_bytes());
            } else if method == "GET" {
                let (code, ct, bytes) = serve_static(&web_dir, &path);
                send_response(&mut s, code, ct, &bytes);
            } else {
                send_response(&mut s, 405, "application/json", b"{\"error\":\"method not allowed\"}");
            }
        }
    }
}
