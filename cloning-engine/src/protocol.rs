//! Dynamic, parameter-aware Cloning Protocol Generator for:
//! - NEB T4 Restriction-Ligation
//! - Split-Insert Inverse PCR + ELPIS Overlap Cloner (37 °C)
//! - Direct Liu–Naismith SDM + NEB DpnI
//! - Back-to-Back Inverse PCR + KLD (Universal)
//! Tailored to Platinum SuperFi II (60 °C universal annealing) or KOD Hot Start,
//! exact amplicon length, and diagnostic agarose gel RFLP verification.

#![forbid(unsafe_code)]

use crate::profiles::{CloningRoute, PolymerasePreset};

#[derive(Clone, Debug)]
pub struct ProtocolStep {
    pub title: String,
    pub detail: String,
}

#[derive(Clone, Debug)]
pub struct MasterMixRow {
    pub component: &'static str,
    pub volume_50ul: String,
    pub final_conc: &'static str,
}

#[derive(Clone, Debug)]
pub struct CycleStep {
    pub stage: &'static str,
    pub temp_c: String,
    pub duration: String,
    pub cycles: &'static str,
}

#[derive(Clone, Debug)]
pub struct GelGuide {
    pub agarose_pct: &'static str,
    pub buffer: &'static str,
    pub voltage_time: &'static str,
    pub ladder: &'static str,
    pub expected_pcr_bp: usize,
    pub diagnostic_note: String,
}

#[derive(Clone, Debug)]
pub struct CloningProtocol {
    pub backbone_prep: String,
    pub master_mix_50ul: Vec<MasterMixRow>,
    pub pcr_cycles: Vec<CycleStep>,
    pub assembly_steps: Vec<ProtocolStep>,
    pub gel_guide: GelGuide,
}

fn fmt_sec(sec: usize) -> String {
    if sec < 60 {
        format!("{sec} s")
    } else {
        let m = sec / 60;
        let s = sec % 60;
        if s == 0 {
            format!("{m} min")
        } else {
            format!("{m} min {s:02} s")
        }
    }
}

pub fn generate_protocol(
    route: CloningRoute,
    poly: PolymerasePreset,
    amplicon_len: usize,
    min_core_tm_c: f64,
    diagnostic_note: String,
) -> CloningProtocol {
    let kb = (amplicon_len as f64 / 1000.0).max(0.5);

    let backbone_prep = match route {
        CloningRoute::T4RestrictionLigation => {
            "백본 벡터 1 µg을 양측 제한효소(각 1 µL, 1X NEB rCutSmart Buffer, 총 50 µL)로 37°C 1시간 이중 절단 후 젤 추출(Gel Extraction)로 선형화 백본을 준비합니다 (비상보적 말단이므로 탈인산화 불필요).".into()
        }
        CloningRoute::SplitInsertOverlapCloner
        | CloningRoute::SplitInsertSdmDirect
        | CloningRoute::PointSdmLiuNaismith
        | CloningRoute::BackToBackKld => {
            "Dam+ 균주(DH5α 등)에서 추출한 원본 원형 플라스미드 1–10 ng을 주형(Template)으로 직접 사용합니다 (전체 백본을 Inverse PCR로 증폭).".into()
        }
        _ => "선형화된 벡터 백본 50–100 ng과 PCR 정제 인서트(몰비 1:2 ~ 1:3)를 준비합니다.".into(),
    };

    let (master_mix_50ul, pcr_cycles) = match poly {
        PolymerasePreset::KodHotStart => {
            let ext_sec = (kb * 25.0).ceil() as usize;
            let ta = (min_core_tm_c - 3.0).clamp(55.0, 68.0);
            (
                vec![
                    MasterMixRow { component: "10X Buffer for KOD Hot Start", volume_50ul: "5.0 µL".into(), final_conc: "1X" },
                    MasterMixRow { component: "25 mM MgSO4", volume_50ul: "3.0 µL".into(), final_conc: "1.5 mM" },
                    MasterMixRow { component: "2 mM dNTPs (each)", volume_50ul: "5.0 µL".into(), final_conc: "0.2 mM each" },
                    MasterMixRow { component: "10 µM Forward Primer", volume_50ul: "1.5 µL".into(), final_conc: "0.3 µM" },
                    MasterMixRow { component: "10 µM Reverse Primer", volume_50ul: "1.5 µL".into(), final_conc: "0.3 µM" },
                    MasterMixRow { component: "Template Plasmid (1–10 ng)", volume_50ul: "1.0 µL".into(), final_conc: "0.02–0.2 ng/µL" },
                    MasterMixRow { component: "KOD Hot Start DNA Polymerase (1 U/µL)", volume_50ul: "1.0 µL".into(), final_conc: "1.0 U" },
                    MasterMixRow { component: "Nuclease-free Water", volume_50ul: "32.0 µL".into(), final_conc: "to 50 µL" },
                ],
                vec![
                    CycleStep { stage: "Polymerase Activation", temp_c: "95°C".into(), duration: "2 min".into(), cycles: "1" },
                    CycleStep { stage: "Denaturation", temp_c: "95°C".into(), duration: "20 s".into(), cycles: "25–30" },
                    CycleStep { stage: "Annealing (Core Tm − 3°C)", temp_c: format!("{ta:.1}°C"), duration: "10 s".into(), cycles: "25–30" },
                    CycleStep { stage: "Extension (25 s/kb)", temp_c: "70°C".into(), duration: fmt_sec(ext_sec), cycles: "25–30" },
                    CycleStep { stage: "Final Extension", temp_c: "70°C".into(), duration: "3 min".into(), cycles: "1" },
                ],
            )
        }
        _ => {
            // Platinum SuperFi II (Thermo Fisher): universal 60°C annealing, 15–30 s/kb (use 25 s/kb for >5 kb plasmid)
            let rate = if amplicon_len >= 5000 { 25.0 } else { 20.0 };
            let ext_sec = (kb * rate).ceil() as usize;
            let ta_label = if route == CloningRoute::SplitInsertOverlapCloner
                || route == CloningRoute::SplitInsertSdmDirect
            {
                "60°C (고마진 시 62°C 가능)".into()
            } else {
                "60°C (Universal)".into()
            };
            (
                vec![
                    MasterMixRow { component: "2X Platinum SuperFi II Master Mix", volume_50ul: "25.0 µL".into(), final_conc: "1X (1.75 mM Mg2+)" },
                    MasterMixRow { component: "10 µM Forward Primer", volume_50ul: "2.5 µL".into(), final_conc: "0.5 µM" },
                    MasterMixRow { component: "10 µM Reverse Primer", volume_50ul: "2.5 µL".into(), final_conc: "0.5 µM" },
                    MasterMixRow { component: "Template Plasmid (1–10 ng)", volume_50ul: "1.0 µL".into(), final_conc: "0.02–0.2 ng/µL" },
                    MasterMixRow { component: "Nuclease-free Water", volume_50ul: "19.0 µL".into(), final_conc: "to 50 µL" },
                ],
                vec![
                    CycleStep { stage: "Initial Denaturation", temp_c: "98°C".into(), duration: "30 s".into(), cycles: "1" },
                    CycleStep { stage: "Denaturation", temp_c: "98°C".into(), duration: "10 s".into(), cycles: "25–30" },
                    CycleStep { stage: "Annealing", temp_c: ta_label, duration: "10 s".into(), cycles: "25–30" },
                    CycleStep { stage: "Extension (20–25 s/kb)", temp_c: "72°C".into(), duration: fmt_sec(ext_sec), cycles: "25–30" },
                    CycleStep { stage: "Final Extension", temp_c: "72°C".into(), duration: "5 min".into(), cycles: "1" },
                ],
            )
        }
    };

    let assembly_steps = match route {
        CloningRoute::T4RestrictionLigation => vec![
            ProtocolStep {
                title: "1. PCR 정제 & 인서트 이중 절단".into(),
                detail: "PCR 산물 컬럼 정제 후 백본과 동일한 NEB 제한효소 2종(1X rCutSmart, 37°C 1 h)으로 절단하고 재정제합니다.".into(),
            },
            ProtocolStep {
                title: "2. NEB T4 DNA Ligase 반응 (총 20 µL)".into(),
                detail: "선형화 백본 50 ng + 절단 인서트 (몰비 1:3) + 10X T4 Ligase Buffer 2 µL + NEB T4 DNA Ligase 1 µL → 16°C 밤샘(또는 실온 10–30분), 65°C 10분 불활성화.".into(),
            },
            ProtocolStep {
                title: "3. 형질전환 (Transformation)".into(),
                detail: "반응액 2–5 µL를 DH5α competent cell 50 µL에 heat shock(42°C 30–45 s) → SOC 37°C 1 h 회복 → 항생제 플레이트 도말.".into(),
            },
        ],
        CloningRoute::SplitInsertOverlapCloner | CloningRoute::MultiFragOverlapCloner => vec![
            ProtocolStep {
                title: "1. NEB DpnI 원본 주형 제거".into(),
                detail: "PCR 산물에 NEB DpnI 1 µL(20 U)를 직접 넣고 37°C 1시간 반응 → 80°C 20분 열불활성화 후 PCR 정제(또는 젤 추출).".into(),
            },
            ProtocolStep {
                title: "2. ELPIS Overlap Cloner 조립 (총 10 µL)".into(),
                detail: "정제된 DNA 50–100 ng + 10X Overlap Cloner Buffer 1 µL + Overlap Cloner Enzyme 1 µL + 증류수(총 10 µL) → 37°C 30–60분 반응.".into(),
            },
            ProtocolStep {
                title: "3. 형질전환 (Transformation)".into(),
                detail: "반응액 5–10 µL를 고효율 DH5α (≥10⁸ cfu/µg) 50–100 µL에 heat shock → SOC 37°C 1 h 회복 → 항생제 플레이트 도말.".into(),
            },
        ],
        CloningRoute::SplitInsertSdmDirect | CloningRoute::PointSdmLiuNaismith => vec![
            ProtocolStep {
                title: "1. NEB DpnI 원본 주형 제거".into(),
                detail: "PCR 산물 25–50 µL에 NEB DpnI 1 µL(20 U) 첨가 → 37°C 1시간 반응 → 80°C 20분 열불활성화.".into(),
            },
            ProtocolStep {
                title: "2. 직접 형질전환 (In-vivo E. coli 원형화)".into(),
                detail: "DpnI 처리 산물 2–5 µL(정제 권장)를 고효율 DH5α 50 µL에 heat shock → SOC 37°C 1 h 회복 → 도말.".into(),
            },
        ],
        CloningRoute::BackToBackKld => vec![
            ProtocolStep {
                title: "1. NEB KLD Enzyme Mix 반응 (총 10 µL)".into(),
                detail: "PCR 산물 1 µL + 2X KLD Reaction Buffer 5 µL + 10X KLD Enzyme Mix 1 µL + 증류수 3 µL → 실온 5–15분.".into(),
            },
            ProtocolStep {
                title: "2. 형질전환 (Transformation)".into(),
                detail: "KLD 반응액 5 µL를 DH5α 50 µL에 heat shock → SOC 37°C 1 h 회복 → 도말.".into(),
            },
        ],
        _ => vec![],
    };

    let (agarose_pct, voltage_time, ladder) = if amplicon_len >= 5000 {
        ("0.8% Agarose", "100 V, 35–45 min", "1 kb Plus DNA Ladder")
    } else if amplicon_len >= 1000 {
        ("1.0% Agarose", "100 V, 30 min", "1 kb DNA Ladder")
    } else if amplicon_len >= 300 {
        ("1.5% Agarose", "100 V, 25–30 min", "100 bp DNA Ladder")
    } else {
        ("2.0% Agarose", "100 V, 25 min", "100 bp DNA Ladder")
    };

    CloningProtocol {
        backbone_prep,
        master_mix_50ul,
        pcr_cycles,
        assembly_steps,
        gel_guide: GelGuide {
            agarose_pct,
            buffer: "1X TAE Buffer",
            voltage_time,
            ladder,
            expected_pcr_bp: amplicon_len,
            diagnostic_note,
        },
    }
}
