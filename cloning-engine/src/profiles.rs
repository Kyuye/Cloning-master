//! Layer 6 / Section 8: Exact Rust mirrors of `LabProfile` (`myLabProfile` vs `universalProfile`),
//! `OverlapAssemblyKit` (ELPIS Overlap Cloner 37°C vs Gibson/HiFi 50°C), `PolymerasePreset`
//! (Platinum SuperFi II / KOD Hot Start), and `evaluatePartialOverlapSdm` 3-tier gate.

#![forbid(unsafe_code)]

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MethylSource {
    DamPlusHost,
    DamMinusHost,
    InVitroUnmethylated,
    UnknownMethyl,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PolymeraseClass {
    Taq,
    StandardProofreading,
    UracilTolerantProofreading,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PolymerasePreset {
    PlatinumSuperFiII,
    KodHotStart,
    StandardTaq,
    UracilTolerantQ5U,
}

impl PolymerasePreset {
    pub fn class(self) -> PolymeraseClass {
        match self {
            PolymerasePreset::PlatinumSuperFiII | PolymerasePreset::KodHotStart => {
                PolymeraseClass::StandardProofreading
            }
            PolymerasePreset::StandardTaq => PolymeraseClass::Taq,
            PolymerasePreset::UracilTolerantQ5U => PolymeraseClass::UracilTolerantProofreading,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            PolymerasePreset::PlatinumSuperFiII => "Platinum SuperFi II (60C universal, blunt)",
            PolymerasePreset::KodHotStart => "KOD Hot Start (blunt, up to 21 kb)",
            PolymerasePreset::StandardTaq => "Taq (3'-A overhang)",
            PolymerasePreset::UracilTolerantQ5U => "Q5U / Phusion U (dU-tolerant blunt)",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum OverlapAssemblyKit {
    ElpisOverlapCloner37C,
    InFusion50C,
    GibsonHiFi50C,
}

impl OverlapAssemblyKit {
    /// Reaction temperature in `0.1 °C` matching `kitReactionTemp10` in Lean 4.
    pub fn reaction_temp_10(self) -> i64 {
        match self {
            OverlapAssemblyKit::ElpisOverlapCloner37C => 370,
            OverlapAssemblyKit::InFusion50C | OverlapAssemblyKit::GibsonHiFi50C => 500,
        }
    }

    /// Maximum safe slippage/hairpin Tm in `0.1 °C` (`reaction_temp - 5.0 °C`).
    pub fn max_safe_slippage_tm_10(self) -> i64 {
        self.reaction_temp_10() - 50
    }

    /// Exact mirror of `overlapKitSafe` in `lean/CloningSpec/HomologyAssembly.lean`.
    pub fn is_safe(self, fragment_count: usize, overlap_bp: usize, worst_slippage_tm_10: i64) -> bool {
        (1..=6).contains(&fragment_count)
            && overlap_bp >= 15
            && worst_slippage_tm_10 <= self.max_safe_slippage_tm_10()
    }

    pub fn name(self) -> &'static str {
        match self {
            OverlapAssemblyKit::ElpisOverlapCloner37C => "ELPIS Overlap Cloner (37C, >=15bp, <=6 frags)",
            OverlapAssemblyKit::InFusion50C => "Takara In-Fusion (50C, >=15bp, <=6 frags)",
            OverlapAssemblyKit::GibsonHiFi50C => "NEBuilder HiFi / Gibson (50C, >=15bp, <=6 frags)",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum CloningRoute {
    T4RestrictionLigation,
    PointSdmLiuNaismith,
    SplitInsertSdmDirect,
    SplitInsertOverlapCloner,
    MultiFragOverlapCloner,
    BackToBackKld,
    GoldenGateTypeIIS,
    UserCloning,
    GatewayRecombination,
    TaCloning,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LabProfile {
    pub name: &'static str,
    pub has_t4_ligase: bool,
    pub has_dpni: bool,
    pub has_kld_or_pnk: bool,
    pub has_type_iis: bool,
    pub has_user_enzyme: bool,
    pub has_gateway: bool,
    pub overlap_kit: Option<OverlapAssemblyKit>,
    pub polymerases: Vec<PolymerasePreset>,
}

impl LabProfile {
    /// Exact mirror of `myLabProfile` in `lean/CloningSpec/MasterGate.lean`:
    /// NEB T4 Ligase + NEB DpnI + ELPIS Overlap Cloner (37°C) + Platinum SuperFi II & KOD Hot Start.
    pub fn my_lab() -> Self {
        Self {
            name: "MyLab_NEB_ELPIS",
            has_t4_ligase: true,
            has_dpni: true,
            has_kld_or_pnk: false,
            has_type_iis: false,
            has_user_enzyme: false,
            has_gateway: false,
            overlap_kit: Some(OverlapAssemblyKit::ElpisOverlapCloner37C),
            polymerases: vec![
                PolymerasePreset::PlatinumSuperFiII,
                PolymerasePreset::KodHotStart,
            ],
        }
    }

    /// Exact mirror of `universalProfile` in `lean/CloningSpec/MasterGate.lean`.
    pub fn universal() -> Self {
        Self {
            name: "Universal",
            has_t4_ligase: true,
            has_dpni: true,
            has_kld_or_pnk: true,
            has_type_iis: true,
            has_user_enzyme: true,
            has_gateway: true,
            overlap_kit: Some(OverlapAssemblyKit::GibsonHiFi50C),
            polymerases: vec![
                PolymerasePreset::PlatinumSuperFiII,
                PolymerasePreset::KodHotStart,
                PolymerasePreset::StandardTaq,
                PolymerasePreset::UracilTolerantQ5U,
            ],
        }
    }

    pub fn has_polymerase_class(&self, cls: PolymeraseClass) -> bool {
        self.polymerases.iter().any(|p| p.class() == cls)
    }

    /// Exact mirror of `routeAllowedInLab` in `lean/CloningSpec/MasterGate.lean`.
    pub fn route_allowed(&self, route: CloningRoute) -> bool {
        match route {
            CloningRoute::T4RestrictionLigation => self.has_t4_ligase,
            CloningRoute::PointSdmLiuNaismith => {
                self.has_dpni && self.has_polymerase_class(PolymeraseClass::StandardProofreading)
            }
            CloningRoute::SplitInsertSdmDirect => {
                self.has_dpni && self.has_polymerase_class(PolymeraseClass::StandardProofreading)
            }
            CloningRoute::SplitInsertOverlapCloner => {
                self.has_dpni
                    && self.overlap_kit.is_some()
                    && self.has_polymerase_class(PolymeraseClass::StandardProofreading)
            }
            CloningRoute::MultiFragOverlapCloner => {
                self.overlap_kit.is_some()
                    && self.has_polymerase_class(PolymeraseClass::StandardProofreading)
            }
            CloningRoute::BackToBackKld => {
                self.has_kld_or_pnk
                    && self.has_t4_ligase
                    && self.has_dpni
                    && self.has_polymerase_class(PolymeraseClass::StandardProofreading)
            }
            CloningRoute::GoldenGateTypeIIS => self.has_type_iis && self.has_t4_ligase,
            CloningRoute::UserCloning => {
                self.has_user_enzyme
                    && self.has_polymerase_class(PolymeraseClass::UracilTolerantProofreading)
            }
            CloningRoute::GatewayRecombination => self.has_gateway,
            CloningRoute::TaCloning => {
                self.has_t4_ligase && self.has_polymerase_class(PolymeraseClass::Taq)
            }
        }
    }
}

/// Exact mirror of `SdmDesignTier` in `lean/CloningSpec/PcrAndSdm.lean`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SdmDesignTier {
    CertifiedPass,
    PassWithCaution(&'static str),
    Blocked(&'static str),
}

/// Exact mirror of `PartialOverlapQc` in `lean/CloningSpec/PcrAndSdm.lean`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PartialOverlapQc {
    pub overlap_bp: usize,
    pub fwd_len: usize,
    pub rev_len: usize,
    pub max_oligo_bp: usize,
    pub min_core_tm_10: i64,
    pub overlap_tm_10: i64,
    pub worst_unintended_het_dg_10: i64,
    pub max_offsite_repeat_bp: usize,
}

/// Exact mirror of `evaluatePartialOverlapSdm` in `lean/CloningSpec/PcrAndSdm.lean`.
pub fn evaluate_partial_overlap_sdm(qc: &PartialOverlapQc) -> SdmDesignTier {
    if qc.overlap_bp < 15 {
        SdmDesignTier::Blocked("OVERLAP_TOO_SHORT")
    } else if qc.fwd_len > qc.max_oligo_bp || qc.rev_len > qc.max_oligo_bp {
        SdmDesignTier::Blocked("OLIGO_EXCEEDS_SYNTHESIS_LIMIT")
    } else if qc.min_core_tm_10 <= qc.overlap_tm_10 {
        SdmDesignTier::Blocked("OVERLAP_TM_EXCEEDS_CORE_TM_SEQUESTRATION")
    } else if qc.min_core_tm_10 - qc.overlap_tm_10 < 50 {
        SdmDesignTier::PassWithCaution("LOW_TM_MARGIN_PRIMER_SEQUESTRATION_RISK")
    } else if qc.worst_unintended_het_dg_10 < -90 {
        SdmDesignTier::PassWithCaution("INTERNAL_REPEAT_SLIPPAGE_RISK")
    } else if qc.max_offsite_repeat_bp >= 11 {
        SdmDesignTier::PassWithCaution("OFFSITE_PLASMID_REPEAT_COLLISION")
    } else {
        SdmDesignTier::CertifiedPass
    }
}
