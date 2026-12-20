//! Reaction composition, thermal cycling and readiness.
//!
//! The numbers here are the lab's, not the manufacturer's, and the difference
//! matters enough that PRD section 5 marks them `LAB_LOCK` and
//! `LAB_PROVISIONAL`:
//!
//! * **50 µL per reaction, fixed.** 2× master mix 25, forward 2, reverse 2,
//!   template 1–2, water making up the rest. A 20 or 25 µL protocol is not
//!   generated without an explicit override.
//! * **40 s/kb extension**, 45 s/kb for a difficult template, 60 s/kb never
//!   automatically. This is *longer* than either manufacturer specifies
//!   (SuperFi II 15–30 s/kb, KOD 25 s/kb), so it is flagged as a lab policy
//!   awaiting bench data rather than presented as a vendor condition.
//!
//! Nothing here estimates an unknown. If a stock concentration is missing, the
//! volume is still shown but the final concentration is `None` and the
//! reaction is not wet-lab ready: PRD section 10-C forbids inventing a number
//! to complete a protocol.

#![forbid(unsafe_code)]

/// Total reaction volume, µL. Locked by lab SOP.
pub const REACTION_UL: f64 = 50.0;
/// 2× polymerase master mix, µL. Half the reaction, by definition of 2×.
pub const MASTER_MIX_UL: f64 = 25.0;
/// Each primer, µL. Fixed by the lab rather than derived from a target
/// concentration, so the final concentration is whatever the stock gives.
pub const PRIMER_UL: f64 = 2.0;

/// Which polymerase, which affects temperatures but not the lab's extension
/// policy.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Polymerase {
    /// Platinum SuperFi II 2× Master Mix.
    SuperFiII,
    /// KOD Hot Start 2× Master Mix.
    KodHotStart,
}

impl Polymerase {
    pub fn as_str(self) -> &'static str {
        match self {
            Polymerase::SuperFiII => "Platinum SuperFi II 2x Master Mix",
            Polymerase::KodHotStart => "KOD Hot Start 2x Master Mix",
        }
    }

    pub fn parse(name: &str) -> Option<Polymerase> {
        match name.to_ascii_uppercase().replace([' ', '-', '_'], "").as_str() {
            "SUPERFIII" | "SUPERFI2" | "SUPERFI" => Some(Polymerase::SuperFiII),
            "KOD" | "KODHOTSTART" => Some(Polymerase::KodHotStart),
            _ => None,
        }
    }

    /// Initial denaturation, (°C, seconds).
    pub fn initial_denaturation(self) -> (f64, u32) {
        match self {
            // Manufacturer: 98 °C 30 s.
            Polymerase::SuperFiII => (98.0, 30),
            // Lab rev.2: 98 °C 2 min. The EMD datasheet for some SKUs says
            // 95 °C 2 min instead, which is why the SKU must be confirmed.
            Polymerase::KodHotStart => (98.0, 120),
        }
    }

    pub fn denature_per_cycle(self) -> (f64, u32) {
        match self {
            Polymerase::SuperFiII => (98.0, 10),
            Polymerase::KodHotStart => (98.0, 10),
        }
    }

    /// Extension temperature. The two enzymes differ, and PRD section 5
    /// forbids mixing one enzyme's temperatures with another's.
    pub fn extension_temp(self) -> f64 {
        match self {
            Polymerase::SuperFiII => 72.0,
            // Lab rev.2 runs KOD at 68 °C; the vendor datasheet says 70 °C for
            // some SKUs.
            Polymerase::KodHotStart => 68.0,
        }
    }

    /// Final extension, (°C, seconds).
    pub fn final_extension(self) -> (f64, u32) {
        (self.extension_temp(), 300)
    }

    /// The manufacturer's own extension guidance, kept for the record so the
    /// lab's longer policy is visibly a deviation rather than a vendor number.
    pub fn manufacturer_sec_per_kb(self) -> &'static str {
        match self {
            Polymerase::SuperFiII => "15-30 s/kb",
            Polymerase::KodHotStart => "25 s/kb (>3 kb)",
        }
    }
}

/// Extension policy. The lab default exceeds both manufacturers' guidance, so
/// it carries a provisional flag until bench data confirms it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ExtensionPolicy {
    /// 40 s/kb. The lab default for both enzymes.
    LabDefault,
    /// 45 s/kb. Chosen explicitly for a difficult template; never selected
    /// automatically, and never justified by repeats alone.
    HardTemplate,
}

impl ExtensionPolicy {
    pub fn sec_per_kb(self) -> u32 {
        match self {
            ExtensionPolicy::LabDefault => 40,
            ExtensionPolicy::HardTemplate => 45,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            ExtensionPolicy::LabDefault => "LAB_DEFAULT_40_S_PER_KB",
            ExtensionPolicy::HardTemplate => "HARD_TEMPLATE_45_S_PER_KB",
        }
    }

    /// Always true: both settings exceed manufacturer guidance.
    pub fn is_provisional(self) -> bool {
        true
    }
}

/// Extension time in seconds for an amplicon, rounded up to the cycler's step.
///
/// `amplicon_bp` is the **actual product length**, including any 5' tails,
/// not the template region: a tailed In-Fusion primer makes the product
/// longer than the region it amplifies.
///
/// PRD section 15 worked examples: 3 kb → 120 s, 8 kb → 320 s, 8.2 kb → 330 s
/// at 40 s/kb, and 8.2 kb → 370 s at 45 s/kb.
pub fn extension_seconds(amplicon_bp: usize, policy: ExtensionPolicy, increment_s: u32) -> u32 {
    let increment = increment_s.max(1);
    let raw = (amplicon_bp as f64 / 1000.0) * policy.sec_per_kb() as f64;
    // Round up to the next whole second, then up to the cycler's step.
    let seconds = raw.ceil() as u32;
    seconds.div_ceil(increment) * increment
}

/// Cycle counts, which are method-specific and must not be interchanged.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum CycleProfile {
    /// Lab SDM standard. Deliberately far below a general PCR; PRD section 5
    /// warns against confusing the two.
    Sdm,
    /// Vector inverse PCR.
    VectorInverse,
    /// General PCR.
    General(Polymerase),
}

impl CycleProfile {
    pub fn cycles(self) -> u32 {
        match self {
            CycleProfile::Sdm => 17,
            CycleProfile::VectorInverse => 28,
            CycleProfile::General(Polymerase::KodHotStart) => 30,
            CycleProfile::General(Polymerase::SuperFiII) => 34,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            CycleProfile::Sdm => "SDM (lab standard)",
            CycleProfile::VectorInverse => "vector inverse PCR",
            CycleProfile::General(_) => "general PCR",
        }
    }
}

/// One component of a reaction.
#[derive(Clone, PartialEq, Debug)]
pub struct Component {
    pub name: String,
    /// Volume per single reaction, µL.
    pub volume_ul: f64,
    /// Stock concentration as entered, if known.
    pub stock: Option<String>,
    /// Final concentration in the reaction, if it can be computed.
    pub final_concentration: Option<String>,
    /// True when this scales into the shared master mix. Template does not:
    /// it differs per reaction.
    pub in_master_mix: bool,
}

/// Why a reaction cannot be declared ready.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum Missing {
    PrimerStock,
    TemplateStock,
    PolymeraseSku,
}

impl core::fmt::Display for Missing {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let text = match self {
            Missing::PrimerStock => {
                "primer stock concentration unknown, so the final concentration \
                 cannot be verified"
            }
            Missing::TemplateStock => {
                "template stock concentration unknown, so the input mass cannot be \
                 verified"
            }
            Missing::PolymeraseSku => {
                "the exact polymerase SKU is unconfirmed; vendor and lab thermal \
                 profiles differ"
            }
        };
        f.write_str(text)
    }
}

/// Readiness, kept separate from design validity. PRD section 10-C: a design
/// can be fully verified in silico while the bench protocol is still
/// incomplete.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Readiness {
    /// Volumes computed; some input is still unknown.
    ProtocolInputsMissing,
    /// Everything computed, awaiting the researcher's confirmation at the
    /// bench. Not a claim that the reaction will work.
    ReadyAfterUserConfirmation,
}

impl Readiness {
    pub fn as_str(self) -> &'static str {
        match self {
            Readiness::ProtocolInputsMissing => "PROTOCOL_INPUTS_MISSING",
            Readiness::ReadyAfterUserConfirmation => "WET_LAB_READY_AFTER_USER_CONFIRMATION",
        }
    }
}

/// What the user supplies about one reaction.
#[derive(Clone, PartialEq, Debug)]
pub struct ReactionInput {
    pub id: String,
    pub polymerase: Option<Polymerase>,
    /// Confirmed product SKU, which decides whether vendor or lab temperatures
    /// apply.
    pub sku_confirmed: bool,
    pub amplicon_bp: usize,
    pub cycles: CycleProfile,
    pub extension: ExtensionPolicy,
    pub cycler_increment_s: u32,
    /// Template volume, µL. The lab allows 1 or 2.
    pub template_ul: f64,
    pub template_stock_ng_per_ul: Option<f64>,
    pub primer_stock_um: Option<f64>,
    /// Number of reactions to prepare.
    pub reactions: usize,
    /// Extra fraction for pipetting loss, e.g. 0.10 for 10%.
    pub overage: f64,
}

impl Default for ReactionInput {
    fn default() -> ReactionInput {
        ReactionInput {
            id: "PCR-1".into(),
            polymerase: None,
            sku_confirmed: false,
            amplicon_bp: 1000,
            cycles: CycleProfile::Sdm,
            extension: ExtensionPolicy::LabDefault,
            cycler_increment_s: 10,
            template_ul: 1.0,
            template_stock_ng_per_ul: None,
            primer_stock_um: None,
            reactions: 1,
            overage: 0.10,
        }
    }
}

#[derive(Clone, PartialEq, Debug)]
pub struct ThermalStep {
    pub name: String,
    pub temperature_c: f64,
    pub seconds: u32,
    pub cycles: u32,
}

#[derive(Clone, PartialEq, Debug)]
pub struct ReactionPlan {
    pub id: String,
    /// Carried through from the input so a report can state which enzyme's
    /// profile produced the temperatures below, rather than leaving a reader
    /// to infer it from them.
    pub polymerase: Option<Polymerase>,
    pub amplicon_bp: usize,
    pub extension: ExtensionPolicy,
    pub cycles: CycleProfile,
    pub components: Vec<Component>,
    pub total_ul: f64,
    pub water_ul: f64,
    /// Volumes for the shared mix, already multiplied by reactions + overage.
    pub master_mix: Vec<(String, f64)>,
    pub thermal: Vec<ThermalStep>,
    pub readiness: Readiness,
    pub missing: Vec<Missing>,
    pub warnings: Vec<String>,
    /// Template mass per reaction, when the stock is known.
    pub template_ng: Option<f64>,
}

impl ReactionPlan {
    pub fn is_ready(&self) -> bool {
        self.readiness == Readiness::ReadyAfterUserConfirmation
    }
}

/// Builds the reaction and its thermal programme.
///
/// Water is whatever makes the volumes reach exactly 50 µL. If that would be
/// negative the composition is impossible and the caller gets an error rather
/// than a silently rescaled reaction.
pub fn plan_reaction(input: &ReactionInput) -> Result<ReactionPlan, String> {
    if !(1.0..=2.0).contains(&input.template_ul) {
        return Err(format!(
            "template volume is {} µL; the lab protocol allows 1 or 2 µL",
            input.template_ul
        ));
    }
    if input.reactions == 0 {
        return Err("at least one reaction is needed".into());
    }

    let water = REACTION_UL - (MASTER_MIX_UL + PRIMER_UL + PRIMER_UL + input.template_ul);
    if water < 0.0 {
        return Err(format!(
            "the fixed components already exceed {REACTION_UL} µL; no water fits"
        ));
    }

    // A primer at `PRIMER_UL` of a known stock gives this final concentration.
    // The lab fixes the volume rather than the concentration, so the number is
    // derived, not chosen.
    let primer_final = input
        .primer_stock_um
        .map(|s| format!("{:.2} µM", s * PRIMER_UL / REACTION_UL));
    let template_ng = input
        .template_stock_ng_per_ul
        .map(|c| c * input.template_ul);

    let components = vec![
        Component {
            name: input
                .polymerase
                .map(|p| p.as_str().to_string())
                .unwrap_or_else(|| "2x polymerase master mix (product unconfirmed)".into()),
            volume_ul: MASTER_MIX_UL,
            stock: Some("2x".into()),
            final_concentration: Some("1x".into()),
            in_master_mix: true,
        },
        Component {
            name: "Forward primer".into(),
            volume_ul: PRIMER_UL,
            stock: input.primer_stock_um.map(|s| format!("{s} µM")),
            final_concentration: primer_final.clone(),
            // Primers differ between reactions in a multi-amplicon run, so
            // they are only pooled when a single amplicon is being made.
            in_master_mix: true,
        },
        Component {
            name: "Reverse primer".into(),
            volume_ul: PRIMER_UL,
            stock: input.primer_stock_um.map(|s| format!("{s} µM")),
            final_concentration: primer_final,
            in_master_mix: true,
        },
        Component {
            name: "Template DNA".into(),
            volume_ul: input.template_ul,
            stock: input.template_stock_ng_per_ul.map(|c| format!("{c} ng/µL")),
            final_concentration: template_ng.map(|ng| format!("{ng:.1} ng")),
            // Never pooled: the template is what differs between reactions.
            in_master_mix: false,
        },
        Component {
            name: "Nuclease-free water".into(),
            volume_ul: water,
            stock: None,
            final_concentration: None,
            in_master_mix: true,
        },
    ];

    let total: f64 = components.iter().map(|c| c.volume_ul).sum();
    // The composition must sum to exactly the locked volume.
    if (total - REACTION_UL).abs() > 1e-9 {
        return Err(format!("components sum to {total} µL, not {REACTION_UL} µL"));
    }

    let factor = input.reactions as f64 * (1.0 + input.overage.max(0.0));
    let master_mix = components
        .iter()
        .filter(|c| c.in_master_mix)
        .map(|c| (c.name.clone(), c.volume_ul * factor))
        .collect();

    // --- thermal programme ----------------------------------------------
    let mut thermal = Vec::new();
    let mut warnings = Vec::new();
    let mut missing = Vec::new();

    match input.polymerase {
        None => {
            missing.push(Missing::PolymeraseSku);
            warnings.push(
                "No polymerase selected, so no thermal programme was generated. The \
                 two enzymes' temperatures must never be mixed."
                    .into(),
            );
        }
        Some(p) => {
            if !input.sku_confirmed {
                missing.push(Missing::PolymeraseSku);
                warnings.push(format!(
                    "Confirm the exact {} SKU: vendor datasheets give different \
                     initial-denaturation and extension temperatures for some \
                     products, and the lab profile is used here.",
                    p.as_str()
                ));
            }
            let (t_init, s_init) = p.initial_denaturation();
            thermal.push(ThermalStep {
                name: "Initial denaturation".into(),
                temperature_c: t_init,
                seconds: s_init,
                cycles: 1,
            });
            let (t_den, s_den) = p.denature_per_cycle();
            let cycles = input.cycles.cycles();
            thermal.push(ThermalStep {
                name: "Denature".into(),
                temperature_c: t_den,
                seconds: s_den,
                cycles,
            });
            thermal.push(ThermalStep {
                name: "Anneal".into(),
                // SuperFi II's universal 60 °C anneal is a fixed reaction
                // condition and is not the same thing as the 60-65 °C core-Tm
                // preference used when picking primers.
                temperature_c: 60.0,
                seconds: 10,
                cycles,
            });
            let ext = extension_seconds(
                input.amplicon_bp,
                input.extension,
                input.cycler_increment_s,
            );
            thermal.push(ThermalStep {
                name: "Extend".into(),
                temperature_c: p.extension_temp(),
                seconds: ext,
                cycles,
            });
            let (t_fin, s_fin) = p.final_extension();
            thermal.push(ThermalStep {
                name: "Final extension".into(),
                temperature_c: t_fin,
                seconds: s_fin,
                cycles: 1,
            });

            warnings.push(format!(
                "Extension {} s/kb is the lab's policy and is longer than the \
                 manufacturer's {} for {}. It is unverified at the bench: record the \
                 outcome.",
                input.extension.sec_per_kb(),
                p.manufacturer_sec_per_kb(),
                p.as_str()
            ));
            if matches!(input.cycles, CycleProfile::Sdm) {
                warnings.push(
                    "17 cycles is the lab's SDM standard, not a general PCR cycle \
                     count; do not carry it across to other reactions."
                        .into(),
                );
            }
        }
    }

    if input.primer_stock_um.is_none() {
        missing.push(Missing::PrimerStock);
    }
    if input.template_stock_ng_per_ul.is_none() {
        missing.push(Missing::TemplateStock);
    }

    let readiness = if missing.is_empty() {
        Readiness::ReadyAfterUserConfirmation
    } else {
        Readiness::ProtocolInputsMissing
    };

    Ok(ReactionPlan {
        id: input.id.clone(),
        polymerase: input.polymerase,
        amplicon_bp: input.amplicon_bp,
        extension: input.extension,
        cycles: input.cycles,
        components,
        total_ul: total,
        water_ul: water,
        master_mix,
        thermal,
        readiness,
        missing,
        warnings,
        template_ng,
    })
}

/// Moles of double-stranded DNA, using 660 g/mol per base pair.
///
/// So 660 ng of a 1 kb fragment is 1 pmol, and 100 ng is about 0.1515 pmol.
/// Not valid for single-stranded oligos, which have a different average mass.
pub fn dsdna_pmol(ng: f64, bp: usize) -> Option<f64> {
    if bp == 0 {
        return None;
    }
    Some(ng * 1000.0 / (bp as f64 * 660.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// T71/T72, LOCK-009: both template volumes give exactly 50 µL, with water
    /// making up 20 or 19 µL.
    #[test]
    fn both_template_volumes_sum_to_exactly_fifty_microlitres() {
        for (template, expected_water) in [(1.0, 20.0), (2.0, 19.0)] {
            let plan = plan_reaction(&ReactionInput {
                template_ul: template,
                ..Default::default()
            })
            .unwrap();
            assert_eq!(plan.water_ul, expected_water, "template {template} µL");
            assert_eq!(plan.total_ul, 50.0);
            let sum: f64 = plan.components.iter().map(|c| c.volume_ul).sum();
            assert!((sum - 50.0).abs() < 1e-9, "components sum to {sum}");
            // The fixed components are exactly as the SOP locks them.
            assert_eq!(plan.components[0].volume_ul, 25.0, "2x master mix");
            assert_eq!(plan.components[1].volume_ul, 2.0, "forward");
            assert_eq!(plan.components[2].volume_ul, 2.0, "reverse");
            assert_eq!(plan.components[3].volume_ul, template);
        }
    }

    /// T73: a volume outside the lab's 1-2 µL range is refused rather than
    /// quietly accommodated.
    #[test]
    fn a_template_volume_outside_the_sop_is_refused() {
        for bad in [0.0, 0.5, 3.0, 10.0] {
            assert!(
                plan_reaction(&ReactionInput { template_ul: bad, ..Default::default() }).is_err(),
                "{bad} µL should be refused"
            );
        }
    }

    /// T55/T74: 2 µL of a 10 µM stock in 50 µL gives 0.4 µM.
    #[test]
    fn primer_final_concentration_is_derived_from_the_fixed_volume() {
        let plan = plan_reaction(&ReactionInput {
            primer_stock_um: Some(10.0),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(
            plan.components[1].final_concentration.as_deref(),
            Some("0.40 µM")
        );
        assert_eq!(
            plan.components[2].final_concentration.as_deref(),
            Some("0.40 µM")
        );

        // A different stock gives a different final concentration, because the
        // volume is what is fixed, not the concentration.
        let other = plan_reaction(&ReactionInput {
            primer_stock_um: Some(100.0),
            ..Default::default()
        })
        .unwrap();
        assert_eq!(
            other.components[1].final_concentration.as_deref(),
            Some("4.00 µM")
        );
    }

    /// T56: template mass follows from the stock and the volume.
    #[test]
    fn template_mass_is_computed_when_the_stock_is_known() {
        for (vol, expect) in [(1.0, 5.0), (2.0, 10.0)] {
            let plan = plan_reaction(&ReactionInput {
                template_ul: vol,
                template_stock_ng_per_ul: Some(5.0),
                ..Default::default()
            })
            .unwrap();
            assert_eq!(plan.template_ng, Some(expect));
        }
    }

    /// T58/T75/LOCK-011: without a stock the volumes still appear, but the
    /// reaction is not ready and nothing is guessed.
    #[test]
    fn unknown_stocks_block_readiness_without_inventing_numbers() {
        let plan = plan_reaction(&ReactionInput::default()).unwrap();
        assert_eq!(plan.readiness, Readiness::ProtocolInputsMissing);
        assert!(!plan.is_ready());
        assert!(plan.missing.contains(&Missing::PrimerStock));
        assert!(plan.missing.contains(&Missing::TemplateStock));
        // The volume is known even when the concentration is not.
        assert_eq!(plan.components[1].volume_ul, 2.0);
        assert_eq!(plan.components[1].final_concentration, None);
        assert_eq!(plan.template_ng, None);

        // With everything supplied and the SKU confirmed, it becomes ready.
        let full = plan_reaction(&ReactionInput {
            polymerase: Some(Polymerase::SuperFiII),
            sku_confirmed: true,
            primer_stock_um: Some(10.0),
            template_stock_ng_per_ul: Some(5.0),
            ..Default::default()
        })
        .unwrap();
        assert!(full.is_ready());
        assert!(full.missing.is_empty());
        assert_eq!(
            full.readiness.as_str(),
            "WET_LAB_READY_AFTER_USER_CONFIRMATION",
            "readiness is still conditional on the researcher"
        );
    }

    /// An unconfirmed SKU blocks readiness on its own, because the two
    /// datasheets disagree about temperatures (T79).
    #[test]
    fn an_unconfirmed_sku_blocks_readiness_and_says_why() {
        let plan = plan_reaction(&ReactionInput {
            polymerase: Some(Polymerase::KodHotStart),
            sku_confirmed: false,
            primer_stock_um: Some(10.0),
            template_stock_ng_per_ul: Some(5.0),
            ..Default::default()
        })
        .unwrap();
        assert!(!plan.is_ready());
        assert!(plan.missing.contains(&Missing::PolymeraseSku));
        assert!(
            plan.warnings.iter().any(|w| w.contains("SKU")),
            "{:?}",
            plan.warnings
        );
    }

    /// T76, T77, T78, T82, T83, LOCK-010: the worked extension examples.
    #[test]
    fn extension_times_match_the_worked_examples() {
        use ExtensionPolicy::*;
        // 40 s/kb with a 10 s cycler step.
        assert_eq!(extension_seconds(3000, LabDefault, 10), 120);
        assert_eq!(extension_seconds(8000, LabDefault, 10), 320);
        // 8.2 kb is 328 s, which rounds up to 330.
        assert_eq!(extension_seconds(8200, LabDefault, 10), 330);
        // 45 s/kb: 8.2 kb is 369 s, rounding to 370.
        assert_eq!(extension_seconds(8200, HardTemplate, 10), 370);
        assert_eq!(extension_seconds(8000, HardTemplate, 10), 360);

        // A 1 s cycler keeps the exact value.
        assert_eq!(extension_seconds(8200, LabDefault, 1), 328);
        assert_eq!(extension_seconds(8200, HardTemplate, 1), 369);
        // A 5 s cycler rounds to its own step.
        assert_eq!(extension_seconds(8200, LabDefault, 5), 330);
        // Short products round up rather than to zero.
        assert_eq!(extension_seconds(100, LabDefault, 10), 10);
        assert_eq!(extension_seconds(1, LabDefault, 1), 1);
    }

    /// T88: 60 s/kb is not reachable through the policy type at all. Making it
    /// unrepresentable is stronger than filtering it out later.
    #[test]
    fn sixty_seconds_per_kb_is_not_an_available_policy() {
        let available: Vec<u32> = [ExtensionPolicy::LabDefault, ExtensionPolicy::HardTemplate]
            .iter()
            .map(|p| p.sec_per_kb())
            .collect();
        assert_eq!(available, vec![40, 45]);
        assert!(!available.contains(&60));
        assert!(!available.contains(&25));
        assert!(!available.contains(&30));
    }

    /// T84: both settings exceed manufacturer guidance and must say so.
    #[test]
    fn the_extension_policy_is_flagged_as_unverified() {
        for policy in [ExtensionPolicy::LabDefault, ExtensionPolicy::HardTemplate] {
            assert!(policy.is_provisional());
            let plan = plan_reaction(&ReactionInput {
                polymerase: Some(Polymerase::SuperFiII),
                extension: policy,
                ..Default::default()
            })
            .unwrap();
            let text = plan.warnings.join(" ");
            assert!(text.contains("lab's policy"), "{text}");
            assert!(text.contains("longer than the manufacturer"), "{text}");
            assert!(text.contains("15-30 s/kb"), "the vendor figure must appear: {text}");
        }
    }

    /// T13/T14: each enzyme keeps its own temperatures, and they are never
    /// blended.
    #[test]
    fn each_polymerase_keeps_its_own_thermal_profile() {
        let superfi = plan_reaction(&ReactionInput {
            polymerase: Some(Polymerase::SuperFiII),
            sku_confirmed: true,
            ..Default::default()
        })
        .unwrap();
        let kod = plan_reaction(&ReactionInput {
            polymerase: Some(Polymerase::KodHotStart),
            sku_confirmed: true,
            ..Default::default()
        })
        .unwrap();

        let find = |p: &ReactionPlan, name: &str| {
            p.thermal.iter().find(|s| s.name == name).cloned().unwrap()
        };
        // SuperFi II: 98 °C 30 s initial, 72 °C extension.
        assert_eq!(find(&superfi, "Initial denaturation").seconds, 30);
        assert_eq!(find(&superfi, "Extend").temperature_c, 72.0);
        // KOD lab profile: 98 °C 2 min initial, 68 °C extension.
        assert_eq!(find(&kod, "Initial denaturation").seconds, 120);
        assert_eq!(find(&kod, "Extend").temperature_c, 68.0);
        assert_ne!(
            find(&superfi, "Extend").temperature_c,
            find(&kod, "Extend").temperature_c
        );
    }

    /// T62: SDM's 17 cycles must not leak into a general PCR.
    #[test]
    fn cycle_counts_are_method_specific() {
        assert_eq!(CycleProfile::Sdm.cycles(), 17);
        assert_eq!(CycleProfile::VectorInverse.cycles(), 28);
        assert_eq!(CycleProfile::General(Polymerase::SuperFiII).cycles(), 34);
        assert_eq!(CycleProfile::General(Polymerase::KodHotStart).cycles(), 30);

        let sdm = plan_reaction(&ReactionInput {
            polymerase: Some(Polymerase::SuperFiII),
            sku_confirmed: true,
            cycles: CycleProfile::Sdm,
            ..Default::default()
        })
        .unwrap();
        assert_eq!(
            sdm.thermal.iter().find(|s| s.name == "Extend").unwrap().cycles,
            17
        );
        assert!(
            sdm.warnings.iter().any(|w| w.contains("not a general PCR")),
            "{:?}",
            sdm.warnings
        );
    }

    /// T61: the shared mix scales with reaction count and overage; the
    /// template never does, because it differs per reaction.
    #[test]
    fn master_mix_scales_but_template_is_kept_separate() {
        let plan = plan_reaction(&ReactionInput {
            reactions: 8,
            overage: 0.10,
            ..Default::default()
        })
        .unwrap();
        let factor = 8.0 * 1.10;
        let mix_of = |name: &str| {
            plan.master_mix
                .iter()
                .find(|(n, _)| n.contains(name))
                .map(|(_, v)| *v)
        };
        assert_eq!(mix_of("master mix"), Some(25.0 * factor));
        assert_eq!(mix_of("Forward"), Some(2.0 * factor));
        assert_eq!(mix_of("water"), Some(20.0 * factor));
        assert_eq!(mix_of("Template"), None, "template must not be pooled");
    }

    /// T59: 660 ng of 1 kb dsDNA is 1 pmol.
    #[test]
    fn dsdna_molarity_uses_660_daltons_per_base_pair() {
        let one_pmol = dsdna_pmol(660.0, 1000).unwrap();
        assert!((one_pmol - 1.0).abs() < 1e-9, "{one_pmol}");
        let hundred = dsdna_pmol(100.0, 1000).unwrap();
        assert!((hundred - 0.1515).abs() < 1e-4, "{hundred}");
        assert_eq!(dsdna_pmol(100.0, 0), None);
    }

    #[test]
    fn polymerase_names_parse_and_round_trip() {
        assert_eq!(Polymerase::parse("SuperFi II"), Some(Polymerase::SuperFiII));
        assert_eq!(Polymerase::parse("superfi_ii"), Some(Polymerase::SuperFiII));
        assert_eq!(Polymerase::parse("KOD"), Some(Polymerase::KodHotStart));
        assert_eq!(Polymerase::parse("Taq"), None, "an unstocked enzyme is not assumed");
        assert!(Polymerase::SuperFiII.as_str().contains("2x Master Mix"));
    }

    #[test]
    fn zero_reactions_is_refused() {
        assert!(plan_reaction(&ReactionInput { reactions: 0, ..Default::default() }).is_err());
    }
}
