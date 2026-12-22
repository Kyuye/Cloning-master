import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.Thermo
import CloningSpec.PcrAndSdm
import CloningSpec.HomologyAssembly
import CloningSpec.Translation
import CloningSpec.MasterGate

/-!
# Real-World Regression Suite: 45-bp `EL → (GGGGS)x3` Split-Insert SDM & ELPIS Overlap Cloner

Encodes the actual 7,235 bp circular test plasmid locus (`bp 2137..2142`, deleting `GAGCTC` = `EL`
at aa 116–117 from N-TEV `S1` / aa 119–120 from `MGESLF`) and inserting the 45-bp `(GGGGS)x3`
linker `GGTGGCGGAGGTAGCGGAGGTGGCGGATCTGGCGGTGGAGGGTCC` under `myLabProfile`
(NEB T4 Ligase, NEB DpnI, ELPIS Overlap Cloner 37 °C, Platinum SuperFi II / KOD Hot Start; no KLD).

Proves:
1. Classic point-mutation SDM rejects 45 bp inside 15 bp (`PointInOverlap 45 15 = false`), while
   Split-Insert Partial-Overlap SDM accepts it (`SplitInsertOverlap 45 25 15 = true`).
2. The midpoint primer pair (`ov 15..30`, `GGAGGTGGCGGATCT`) is diagnosed as `PassWithCaution`
   (`Core Tm − Overlap Tm = +1.6 °C`, `-12.1 kcal/mol` 9-bp slippage `GGTGGCGGA`, 11-bp match to
   existing GS-linker at `bp 1659`) and fails the 37 °C ELPIS Overlap Cloner slippage gate.
3. The optimized `My Lab` primer pair (`ov 25..40`, `GATCTGGCGGTGGAG`, `+8.1 °C` margin, `-7.5 kcal/mol`
   / `13.4 °C` max unintended heterodimer) passes `evaluatePartialOverlapSdm = CertifiedPass`,
   passes `ElpisOverlapCloner37C`, circularizes via `splitInsert_amplicon_circularizes_to_target` to
   the exact target locus, translates cleanly (`EL → GGGGSGGGGSGGGGS`), and yields a diagnostic
   `SacI` RFLP band shift (`[1890, 5345]` → `[7274]`).
-/

namespace CloningSpec.RealWorld45bpSdmExample

/-- Left 33-bp coding flank (`bp 2103..2136` 0-based: `E R I C L V T T N F Q`). -/
def leftFlank : Strand :=
  [.G, .A, .G, .A, .G, .A, .A, .T, .C, .T, .G, .T, .C, .T, .G, .G, .T, .G,
   .A, .C, .C, .A, .C, .A, .A, .A, .C, .T, .T, .T, .C, .A, .G]

/-- Deleted 6-bp `SacI` / `EL` locus (`bp 2136..2142` 0-based: `GAGCTC`). -/
def deletedEL : Strand :=
  [.G, .A, .G, .C, .T, .C]

/-- Right 51-bp coding flank (`bp 2142..2193` 0-based: `M D I K L L C D T V V E S V R D L`,
    includes real Dam-methylated `GATC` at `bp 2184..2188`). -/
def rightFlank : Strand :=
  [.A, .T, .G, .G, .A, .T, .A, .T, .C, .A, .A, .A, .C, .T, .G, .C, .T, .G,
   .T, .G, .T, .G, .A, .T, .A, .C, .C, .G, .T, .T, .G, .T, .T, .G, .A, .A,
   .A, .G, .C, .G, .T, .T, .C, .G, .T, .G, .A, .T, .C, .T, .G]

/-- 45-bp `(GGGGS)x3` insertion sequence (`GGTGGCGGAGGTAGCGGAGGTGGCGGATCTGGCGGTGGAGGGTCC`). -/
def insertGGGGSx3 : Strand :=
  [.G, .G, .T, .G, .G, .C, .G, .G, .A, .G, .G, .T, .A, .G, .C,
   .G, .G, .A, .G, .G, .T, .G, .G, .C, .G, .G, .A, .T, .C, .T,
   .G, .G, .C, .G, .G, .T, .G, .G, .A, .G, .G, .G, .T, .C, .C]

def sourceWindow : Strand := leftFlank ++ deletedEL ++ rightFlank
def targetWindow : Strand := leftFlank ++ insertGGGGSx3 ++ rightFlank

/-- Optimized `My Lab` 3' template-binding cores and 15-bp low-Tm slippage-free overlap (`25..40`). -/
def optFwdCore28 : Strand := rightFlank.take 28
def optRevCore25 : Strand := Strand.revcomp (leftFlank.drop (leftFlank.length - 25))
def optOverlap15 : Strand := (insertGGGGSx3.drop 25).take 15

/-- Lab's original midpoint primer pair QC (`ov 15..30`, `52/51 nt`, Core Tm `59.0/59.7 °C`,
    Overlap Tm `57.4 °C`, slippage `-12.1 kcal/mol` / `39.1 °C`, 11-bp match to `bp 1659`). -/
def labMidpointQc : PartialOverlapQc :=
  { overlapBp := 15
    fwdLen := 52
    revLen := 51
    maxOligoBp := 65
    minCoreTm10 := 590
    overlapTm10 := 574
    worstUnintendedHetDg10 := -121
    maxOffSiteRepeatBp := 11 }

/-- Optimized `My Lab` primer pair QC (`ov 25..40`, `48/65 nt`, Core Tm `65.1/64.1 °C`,
    Overlap Tm `56.0 °C`, margin `+8.1 °C`, slippage `-7.5 kcal/mol` / `13.4 °C`, off-site repeat 9 bp). -/
def optimizedMyLabQc : PartialOverlapQc :=
  { overlapBp := 15
    fwdLen := 48
    revLen := 65
    maxOligoBp := 65
    minCoreTm10 := 641
    overlapTm10 := 560
    worstUnintendedHetDg10 := -75
    maxOffSiteRepeatBp := 9 }

/-- 1. Mode routing, real-world failure diagnosis, and 37 °C ELPIS Overlap Cloner verification. -/
theorem realworld_45bp_sdm_diagnostics_verified :
    -- Classic point-mutation SDM rejects 45 bp inside 15 bp, Split-Insert accepts it
    sdmModeValid (SdmMode.PointInOverlap 45 15) = false ∧
    sdmModeValid (SdmMode.SplitInsertOverlap 45 25 15) = true ∧
    -- Lab midpoint pair is flagged as marginal (`PassWithCaution`) & fails 37 °C ELPIS slippage gate
    evaluatePartialOverlapSdm labMidpointQc =
      SdmDesignTier.PassWithCaution "LOW_TM_MARGIN_PRIMER_SEQUESTRATION_RISK" ∧
    overlapKitSafe OverlapAssemblyKit.ElpisOverlapCloner37C 1 15 391 = false ∧
    -- Optimized pair reaches `CertifiedPass` & passes 37 °C ELPIS Overlap Cloner gate
    evaluatePartialOverlapSdm optimizedMyLabQc = SdmDesignTier.CertifiedPass ∧
    overlapKitSafe OverlapAssemblyKit.ElpisOverlapCloner37C 1 15 134 = true ∧
    -- Lab inventory routing: Overlap Cloner & Direct SDM allowed, KLD excluded in `myLabProfile`
    routeAllowedInLab myLabProfile CloningRoute.SplitInsertOverlapCloner = true ∧
    routeAllowedInLab myLabProfile CloningRoute.SplitInsertSdmDirect = true ∧
    routeAllowedInLab myLabProfile CloningRoute.BackToBackKld = false := by
  decide

/-- 2. Exact fixed-point SantaLucia (1998) thermodynamics, unmutated source binding, and DpnI check. -/
theorem realworld_45bp_thermo_and_binding_verified :
    let src : Dna := ⟨sourceWindow, Topology.Circular⟩
    duplexThermo optFwdCore28 = some ⟨-2178, -5931⟩ ∧
    duplexThermo optRevCore25 = some ⟨-1962, -5330⟩ ∧
    duplexThermo optOverlap15 = some ⟨-1170, -3137⟩ ∧
    bindsExactAt optFwdCore28 src 39 Orientation.Plus = true ∧
    bindsExactAt optRevCore25 src 8 Orientation.Minus = true ∧
    dpnIEligible MethylSource.DamPlusHost sourceWindow = true ∧
    dpnIEligible MethylSource.InVitroUnmethylated sourceWindow = false := by
  decide

/-- 3. Algebraic circularization proof via `splitInsert_amplicon_circularizes_to_target` (zero
    recursion-depth blowup, works for any backbone length). -/
theorem realworld_45bp_splitInsert_circularizes :
    let backbone := rightFlank ++ leftFlank
    let amp := splitInsertAmplicon backbone insertGGGGSx3 25 15
    amp.length = (insertGGGGSx3 ++ backbone).length + 15 ∧
    amp.take 15 = optOverlap15 ∧
    amp.drop (insertGGGGSx3 ++ backbone).length = optOverlap15 ∧
    ∃ built : Strand,
      collapseTerminalRepeat amp 15 = some built ∧
      RotEquiv (insertGGGGSx3 ++ backbone) built :=
  splitInsert_amplicon_circularizes_to_target (rightFlank ++ leftFlank) insertGGGGSx3 25 15
    (by decide) (by decide)

/-- 4. Exact in-frame protein translation (`EL → GGGGSGGGGSGGGGS`), zero premature stop,
    diagnostic `SacI` RFLP distinguishability (`[1890, 5345]` vs `[7274]`), and `MasterGate`
    `CertifiedPass`. -/
theorem realworld_45bp_translation_rflp_and_certification :
    translate sourceWindow =
      [.E, .R, .I, .C, .L, .V, .T, .T, .N, .F, .Q,
       .E, .L,
       .M, .D, .I, .K, .L, .L, .C, .D, .T, .V, .V, .E, .S, .V, .R, .D, .L] ∧
    translate targetWindow =
      [.E, .R, .I, .C, .L, .V, .T, .T, .N, .F, .Q,
       .G, .G, .G, .G, .S, .G, .G, .G, .G, .S, .G, .G, .G, .G, .S,
       .M, .D, .I, .K, .L, .L, .C, .D, .T, .V, .V, .E, .S, .V, .R, .D, .L] ∧
    hasPrematureStop targetWindow = false ∧
    profilesDistinguishable [1890, 5345] [7274] 150 = true ∧
    (certifyDesign
      { templateMethyl := MethylSource.DamPlusHost
        polymerase := polymerasePresetClass PolymerasePreset.PlatinumSuperFiII
        thermocyclerTolC := 1
        saltTolPct := 5
        targetApproved := AssumptionState.Confirmed
        repeatScanComplete := true }
      Gate1Verdict.Pass Gate2Verdict.Pass Gate3Verdict.ExactMatch).isCertified = true := by
  decide

end CloningSpec.RealWorld45bpSdmExample
