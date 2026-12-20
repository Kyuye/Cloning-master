import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Thermo
import CloningSpec.PcrAndSdm
import CloningSpec.Translation
import CloningSpec.MasterGate

/-!
# End-to-End Worked Verification: SDM (Liu–Naismith & Back-to-Back) & Inverse PCR

Verifies both positive paths and adversarial faults for:
1. **Liu–Naismith Partial-Overlap SDM**: `TAC → TGG` (`Y → W`) chromophore point mutation on a
   36-bp circular plasmid, plus origin-crossing mutation at position 0.
2. **Back-to-Back (Q5 / KLD) SDM** & **Standalone Inverse PCR** (PRD T28, divergent complementary arcs).
3. **Adversarial Faults**: non-methylated template DpnI block, oversized edit in overlap,
   broken terminal repeat, primer core targeting mutated sequence instead of unmutated source,
   missing 5'-P in KLD, and linear divergent primers.
-/

namespace CloningSpec.SdmAndInversePcrExample

-- ---------------------------------------------------------------------------
-- 1. Liu–Naismith Partial-Overlap SDM (`TAC → TGG`, Y → W)
-- ---------------------------------------------------------------------------

/-- 36-bp circular source plasmid containing a 12-bp coding region `ATG GCT TAC TAA` (`M A Y *`)
    at indices `12..24` and a Dam-methylated `GATC` site at indices `4..8`. -/
def sourcePlasmid : Strand :=
  -- 0..12: flanking backbone with GATC at 4..8
  [.C, .G, .T, .A, .G, .A, .T, .C, .C, .T, .A, .G] ++
  -- 12..24: CDS `ATG GCT TAC TAA` (M A Y *), `TAC` at indices 18..21
  [.A, .T, .G, .G, .C, .T, .T, .A, .C, .T, .A, .A] ++
  -- 24..36: downstream flank
  [.C, .A, .G, .T, .G, .C, .A, .T, .G, .C, .T, .A]

/-- Intended mutated circular target plasmid: `TAC` (18..21) → `TGG` (`M A W *`). -/
def targetPlasmid : Strand :=
  [.C, .G, .T, .A, .G, .A, .T, .C, .C, .T, .A, .G] ++
  [.A, .T, .G, .G, .C, .T, .T, .G, .G, .T, .A, .A] ++
  [.C, .A, .G, .T, .G, .C, .A, .T, .G, .C, .T, .A]

/-- 9-bp overlap window centered on `TGG` (indices 15..24 of `targetPlasmid`: `GCT TGG TAA`),
    leaving 3 shared flanking bases on each side (`span = 3, ov = 9, 3 + 2 ≤ 9`). -/
def sdmOverlap : Strand :=
  (targetPlasmid.drop 15).take 9

/-- Forward SDM primer: 5' tail = `sdmOverlap`, 3' core anneals to UNMUTATED `sourcePlasmid[24..33)`. -/
def sdmFwd : Primer :=
  { tail5 := sdmOverlap
    core3 := (sourcePlasmid.drop 24).take 9 }

/-- Reverse SDM primer: 5' tail = `revcomp sdmOverlap`, 3' core anneals to UNMUTATED `sourcePlasmid[6..15)`. -/
def sdmRev : Primer :=
  { tail5 := Strand.revcomp sdmOverlap
    core3 := Strand.revcomp ((sourcePlasmid.drop 6).take 9) }

/-- Positive Path: Liu–Naismith SDM passes all structural, binding, DpnI, circularization,
    and protein-translation invariants! -/
theorem sdm_liu_naismith_full_verified :
    let srcDna : Dna := ⟨sourcePlasmid, Topology.Circular⟩
    let amp := sdmAmplicon targetPlasmid 15 9
    -- 1. Edit fits inside overlap with flanking room on both sides
    sdmSpanFitsOverlap 3 9 = true ∧
    -- 2. Primer 5' tails are exact reverse complements
    sdmFwd.tail5 = Strand.revcomp sdmRev.tail5 ∧
    -- 3. BOTH 3' cores anneal strictly to the UNMUTATED source plasmid (what is in the tube!)
    bindsExactAt sdmFwd.core3 srcDna 24 Orientation.Plus = true ∧
    bindsExactAt sdmRev.core3 srcDna 6 Orientation.Minus = true ∧
    -- 4. Dam+ source plasmid is eligible for DpnI parental clearance
    dpnIEligible MethylSource.DamPlusHost sourcePlasmid = true ∧
    -- 5. Amplicon carries the 9-bp direct terminal repeat and collapses to `RotEquiv targetPlasmid`
    amp.length = 45 ∧
    collapseTerminalRepeat amp 9 = some (Strand.rotate targetPlasmid 15) ∧
    RotEquiv targetPlasmid (Strand.rotate targetPlasmid 15) ∧
    -- 6. Mutated CDS translates strictly from `[M, A, Y, Stop]` to `[M, A, W, Stop]`
    translate ((sourcePlasmid.drop 12).take 12) = [.M, .A, .Y, .Stop] ∧
    translate ((targetPlasmid.drop 12).take 12) = [.M, .A, .W, .Stop] ∧
    hasPrematureStop ((targetPlasmid.drop 12).take 12) = false := by
  refine ⟨by decide, by decide, by decide, by decide, by decide,
          by decide, by decide, ⟨15, rfl⟩, by decide, by decide, by decide⟩

/-- Origin-crossing SDM verification: mutating index 0 (`C → A`) on `sourcePlasmid` works
    identically to an interior edit via `sdm_amplicon_circularizes_to_target`! -/
theorem sdm_origin_crossing_edit_verified :
    let originTarget : Strand := .A :: sourcePlasmid.drop 1
    let amp := sdmAmplicon originTarget 33 9 -- overlap spans indices 33,34,35,0,1,2,3,4,5!
    amp.length = 45 ∧
    collapseTerminalRepeat amp 9 = some (Strand.rotate originTarget 33) ∧
    RotEquiv originTarget (Strand.rotate originTarget 33) := by
  refine ⟨by decide, by decide, ⟨33, rfl⟩⟩

-- ---------------------------------------------------------------------------
-- 2. Back-to-Back (Q5 / KLD) SDM & Inverse PCR Verification
-- ---------------------------------------------------------------------------

/-- Back-to-back circular adjacency & divergent complementary-arc partition on the 36-bp plasmid. -/
theorem inverse_pcr_and_back_to_back_verified :
    -- Back-to-back substitution at coordinate 18: reverse ends at 17, forward starts at 18
    backToBackAdjacent 36 18 17 = true ∧
    -- Origin wrap-around adjacency: reverse ends at 35, forward starts at 0
    backToBackAdjacent 36 0 35 = true ∧
    -- Divergent complementary arcs partition the 36-bp circle + both 9-bp footprints (= 54 bp)
    circularArcLen 36 6 33 + circularArcLen 36 24 15 = 36 + 9 + 9 ∧
    -- Standalone Inverse PCR cannot claim a circular clone (PRD T28)
    evaluateInversePcr RecircRoute.None true = InversePcrOutcome.BlockedNoAssemblyRoute ∧
    evaluateInversePcr RecircRoute.None false = InversePcrOutcome.LinearProductOnly ∧
    -- KLD blunt circularization succeeds ONLY with 5'-phosphate
    evaluateInversePcr (RecircRoute.T4KldBlunt true) true = InversePcrOutcome.CompleteCircular ∧
    evaluateInversePcr (RecircRoute.InFusionTerminalRepeat 15) true = InversePcrOutcome.CompleteCircular := by
  decide

-- ---------------------------------------------------------------------------
-- 3. Adversarial Fault Injections (All 6 Faults Caught!)
-- ---------------------------------------------------------------------------

/-- Fault 1: Unmethylated PCR/synthetic or `dam-` template blocks DpnI clearance even with `GATC`. -/
theorem sdm_fault1_unmethylated_dpni_blocked :
    dpnIEligible MethylSource.InVitroUnmethylated sourcePlasmid = false ∧
    dpnIEligible MethylSource.DamMinusHost sourcePlasmid = false ∧
    dpnIEligible MethylSource.UnknownMethyl sourcePlasmid = false := by
  decide

/-- Fault 2: Edit too large for overlap (`14 bp` edit in `15 bp` overlap leaves <1 bp per flank). -/
theorem sdm_fault2_edit_larger_than_overlap_caught :
    sdmSpanFitsOverlap 14 15 = false := by
  decide

/-- Fault 3: 1-bp corruption in the SDM terminal repeat strictly blocks circularization (`none`). -/
theorem sdm_fault3_broken_terminal_repeat_caught :
    let amp := sdmAmplicon targetPlasmid 15 9
    let corrupted := amp.take 44 ++ [.G] -- flip last base A → G
    collapseTerminalRepeat corrupted 9 = none := by
  decide

/-- Fault 4: Designing a primer core over the MUTATED codon (`TGG`) fails to bind the unmutated
    `sourcePlasmid` in Cycle 1! -/
theorem sdm_fault4_core_on_mutated_target_fails_source_binding :
    let badCore := (targetPlasmid.drop 15).take 9 -- contains mutated TGG
    bindsExactAt badCore ⟨sourcePlasmid, Topology.Circular⟩ 15 Orientation.Plus = false := by
  decide

/-- Fault 5: KLD / T4 blunt circularization without 5'-P is strictly blocked. -/
theorem sdm_fault5_kld_missing_5p_blocked :
    evaluateInversePcr (RecircRoute.T4KldBlunt false) true = InversePcrOutcome.BlockedMissing5P := by
  decide

/-- Fault 6: Divergent primers on a LINEAR template strictly produce `none`. -/
theorem sdm_fault6_linear_divergent_blocked :
    linearAmpliconSpan 24 9 6 9 = none := by
  decide

end CloningSpec.SdmAndInversePcrExample
