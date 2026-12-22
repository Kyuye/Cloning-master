import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Thermo

/-!
# Layer 3 & 4C: PCR Specificity, Divergent Inverse PCR, and Site-Directed Mutagenesis (SDM)

Formalizes:
* Two-strand exact primer core binding (`bindsExactAt`) with exact circular rotation invariance.
* Cycle-1 core annealing vs Cycle-2+ tail-extended amplicon length law (`buildAmplicon_length`).
* Linear divergent prohibition & circular divergent complementary-arc partition theorem
  (`arc(A→B) + arc(B→A) = |T| + |F| + |R|`).
* PRD T28: Inverse PCR without explicit recircularization produces a strictly linear product.
* Liu–Naismith partial-overlap SDM:
  - Tail complementarity (`tail_F = revcomp tail_R`),
  - Edit-inside-overlap flank invariant (`span + 2 ≤ ov`),
  - Direct terminal repeat formation (`amp.take ov = amp.drop n = ovSeq`),
  - Exact circularization round-trip (`collapseTerminalRepeat amp ov = some s'` with `RotEquiv s' target`),
  - Adversarial corruption rejection (broken terminal repeat yields `none`).
-/

namespace CloningSpec

/-- Strand orientation on a reference DNA molecule (0-based plus-strand coordinates). -/
inductive Orientation where
  | Plus  -- Forward primer: core matches plus strand, 3' end at `start + len - 1`
  | Minus -- Reverse primer: core is revcomp of plus strand, 3' end at `start`
  deriving DecidableEq, Repr, BEq

/-- Topology-aware slice of a `Dna` molecule (linear bounds-checked, circular wrap-around). -/
def Dna.slice (d : Dna) (start len : Nat) : Option Strand :=
  match d.topology with
  | Topology.Linear =>
      if start + len ≤ d.bases.length then
        some ((d.bases.drop start).take len)
      else
        none
  | Topology.Circular =>
      Strand.circularSlice d.bases start len

/-- Exact, unambiguous primer core binding at `(start, dir)`.
    An ambiguous base in the core or template is NEVER treated as an exact match (PRD T33). -/
def bindsExactAt (core : Strand) (template : Dna) (start : Nat) (dir : Orientation) : Bool :=
  if core.isEmpty || !Strand.isDefinite core then
    false
  else
    match template.slice start core.length with
    | none => false
    | some w =>
        match dir with
        | Orientation.Plus  => w == core
        | Orientation.Minus => w == Strand.revcomp core

/-- Exact circular rotation invariance of primer binding (both plus and minus strands,
    including binding sites crossing the plasmid origin). -/
theorem bindsExactAt_circular_rotate
    (core s : Strand) (k start : Nat) (dir : Orientation) :
    bindsExactAt core ⟨Strand.rotate s k, Topology.Circular⟩ start dir =
      bindsExactAt core ⟨s, Topology.Circular⟩ (k + start) dir := by
  unfold bindsExactAt Dna.slice
  simp only [Strand.circularSlice_rotate]

/-- Cycle-2+ PCR amplicon sequence: Cycle 1 anneals on the 3' cores (`templateSpan`),
    and Cycle 2+ incorporates both 5' tails (`pF.tail5` on the left, `revcomp pR.tail5` on the right). -/
def buildAmplicon (pF pR : Primer) (templateSpan : Strand) : Strand :=
  pF.tail5 ++ templateSpan ++ Strand.revcomp pR.tail5

/-- Exact gel-band length law: tails never prime in Cycle 1, yet strictly add to the amplicon length. -/
theorem buildAmplicon_length (pF pR : Primer) (templateSpan : Strand) :
    (buildAmplicon pF pR templateSpan).length =
      pF.tail5.length + templateSpan.length + pR.tail5.length := by
  simp [buildAmplicon, Strand.revcomp_length, Nat.add_assoc]

/-- Productive PCR template span on a linear molecule:
    exists iff both primers are non-empty and footprints are convergent and non-overlapping. -/
def linearAmpliconSpan (fStart fLen rStart rLen : Nat) : Option Nat :=
  let rEnd := rStart + rLen
  if 0 < fLen ∧ 0 < rLen ∧ fStart + fLen + rLen ≤ rEnd then
    some (rEnd - fStart)
  else
    none

/-- Divergent primers on a linear template NEVER produce an amplicon. -/
theorem linear_divergent_no_product (fStart fLen rStart rLen : Nat)
    (hdiv : rStart + rLen ≤ fStart) :
    linearAmpliconSpan fStart fLen rStart rLen = none := by
  unfold linearAmpliconSpan
  dsimp only
  split
  · rename_i hle; omega
  · rfl

/-- Productive circular arc length from forward 5' start (`fStart`) to reverse 5' end (`rEnd`),
    wrapping across the origin when divergent (Inverse PCR). -/
def circularArcLen (n fStart rEnd : Nat) : Nat :=
  if n = 0 || rEnd = 0 then 0
  else ((rEnd - 1) % n + n - fStart % n) % n + 1

/-- **Divergent Complementary-Arc Partition Theorem**:
    Given two disjoint primer footprints `[aStart, aStart + aLen)` and `[bStart, bStart + bLen)`
    on a circular plasmid of length `n`:
    * The convergent arc (`A` forward, `B` reverse) covers `bStart + bLen - aStart`.
    * The divergent wrap-around arc (`B` forward, `A` reverse — Inverse PCR) covers the complement.
    * Their lengths sum to EXACTLY `n + aLen + bLen` (the entire circle plus both shared footprints). -/
theorem circular_divergent_partition_plasmid
    (n aStart aLen bStart bLen : Nat)
    (haPos : 0 < aLen) (hbPos : 0 < bLen)
    (hdisj : aStart + aLen ≤ bStart)
    (hbound : bStart + bLen ≤ n) :
    circularArcLen n aStart (bStart + bLen) + circularArcLen n bStart (aStart + aLen) =
      n + aLen + bLen := by
  have hn : n ≠ 0 := by omega
  have hr1 : bStart + bLen ≠ 0 := by omega
  have hr2 : aStart + aLen ≠ 0 := by omega
  unfold circularArcLen
  simp only [hn, hr1, hr2, decide_false, Bool.or_self, Bool.false_eq_true, ↓reduceIte]
  have haMod : aStart % n = aStart := Nat.mod_eq_of_lt (by omega)
  have hbMod : bStart % n = bStart := Nat.mod_eq_of_lt (by omega)
  have h1Mod : (bStart + bLen - 1) % n = bStart + bLen - 1 := Nat.mod_eq_of_lt (by omega)
  have h2Mod : (aStart + aLen - 1) % n = aStart + aLen - 1 := Nat.mod_eq_of_lt (by omega)
  rw [haMod, hbMod, h1Mod, h2Mod]
  have hsub1 : (bStart + bLen - 1 + n - aStart) % n = bStart + bLen - 1 - aStart := by
    have hge : n ≤ bStart + bLen - 1 + n - aStart := by omega
    rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)]
    omega
  have hsub2 : (aStart + aLen - 1 + n - bStart) % n = aStart + aLen - 1 + n - bStart :=
    Nat.mod_eq_of_lt (by omega)
  rw [hsub1, hsub2]
  omega

-- ---------------------------------------------------------------------------
-- Inverse PCR & Recircularization Status (PRD T28)
-- ---------------------------------------------------------------------------

/-- Explicit recircularization step following divergent Inverse PCR. -/
inductive RecircRoute where
  | None
  | InFusionTerminalRepeat (overlapBp : Nat)
  | T4KldBlunt (has5P : Bool)
  deriving DecidableEq, Repr, BEq

/-- Resulting plan status when a caller specifies whether a circular clone is required. -/
inductive InversePcrOutcome where
  | CompleteCircular
  | LinearProductOnly
  | BlockedNoAssemblyRoute
  | BlockedMissing5P
  deriving DecidableEq, Repr, BEq

def evaluateInversePcr (route : RecircRoute) (wantCircular : Bool) : InversePcrOutcome :=
  match route with
  | RecircRoute.None =>
      if wantCircular then InversePcrOutcome.BlockedNoAssemblyRoute
      else InversePcrOutcome.LinearProductOnly
  | RecircRoute.InFusionTerminalRepeat ov =>
      if ov ≥ 15 then InversePcrOutcome.CompleteCircular
      else InversePcrOutcome.BlockedNoAssemblyRoute
  | RecircRoute.T4KldBlunt has5P =>
      if has5P then InversePcrOutcome.CompleteCircular
      else InversePcrOutcome.BlockedMissing5P

/-- PRD T28: Inverse PCR with no recircularization route NEVER claims a circular plasmid. -/
theorem inverse_pcr_without_route_cannot_claim_circle :
    evaluateInversePcr RecircRoute.None true = InversePcrOutcome.BlockedNoAssemblyRoute ∧
    evaluateInversePcr RecircRoute.None false = InversePcrOutcome.LinearProductOnly :=
  ⟨rfl, rfl⟩

/-- KLD / T4 blunt recircularization without 5'-phosphate is strictly blocked. -/
theorem kld_without_5p_is_blocked :
    evaluateInversePcr (RecircRoute.T4KldBlunt false) true = InversePcrOutcome.BlockedMissing5P :=
  rfl

-- ---------------------------------------------------------------------------
-- Site-Directed Mutagenesis (SDM): Liu–Naismith Partial Overlap & Collapse
-- ---------------------------------------------------------------------------

/-- Gate-3 independent terminal-repeat collapse (circularizes a linear amplicon carrying
    an exact `ov`-bp direct repeat at both ends). Returns `none` if the terminal repeat is broken. -/
def collapseTerminalRepeat (amp : Strand) (ov : Nat) : Option Strand :=
  if ov == 0 || amp.length ≤ ov then
    none
  else
    let n := amp.length - ov
    if amp.take ov == amp.drop n then
      some (amp.take n)
    else
      none

/-- Liu–Naismith SDM overlap flank invariant:
    the edited span must sit strictly inside the overlap with ≥1 shared base on each side. -/
def sdmSpanFitsOverlap (editSpan ov : Nat) : Bool :=
  editSpan + 2 ≤ ov

/-- Construct the idealized Liu–Naismith SDM amplicon for a circular `target` rotated to `c`
    with partial overlap length `ov`: `amp = rotate target c ++ (rotate target c).take ov`. -/
def sdmAmplicon (target : Strand) (c ov : Nat) : Strand :=
  let rot := Strand.rotate target c
  rot ++ rot.take ov

/-- SDM primer tail specification: forward tail = `ovSeq`, reverse tail = `revcomp ovSeq`. -/
theorem sdm_tails_complementary (ovSeq : Strand) :
    ovSeq = Strand.revcomp (Strand.revcomp ovSeq) :=
  (Strand.revcomp_involutive ovSeq).symm

/-- **Liu–Naismith SDM Master Round-Trip Theorem**:
    For ANY non-empty circular `target`, any edit anchor `c`, and any overlap `0 < ov ≤ target.length`:
    1. The amplicon length is strictly `target.length + ov`.
    2. Both ends of the amplicon carry the exact `ov`-bp direct terminal repeat.
    3. Independently collapsing the terminal repeat (`collapseTerminalRepeat`) ALWAYS succeeds
       and yields a circular plasmid rotationally equivalent (`RotEquiv`) to `target`! -/
theorem sdm_amplicon_circularizes_to_target
    (target : Strand) (c ov : Nat)
    (hovPos : 0 < ov) (hovLe : ov ≤ target.length) :
    let amp := sdmAmplicon target c ov
    let ovSeq := (Strand.rotate target c).take ov
    amp.length = target.length + ov ∧
    amp.take ov = ovSeq ∧
    amp.drop target.length = ovSeq ∧
    ∃ built : Strand,
      collapseTerminalRepeat amp ov = some built ∧
      RotEquiv target built := by
  let rot := Strand.rotate target c
  have hrotLen : rot.length = target.length := Strand.rotate_length target c
  have htakeLen : (rot.take ov).length = ov := by
    simp [List.length_take, hrotLen]; omega
  have hampLen : (sdmAmplicon target c ov).length = target.length + ov := by
    simp [sdmAmplicon, rot, List.length_append, hrotLen, htakeLen]
  have hleft : (sdmAmplicon target c ov).take ov = rot.take ov := by
    simp [sdmAmplicon, rot, List.take_append_of_le_length (by omega : ov ≤ rot.length)]
  have hright : (sdmAmplicon target c ov).drop target.length = rot.take ov := by
    simp [sdmAmplicon, rot, hrotLen]
  refine ⟨hampLen, hleft, hright, rot, ?_, ⟨c, rfl⟩⟩
  unfold collapseTerminalRepeat
  have hovNe : (ov == 0) = false := by
    simp [Nat.ne_of_gt hovPos]
  have hgt : ¬ (sdmAmplicon target c ov).length ≤ ov := by omega
  have hsub : (sdmAmplicon target c ov).length - ov = target.length := by omega
  have htakeN : (sdmAmplicon target c ov).take target.length = rot := by
    simp [sdmAmplicon, rot, hrotLen]
  simp only [hovNe, Bool.false_or, decide_eq_true_eq, hgt, ↓reduceIte, hsub, hleft, hright,
    beq_self_eq_true, htakeN]

/-- **Adversarial Corruption Guard (Broken Terminal Repeat)**:
    If the two `ov`-bp ends of an amplicon differ even by a single base,
    `collapseTerminalRepeat` strictly refuses circularization (`none`). -/
theorem broken_terminal_repeat_blocks_circularization
    (amp : Strand) (ov : Nat)
    (hne : amp.take ov ≠ amp.drop (amp.length - ov)) :
    collapseTerminalRepeat amp ov = none := by
  unfold collapseTerminalRepeat
  split
  · rfl
  · simp [beq_eq_false_iff_ne.mpr hne]

/-- Back-to-Back (Inverse PCR / Q5) SDM circular adjacency predicate:
    For substitution/insertion at `fwdStart`, the reverse core ends at `(fwdStart - 1) mod n`
    with zero overlap (`(revEnd + 1) % n = fwdStart % n`). -/
def backToBackAdjacent (n fwdStart revEnd : Nat) : Bool :=
  n > 0 && (revEnd + 1) % n == fwdStart % n

theorem example_sdm_roundtrip_and_corruption :
    let target : Strand := [.A, .T, .G, .C, .G, .A, .T, .C, .T, .A, .A, .G]
    let amp := sdmAmplicon target 3 4
    let corrupted : Strand := [.C, .G, .A, .T, .C, .T, .A, .A, .G, .A, .T, .G, .C, .G, .A, .A]
    collapseTerminalRepeat amp 4 = some (Strand.rotate target 3) ∧
    collapseTerminalRepeat corrupted 4 = none := by
  decide

-- ---------------------------------------------------------------------------
-- Split-Insert Partial-Overlap SDM & Liu–Naismith Thermal-Margin Gate
-- ---------------------------------------------------------------------------

/-- Distinguishes classic point-mutation SDM (edit strictly inside overlap) from
    split-insert partial-overlap SDM (long insertion split across Fwd/Rev 5' tails sharing an
    interior `ov`-bp overlap). -/
inductive SdmMode where
  | PointInOverlap (editSpan ov : Nat)
  | SplitInsertOverlap (insertLen splitStart ov : Nat)
  deriving DecidableEq, Repr

/-- Structural validity of either SDM mode:
    * `PointInOverlap`: `editSpan + 2 ≤ ov` (≥1 shared flanking base on each side).
    * `SplitInsertOverlap`: `ov ≥ 15` and the `ov`-bp overlap window lies strictly inside `[0, insertLen]`. -/
def sdmModeValid : SdmMode → Bool
  | SdmMode.PointInOverlap editSpan ov => sdmSpanFitsOverlap editSpan ov
  | SdmMode.SplitInsertOverlap insertLen splitStart ov =>
      decide (15 ≤ ov ∧ splitStart + ov ≤ insertLen)

/-- Linear PCR amplicon produced by Split-Insert Partial-Overlap Inverse PCR:
    * Fwd 5' tail = `insert.drop a`
    * Rev 5' tail = `revcomp (insert.take (a + ov))`
    * Amplicon    = `fwdTail ++ backbone ++ insert.take (a + ov)` -/
def splitInsertAmplicon (backbone insert : Strand) (a ov : Nat) : Strand :=
  let fwdTail := insert.drop a
  let revTail := Strand.revcomp (insert.take (a + ov))
  fwdTail ++ backbone ++ Strand.revcomp revTail

/-- **Split-Insert Partial-Overlap SDM Master Round-Trip Theorem**:
    For ANY circular `backbone`, ANY `insert`, and ANY overlap window `[a, a + ov) ⊆ [0, insert.length]`
    with `ov > 0`, the split-insert amplicon carries the exact `ov`-bp terminal direct repeat
    `insert[a .. a + ov)` at both ends, and `collapseTerminalRepeat` ALWAYS yields a circle
    rotationally equivalent (`RotEquiv`) to `insert ++ backbone`! -/
theorem splitInsert_amplicon_circularizes_to_target
    (backbone insert : Strand) (a ov : Nat)
    (hovPos : 0 < ov) (hbound : a + ov ≤ insert.length) :
    let target := insert ++ backbone
    let amp := splitInsertAmplicon backbone insert a ov
    let ovSeq := (insert.drop a).take ov
    amp.length = target.length + ov ∧
    amp.take ov = ovSeq ∧
    amp.drop target.length = ovSeq ∧
    ∃ built : Strand,
      collapseTerminalRepeat amp ov = some built ∧
      RotEquiv target built := by
  intro target amp ovSeq
  have haLe : a ≤ insert.length := by omega
  have hrev : Strand.revcomp (Strand.revcomp (insert.take (a + ov))) = insert.take (a + ov) :=
    Strand.revcomp_involutive _
  have hampEq : amp = insert.drop a ++ backbone ++ insert.take (a + ov) := by
    simp [amp, splitInsertAmplicon, hrev]
  have htakeSplit : insert.take (a + ov) = insert.take a ++ (insert.drop a).take ov := by
    rw [List.take_add]
  have htargetLen : target.length = insert.length + backbone.length := by
    simp [target]
  have hrot : Strand.rotate target a = insert.drop a ++ backbone ++ insert.take a := by
    unfold Strand.rotate
    have hne : target.length ≠ 0 := by omega
    have haLt : a < target.length := by omega
    have hmod : a % target.length = a := Nat.mod_eq_of_lt haLt
    rw [if_neg hne, hmod]
    simp only [target, List.drop_append_of_le_length haLe, List.take_append_of_le_length haLe,
      List.append_assoc]
  have hampRot : amp = Strand.rotate target a ++ ovSeq := by
    rw [hampEq, htakeSplit, hrot]
    simp [ovSeq, List.append_assoc]
  have hrotLen : (Strand.rotate target a).length = target.length := Strand.rotate_length target a
  have hovLen : ovSeq.length = ov := by
    simp [ovSeq, List.length_take, List.length_drop]; omega
  have hrotTakeOv : (Strand.rotate target a).take ov = ovSeq := by
    rw [hrot]
    have hdropLen : ov ≤ (insert.drop a).length := by
      simp [List.length_drop]; omega
    simp only [List.append_assoc]
    rw [List.take_append_of_le_length hdropLen]
  have hampLen : amp.length = target.length + ov := by
    rw [hampRot, List.length_append, hrotLen, hovLen]
  have hovLeRot : ov ≤ (Strand.rotate target a).length := by omega
  have hleft : amp.take ov = ovSeq := by
    rw [hampRot, List.take_append_of_le_length hovLeRot, hrotTakeOv]
  have hright : amp.drop target.length = ovSeq := by
    rw [hampRot, ← hrotLen, List.drop_append_of_le_length (Nat.le_refl _)]
    simp
  refine ⟨hampLen, hleft, hright, Strand.rotate target a, ?_, ⟨a, rfl⟩⟩
  unfold collapseTerminalRepeat
  have hovNe : (ov == 0) = false := by simp [Nat.ne_of_gt hovPos]
  have hgt : ¬ amp.length ≤ ov := by omega
  have hsub : amp.length - ov = target.length := by omega
  have htakeN : amp.take target.length = Strand.rotate target a := by
    rw [hampRot, ← hrotLen, List.take_append_of_le_length (Nat.le_refl _),
      List.take_of_length_le (Nat.le_refl _)]
  simp only [hovNe, Bool.false_or, decide_eq_true_eq, hgt, ↓reduceIte, hsub, hleft, hright,
    beq_self_eq_true, htakeN]

/-- Three-tier certification outcome for partial-overlap SDM / split-insert primers:
    * `CertifiedPass`: High-yield, slippage-free, repeat-free design.
    * `PassWithCaution`: Physically viable marginal zone (e.g. narrow `Core Tm − Overlap Tm`
      margin causing low PCR yield, or internal repeat slippage risk).
    * `Blocked`: Structurally invalid or thermally inverted (`Tm(overlap) ≥ Tm(core)`). -/
inductive SdmDesignTier where
  | CertifiedPass
  | PassWithCaution (reason : String)
  | Blocked (reason : String)
  deriving DecidableEq, Repr

/-- Fixed-point QC metrics for a Partial-Overlap SDM / Split-Insert primer pair:
    * Temperatures in `0.1 °C` (e.g. `590` = `59.0 °C`, `50` = `5.0 °C`).
    * Free energies in `0.1 kcal/mol` (e.g. `-121` = `-12.1 kcal/mol`, `-90` = `-9.0 kcal/mol`). -/
structure PartialOverlapQc where
  overlapBp : Nat
  fwdLen : Nat
  revLen : Nat
  maxOligoBp : Nat
  minCoreTm10 : Int
  overlapTm10 : Int
  worstUnintendedHetDg10 : Int
  maxOffSiteRepeatBp : Nat
  deriving DecidableEq, Repr

/-- **Liu–Naismith Primer Sequestration, Slippage & Off-Site Repeat Gate**:
    * Blocks overlap `< 15 bp`, oligo length `> maxOligoBp`, or thermal inversion (`core Tm ≤ overlap Tm`).
    * Flags `PassWithCaution` when `minCoreTm − overlapTm < 5.0 °C` (primer sequestration / low PCR yield),
      unintended heterodimer slippage `< -9.0 kcal/mol`, or non-target plasmid repeat match `≥ 11 bp`. -/
def evaluatePartialOverlapSdm (qc : PartialOverlapQc) : SdmDesignTier :=
  if qc.overlapBp < 15 then
    SdmDesignTier.Blocked "OVERLAP_TOO_SHORT"
  else if qc.fwdLen > qc.maxOligoBp || qc.revLen > qc.maxOligoBp then
    SdmDesignTier.Blocked "OLIGO_EXCEEDS_SYNTHESIS_LIMIT"
  else if qc.minCoreTm10 ≤ qc.overlapTm10 then
    SdmDesignTier.Blocked "OVERLAP_TM_EXCEEDS_CORE_TM_SEQUESTRATION"
  else if qc.minCoreTm10 - qc.overlapTm10 < 50 then
    SdmDesignTier.PassWithCaution "LOW_TM_MARGIN_PRIMER_SEQUESTRATION_RISK"
  else if qc.worstUnintendedHetDg10 < -90 then
    SdmDesignTier.PassWithCaution "INTERNAL_REPEAT_SLIPPAGE_RISK"
  else if qc.maxOffSiteRepeatBp ≥ 11 then
    SdmDesignTier.PassWithCaution "OFFSITE_PLASMID_REPEAT_COLLISION"
  else
    SdmDesignTier.CertifiedPass

/-- Thermal inversion (`Tm(core) ≤ Tm(overlap)`) is strictly blocked. -/
theorem sdm_thermal_inversion_blocked (qc : PartialOverlapQc)
    (hov : 15 ≤ qc.overlapBp)
    (hf : qc.fwdLen ≤ qc.maxOligoBp) (hr : qc.revLen ≤ qc.maxOligoBp)
    (hinv : qc.minCoreTm10 ≤ qc.overlapTm10) :
    evaluatePartialOverlapSdm qc = SdmDesignTier.Blocked "OVERLAP_TM_EXCEEDS_CORE_TM_SEQUESTRATION" := by
  unfold evaluatePartialOverlapSdm
  have h1 : ¬ qc.overlapBp < 15 := by omega
  have h2 : ¬ (qc.fwdLen > qc.maxOligoBp || qc.revLen > qc.maxOligoBp) = true := by
    simp; omega
  simp [h1, h2, hinv]

/-- Narrow Liu–Naismith margin (`Tm(core) − Tm(overlap) < 5.0 °C`) can NEVER receive `CertifiedPass`. -/
theorem sdm_narrow_margin_never_certified (qc : PartialOverlapQc)
    (hm : qc.minCoreTm10 - qc.overlapTm10 < 50) :
    evaluatePartialOverlapSdm qc ≠ SdmDesignTier.CertifiedPass := by
  unfold evaluatePartialOverlapSdm
  repeat (first | split | simp | omega)

/-- Unintended repeat slippage (`ΔG37 < -9.0 kcal/mol`) can NEVER receive `CertifiedPass`. -/
theorem sdm_slippage_never_certified (qc : PartialOverlapQc)
    (hs : qc.worstUnintendedHetDg10 < -90) :
    evaluatePartialOverlapSdm qc ≠ SdmDesignTier.CertifiedPass := by
  unfold evaluatePartialOverlapSdm
  repeat (first | split | simp | omega)

/-- Off-site plasmid repeat collision (`≥ 11 bp` exact match, e.g. existing GS-linker)
    can NEVER receive `CertifiedPass`. -/
theorem sdm_offsite_repeat_never_certified (qc : PartialOverlapQc)
    (hr : qc.maxOffSiteRepeatBp ≥ 11) :
    evaluatePartialOverlapSdm qc ≠ SdmDesignTier.CertifiedPass := by
  unfold evaluatePartialOverlapSdm
  repeat (first | split | simp | omega)

end CloningSpec
