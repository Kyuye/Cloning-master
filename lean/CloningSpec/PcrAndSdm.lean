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

end CloningSpec
