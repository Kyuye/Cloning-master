import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Digestion
import CloningSpec.PcrAndSdm

/-!
# Layer 4D & 4E: Homology Assembly (In-Fusion / Gibson) & Unique Cycle Graph Theory (Golden Gate)

Formalizes:
* Overlap-collapsing fragment join (`collapsePair`) and multi-fragment In-Fusion / Gibson
  single-side homology carry (`infusionInsertAmplicon`, `collapseChain`).
* Exact single-insert and multi-insert collapse theorems proving that homology arms collapse
  completely (`product = V ++ I_1 ++ ... ++ I_k`, adding zero spurious length).
* Inverted-insert detection theorem (same length, distinct bases — PRD T30).
* Universal Assembly Graph Theory (Golden Gate, In-Fusion, Gibson, CPEC, LCR, USER):
  - `unique_successor_of_distinct_leftEnds`
  - **`walk_forced_mod`**: any valid directed assembly walk starting at backbone `0` is
    uniquely forced to satisfy `walk[t] = t % n` at every step `t`.
  - **Unique Hamiltonian Order Corollary** & **Zero Short Subcycle Corollary** (preventing
    faster-growing mini-plasmids that skip fragments, Deep Axiom 2).
* Concrete verified examples for 2-insert In-Fusion and 3-part BsaI Golden Gate domestication.
-/

namespace CloningSpec

-- ---------------------------------------------------------------------------
-- Part 1: Overlap-Collapsing Reconstruction (In-Fusion / Gibson)
-- ---------------------------------------------------------------------------

/-- Join two linear DNA molecules across a shared homology arm `ov`, collapsing `ov` once.
    Returns `none` if either meeting end fails to carry the exact arm `ov`. -/
def collapsePair (left right ov : Strand) : Option Strand :=
  if ov.isEmpty || left.length < ov.length || right.length < ov.length then
    none
  else if left.drop (left.length - ov.length) == ov && right.take ov.length == ov then
    some (left ++ right.drop ov.length)
  else
    none

theorem collapsePair_eq_some (left right ov : Strand)
    (hne : ov.isEmpty = false)
    (hleL : ov.length ≤ left.length)
    (hleR : ov.length ≤ right.length)
    (hL : left.drop (left.length - ov.length) = ov)
    (hR : right.take ov.length = ov) :
    collapsePair left right ov = some (left ++ right.drop ov.length) := by
  unfold collapsePair
  have h1 : ¬ left.length < ov.length := Nat.not_lt_of_ge hleL
  have h2 : ¬ right.length < ov.length := Nat.not_lt_of_ge hleR
  simp [hne, h1, h2, hL, hR]

/-- Single-insert In-Fusion amplicon (single-side homology carry):
    * Forward tail carries the last `ov` bp of the linearized vector (`vEnd`).
    * Reverse tail carries `revcomp` of the first `ov` bp of the linearized vector (`vStart`).
    * Resulting Cycle-2+ amplicon is `vEnd ++ insertBody ++ vStart`. -/
def infusionSingleAmplicon (vectorBody insertBody : Strand) (ov : Nat) : Strand :=
  let vEnd := vectorBody.drop (vectorBody.length - ov)
  let vStart := vectorBody.take ov
  vEnd ++ insertBody ++ vStart

/-- **Single-Insert In-Fusion Exact Collapse Theorem**:
    For any linearized vector `V` (post `ExoChew3to5` normalization) and insert `I` with
    `0 < ov ≤ V.length`:
    1. Joining `V` with `infusionSingleAmplicon V I ov` across `vEnd` collapses to `V ++ I ++ vStart`.
    2. Closing the circle across `vStart` via `collapseTerminalRepeat` yields EXACTLY `V ++ I`.
    3. Final plasmid length equals `V.length + I.length` (homology arms add zero length). -/
theorem infusion_single_insert_exact_collapse
    (V I : Strand) (ov : Nat)
    (hovPos : 0 < ov) (hVlen : ov ≤ V.length) :
    let vEnd := V.drop (V.length - ov)
    let vStart := V.take ov
    let amp := infusionSingleAmplicon V I ov
    collapsePair V amp vEnd = some (V ++ I ++ vStart) ∧
    collapseTerminalRepeat (V ++ I ++ vStart) ov = some (V ++ I) ∧
    (V ++ I).length = V.length + I.length := by
  intro vEnd vStart amp
  have hvEndLen : vEnd.length = ov := by
    simp [vEnd, List.length_drop]; omega
  have hvStartLen : vStart.length = ov := by
    simp [vStart, List.length_take]; omega
  have hvEndNe : vEnd.isEmpty = false := by
    cases h : vEnd with
    | nil => rw [h] at hvEndLen; simp at hvEndLen; omega
    | cons _ _ => rfl
  have hampLen : amp.length = ov + I.length + ov := by
    simp [amp, infusionSingleAmplicon, vEnd, vStart, hvEndLen, hvStartLen, Nat.add_assoc]
  have htakeAmp : amp.take vEnd.length = vEnd := by
    simp only [amp, infusionSingleAmplicon, List.append_assoc]
    rw [List.take_append_of_le_length (Nat.le_refl _), List.take_of_length_le (Nat.le_refl _)]
  have hdropAmp : amp.drop vEnd.length = I ++ vStart := by
    simp [amp, infusionSingleAmplicon, vEnd, vStart, List.append_assoc]
  have h1 : collapsePair V amp vEnd = some (V ++ I ++ vStart) := by
    have hc := collapsePair_eq_some V amp vEnd hvEndNe (by omega) (by omega)
      (by rw [hvEndLen]) htakeAmp
    rw [hc, hdropAmp, List.append_assoc]
  have h2 : collapseTerminalRepeat (V ++ I ++ vStart) ov = some (V ++ I) := by
    unfold collapseTerminalRepeat
    have hovNe : (ov == 0) = false := by simp [Nat.ne_of_gt hovPos]
    have htotLen : (V ++ I ++ vStart).length = V.length + I.length + ov := by
      simp [hvStartLen, Nat.add_assoc]
    have hgt : ¬ (V ++ I ++ vStart).length ≤ ov := by omega
    have hsub : (V ++ I ++ vStart).length - ov = V.length + I.length := by omega
    have htakeOv : (V ++ I ++ vStart).take ov = vStart := by
      simp only [List.append_assoc]
      rw [List.take_append_of_le_length hVlen]
    have hdropEnd : (V ++ I ++ vStart).drop (V.length + I.length) = vStart := by
      have hlenVI : (V ++ I).length = V.length + I.length := List.length_append V I
      rw [← hlenVI]
      simp
    have htakeVI : (V ++ I ++ vStart).take (V.length + I.length) = V ++ I := by
      have hlenVI : (V ++ I).length = V.length + I.length := List.length_append V I
      rw [← hlenVI, List.take_append_of_le_length (Nat.le_refl _),
        List.take_of_length_le (Nat.le_refl _)]
    simp only [hovNe, Bool.false_or, decide_eq_true_eq, hgt, ↓reduceIte, hsub,
      htakeOv, hdropEnd, beq_self_eq_true, htakeVI]
  exact ⟨h1, h2, List.length_append V I⟩

/-- Multi-fragment chain collapse: sequentially joins an upstream accumulated strand with each
    downstream insert carrying its single-side 5' homology arm. -/
def collapseInserts (acc : Strand) (ov : Nat) : List Strand → Option Strand
  | [] => some acc
  | amp :: rest =>
      let arm := acc.drop (acc.length - ov)
      match collapsePair acc amp arm with
      | none => none
      | some next => collapseInserts next ov rest

/-- Build the amplified insert list for a multi-insert In-Fusion assembly:
    each insert `i` carries the upstream body's trailing `ov` bp as its 5' arm,
    and ONLY the final insert also carries `vStart = V.take ov` on its 3' end. -/
def buildMultiInsertAmplicons (vStart : Strand) (ov : Nat) :
    Strand → List Strand → List Strand
  | _, [] => []
  | prevBody, [lastBody] =>
      [prevBody.drop (prevBody.length - ov) ++ lastBody ++ vStart]
  | prevBody, body :: more =>
      (prevBody.drop (prevBody.length - ov) ++ body) ::
        buildMultiInsertAmplicons vStart ov body more

private theorem collapseInserts_exact
    (vStart : Strand) (ov : Nat) (hovPos : 0 < ov) :
    ∀ (acc prevBody : Strand) (inserts : List Strand),
      inserts ≠ [] →
      ov ≤ prevBody.length →
      ov ≤ acc.length →
      acc.drop (acc.length - ov) = prevBody.drop (prevBody.length - ov) →
      (∀ b ∈ inserts, ov ≤ b.length) →
      collapseInserts acc ov (buildMultiInsertAmplicons vStart ov prevBody inserts) =
        some (acc ++ inserts.flatten ++ vStart) := by
  intro acc prevBody inserts
  induction inserts generalizing acc prevBody with
  | nil =>
    intro hne; exact absurd rfl hne
  | cons body rest ih =>
    intro _ hprevLen haccLen htailEq hallLen
    have hbodyLen : ov ≤ body.length := hallLen body (List.mem_cons_self _ _)
    let arm := prevBody.drop (prevBody.length - ov)
    have harmLen : arm.length = ov := by
      simp [arm, List.length_drop]; omega
    have harmNe : arm.isEmpty = false := by
      cases h : arm with
      | nil => rw [h] at harmLen; simp at harmLen; omega
      | cons _ _ => rfl
    cases rest with
    | nil =>
      -- Final insert carries both `arm` (5') and `vStart` (3')
      simp only [buildMultiInsertAmplicons, collapseInserts]
      have htake : (arm ++ body ++ vStart).take arm.length = arm := by
        simp only [List.append_assoc]
        rw [List.take_append_of_le_length (Nat.le_refl _),
          List.take_of_length_le (Nat.le_refl _)]
      have hdrop : (arm ++ body ++ vStart).drop arm.length = body ++ vStart := by
        simp [List.append_assoc]
      have hjoin : collapsePair acc (arm ++ body ++ vStart) (acc.drop (acc.length - ov)) =
          some (acc ++ body ++ vStart) := by
        rw [htailEq]
        have hc := collapsePair_eq_some acc (arm ++ body ++ vStart) arm harmNe
          (by omega) (by simp [harmLen]) (by rw [harmLen]; exact htailEq) htake
        rw [hc, hdrop, List.append_assoc]
      rw [hjoin]
      simp [collapseInserts, List.append_assoc]
    | cons nextBody more =>
      -- Intermediate insert carries ONLY `arm` (5')
      simp only [buildMultiInsertAmplicons, collapseInserts]
      have htake : (arm ++ body).take arm.length = arm := by
        rw [List.take_append_of_le_length (Nat.le_refl _),
          List.take_of_length_le (Nat.le_refl _)]
      have hdrop : (arm ++ body).drop arm.length = body := by
        simp
      have hjoin : collapsePair acc (arm ++ body) (acc.drop (acc.length - ov)) =
          some (acc ++ body) := by
        rw [htailEq]
        have hc := collapsePair_eq_some acc (arm ++ body) arm harmNe
          (by omega) (by simp [harmLen]) (by rw [harmLen]; exact htailEq) htake
        rw [hc, hdrop]
      rw [hjoin]
      dsimp only
      have hnextTail : (acc ++ body).drop ((acc ++ body).length - ov) =
          body.drop (body.length - ov) := by
        have hsub : (acc ++ body).length - ov = acc.length + (body.length - ov) := by
          simp; omega
        rw [hsub, List.drop_append]
      have hnextAccLen : ov ≤ (acc ++ body).length := by simp; omega
      have hrestLen : ∀ b ∈ nextBody :: more, ov ≤ b.length := fun b hb =>
        hallLen b (List.mem_cons_of_mem _ hb)
      have hrec := ih (acc ++ body) body (by simp) hbodyLen hnextAccLen hnextTail hrestLen
      rw [hrec]
      simp [List.append_assoc]

/-- **Multi-Insert In-Fusion / Gibson Exact Assembly Theorem** (for ANY number of inserts `k ≥ 1`):
    Walking all `k` single-side homology junctions and closing the terminal repeat on `V.take ov`
    reconstructs EXACTLY `V ++ inserts.flatten`, with every overlap collapsing cleanly! -/
theorem infusion_multi_insert_exact_collapse
    (V : Strand) (inserts : List Strand) (ov : Nat)
    (hne : inserts ≠ []) (hovPos : 0 < ov) (hVlen : ov ≤ V.length)
    (hallLen : ∀ b ∈ inserts, ov ≤ b.length) :
    let vStart := V.take ov
    let amps := buildMultiInsertAmplicons vStart ov V inserts
    collapseInserts V ov amps = some (V ++ inserts.flatten ++ vStart) ∧
    collapseTerminalRepeat (V ++ inserts.flatten ++ vStart) ov = some (V ++ inserts.flatten) := by
  intro vStart amps
  have h1 : collapseInserts V ov amps = some (V ++ inserts.flatten ++ vStart) :=
    collapseInserts_exact vStart ov hovPos V V inserts hne hVlen hVlen rfl hallLen
  have hvStartLen : vStart.length = ov := by simp [vStart, List.length_take]; omega
  have h2 : collapseTerminalRepeat (V ++ inserts.flatten ++ vStart) ov = some (V ++ inserts.flatten) := by
    unfold collapseTerminalRepeat
    have hovNe : (ov == 0) = false := by simp [Nat.ne_of_gt hovPos]
    have htotLen : (V ++ inserts.flatten ++ vStart).length =
        (V ++ inserts.flatten).length + ov := by
      simp [hvStartLen, Nat.add_assoc]
    have hgt : ¬ (V ++ inserts.flatten ++ vStart).length ≤ ov := by
      have : ov ≤ (V ++ inserts.flatten).length := by simp; omega
      omega
    have hsub : (V ++ inserts.flatten ++ vStart).length - ov = (V ++ inserts.flatten).length := by
      omega
    have htakeOv : (V ++ inserts.flatten ++ vStart).take ov = vStart := by
      simp only [List.append_assoc]
      rw [List.take_append_of_le_length hVlen]
    have hdropEnd : (V ++ inserts.flatten ++ vStart).drop (V ++ inserts.flatten).length = vStart := by
      rw [List.drop_append_of_le_length (Nat.le_refl _)]
      simp
    have htakeFull : (V ++ inserts.flatten ++ vStart).take (V ++ inserts.flatten).length =
        V ++ inserts.flatten := by
      rw [List.take_append_of_le_length (Nat.le_refl _),
        List.take_of_length_le (Nat.le_refl _)]
    simp only [hovNe, Bool.false_or, decide_eq_true_eq, hgt, ↓reduceIte, hsub,
      htakeOv, hdropEnd, beq_self_eq_true, htakeFull]
  exact ⟨h1, h2⟩

/-- **PRD T30 (Inverted Insert Length Trap)**:
    An inverted non-palindromic insert produces a construct of the EXACT SAME length as the
    intended forward construct, yet strictly distinct bases — proving why length-only screening
    is unsound and Gate 3 must verify base-for-base identity. -/
theorem inverted_insert_same_length_distinct_bases
    (V I : Strand) (hnonpal : I ≠ Strand.revcomp I) :
    (V ++ I).length = (V ++ Strand.revcomp I).length ∧
    V ++ I ≠ V ++ Strand.revcomp I := by
  refine ⟨by simp [Strand.revcomp_length], ?_⟩
  intro heq
  exact hnonpal (List.append_cancel_left heq)

-- ---------------------------------------------------------------------------
-- Part 2: Universal Assembly Graph Theory (Unique Cycle & No Short Subcycle)
-- Applies to Golden Gate, In-Fusion, Gibson, CPEC, LCR, and USER Cloning
-- ---------------------------------------------------------------------------

/-- A directed DNA part edge in an assembly graph, labelled by its left and right junction ends
    (4-bp overhangs for Golden Gate, homology arms for In-Fusion/Gibson/USER). -/
structure PartEdge where
  leftEnd : Strand
  rightEnd : Strand
  deriving DecidableEq, Repr, BEq

/-- Ring specification for an `n`-part circular assembly (`n ≥ 1`):
    * Adjacent ring edges match (`parts[i].rightEnd = parts[(i + 1) % n].leftEnd`).
    * All `leftEnd`s are pairwise distinct (no duplicate overhangs/homologies).
    * No end is palindromic and no end collides with any reverse complement (blocks inversion). -/
structure UniqueRingGraph (n : Nat) (parts : Fin n → PartEdge) : Prop where
  nPos : 0 < n
  ringMatch : ∀ i : Fin n,
    (parts i).rightEnd = (parts ⟨(i.val + 1) % n, Nat.mod_lt _ nPos⟩).leftEnd
  distinctLeft : ∀ i j : Fin n, (parts i).leftEnd = (parts j).leftEnd → i = j
  noReverseCollision : ∀ i j : Fin n, (parts i).leftEnd ≠ Strand.revcomp (parts j).leftEnd

/-- Deterministic successor lemma: in a `UniqueRingGraph`, every part `i` has ONE AND ONLY ONE
    valid successor `j` satisfying `(parts i).rightEnd = (parts j).leftEnd`, namely `(i + 1) % n`. -/
theorem unique_ring_successor {n : Nat} {parts : Fin n → PartEdge}
    (hg : UniqueRingGraph n parts) (i j : Fin n)
    (hstep : (parts i).rightEnd = (parts j).leftEnd) :
    j.val = (i.val + 1) % n := by
  have h1 : (parts ⟨(i.val + 1) % n, Nat.mod_lt _ hg.nPos⟩).leftEnd = (parts j).leftEnd := by
    rw [← hg.ringMatch i, hstep]
  have heq := hg.distinctLeft ⟨(i.val + 1) % n, Nat.mod_lt _ hg.nPos⟩ j h1
  exact (congrArg Fin.val heq).symm

/-- A valid directed assembly walk `w : Nat → Fin n` follows matching junctions at every step. -/
def IsValidWalk {n : Nat} (parts : Fin n → PartEdge) (w : Nat → Fin n) : Prop :=
  ∀ t : Nat, (parts (w t)).rightEnd = (parts (w (t + 1))).leftEnd

/-- **Universal Forced-Walk Theorem**:
    In ANY `UniqueRingGraph`, every valid assembly walk starting at backbone `w 0 = 0`
    is uniquely forced at every step `t` to visit `(w t).val = t % n`! -/
theorem walk_forced_mod {n : Nat} {parts : Fin n → PartEdge}
    (hg : UniqueRingGraph n parts) (w : Nat → Fin n)
    (hstart : (w 0).val = 0) (hvalid : IsValidWalk parts w) :
    ∀ t : Nat, (w t).val = t % n := by
  intro t
  induction t with
  | zero =>
    rw [hstart, Nat.zero_mod]
  | succ t ih =>
    have hstep := unique_ring_successor hg (w t) (w (t + 1)) (hvalid t)
    rw [hstep, ih, Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]

/-- **Corollary 1 (Unique Hamiltonian Cycle)**:
    Two valid assembly walks starting at the backbone `0` MUST visit the exact same sequence
    of parts at every single position (zero alternative permutations or misassemblies). -/
theorem unique_hamiltonian_order {n : Nat} {parts : Fin n → PartEdge}
    (hg : UniqueRingGraph n parts) (w1 w2 : Nat → Fin n)
    (h10 : (w1 0).val = 0) (h20 : (w2 0).val = 0)
    (hv1 : IsValidWalk parts w1) (hv2 : IsValidWalk parts w2) :
    ∀ t : Nat, w1 t = w2 t := by
  intro t
  apply Fin.ext
  rw [walk_forced_mod hg w1 h10 hv1 t, walk_forced_mod hg w2 h20 hv2 t]

/-- **Corollary 2 (Zero Short Subcycles — Deep Axiom 2)**:
    No valid assembly walk starting at the backbone `0` can close back onto `0` at any intermediate
    step `0 < k < n` (mathematically eliminating faster-growing mini-plasmids that skip fragments!),
    and it closes back onto `0` at step `n`. -/
theorem no_short_subcycle {n : Nat} {parts : Fin n → PartEdge}
    (hg : UniqueRingGraph n parts) (w : Nat → Fin n)
    (hstart : (w 0).val = 0) (hvalid : IsValidWalk parts w) :
    (∀ k : Nat, 0 < k → k < n → (w k).val ≠ 0) ∧ (w n).val = 0 := by
  refine ⟨?_, ?_⟩
  · intro k hkPos hkLt
    rw [walk_forced_mod hg w hstart hvalid k, Nat.mod_eq_of_lt hkLt]
    omega
  · rw [walk_forced_mod hg w hstart hvalid n, Nat.mod_self]

/-- **Corollary 3 (Zero Palindromic Overhangs)**:
    `noReverseCollision` automatically implies no junction end in the ring is palindromic. -/
theorem no_palindrome_in_ring {n : Nat} {parts : Fin n → PartEdge}
    (hg : UniqueRingGraph n parts) (i : Fin n) :
    (parts i).leftEnd ≠ Strand.revcomp (parts i).leftEnd :=
  hg.noReverseCollision i i

-- ---------------------------------------------------------------------------
-- Concrete Verified End-to-End Examples
-- ---------------------------------------------------------------------------

/-- Verified 2-insert In-Fusion assembly: `V (8 bp) + I1 (6 bp) + I2 (6 bp) → 20 bp` circle,
    with 4-bp homology arms collapsing cleanly and adding 0 spurious length. -/
theorem example_two_insert_infusion :
    let V  : Strand := [.A, .T, .G, .C, .C, .G, .A, .T]
    let I1 : Strand := [.G, .G, .T, .A, .C, .C]
    let I2 : Strand := [.T, .T, .A, .A, .G, .C]
    let vStart := V.take 4
    let amps := buildMultiInsertAmplicons vStart 4 V [I1, I2]
    collapseInserts V 4 amps = some (V ++ I1 ++ I2 ++ vStart) ∧
    collapseTerminalRepeat (V ++ I1 ++ I2 ++ vStart) 4 = some (V ++ I1 ++ I2) := by
  decide

/-- Verified 3-part BsaI Golden Gate assembly (`Vector + Promoter + GFP` with MoClo overhangs
    `GGAG → AATG → GCTT → GGAG`) satisfies `UniqueRingGraph` AND Domestication (0 BsaI sites). -/
theorem example_three_part_golden_gate_unique_and_domesticated :
    let ggag : Strand := [.G, .G, .A, .G]
    let aatg : Strand := [.A, .A, .T, .G]
    let gctt : Strand := [.G, .C, .T, .T]
    let parts : Fin 3 → PartEdge := fun i =>
      match i.val with
      | 0 => ⟨gctt, ggag⟩ -- Vector backbone
      | 1 => ⟨ggag, aatg⟩ -- Promoter
      | _ => ⟨aatg, gctt⟩ -- GFP
    let finalPlasmid : Strand := gctt ++ [.A, .A, .A] ++ ggag ++ [.C, .C, .C] ++ aatg ++ [.T, .T, .T]
    UniqueRingGraph 3 parts ∧ countCircularSites finalPlasmid Enzyme.bsaI = 0 := by
  refine ⟨⟨by omega, by decide, by decide, by decide⟩, by decide⟩

-- ---------------------------------------------------------------------------
-- Part 3: Temperature-Aware Overlap Assembly Kit Gate (37°C vs 50°C)
-- ---------------------------------------------------------------------------

/-- Seamless homology-based assembly kit specification.
    * `ElpisOverlapCloner37C`: ELPIS-BIOTECH Overlap Cloner (37 °C reaction, ≥ 15 bp overlap, ≤ 6 fragments).
    * `InFusion50C`: Takara In-Fusion (50 °C reaction, ≥ 15 bp overlap, ≤ 6 fragments).
    * `GibsonHiFi50C`: NEBuilder HiFi / Gibson Assembly (50 °C reaction, ≥ 15 bp overlap, ≤ 6 fragments). -/
inductive OverlapAssemblyKit where
  | ElpisOverlapCloner37C
  | InFusion50C
  | GibsonHiFi50C
  deriving DecidableEq, Repr

/-- Reaction incubation temperature in `0.1 °C` (370 = 37.0 °C, 500 = 50.0 °C). -/
def kitReactionTemp10 : OverlapAssemblyKit → Int
  | OverlapAssemblyKit.ElpisOverlapCloner37C => 370
  | OverlapAssemblyKit.InFusion50C => 500
  | OverlapAssemblyKit.GibsonHiFi50C => 500

/-- Maximum safe slippage/hairpin Tm in `0.1 °C` allowed at an exposed single-stranded end:
    must remain at least `5.0 °C` below the kit's reaction temperature (`32.0 °C` for 37 °C kits,
    `45.0 °C` for 50 °C kits) so unintended secondary structures / repeat slippages stay melted. -/
def kitMaxSafeSlippageTm10 (kit : OverlapAssemblyKit) : Int :=
  kitReactionTemp10 kit - 50

/-- Overlap assembly kit parameter gate (fragment count, overlap length, and temperature-aware
    exposed-end slippage/hairpin safety). -/
def overlapKitSafe (kit : OverlapAssemblyKit) (fragmentCount overlapBp : Nat)
    (worstSlippageOrHairpinTm10 : Int) : Bool :=
  decide (1 ≤ fragmentCount ∧ fragmentCount ≤ 6 ∧
          15 ≤ overlapBp ∧
          worstSlippageOrHairpinTm10 ≤ kitMaxSafeSlippageTm10 kit)

/-- **37 °C vs 50 °C Differential Slippage Theorem**:
    A 39.1 °C repeat slippage (`391`, such as `GGTGGCGGA` 9-bp repeat in `(GGGGS)x3`) is melted at
    50 °C (passes `GibsonHiFi50C` / `InFusion50C`) yet remains annealed and **fails** at 37 °C
    (`ElpisOverlapCloner37C`), proving why kit incubation temperature MUST enter the formal gate! -/
theorem elpis_37c_catches_slippage_missed_at_50c :
    overlapKitSafe OverlapAssemblyKit.GibsonHiFi50C 1 15 391 = true ∧
    overlapKitSafe OverlapAssemblyKit.ElpisOverlapCloner37C 1 15 391 = false ∧
    overlapKitSafe OverlapAssemblyKit.ElpisOverlapCloner37C 1 15 134 = true := by
  decide

end CloningSpec
