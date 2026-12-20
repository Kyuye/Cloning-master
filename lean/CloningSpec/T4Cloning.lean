import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Digestion

/-!
# Layer 4B: T4 DNA Ligase Cloning Formal Specification & Uniqueness Theorem

Formalizes:
* T4 double-digest primer structure (`cap5 ++ site ++ frameSpacer ++ core`).
* Protective 5' cap length invariant (`|cap5| ≥ enzyme.minFlank`), internal site exclusion,
  sequential double-digest MCS clearance (`|cut2 - cut1| ≥ max(minFlank1, minFlank2)`),
  and Dam/Dcm methylation non-interference.
* Fragment orientation flip (`DsFragment.flip`, representing 180° inverted insertion).
* **T4 Directional Double-Digest Uniqueness Theorem**:
  When `E1` and `E2` generate mutually incompatible ends, empty-vector self-ligation is
  impossible, insert self-ligation is impossible, inverted insertion is impossible, and
  forward insertion uniquely produces the exact target plasmid with strict base conservation.
-/

namespace CloningSpec

/-- 180° physical inversion (flipping a linear dsDNA fragment upside-down so it inserts backwards).
    Swaps left and right termini and reverse-complements the double-stranded core. -/
def DsFragment.flip (f : DsFragment) : DsFragment :=
  { core := Strand.revcomp f.core
    left := f.right
    right := f.left
    methyl := f.methyl }

@[simp]
theorem DsFragment.flip_involutive (f : DsFragment) : f.flip.flip = f := by
  cases f
  simp [DsFragment.flip, Strand.revcomp_involutive]

theorem DsFragment.flip_swaps_strand_lens (f : DsFragment) :
    f.flip.topLen = f.botLen ∧ f.flip.botLen = f.topLen := by
  cases f with
  | mk core left right methyl =>
    simp [DsFragment.flip, DsFragment.topLen, DsFragment.botLen, Strand.revcomp_length]
    omega

/-- T4 restriction-cloning primer anatomy:
    `5' - [cap5 (protective bases)] - [enzyme.site] - [frameSpacer] - [core3] - 3'`. -/
structure T4Primer where
  cap5 : Strand
  enzyme : Enzyme
  frameSpacer : Strand
  core3 : Strand
  deriving DecidableEq, Repr, BEq

namespace T4Primer

def fullOligo (p : T4Primer) : Strand :=
  p.cap5 ++ p.enzyme.site ++ p.frameSpacer ++ p.core3

/-- Tier-1/2 protective 5' cap length invariant: cleavage close to linear PCR ends fails
    without at least `enzyme.minFlank` extra bases upstream of the recognition site. -/
def hasSufficientFlank (p : T4Primer) : Bool :=
  p.cap5.length ≥ p.enzyme.minFlank

/-- No accidental extra recognition site created in the engineered 5' tail (`cap5 ++ site ++ spacer`). -/
def hasSingleEngineeredSite (p : T4Primer) : Bool :=
  countLinearSites (p.cap5 ++ p.enzyme.site ++ p.frameSpacer) p.enzyme == 1

/-- Dam/Dcm methylation non-interference check on the engineered junction boundary. -/
def methylSafe (p : T4Primer) (host : MethylSource) : Bool :=
  let boundary := p.cap5 ++ p.enzyme.site ++ p.frameSpacer ++ p.core3.take 4
  let damOk := !(p.enzyme.damSensitive && host == MethylSource.DamPlusHost &&
    containsExactSubseq boundary damMotif)
  let dcmMotif1 : Strand := [.C, .C, .A, .G, .G]
  let dcmMotif2 : Strand := [.C, .C, .T, .G, .G]
  let dcmOk := !(p.enzyme.dcmSensitive && host == MethylSource.DamPlusHost &&
    (containsExactSubseq boundary dcmMotif1 || containsExactSubseq boundary dcmMotif2))
  damOk && dcmOk

end T4Primer

/-- Counterexample 4 guard: Sequential double-digest clearance on a vector MCS.
    If two cut sites are closer than `max(e1.minFlank, e2.minFlank)`, cleaving the first site
    strips the protective flanking bases needed by the second enzyme! -/
def doubleDigestSpacingOk (cutSpacing : Nat) (e1 e2 : Enzyme) : Bool :=
  cutSpacing ≥ max e1.minFlank e2.minFlank

/-- Complete structural validity predicate for directional T4 double-digest cloning. -/
structure T4DirectionalValid
    (mode : LigateMode) (backbone insert : DsFragment) : Prop where
  /-- Left insert junction (`backbone.right` ↔ `insert.left`) seals cleanly. -/
  leftCompat : EndState.ligateCompat mode backbone.right insert.left = true
  /-- Right insert junction (`insert.right` ↔ `backbone.left`) seals cleanly. -/
  rightCompat : EndState.ligateCompat mode insert.right backbone.left = true
  /-- Incompatible double-digest ends prevent empty-vector self-ligation. -/
  noVectorSelfLigate : EndState.ligateCompat mode backbone.right backbone.left = false
  /-- Incompatible double-digest ends prevent insert self-ligation. -/
  noInsertSelfLigate : EndState.ligateCompat mode insert.right insert.left = false
  /-- Incompatible ends prevent inverted (180° flipped) insertion at the left junction. -/
  noInvertedLeft : EndState.ligateCompat mode backbone.right insert.right = false
  /-- Incompatible ends prevent inverted (180° flipped) insertion at the right junction. -/
  noInvertedRight : EndState.ligateCompat mode insert.left backbone.left = false

/-- Circular two-fragment T4 ligation attempt: linearly join `f1` and `f2`, then circularize. -/
def ligateCircularPair (mode : LigateMode) (f1 f2 : DsFragment) : Option Strand :=
  match DsFragment.ligate mode f1 f2 with
  | none => none
  | some joined => circularize mode joined

/-- **T4 Directional Double-Digest Uniqueness Theorem**:
    Under `T4DirectionalValid mode backbone insert`:
    1. Empty-vector self-circularization is strictly impossible (`none`).
    2. Insert self-circularization is strictly impossible (`none`).
    3. Inverted (`insert.flip`) circular insertion is strictly impossible (`none`).
    4. Forward circular insertion ALWAYS succeeds and produces a unique circular plasmid `target`
       whose length strictly equals the total top-strand (and bottom-strand) bases of `backbone + insert`. -/
theorem t4_directional_unique_assembly
    (mode : LigateMode) (backbone insert : DsFragment)
    (hv : T4DirectionalValid mode backbone insert) :
    circularize mode backbone = none ∧
    circularize mode insert = none ∧
    ligateCircularPair mode backbone insert.flip = none ∧
    ∃ target : Strand,
      ligateCircularPair mode backbone insert = some target ∧
      target.length = backbone.topLen + insert.topLen := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · -- 1. Vector cannot self-ligate
    simp [circularize, hv.noVectorSelfLigate]
  · -- 2. Insert cannot self-ligate
    simp [circularize, hv.noInsertSelfLigate]
  · -- 3. Flipped (inverted) insert cannot ligate at the left junction
    simp [ligateCircularPair, DsFragment.ligate, DsFragment.flip, hv.noInvertedLeft]
  · -- 4. Forward ligation + circularization succeeds with exact base conservation
    let jCore : Strand :=
      match backbone.right.kind, insert.left.kind with
      | EndKind.Blunt, EndKind.Blunt => []
      | EndKind.Overhang5 _, EndKind.Overhang5 sTop => sTop
      | EndKind.Overhang3 sTop, EndKind.Overhang3 _ => sTop
      | _, _ => []
    let joined : DsFragment :=
      { core := backbone.core ++ jCore ++ insert.core
        left := backbone.left
        right := insert.right
        methyl := MethylSource.InVitroUnmethylated }
    have hjoined : DsFragment.ligate mode backbone insert = some joined := by
      unfold DsFragment.ligate
      simp only [hv.leftCompat, ↓reduceIte]; rfl
    have hjtop : joined.topLen = backbone.topLen + insert.topLen :=
      (DsFragment.ligate_conserves_bases mode backbone insert joined hjoined).1
    have hcircCompat : EndState.ligateCompat mode joined.right joined.left = true :=
      hv.rightCompat
    unfold ligateCircularPair
    rw [hjoined]
    unfold circularize
    simp only [hcircCompat, ↓reduceIte]
    refine ⟨_, rfl, ?_⟩
    -- Prove `target.length = joined.topLen = backbone.topLen + insert.topLen`
    rw [← hjtop]
    unfold EndState.ligateCompat at hcircCompat
    have hgeom : EndKind.compat joined.right.kind joined.left.kind = true := by
      cases mode <;> simp_all
    cases hkr : joined.right.kind with
    | Blunt =>
      cases hkl : joined.left.kind with
      | Blunt => simp [DsFragment.topLen, hkr, hkl]
      | Overhang5 _ => rw [hkr, hkl] at hgeom; simp [EndKind.compat] at hgeom
      | Overhang3 _ => rw [hkr, hkl] at hgeom; simp [EndKind.compat] at hgeom
    | Overhang5 s1 =>
      cases hkl : joined.left.kind with
      | Overhang5 s2 =>
        simp [DsFragment.topLen, hkr, hkl]
        omega
      | Blunt => rw [hkr, hkl] at hgeom; simp [EndKind.compat] at hgeom
      | Overhang3 _ => rw [hkr, hkl] at hgeom; simp [EndKind.compat] at hgeom
    | Overhang3 s1 =>
      cases hkl : joined.left.kind with
      | Overhang3 s2 =>
        simp [DsFragment.topLen, hkr, hkl]
      | Blunt => rw [hkr, hkl] at hgeom; simp [EndKind.compat] at hgeom
      | Overhang5 _ => rw [hkr, hkl] at hgeom; simp [EndKind.compat] at hgeom

/-- Concrete verified adversarial check (Counterexample 6 / Dam methylation):
    XbaI (`TCTAGA`) followed by `TC` creates `GATC`, which is Dam-methylated in `DamPlusHost`
    and flagged unsafe by `T4Primer.methylSafe`, whereas `TCTAGA` followed by `AA` is safe. -/
theorem example_xbai_dam_methylation_trap :
    let badPrimer : T4Primer :=
      { cap5 := [.G, .C, .G, .C]
        enzyme := Enzyme.xbaI
        frameSpacer := []
        core3 := [.T, .C, .A, .T, .G, .G] } -- TCTAGA + TC contains GATC!
    let goodPrimer : T4Primer :=
      { cap5 := [.G, .C, .G, .C]
        enzyme := Enzyme.xbaI
        frameSpacer := []
        core3 := [.A, .A, .A, .T, .G, .G] } -- TCTAGA + AA has no GATC
    badPrimer.methylSafe MethylSource.DamPlusHost = false ∧
    goodPrimer.methylSafe MethylSource.DamPlusHost = true ∧
    goodPrimer.hasSufficientFlank = true := by
  decide

end CloningSpec
