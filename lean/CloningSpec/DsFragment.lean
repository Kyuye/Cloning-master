import CloningSpec.Base
import CloningSpec.Topology

/-!
# Layer 1B: Double-Stranded DNA Fragments, Chemical Ends, Methylation & Ligation Soundness

Formalizes:
* Double-stranded fragment representation (`DsFragment`) with unified 5'→3' overhang conventions.
* Chemical end state (`EndState`: `Blunt | Overhang5 | Overhang3`, `has5P`, `has3OH`).
* Enzymatic end modifications (`PNK`, `CIP`, `BluntFillTrim`, `Add3A`, `ExoChew3to5`, `ExoChew5to3`).
* Methylation origin tracking (`MethylSource`) to block false DpnI clearance on PCR/synthetic/$dam^-$ DNA.
* Biochemically exact ligation compatibility (`FullSeal` vs `NickTolerant`) and base conservation laws.
-/

namespace CloningSpec

/-- Geometry of a dsDNA terminus.
    Unified 5'→3' overhang convention:
    * `Overhang5 seq`: protruding 5' single strand read 5'→3' (`seq`).
      (For a left end: top strand 5' protrusion; for a right end: bottom strand 5' protrusion.)
    * `Overhang3 seq`: protruding 3' single strand read 5'→3' (`seq`).
      (For a left end: bottom strand 3' protrusion; for a right end: top strand 3' protrusion.)
    Under this convention, two sticky ends pair iff they have the same polarity and
    `seq1 = revcomp seq2`. -/
inductive EndKind where
  | Blunt
  | Overhang5 (seq : Strand)
  | Overhang3 (seq : Strand)
  deriving DecidableEq, Repr, BEq, Inhabited

/-- Chemical and geometric state of one terminus of a dsDNA fragment. -/
structure EndState where
  kind : EndKind
  has5P : Bool
  has3OH : Bool
  deriving DecidableEq, Repr, BEq

/-- Enzymatic modifications acting on a dsDNA terminus. -/
inductive EndModOp where
  | PNK           -- T4 Polynucleotide Kinase: adds 5'-phosphate
  | CIP           -- Phosphatase (CIP / rSAP): strips 5'-phosphate
  | BluntFillTrim -- Klenow / T4 DNA pol: fills 5'-overhang or trims 3'-overhang to Blunt
  | Add3A         -- Taq non-templated 3'-A addition on Blunt ends
  | ExoChew3to5   -- In-Fusion / SLIC 3'→5' exonuclease: trims 3'-overhang, preserves 5'-overhang
  | ExoChew5to3   -- Gibson / T5 5'→3' exonuclease: trims 5'-overhang, preserves 3'-overhang
  deriving DecidableEq, Repr, BEq

/-- Methylation provenance of a template DNA molecule (Counterexample 6). -/
inductive MethylSource where
  | DamPlusHost         -- Grown in dam+ E. coli (GATC is m6A-methylated → DpnI cleaves)
  | DamMinusHost        -- Grown in dam- host (e.g. JM110 → DpnI does NOT cleave)
  | InVitroUnmethylated -- PCR amplicon or synthetic DNA (→ DpnI does NOT cleave)
  | UnknownMethyl       -- Provenance unknown (→ DpnI clearance is NotAssessable)
  deriving DecidableEq, Repr, BEq

/-- Ligation seal requirement:
    * `FullSeal`: both top and bottom phosphodiester bonds must form.
    * `NickTolerant`: at least one strand seals (nicked duplex still transforms in E. coli). -/
inductive LigateMode where
  | FullSeal
  | NickTolerant
  deriving DecidableEq, Repr, BEq

namespace EndKind

/-- Length of the protruding overhang (0 for Blunt). -/
def overhangLen : EndKind → Nat
  | Blunt => 0
  | Overhang5 s => s.length
  | Overhang3 s => s.length

/-- Geometric & Watson-Crick base-pairing compatibility of two termini.
    Requires definite bases and exact reverse-complement overhang match of identical polarity. -/
def compat : EndKind → EndKind → Bool
  | Blunt, Blunt => true
  | Overhang5 s1, Overhang5 s2 =>
      !s1.isEmpty && Strand.isDefinite s1 && Strand.isDefinite s2 && (s1 == Strand.revcomp s2)
  | Overhang3 s1, Overhang3 s2 =>
      !s1.isEmpty && Strand.isDefinite s1 && Strand.isDefinite s2 && (s1 == Strand.revcomp s2)
  | _, _ => false

theorem compat_symm (k1 k2 : EndKind) : compat k1 k2 = compat k2 k1 := by
  cases k1 with
  | Blunt =>
    cases k2 <;> rfl
  | Overhang5 s1 =>
    cases k2 with
    | Overhang5 s2 =>
      simp only [compat]
      by_cases h : s1 = Strand.revcomp s2
      · subst h
        have hlen : (Strand.revcomp s2).isEmpty = s2.isEmpty := by
          cases s2 <;> simp [Strand.revcomp]
        simp [hlen, Strand.revcomp_preserves_definite, Bool.and_comm, Bool.and_left_comm]
      · have h2 : s2 ≠ Strand.revcomp s1 := fun heq => h (by rw [heq, Strand.revcomp_involutive])
        simp [beq_eq_false_iff_ne.mpr h, beq_eq_false_iff_ne.mpr h2]
    | _ => rfl
  | Overhang3 s1 =>
    cases k2 with
    | Overhang3 s2 =>
      simp only [compat]
      by_cases h : s1 = Strand.revcomp s2
      · subst h
        have hlen : (Strand.revcomp s2).isEmpty = s2.isEmpty := by
          cases s2 <;> simp [Strand.revcomp]
        simp [hlen, Strand.revcomp_preserves_definite, Bool.and_comm, Bool.and_left_comm]
      · have h2 : s2 ≠ Strand.revcomp s1 := fun heq => h (by rw [heq, Strand.revcomp_involutive])
        simp [beq_eq_false_iff_ne.mpr h, beq_eq_false_iff_ne.mpr h2]
    | _ => rfl

/-- Polarity mismatch is strictly impossible: a 5' overhang NEVER pairs with a 3' overhang. -/
theorem overhang5_never_compat_overhang3 (s1 s2 : Strand) :
    compat (Overhang5 s1) (Overhang3 s2) = false := rfl

/-- Sticky ends NEVER pair with blunt ends. -/
theorem overhang_never_compat_blunt (s : Strand) :
    compat (Overhang5 s) Blunt = false ∧ compat (Overhang3 s) Blunt = false :=
  ⟨rfl, rfl⟩

end EndKind

namespace EndState

/-- Apply an enzymatic end-modification operation to a terminus. -/
def modify (e : EndState) : EndModOp → EndState
  | EndModOp.PNK => { e with has5P := true }
  | EndModOp.CIP => { e with has5P := false }
  | EndModOp.BluntFillTrim => { e with kind := EndKind.Blunt }
  | EndModOp.Add3A =>
      match e.kind with
      | EndKind.Blunt => { e with kind := EndKind.Overhang3 [Iupac.A] }
      | _ => e
  | EndModOp.ExoChew3to5 =>
      -- In-Fusion: 3'→5' exonuclease chews away any 3'-overhang; 5'-overhang survives.
      match e.kind with
      | EndKind.Overhang3 _ => { e with kind := EndKind.Blunt }
      | _ => e
  | EndModOp.ExoChew5to3 =>
      -- Gibson: 5'→3' T5 exonuclease chews away any 5'-overhang; 3'-overhang survives.
      match e.kind with
      | EndKind.Overhang5 _ => { e with kind := EndKind.Blunt }
      | _ => e

/-- Biochemically exact ligation compatibility between left fragment's right end (`e1`)
    and right fragment's left end (`e2`):
    * Top phosphodiester bond requires `e1.has3OH ∧ e2.has5P`.
    * Bottom phosphodiester bond requires `e2.has3OH ∧ e1.has5P`. -/
def ligateCompat (mode : LigateMode) (e1 e2 : EndState) : Bool :=
  let geom := EndKind.compat e1.kind e2.kind
  let topBond := e1.has3OH && e2.has5P
  let botBond := e2.has3OH && e1.has5P
  match mode with
  | LigateMode.FullSeal => geom && topBond && botBond
  | LigateMode.NickTolerant => geom && (topBond || botBond)

theorem ligateCompat_symm (mode : LigateMode) (e1 e2 : EndState) :
    ligateCompat mode e1 e2 = ligateCompat mode e2 e1 := by
  unfold ligateCompat
  rw [EndKind.compat_symm]
  cases mode <;> cases (EndKind.compat e2.kind e1.kind) <;>
    cases e1.has3OH <;> cases e2.has5P <;> cases e2.has3OH <;> cases e1.has5P <;> rfl

/-- Blunting is idempotent. -/
theorem blunt_idempotent (e : EndState) :
    (e.modify EndModOp.BluntFillTrim).modify EndModOp.BluntFillTrim =
      e.modify EndModOp.BluntFillTrim := rfl

/-- In-Fusion 3'→5' exonuclease trims 3'-overhangs (preventing 4 bp deletion bugs)
    while preserving 5'-overhangs. -/
theorem exo3to5_trims_3oh_preserves_5oh (s : Strand) (p oh : Bool) :
    (EndState.mk (EndKind.Overhang3 s) p oh).modify EndModOp.ExoChew3to5 =
      EndState.mk EndKind.Blunt p oh ∧
    (EndState.mk (EndKind.Overhang5 s) p oh).modify EndModOp.ExoChew3to5 =
      EndState.mk (EndKind.Overhang5 s) p oh :=
  ⟨rfl, rfl⟩

/-- Gibson 5'→3' T5 exonuclease trims 5'-overhangs while preserving 3'-overhangs. -/
theorem exo5to3_trims_5oh_preserves_3oh (s : Strand) (p oh : Bool) :
    (EndState.mk (EndKind.Overhang5 s) p oh).modify EndModOp.ExoChew5to3 =
      EndState.mk EndKind.Blunt p oh ∧
    (EndState.mk (EndKind.Overhang3 s) p oh).modify EndModOp.ExoChew5to3 =
      EndState.mk (EndKind.Overhang3 s) p oh :=
  ⟨rfl, rfl⟩

/-- CIP dephosphorylation completely blocks self-ligation under BOTH `FullSeal` and `NickTolerant`. -/
theorem cip_blocks_self_ligation (mode : LigateMode) (e : EndState) :
    let d := e.modify EndModOp.CIP
    ligateCompat mode d d = false := by
  cases mode <;> simp [modify, ligateCompat]

/-- A dephosphorylated vector and an unphosphorylated PCR amplicon can NEVER ligate. -/
theorem cip_and_unphos_cannot_ligate (mode : LigateMode) (vec pcr : EndState)
    (hpcr : pcr.has5P = false) :
    ligateCompat mode (vec.modify EndModOp.CIP) pcr = false := by
  cases mode <;> simp [modify, ligateCompat, hpcr]

/-- A dephosphorylated vector + phosphorylated insert CAN ligate in `NickTolerant` mode
    (when ends are compatible and 3'-OH is present), while `FullSeal` detects the remaining nick. -/
theorem cip_vector_with_phos_insert_nick_tolerant (k1 k2 : EndKind)
    (hgeom : EndKind.compat k1 k2 = true) :
    let vec := (EndState.mk k1 true true).modify EndModOp.CIP
    let ins := EndState.mk k2 true true
    ligateCompat LigateMode.NickTolerant vec ins = true ∧
    ligateCompat LigateMode.FullSeal vec ins = false := by
  simp [modify, ligateCompat, hgeom]

end EndState

/-- Double-stranded linear DNA fragment:
    * `core`: the double-stranded interior (top strand 5'→3').
    * `left`: chemical & overhang state at the left terminus.
    * `right`: chemical & overhang state at the right terminus. -/
structure DsFragment where
  core : Strand
  left : EndState
  right : EndState
  methyl : MethylSource := MethylSource.InVitroUnmethylated
  deriving DecidableEq, Repr, BEq

namespace DsFragment

/-- Total nucleotide count on the top (5'→3') strand:
    left 5'-overhang + dsDNA core + right 3'-overhang. -/
def topLen (f : DsFragment) : Nat :=
  let l := match f.left.kind with | EndKind.Overhang5 s => s.length | _ => 0
  let r := match f.right.kind with | EndKind.Overhang3 s => s.length | _ => 0
  l + f.core.length + r

/-- Total nucleotide count on the bottom (5'→3') strand:
    left 3'-overhang + dsDNA core + right 5'-overhang. -/
def botLen (f : DsFragment) : Nat :=
  let l := match f.left.kind with | EndKind.Overhang3 s => s.length | _ => 0
  let r := match f.right.kind with | EndKind.Overhang5 s => s.length | _ => 0
  l + f.core.length + r

/-- Linear ligation of `f1` (left) and `f2` (right) when `f1.right` and `f2.left` are compatible.
    The paired complementary overhangs become double-stranded core bases in the product. -/
def ligate (mode : LigateMode) (f1 f2 : DsFragment) : Option DsFragment :=
  if EndState.ligateCompat mode f1.right f2.left then
    let junctionCore : Strand :=
      match f1.right.kind, f2.left.kind with
      | EndKind.Blunt, EndKind.Blunt => []
      | EndKind.Overhang5 _, EndKind.Overhang5 sTop => sTop
      | EndKind.Overhang3 sTop, EndKind.Overhang3 _ => sTop
      | _, _ => []
    some {
      core := f1.core ++ junctionCore ++ f2.core
      left := f1.left
      right := f2.right
      methyl := MethylSource.InVitroUnmethylated
    }
  else
    none

/-- Base conservation law for dsDNA ligation:
    Ligating two fragments strictly conserves BOTH top-strand and bottom-strand base counts
    (no base is ever lost or duplicated at sticky-end or blunt junctions). -/
theorem ligate_conserves_bases (mode : LigateMode) (f1 f2 prod : DsFragment)
    (h : ligate mode f1 f2 = some prod) :
    prod.topLen = f1.topLen + f2.topLen ∧
    prod.botLen = f1.botLen + f2.botLen := by
  unfold ligate at h
  split at h
  · rename_i hcompat
    injection h with hprod
    subst hprod
    unfold EndState.ligateCompat at hcompat
    have hgeom : EndKind.compat f1.right.kind f2.left.kind = true := by
      cases mode <;> simp_all
    cases hk1 : f1.right.kind with
    | Blunt =>
      cases hk2 : f2.left.kind with
      | Blunt =>
        simp [topLen, botLen, hk1, hk2]
        omega
      | Overhang5 s2 => rw [hk1, hk2] at hgeom; simp [EndKind.compat] at hgeom
      | Overhang3 s2 => rw [hk1, hk2] at hgeom; simp [EndKind.compat] at hgeom
    | Overhang5 s1 =>
      cases hk2 : f2.left.kind with
      | Overhang5 s2 =>
        rw [hk1, hk2] at hgeom
        simp only [EndKind.compat, Bool.and_eq_true] at hgeom
        have hlen : s1.length = s2.length := by
          rw [eq_of_beq hgeom.2, Strand.revcomp_length]
        simp [topLen, botLen, hk1, hk2]
        omega
      | Blunt => rw [hk1, hk2] at hgeom; simp [EndKind.compat] at hgeom
      | Overhang3 s2 => rw [hk1, hk2] at hgeom; simp [EndKind.compat] at hgeom
    | Overhang3 s1 =>
      cases hk2 : f2.left.kind with
      | Overhang3 s2 =>
        rw [hk1, hk2] at hgeom
        simp only [EndKind.compat, Bool.and_eq_true] at hgeom
        have hlen : s1.length = s2.length := by
          rw [eq_of_beq hgeom.2, Strand.revcomp_length]
        simp [topLen, botLen, hk1, hk2]
        omega
      | Blunt => rw [hk1, hk2] at hgeom; simp [EndKind.compat] at hgeom
      | Overhang5 s2 => rw [hk1, hk2] at hgeom; simp [EndKind.compat] at hgeom
  · contradiction

end DsFragment

/-- Exact subsequence check on a strand (used for GATC Dam-methylation motif check). -/
def containsExactSubseq (haystack needle : Strand) : Bool :=
  if needle.isEmpty then true
  else if needle.length > haystack.length then false
  else (List.range (haystack.length - needle.length + 1)).any (fun i =>
    (haystack.drop i).take needle.length == needle)

/-- Dam methylation recognition sequence (`GATC`), required for DpnI digestion. -/
def damMotif : Strand := [.G, .A, .T, .C]

/-- Counterexample 6 guard: DpnI template removal is valid ONLY when the parental template
    was purified from a `DamPlusHost` AND contains at least one `GATC` motif. -/
def dpnIEligible (m : MethylSource) (s : Strand) : Bool :=
  match m with
  | MethylSource.DamPlusHost => containsExactSubseq s damMotif
  | MethylSource.DamMinusHost => false
  | MethylSource.InVitroUnmethylated => false
  | MethylSource.UnknownMethyl => false

/-- Even if a sequence contains `GATC`, DpnI CANNOT clear PCR, synthetic, `dam-`, or unknown DNA. -/
theorem dpnI_blocked_without_dam_plus (s : Strand) :
    dpnIEligible MethylSource.InVitroUnmethylated s = false ∧
    dpnIEligible MethylSource.DamMinusHost s = false ∧
    dpnIEligible MethylSource.UnknownMethyl s = false :=
  ⟨rfl, rfl, rfl⟩

/-- Concrete directional T4 double-digest verification (EcoRI `AATT` + BamHI `GATC`):
    Vector self-ligation is impossible, insert inversion is impossible,
    while the forward EcoRI-EcoRI and BamHI-BamHI junctions seal cleanly. -/
theorem example_ecori_bamhi_directional_t4 :
    let ecoEnd := EndState.mk (EndKind.Overhang5 [.A, .A, .T, .T]) true true
    let bamEnd := EndState.mk (EndKind.Overhang5 [.G, .A, .T, .C]) true true
    EndState.ligateCompat LigateMode.FullSeal ecoEnd ecoEnd = true ∧
    EndState.ligateCompat LigateMode.FullSeal bamEnd bamEnd = true ∧
    EndState.ligateCompat LigateMode.FullSeal ecoEnd bamEnd = false ∧
    EndState.ligateCompat LigateMode.FullSeal bamEnd ecoEnd = false := by
  decide

end CloningSpec
