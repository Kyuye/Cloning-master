import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment

/-!
# Layer 4A: General Restriction Digestion (Type II & Type IIS Unified)

Formalizes:
* Unified `Enzyme` model covering Type II (5'-overhang, 3'-overhang, Blunt) and
  Type IIS external-cutting enzymes (BsaI, BsmBI, BbsI, SapI), plus protective flank
  requirements (`minFlank`), two-site requirement (`requiresTwoSites`), and Dam/Dcm
  methylation sensitivity.
* Single-cut circular digestion (`digestCircularSingle`) and circular self-ligation (`circularize`).
* Base conservation (`topLen = n ∧ botLen = n`), exact rotation invariance, and
  single-cut self-ligation reversibility (`RotEquiv`).
* Standard enzyme definitions (`ecoRI`, `bamHI`, `bglII`, `kpnI`, `bsaI`) and
  compatible-cohesive-end hybrid scar verification (`BamHI + BglII → GGATCT`).
-/

namespace CloningSpec

/-- Unified restriction endonuclease specification (Type II and Type IIS). -/
structure Enzyme where
  name : String
  /-- 5'→3' recognition pattern (supports IUPAC codes, e.g. `CCWGG`). -/
  site : Strand
  /-- 0-based cut offset on the top strand from recognition start. -/
  topCut : Nat
  /-- 0-based cut offset on the bottom strand from recognition start. -/
  botCut : Nat
  /-- Minimum protective flanking bases required for efficient cleavage near linear ends. -/
  minFlank : Nat
  /-- True for Type IIE/IIF enzymes requiring two recognition sites for efficient cleavage. -/
  requiresTwoSites : Bool := false
  /-- True if Dam methylation (`GATC`) blocks cleavage. -/
  damSensitive : Bool := false
  /-- True if Dcm methylation (`CCWGG`) blocks cleavage. -/
  dcmSensitive : Bool := false
  deriving DecidableEq, Repr, BEq

namespace Enzyme

/-- Overhang length produced by cleavage (`|botCut - topCut|`). -/
def overhangLen (e : Enzyme) : Nat :=
  if e.topCut ≤ e.botCut then e.botCut - e.topCut else e.topCut - e.botCut

/-- True iff this enzyme cuts downstream/upstream outside its recognition site (Type IIS). -/
def isTypeIIS (e : Enzyme) : Bool :=
  e.topCut > e.site.length || e.botCut > e.site.length

/-- Standard cloning enzymes. -/
def ecoRI : Enzyme :=
  { name := "EcoRI", site := [.G, .A, .A, .T, .T, .C], topCut := 1, botCut := 5, minFlank := 4 }

def bamHI : Enzyme :=
  { name := "BamHI", site := [.G, .G, .A, .T, .C, .C], topCut := 1, botCut := 5, minFlank := 4 }

def bglII : Enzyme :=
  { name := "BglII", site := [.A, .G, .A, .T, .C, .T], topCut := 1, botCut := 5, minFlank := 4 }

def kpnI : Enzyme :=
  { name := "KpnI", site := [.G, .G, .T, .A, .C, .C], topCut := 5, botCut := 1, minFlank := 4 }

def ecoRV : Enzyme :=
  { name := "EcoRV", site := [.G, .A, .T, .A, .T, .C], topCut := 3, botCut := 3, minFlank := 4 }

def xbaI : Enzyme :=
  { name := "XbaI", site := [.T, .C, .T, .A, .G, .A], topCut := 1, botCut := 5, minFlank := 4,
    damSensitive := true }

def bsaI : Enzyme :=
  { name := "BsaI", site := [.G, .G, .T, .C, .T, .C], topCut := 7, botCut := 11, minFlank := 4 }

end Enzyme

/-- Circular recognition-site search using asymmetric IUPAC pattern matching (`seq ⊆ pat`).
    Non-palindromic sites are checked on both strands; palindromic sites are counted once. -/
def siteMatchesAtCircular (s : Strand) (e : Enzyme) (pos : Nat) : Bool :=
  match Strand.circularSlice s pos e.site.length with
  | none => false
  | some w =>
      let fwd := Strand.matchesPattern w e.site
      let rev := !Strand.isPalindrome e.site && Strand.matchesPattern w (Strand.revcomp e.site)
      fwd || rev

/-- Count all occurrences of `e`'s recognition site around a circular plasmid. -/
def countCircularSites (s : Strand) (e : Enzyme) : Nat :=
  ((List.range s.length).filter (fun pos => siteMatchesAtCircular s e pos)).length

/-- Count all occurrences of `e`'s recognition site on a linear strand (both strands). -/
def countLinearSites (s : Strand) (e : Enzyme) : Nat :=
  if e.site.isEmpty || e.site.length > s.length then 0
  else
    let rc := Strand.revcomp e.site
    let pal := Strand.isPalindrome e.site
    ((List.range (s.length - e.site.length + 1)).filter (fun i =>
      let w := (s.drop i).take e.site.length
      Strand.matchesPattern w e.site || (!pal && Strand.matchesPattern w rc))).length

/-- Single-cut linearization of a circular plasmid `s` at site position `pos` with enzyme `e`.
    Handles 5'-overhangs, 3'-overhangs, Blunt ends, and external Type IIS cuts identically.
    Restriction endonuclease cleavage restores `has5P = true` and `has3OH = true` on both ends. -/
def digestCircularSingle (s : Strand) (pos : Nat) (e : Enzyme)
    (methyl : MethylSource := MethylSource.InVitroUnmethylated) : Option DsFragment :=
  let n := s.length
  let ohLen := e.overhangLen
  if n = 0 || ohLen ≥ n then
    none
  else if e.topCut = e.botCut then
    let r := Strand.rotate s (pos + e.topCut)
    let bluntEnd : EndState := ⟨EndKind.Blunt, true, true⟩
    some ⟨r, bluntEnd, bluntEnd, methyl⟩
  else if e.topCut < e.botCut then
    -- 5'-overhang: top cut at `pos + topCut`, bottom cut `ohLen` downstream.
    let r := Strand.rotate s (pos + e.topCut)
    let oh := r.take ohLen
    let core := r.drop ohLen
    let leftEnd : EndState := ⟨EndKind.Overhang5 oh, true, true⟩
    let rightEnd : EndState := ⟨EndKind.Overhang5 (Strand.revcomp oh), true, true⟩
    some ⟨core, leftEnd, rightEnd, methyl⟩
  else
    -- 3'-overhang: bottom cut at `pos + botCut`, top cut `ohLen` downstream.
    let r := Strand.rotate s (pos + e.botCut)
    let oh := r.take ohLen
    let core := r.drop ohLen
    let leftEnd : EndState := ⟨EndKind.Overhang3 (Strand.revcomp oh), true, true⟩
    let rightEnd : EndState := ⟨EndKind.Overhang3 oh, true, true⟩
    some ⟨core, leftEnd, rightEnd, methyl⟩

/-- Circular self-ligation (recircularization) of a single linear `DsFragment`. -/
def circularize (mode : LigateMode) (f : DsFragment) : Option Strand :=
  if EndState.ligateCompat mode f.right f.left then
    let junctionCore : Strand :=
      match f.right.kind, f.left.kind with
      | EndKind.Blunt, EndKind.Blunt => []
      | EndKind.Overhang5 _, EndKind.Overhang5 sTop => sTop
      | EndKind.Overhang3 sTop, EndKind.Overhang3 _ => sTop
      | _, _ => []
    some (f.core ++ junctionCore)
  else
    none

/-- Base conservation law for single-site circular restriction digestion:
    BOTH top-strand and bottom-strand base counts of the linearized fragment equal `s.length`. -/
theorem digestCircularSingle_conserves_bases
    (s : Strand) (pos : Nat) (e : Enzyme) (m : MethylSource) (f : DsFragment)
    (h : digestCircularSingle s pos e m = some f) :
    f.topLen = s.length ∧ f.botLen = s.length := by
  unfold digestCircularSingle at h
  dsimp only at h
  split at h
  · contradiction
  · rename_i hok
    have hlt : e.overhangLen < s.length := by
      simp only [Bool.or_eq_true, decide_eq_true_eq, not_or] at hok
      omega
    split at h
    · injection h with hf; subst hf
      simp [DsFragment.topLen, DsFragment.botLen, Strand.rotate_length]
    · split at h
      · injection h with hf; subst hf
        simp only [DsFragment.topLen, DsFragment.botLen, List.length_take, List.length_drop,
          Strand.revcomp_length, Strand.rotate_length]
        omega
      · injection h with hf; subst hf
        simp only [DsFragment.topLen, DsFragment.botLen, List.length_take, List.length_drop,
          Strand.revcomp_length, Strand.rotate_length]
        omega

/-- Rotation invariance of single-site circular digestion:
    Rotating a circular plasmid by `k` and cutting at `pos` yields the EXACT same `DsFragment`
    as cutting the original plasmid at `k + pos`. -/
theorem digestCircularSingle_rotate
    (s : Strand) (k pos : Nat) (e : Enzyme) (m : MethylSource) :
    digestCircularSingle (Strand.rotate s k) pos e m =
      digestCircularSingle s (k + pos) e m := by
  unfold digestCircularSingle
  simp only [Strand.rotate_length, Strand.rotate_add, Nat.add_assoc]

/-- Helper: taking a prefix of a definite strand is definite. -/
private theorem isDefinite_take (s : Strand) (k : Nat) (h : Strand.isDefinite s = true) :
    Strand.isDefinite (s.take k) = true := by
  have hsplit := congrArg Strand.isDefinite (List.take_append_drop k s)
  unfold Strand.isDefinite at h hsplit ⊢
  simp only [List.all_append] at hsplit
  rw [h] at hsplit
  exact (Bool.and_eq_true _ _ |>.mp hsplit).1

/-- Cut-and-religate reversibility theorem:
    Cutting ANY definite circular plasmid at a single site (5'-overhang, 3'-overhang, Blunt,
    or Type IIS) and self-ligating (`FullSeal`) ALWAYS succeeds and recovers a circular plasmid
    rotationally equivalent (`RotEquiv`) to the original plasmid. -/
theorem digestCircularSingle_selfLigate_reversible
    (s : Strand) (pos : Nat) (e : Enzyme) (m : MethylSource) (f : DsFragment)
    (hdef : Strand.isDefinite s = true)
    (hcut : digestCircularSingle s pos e m = some f) :
    ∃ s', circularize LigateMode.FullSeal f = some s' ∧ RotEquiv s s' := by
  unfold digestCircularSingle at hcut
  dsimp only at hcut
  split at hcut
  · contradiction
  · rename_i hok
    simp only [Bool.or_eq_true, decide_eq_true_eq, not_or] at hok
    have hlt : e.overhangLen < s.length := by omega
    split at hcut
    · -- Blunt case
      injection hcut with hf; subst hf
      refine ⟨Strand.rotate s (pos + e.topCut), ?_, ⟨pos + e.topCut, rfl⟩⟩
      simp [circularize, EndState.ligateCompat, EndKind.compat]
    · rename_i hneq
      split at hcut
      · -- 5'-overhang case
        rename_i htop_lt
        injection hcut with hf; subst hf
        let r := Strand.rotate s (pos + e.topCut)
        let oh := r.take e.overhangLen
        have hoh_pos : 0 < e.overhangLen := by
          simp [Enzyme.overhangLen, Nat.le_of_lt htop_lt]; omega
        have hoh_ne : oh ≠ [] := by
          intro hempty
          have hlen : oh.length = e.overhangLen := by
            simp [oh, r, List.length_take, Strand.rotate_length]; omega
          rw [hempty] at hlen; simp at hlen; omega
        have hrc_ne : Strand.revcomp oh ≠ [] := by
          intro hempty
          have := congrArg List.length hempty
          rw [Strand.revcomp_length] at this
          exact hoh_ne (List.eq_nil_of_length_eq_zero this)
        have hoh_def : Strand.isDefinite oh = true :=
          isDefinite_take r e.overhangLen (by rw [Strand.rotate_isDefinite]; exact hdef)
        have hcompat : EndState.ligateCompat LigateMode.FullSeal
            ⟨EndKind.Overhang5 (Strand.revcomp oh), true, true⟩
            ⟨EndKind.Overhang5 oh, true, true⟩ = true := by
          simp [EndState.ligateCompat, EndKind.compat, hrc_ne, hoh_def,
            Strand.revcomp_preserves_definite]
        refine ⟨r.drop e.overhangLen ++ oh, ?_, ?_⟩
        · simp [circularize, hcompat, r, oh]
        · have hrot : Strand.rotate r e.overhangLen = r.drop e.overhangLen ++ oh := by
            unfold Strand.rotate
            have hrne : r.length ≠ 0 := by simp [r, Strand.rotate_length]; intro hs; exact hok.1 (by simp [hs])
            have hmod : e.overhangLen % r.length = e.overhangLen := by
              apply Nat.mod_eq_of_lt
              simp [r, Strand.rotate_length]; exact hlt
            simp [hrne, hmod, oh]
          rw [← hrot, Strand.rotate_add]
          exact ⟨pos + e.topCut + e.overhangLen, rfl⟩
      · -- 3'-overhang case
        rename_i hnot_lt
        injection hcut with hf; subst hf
        let r := Strand.rotate s (pos + e.botCut)
        let oh := r.take e.overhangLen
        have hoh_pos : 0 < e.overhangLen := by
          have hgt : e.botCut < e.topCut := by omega
          simp [Enzyme.overhangLen, Nat.not_le_of_gt hgt]; omega
        have hoh_ne : oh ≠ [] := by
          intro hempty
          have hlen : oh.length = e.overhangLen := by
            simp [oh, r, List.length_take, Strand.rotate_length]; omega
          rw [hempty] at hlen; simp at hlen; omega
        have hoh_def : Strand.isDefinite oh = true :=
          isDefinite_take r e.overhangLen (by rw [Strand.rotate_isDefinite]; exact hdef)
        have hcompat : EndState.ligateCompat LigateMode.FullSeal
            ⟨EndKind.Overhang3 oh, true, true⟩
            ⟨EndKind.Overhang3 (Strand.revcomp oh), true, true⟩ = true := by
          simp [EndState.ligateCompat, EndKind.compat, hoh_ne, hoh_def,
            Strand.revcomp_preserves_definite]
        refine ⟨r.drop e.overhangLen ++ oh, ?_, ?_⟩
        · simp [circularize, hcompat, r, oh]
        · have hrot : Strand.rotate r e.overhangLen = r.drop e.overhangLen ++ oh := by
            unfold Strand.rotate
            have hrne : r.length ≠ 0 := by simp [r, Strand.rotate_length]; intro hs; exact hok.1 (by simp [hs])
            have hmod : e.overhangLen % r.length = e.overhangLen := by
              apply Nat.mod_eq_of_lt
              simp [r, Strand.rotate_length]; exact hlt
            simp [hrne, hmod, oh]
          rw [← hrot, Strand.rotate_add]
          exact ⟨pos + e.botCut + e.overhangLen, rfl⟩

/-- Compatible-cohesive-end hybrid scar verification:
    BamHI (`G^GATCC`) and BglII (`A^GATCT`) both generate `5'-GATC` overhangs, so they ligate
    cleanly, and the resulting hybrid scar `GGATCT` is cleaved by NEITHER BamHI NOR BglII! -/
theorem example_bamhi_bglii_compatible_scar :
    let bamRight := EndState.mk (EndKind.Overhang5 [.G, .A, .T, .C]) true true
    let bglLeft  := EndState.mk (EndKind.Overhang5 [.G, .A, .T, .C]) true true
    let f1 : DsFragment := ⟨[.G], ⟨EndKind.Blunt, true, true⟩, bamRight, .InVitroUnmethylated⟩
    let f2 : DsFragment := ⟨[.T], bglLeft, ⟨EndKind.Blunt, true, true⟩, .InVitroUnmethylated⟩
    let scar : Strand := [.G, .G, .A, .T, .C, .T]
    (DsFragment.ligate LigateMode.FullSeal f1 f2).map (·.core) = some scar ∧
    countLinearSites scar Enzyme.bamHI = 0 ∧
    countLinearSites scar Enzyme.bglII = 0 := by
  decide

/-- Concrete Type IIS (BsaI) external cleavage verification:
    `GGTCTCA TACG ...` yields a 4-bp `5'-TACG` overhang entirely outside the `GGTCTC` site. -/
theorem example_bsai_external_overhang :
    let plasmid : Strand := [.G, .G, .T, .C, .T, .C, .A, .T, .A, .C, .G, .C, .C, .A, .A]
    Enzyme.bsaI.isTypeIIS = true ∧
    (digestCircularSingle plasmid 0 Enzyme.bsaI).map (fun f => f.left.kind) =
      some (EndKind.Overhang5 [.T, .A, .C, .G]) := by
  decide

end CloningSpec
