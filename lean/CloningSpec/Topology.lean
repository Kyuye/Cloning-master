import CloningSpec.Base

/-!
# Layer 1A: Linear / Circular DNA Topology & Quotient Equivalence

Formalizes:
* Explicit separation of `Linear` and `Circular` DNA (`T03`: never equivalent).
* Circular rotation `rotate s k`, index arithmetic, and `RotEquiv` equivalence relation.
* `CircularDna := Quotient rotSetoid` with lifted length, `revcomp`, `gcCount`, and `isDefinite`.
* Wrap-around circular slicing `circularSlice` and its exact rotation-invariance theorem.
-/

namespace CloningSpec

/-- Molecular topology: linear molecules have free ends; circular molecules wrap modulo length. -/
inductive Topology where
  | Linear
  | Circular
  deriving DecidableEq, Repr, BEq, Inhabited

/-- A DNA molecule carrying both its 5'→3' strand and its topology. -/
structure Dna where
  bases : Strand
  topology : Topology
  deriving DecidableEq, Repr, BEq

namespace Strand

/-- Left-rotate a circular strand by `k` bases so index `k % n` becomes the new origin `0`. -/
def rotate (s : Strand) (k : Nat) : Strand :=
  if s.length = 0 then []
  else
    let r := k % s.length
    s.drop r ++ s.take r

@[simp]
theorem rotate_nil (k : Nat) : rotate [] k = [] := rfl

@[simp]
theorem rotate_length (s : Strand) (k : Nat) : (rotate s k).length = s.length := by
  unfold rotate
  split
  · rename_i h
    exact h.symm
  · rename_i h
    have hpos : 0 < s.length := Nat.pos_of_ne_zero h
    have hlt : k % s.length < s.length := Nat.mod_lt k hpos
    simp [List.length_append, List.length_drop, List.length_take]
    omega

theorem rotate_zero (s : Strand) : rotate s 0 = s := by
  unfold rotate
  split
  · rename_i h
    exact (List.eq_nil_of_length_eq_zero h).symm
  · simp

theorem rotate_mod (s : Strand) (k : Nat) : rotate s (k % s.length) = rotate s k := by
  unfold rotate
  split
  · rfl
  · simp [Nat.mod_mod]

/-- Exact indexing law for `rotate`: `(rotate s k)[i] = s[(k + i) % s.length]`. -/
theorem getElem_rotate (s : Strand) (k i : Nat) (hi : i < (rotate s k).length) :
    (rotate s k)[i] = s[(k + i) % s.length]'(by
      have hpos : 0 < s.length := by rw [rotate_length] at hi; omega
      exact Nat.mod_lt _ hpos) := by
  have hi' : i < s.length := by simpa [rotate_length] using hi
  have hne : s.length ≠ 0 := by omega
  have hpos : 0 < s.length := by omega
  have hr : k % s.length < s.length := Nat.mod_lt k hpos
  unfold rotate
  simp only [hne, ↓reduceIte]
  rw [List.getElem_append]
  split
  · rename_i hleft
    rw [List.getElem_drop]
    have hidx : k % s.length + i < s.length := by
      simp [List.length_drop] at hleft
      omega
    have hmod : (k + i) % s.length = k % s.length + i := by
      rw [Nat.add_mod, Nat.mod_eq_of_lt (by omega : i < s.length), Nat.mod_eq_of_lt hidx]
    congr 1
    omega
  · rename_i hright
    rw [List.getElem_take]
    have hge : s.length - k % s.length ≤ i := by
      simp [List.length_drop] at hright
      omega
    have hmod : (k + i) % s.length = k % s.length + i - s.length := by
      rw [Nat.add_mod, Nat.mod_eq_of_lt hi']
      have hsum_ge : s.length ≤ k % s.length + i := by omega
      have hsum_lt : k % s.length + i < s.length + s.length := by omega
      rw [Nat.mod_eq_sub_mod hsum_ge, Nat.mod_eq_of_lt (by omega)]
    congr 1
    simp [List.length_drop]
    omega

/-- Rotation forms an additive monoid action on strands. -/
theorem rotate_add (s : Strand) (k1 k2 : Nat) :
    rotate (rotate s k1) k2 = rotate s (k1 + k2) := by
  by_cases h0 : s.length = 0
  · have hs : s = [] := List.eq_nil_of_length_eq_zero h0
    subst hs; rfl
  · apply List.ext_getElem
    · simp [rotate_length]
    · intro i hi1 hi2
      rw [getElem_rotate, getElem_rotate, getElem_rotate]
      congr 1
      have hpos : 0 < s.length := Nat.pos_of_ne_zero h0
      simp only [rotate_length]
      rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod, Nat.add_assoc]

theorem rotate_self_length (s : Strand) : rotate s s.length = s := by
  rw [← rotate_mod, Nat.mod_self, rotate_zero]

/-- Reversing and complementing a rotated circular strand equals a rotated reverse complement. -/
theorem revcomp_rotate (s : Strand) (k : Nat) :
    revcomp (rotate s k) = rotate (revcomp s) (s.length - k % s.length) := by
  by_cases h0 : s.length = 0
  · have hs : s = [] := List.eq_nil_of_length_eq_zero h0
    subst hs; rfl
  · have hpos : 0 < s.length := Nat.pos_of_ne_zero h0
    have hr : k % s.length < s.length := Nat.mod_lt k hpos
    apply List.ext_getElem
    · simp [revcomp_length, rotate_length]
    · intro i hi1 hi2
      have hi : i < s.length := by simpa [revcomp_length, rotate_length] using hi1
      rw [getElem_revcomp, getElem_rotate, getElem_rotate, getElem_revcomp]
      congr 2
      simp only [rotate_length, revcomp_length]
      by_cases hlt : i < k % s.length
      · have h1 : (s.length - k % s.length + i) % s.length = s.length - k % s.length + i :=
          Nat.mod_eq_of_lt (by omega)
        have h2 : (k + (s.length - 1 - i)) % s.length = k % s.length - 1 - i := by
          rw [Nat.add_mod, Nat.mod_eq_of_lt (by omega : s.length - 1 - i < s.length)]
          have hge : s.length ≤ k % s.length + (s.length - 1 - i) := by omega
          rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)]
          omega
        omega
      · have h1 : (s.length - k % s.length + i) % s.length = i - k % s.length := by
          have hge : s.length ≤ s.length - k % s.length + i := by omega
          rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)]
          omega
        have h2 : (k + (s.length - 1 - i)) % s.length = k % s.length + (s.length - 1 - i) := by
          rw [Nat.add_mod, Nat.mod_eq_of_lt (by omega : s.length - 1 - i < s.length)]
          exact Nat.mod_eq_of_lt (by omega)
        omega

theorem rotate_gcCount (s : Strand) (k : Nat) : gcCount (rotate s k) = gcCount s := by
  unfold rotate
  split
  · rename_i h
    have hs : s = [] := List.eq_nil_of_length_eq_zero h
    subst hs; rfl
  · have hsplit := congrArg gcCount (List.take_append_drop (k % s.length) s)
    simp only [gcCount, List.filter_append, List.length_append] at hsplit ⊢
    omega

theorem rotate_isDefinite (s : Strand) (k : Nat) : isDefinite (rotate s k) = isDefinite s := by
  unfold rotate
  split
  · rename_i h
    have hs : s = [] := List.eq_nil_of_length_eq_zero h
    subst hs; rfl
  · have hsplit := congrArg isDefinite (List.take_append_drop (k % s.length) s)
    simp only [isDefinite, List.all_append] at hsplit ⊢
    rw [Bool.and_comm, hsplit]

/-- Wrap-around circular slice of length `len` starting at `start`.
    Returns `none` if `len > s.length` (a slice may never read the same base twice). -/
def circularSlice (s : Strand) (start len : Nat) : Option Strand :=
  if len > s.length then none
  else if h : s.length = 0 then some []
  else
    some ((List.range len).map (fun j =>
      s[(start + j) % s.length]'(Nat.mod_lt _ (Nat.pos_of_ne_zero h))))

/-- Wrap-around slicing is strictly invariant under origin rotation (only coordinate shifts by `k`). -/
theorem circularSlice_rotate (s : Strand) (k start len : Nat) :
    circularSlice (rotate s k) start len = circularSlice s (k + start) len := by
  unfold circularSlice
  simp only [rotate_length]
  split
  · rfl
  · split
    · rfl
    · rename_i hle hne
      congr 1
      apply List.map_congr_left
      intro j _
      rw [getElem_rotate]
      congr 1
      have hpos : 0 < s.length := Nat.pos_of_ne_zero hne
      rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod, Nat.add_assoc]

end Strand

/-- Circular equivalence: two strands represent the same circular plasmid iff one is a rotation of the other. -/
def RotEquiv (s1 s2 : Strand) : Prop :=
  ∃ k : Nat, Strand.rotate s1 k = s2

theorem rotEquiv_length {s1 s2 : Strand} (h : RotEquiv s1 s2) : s1.length = s2.length := by
  rcases h with ⟨k, rfl⟩
  exact (Strand.rotate_length s1 k).symm

theorem rotEquiv_refl (s : Strand) : RotEquiv s s :=
  ⟨0, Strand.rotate_zero s⟩

theorem rotEquiv_symm {s1 s2 : Strand} (h : RotEquiv s1 s2) : RotEquiv s2 s1 := by
  rcases h with ⟨k, rfl⟩
  by_cases h0 : s1.length = 0
  · exact ⟨0, by rw [Strand.rotate_zero, List.eq_nil_of_length_eq_zero h0]; rfl⟩
  · refine ⟨s1.length - k % s1.length, ?_⟩
    rw [Strand.rotate_add, ← Strand.rotate_mod]
    have hpos : 0 < s1.length := Nat.pos_of_ne_zero h0
    have hr : k % s1.length < s1.length := Nat.mod_lt k hpos
    have hmod : (k + (s1.length - k % s1.length)) % s1.length = 0 := by
      rw [Nat.add_mod]
      by_cases hrz : k % s1.length = 0
      · simp [hrz]
      · rw [Nat.mod_eq_of_lt (by omega : s1.length - k % s1.length < s1.length)]
        have hsum : k % s1.length + (s1.length - k % s1.length) = s1.length := by omega
        rw [hsum, Nat.mod_self]
    rw [hmod, Strand.rotate_zero]

theorem rotEquiv_trans {s1 s2 s3 : Strand}
    (h12 : RotEquiv s1 s2) (h23 : RotEquiv s2 s3) : RotEquiv s1 s3 := by
  rcases h12 with ⟨k1, rfl⟩
  rcases h23 with ⟨k2, rfl⟩
  exact ⟨k1 + k2, (Strand.rotate_add s1 k1 k2).symm⟩

theorem rotEquiv_revcomp {s1 s2 : Strand} (h : RotEquiv s1 s2) :
    RotEquiv (Strand.revcomp s1) (Strand.revcomp s2) := by
  rcases h with ⟨k, rfl⟩
  exact ⟨s1.length - k % s1.length, (Strand.revcomp_rotate s1 k).symm⟩

/-- Setoid of strands modulo circular rotation. -/
instance rotSetoid : Setoid Strand where
  r := RotEquiv
  iseqv := ⟨rotEquiv_refl, rotEquiv_symm, rotEquiv_trans⟩

/-- Circular DNA represented canonically as the quotient of strands by rotation equivalence. -/
abbrev CircularDna := Quotient rotSetoid

namespace CircularDna

def mk (s : Strand) : CircularDna := Quotient.mk rotSetoid s

def length : CircularDna → Nat :=
  Quotient.lift List.length (fun _ _ h => rotEquiv_length h)

def gcCount : CircularDna → Nat :=
  Quotient.lift Strand.gcCount (fun _ _ ⟨k, hk⟩ => by rw [← hk, Strand.rotate_gcCount])

def isDefinite : CircularDna → Bool :=
  Quotient.lift Strand.isDefinite (fun _ _ ⟨k, hk⟩ => by rw [← hk, Strand.rotate_isDefinite])

def revcomp : CircularDna → CircularDna :=
  Quotient.lift (fun s => mk (Strand.revcomp s))
    (fun _ _ h => Quotient.sound (rotEquiv_revcomp h))

theorem mk_rotate (s : Strand) (k : Nat) : mk (Strand.rotate s k) = mk s :=
  Quotient.sound (rotEquiv_symm ⟨k, rfl⟩)

theorem revcomp_involutive (c : CircularDna) : c.revcomp.revcomp = c := by
  refine Quotient.inductionOn c (fun s => ?_)
  change mk (Strand.revcomp (Strand.revcomp s)) = mk s
  rw [Strand.revcomp_involutive]

theorem revcomp_length (c : CircularDna) : c.revcomp.length = c.length := by
  refine Quotient.inductionOn c (fun s => ?_)
  exact Strand.revcomp_length s

theorem revcomp_gcCount (c : CircularDna) : c.revcomp.gcCount = c.gcCount := by
  refine Quotient.inductionOn c (fun s => ?_)
  exact Strand.revcomp_gcCount s

end CircularDna

namespace Dna

/-- Molecular identity: linear molecules require exact base-for-base equality;
    circular molecules allow rotation equivalence. Topologies must match (`T03`). -/
def sameMolecule (a b : Dna) : Prop :=
  a.topology = b.topology ∧
    match a.topology with
    | Topology.Linear => a.bases = b.bases
    | Topology.Circular => RotEquiv a.bases b.bases

/-- PRD T03: a linear molecule and a circular molecule are NEVER equivalent,
    even when their base sequences are identical. -/
theorem linear_ne_circular (s : Strand) :
    ¬ sameMolecule ⟨s, Topology.Linear⟩ ⟨s, Topology.Circular⟩ := by
  intro h
  exact Topology.noConfusion h.1

theorem sameMolecule_refl (a : Dna) : sameMolecule a a := by
  cases h : a.topology <;> simp [sameMolecule, h, rotEquiv_refl]

theorem sameMolecule_symm {a b : Dna} (h : sameMolecule a b) : sameMolecule b a := by
  rcases h with ⟨htop, hseq⟩
  refine ⟨htop.symm, ?_⟩
  cases ha : a.topology with
  | Linear =>
    rw [ha] at htop hseq
    rw [← htop]
    exact hseq.symm
  | Circular =>
    rw [ha] at htop hseq
    rw [← htop]
    exact rotEquiv_symm hseq

theorem sameMolecule_trans {a b c : Dna}
    (hab : sameMolecule a b) (hbc : sameMolecule b c) : sameMolecule a c := by
  rcases hab with ⟨ht1, hs1⟩
  rcases hbc with ⟨ht2, hs2⟩
  refine ⟨ht1.trans ht2, ?_⟩
  cases ha : a.topology with
  | Linear =>
    rw [ha] at ht1 hs1
    rw [← ht1] at hs2
    exact hs1.trans hs2
  | Circular =>
    rw [ha] at ht1 hs1
    rw [← ht1] at hs2
    exact rotEquiv_trans hs1 hs2

end Dna

/-- Worked verification example: EcoRI site (`GAATTC`) spanning the origin on an 8 bp plasmid.
    `GAATTCGG` and its 3-bp rotation `TTCGGGAA` denote the exact same circular molecule,
    and both expose `GAATTC` identically via `circularSlice`. -/
theorem example_ecori_wrap_around :
    let pA : Strand := [.G, .A, .A, .T, .T, .C, .G, .G]
    let pB : Strand := [.T, .T, .C, .G, .G, .G, .A, .A]
    let ecoRI : Strand := [.G, .A, .A, .T, .T, .C]
    CircularDna.mk pA = CircularDna.mk pB ∧
    Strand.circularSlice pA 0 6 = some ecoRI ∧
    Strand.circularSlice pB 5 6 = some ecoRI := by
  refine ⟨Quotient.sound ⟨3, by decide⟩, by decide, by decide⟩

end CloningSpec
