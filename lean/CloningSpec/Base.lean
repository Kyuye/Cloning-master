/-!
# Layer 0: IUPAC 4-bit Lattice & Single-Strand DNA Algebra

Formalizes:
* The 15 non-empty IUPAC nucleotide codes as a 4-bit subset lattice over `{A, C, G, T}`.
* Watson-Crick complement involution over all 15 IUPAC codes (`R ↔ Y`, `K ↔ M`, `B ↔ V`, `D ↔ H`).
* Strict separation of equality (`=`), compatibility (`compat`), and asymmetric pattern matching
  (`matches`: sequence bits ⊆ pattern bits, preventing `N` in a molecule from falsely matching a site).
* Single-strand 5'→3' sequence algebra: `revcomp` involution, anti-homomorphism, length & GC conservation.
-/

namespace CloningSpec

/-- All 15 non-empty IUPAC nucleotide ambiguity codes (A=1, C=2, G=4, T=8). -/
inductive Iupac where
  | A | C | G | T
  | R | Y | S | W | K | M
  | B | D | H | V
  | N
  deriving DecidableEq, Repr, Inhabited

namespace Iupac

/-- 4-bit mask representation over `{A=1, C=2, G=4, T=8}`. -/
def bits : Iupac → Nat
  | A => 0b0001
  | C => 0b0010
  | G => 0b0100
  | T => 0b1000
  | R => 0b0101 -- A | G
  | Y => 0b1010 -- C | T
  | S => 0b0110 -- C | G
  | W => 0b1001 -- A | T
  | K => 0b1100 -- G | T
  | M => 0b0011 -- A | C
  | B => 0b1110 -- C | G | T
  | D => 0b1101 -- A | G | T
  | H => 0b1011 -- A | C | T
  | V => 0b0111 -- A | C | G
  | N => 0b1111 -- A | C | G | T

/-- Watson-Crick complement across all 15 IUPAC codes (bit permutation `0↔3, 1↔2`). -/
def comp : Iupac → Iupac
  | A => T
  | T => A
  | C => G
  | G => C
  | R => Y
  | Y => R
  | S => S
  | W => W
  | K => M
  | M => K
  | B => V
  | V => B
  | D => H
  | H => D
  | N => N

/-- True iff the code represents a single definite base in `{A, C, G, T}`. -/
def isDefinite : Iupac → Bool
  | A | C | G | T => true
  | _ => false

/-- True iff the code is a definite G or C base (ambiguous `S` is not counted as definite GC). -/
def isGC : Iupac → Bool
  | C | G => true
  | _ => false

/-- Symmetric compatibility: the two codes share at least one concrete base (`x ∩ y ≠ ∅`).
    WARNING: Compatibility is strictly weaker than equality and must NEVER be used for
    exact-target identity or exact primer binding verification. -/
def compat (x y : Iupac) : Bool :=
  (x.bits &&& y.bits) != 0

/-- Asymmetric pattern matching: `x` satisfies pattern `pat` iff `x ⊆ pat`.
    Ambiguity in `pat` widens what matches, whereas ambiguity in the sequence `x`
    is never evidence of a match (prevents `N` from matching restriction sites). -/
def matchesPat (x pat : Iupac) : Bool :=
  (x.bits &&& (15 - pat.bits)) == 0

theorem bits_bounds (x : Iupac) : 1 ≤ x.bits ∧ x.bits ≤ 15 := by
  cases x <;> decide

theorem bits_injective (x y : Iupac) (h : x.bits = y.bits) : x = y := by
  cases x <;> cases y <;> simp_all [bits]

theorem comp_involutive (x : Iupac) : x.comp.comp = x := by
  cases x <;> rfl

theorem comp_injective (x y : Iupac) (h : x.comp = y.comp) : x = y := by
  have := congrArg comp h
  simpa [comp_involutive] using this

theorem comp_preserves_definite (x : Iupac) : x.comp.isDefinite = x.isDefinite := by
  cases x <;> rfl

theorem comp_preserves_gc (x : Iupac) : x.comp.isGC = x.isGC := by
  cases x <;> rfl

theorem compat_refl (x : Iupac) : x.compat x = true := by
  cases x <;> decide

theorem compat_symm (x y : Iupac) : x.compat y = y.compat x := by
  cases x <;> cases y <;> decide

theorem compat_comp (x y : Iupac) : x.comp.compat y.comp = x.compat y := by
  cases x <;> cases y <;> decide

theorem matchesPat_refl (x : Iupac) : x.matchesPat x = true := by
  cases x <;> decide

/-- Lattice characterization: `x ⊆ pat` iff every definite base compatible with `x`
    is also compatible with `pat`. -/
theorem matchesPat_iff_forall_definite (x pat : Iupac) :
    x.matchesPat pat = true ↔
      (∀ b : Iupac, b.isDefinite = true → b.compat x = true → b.compat pat = true) := by
  constructor
  · intro h b hb hbx
    cases b <;> first | (simp [isDefinite] at hb; done) | (cases x <;> cases pat <;> revert h hbx <;> decide)
  · intro h
    cases x <;> cases pat
    all_goals
      first
      | rfl
      | (exfalso;
         first
         | exact absurd (h .A rfl rfl) (by decide)
         | exact absurd (h .C rfl rfl) (by decide)
         | exact absurd (h .G rfl rfl) (by decide)
         | exact absurd (h .T rfl rfl) (by decide))

theorem matchesPat_trans (x y z : Iupac)
    (h1 : x.matchesPat y = true) (h2 : y.matchesPat z = true) :
    x.matchesPat z = true := by
  rw [matchesPat_iff_forall_definite] at h1 h2 ⊢
  intro b hb hbx
  exact h2 b hb (h1 b hb hbx)

theorem matchesPat_antisymm (x y : Iupac)
    (h1 : x.matchesPat y = true) (h2 : y.matchesPat x = true) :
    x = y := by
  cases x <;> cases y <;> revert h1 h2 <;> decide

theorem matchesPat_comp (x pat : Iupac) :
    x.comp.matchesPat pat.comp = x.matchesPat pat := by
  cases x <;> cases pat <;> decide

/-- If a pattern position is definite, `x` matches it iff `x = pat`. -/
theorem matchesPat_definite_iff_eq (x pat : Iupac) (hp : pat.isDefinite = true) :
    x.matchesPat pat = true ↔ x = pat := by
  cases x <;> cases pat <;> revert hp <;> decide

/-- Pattern `N` accepts every IUPAC code. -/
theorem matchesPat_N_right (x : Iupac) : x.matchesPat Iupac.N = true := by
  cases x <;> decide

/-- T33 / motif-matching safety theorem:
    `N` in a DNA molecule is compatible with every definite base, yet is neither equal to it
    nor accepted as a match for a definite pattern position. -/
theorem N_in_molecule_never_matches_definite_pattern (pat : Iupac) (hp : pat.isDefinite = true) :
    Iupac.N.compat pat = true ∧ Iupac.N ≠ pat ∧ Iupac.N.matchesPat pat = false := by
  cases pat <;> revert hp <;> decide

/-- Compatibility implies equality ONLY when both codes are definite. -/
theorem compat_definite_iff_eq (x y : Iupac)
    (hx : x.isDefinite = true) (hy : y.isDefinite = true) :
    x.compat y = true ↔ x = y := by
  cases x <;> cases y <;> revert hx hy <;> decide

end Iupac

/-- A single-stranded DNA sequence, always oriented 5'→3'. -/
abbrev Strand := List Iupac

namespace Strand

/-- Reverse complement of a 5'→3' strand, preserving 5'→3' orientation. -/
def revcomp (s : Strand) : Strand :=
  (s.map Iupac.comp).reverse

/-- True iff every base in the strand is definite (`A`, `C`, `G`, `T`). -/
def isDefinite (s : Strand) : Bool :=
  s.all Iupac.isDefinite

/-- Count of definite G and C bases. -/
def gcCount (s : Strand) : Nat :=
  (s.filter Iupac.isGC).length

/-- True iff `s` is self-complementary (a DNA palindrome). -/
def isPalindrome (s : Strand) : Bool :=
  s == revcomp s

/-- Asymmetric pattern matching of equal-length strands: every position satisfies `seq[i] ⊆ pat[i]`. -/
def matchesPattern (seq pat : Strand) : Bool :=
  seq.length == pat.length && (seq.zip pat).all (fun p => p.1.matchesPat p.2)

@[simp]
theorem revcomp_nil : revcomp [] = [] := rfl

@[simp]
theorem revcomp_singleton (b : Iupac) : revcomp [b] = [b.comp] := rfl

@[simp]
theorem revcomp_length (s : Strand) : (revcomp s).length = s.length := by
  simp [revcomp]

/-- Anti-homomorphism: reverse complement reverses concatenation order. -/
theorem revcomp_append (s1 s2 : Strand) :
    revcomp (s1 ++ s2) = revcomp s2 ++ revcomp s1 := by
  simp [revcomp, List.map_append, List.reverse_append]

/-- Involution: applying reverse complement twice recovers the exact original strand. -/
@[simp]
theorem revcomp_involutive (s : Strand) : revcomp (revcomp s) = s := by
  induction s with
  | nil => rfl
  | cons h t ih =>
    simp [revcomp, List.reverse_cons, List.map_append, List.reverse_append, Iupac.comp_involutive]
    simpa [revcomp] using ih

theorem revcomp_injective {s1 s2 : Strand} (h : revcomp s1 = revcomp s2) : s1 = s2 := by
  have := congrArg revcomp h
  simpa using this

theorem revcomp_eq_iff (s1 s2 : Strand) : revcomp s1 = s2 ↔ s1 = revcomp s2 := by
  constructor
  · intro h; rw [← h, revcomp_involutive]
  · intro h; rw [h, revcomp_involutive]

theorem revcomp_preserves_definite (s : Strand) :
    isDefinite (revcomp s) = isDefinite s := by
  induction s with
  | nil => rfl
  | cons h t ih =>
    unfold isDefinite revcomp at ih ⊢
    simp only [List.map_cons, List.reverse_cons, List.all_append, List.all_cons, List.all_nil,
      Bool.and_true, Iupac.comp_preserves_definite]
    rw [ih, Bool.and_comm]

theorem revcomp_gcCount (s : Strand) : gcCount (revcomp s) = gcCount s := by
  induction s with
  | nil => rfl
  | cons h t ih =>
    unfold gcCount revcomp at ih ⊢
    simp only [List.map_cons, List.reverse_cons, List.filter_append, List.length_append,
      List.filter_cons, List.filter_nil, Iupac.comp_preserves_gc]
    rw [ih]
    cases h.isGC <;> simp [Nat.add_comm]

/-- Indexing formula for `revcomp`: the `i`-th base of `revcomp s` is the complement of
    `s[s.length - 1 - i]`. -/
theorem getElem_revcomp (s : Strand) (i : Nat) (hi : i < (revcomp s).length) :
    (revcomp s)[i] = (s[s.length - 1 - i]'(by rw [revcomp_length] at hi; omega)).comp := by
  simp [revcomp, List.getElem_reverse, List.getElem_map]

/-- Exact GC% window check using exact integer arithmetic (zero floating-point error):
    `minPct / 100 ≤ gc / len ≤ maxPct / 100`. -/
def gcInRange (s : Strand) (minPct maxPct : Nat) : Bool :=
  s.length > 0 && minPct * s.length ≤ 100 * gcCount s && 100 * gcCount s ≤ maxPct * s.length

theorem revcomp_preserves_gcInRange (s : Strand) (minPct maxPct : Nat) :
    gcInRange (revcomp s) minPct maxPct = gcInRange s minPct maxPct := by
  simp [gcInRange, revcomp_length, revcomp_gcCount]

end Strand

end CloningSpec
