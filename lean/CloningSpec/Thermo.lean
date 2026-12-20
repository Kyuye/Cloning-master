import CloningSpec.Base

/-!
# Layer 2A: Exact Fixed-Point SantaLucia (1998) Nearest-Neighbor Thermodynamics

Formalizes:
* Exact integer-scaled SantaLucia (1998) unified nearest-neighbor parameters
  (`dH` in `0.1 kcal/mol` = `100 cal/mol`, `dS` in `0.1 cal/(mol·K)`), matching
  Primer3 `ntthal` (`AA/TT = (-79, -222)` rather than 2004's `(-76, -213)`).
* Exact reverse-complement symmetry over all 16 Watson-Crick doublets and arbitrary strands
  with ZERO floating-point error.
* Strict refusal of ambiguous IUPAC codes (never averaging over degenerate bases, PRD T33).
* Separation of 3' template-binding core (annealing) from 5' non-template tail.
-/

namespace CloningSpec

/-- Exact integer-scaled duplex enthalpy and entropy:
    * `dH`: units of `0.1 kcal/mol` (`100 cal/mol`)
    * `dS`: units of `0.1 cal/(mol·K)` -/
structure ThermoInt where
  dH : Int
  dS : Int
  deriving DecidableEq, Repr, BEq

namespace ThermoInt

def zero : ThermoInt := ⟨0, 0⟩

def add (x y : ThermoInt) : ThermoInt :=
  ⟨x.dH + y.dH, x.dS + y.dS⟩

theorem add_comm (x y : ThermoInt) : add x y = add y x := by
  cases x; cases y
  simp [add, Int.add_comm]

theorem add_assoc (x y z : ThermoInt) : add (add x y) z = add x (add y z) := by
  cases x; cases y; cases z
  simp [add, Int.add_assoc]

@[simp]
theorem add_zero (x : ThermoInt) : add x zero = x := by
  cases x; simp [add, zero]

@[simp]
theorem zero_add (x : ThermoInt) : add zero x = x := by
  cases x; simp [add, zero]

end ThermoInt

/-- SantaLucia (1998) nearest-neighbour stacking parameters for the 16 definite doublets.
    Returns `none` if either base is ambiguous (PRD T33: never average ambiguity). -/
def nnDoublet (a b : Iupac) : Option ThermoInt :=
  match a, b with
  | .A, .A => some ⟨-79, -222⟩
  | .A, .T => some ⟨-72, -204⟩
  | .T, .A => some ⟨-72, -213⟩
  | .C, .A => some ⟨-85, -227⟩
  | .G, .T => some ⟨-84, -224⟩
  | .C, .T => some ⟨-78, -210⟩
  | .G, .A => some ⟨-82, -222⟩
  | .C, .G => some ⟨-106, -272⟩
  | .G, .C => some ⟨-98, -244⟩
  | .G, .G => some ⟨-80, -199⟩
  -- Reverse-complement partners (exact symmetry):
  | .T, .T => some ⟨-79, -222⟩ -- rc(AA)
  | .T, .G => some ⟨-85, -227⟩ -- rc(CA)
  | .A, .C => some ⟨-84, -224⟩ -- rc(GT)
  | .A, .G => some ⟨-78, -210⟩ -- rc(CT)
  | .T, .C => some ⟨-82, -222⟩ -- rc(GA)
  | .C, .C => some ⟨-80, -199⟩ -- rc(GG)
  | _, _   => none

/-- Terminal helix initiation enthalpy/entropy (SantaLucia & Hicks):
    G/C end = (+0.1, -2.8), A/T end = (+2.3, +4.1). -/
def initTerm (b : Iupac) : Option ThermoInt :=
  match b with
  | .C | .G => some ⟨1, -28⟩
  | .A | .T => some ⟨23, 41⟩
  | _ => none

/-- Exact doublet symmetry under reverse complement: `nnDoublet(rc(ab)) = nnDoublet(ab)`. -/
theorem nnDoublet_revcomp_symm (a b : Iupac) :
    nnDoublet b.comp a.comp = nnDoublet a b := by
  cases a <;> cases b <;> rfl

theorem initTerm_comp (b : Iupac) : initTerm b.comp = initTerm b := by
  cases b <;> rfl

theorem nnDoublet_some_iff_definite (a b : Iupac) :
    (nnDoublet a b).isSome = (a.isDefinite && b.isDefinite) := by
  cases a <;> cases b <;> rfl

/-- Sum of nearest-neighbour stacking contributions along a strand (without initiation terms). -/
def stackSum : Strand → Option ThermoInt
  | [] => some ThermoInt.zero
  | [_] => some ThermoInt.zero
  | a :: b :: rest =>
      match nnDoublet a b, stackSum (b :: rest) with
      | some t, some acc => some (ThermoInt.add t acc)
      | _, _ => none

private theorem stackSum_append_cons (s1 : Strand) (m : Iupac) (s2 : Strand) :
    stackSum (s1 ++ m :: s2) =
      match stackSum (s1 ++ [m]), stackSum (m :: s2) with
      | some t1, some t2 => some (ThermoInt.add t1 t2)
      | _, _ => none := by
  induction s1 with
  | nil =>
    simp [stackSum]
    cases stackSum (m :: s2) <;> simp
  | cons a rest ih =>
    cases rest with
    | nil =>
      simp only [List.cons_append, List.nil_append, stackSum]
      cases h1 : nnDoublet a m <;> cases h2 : stackSum (m :: s2) <;> simp
    | cons b tail =>
      simp only [List.cons_append, stackSum] at ih ⊢
      rw [ih]
      cases h1 : nnDoublet a b <;>
        cases h2 : stackSum (b :: (tail ++ [m])) <;>
        cases h3 : stackSum (m :: s2) <;>
        simp [ThermoInt.add_assoc]

/-- Exact reverse-complement invariance of nearest-neighbour stacking sum for ALL strands. -/
theorem stackSum_revcomp (s : Strand) :
    stackSum (Strand.revcomp s) = stackSum s := by
  induction s with
  | nil => rfl
  | cons a rest ih =>
    cases rest with
    | nil => rfl
    | cons b tail =>
      have hrev : Strand.revcomp (a :: b :: tail) =
          Strand.revcomp (b :: tail) ++ [a.comp] := by
        simp [Strand.revcomp]
      have hrev2 : Strand.revcomp (b :: tail) = Strand.revcomp tail ++ [b.comp] := by
        simp [Strand.revcomp]
      rw [hrev, hrev2, List.append_assoc]
      simp only [List.singleton_append]
      rw [stackSum_append_cons]
      rw [← hrev2, ih]
      simp only [stackSum, nnDoublet_revcomp_symm]
      cases h1 : nnDoublet a b <;> cases h2 : stackSum (b :: tail) <;>
        simp [ThermoInt.add_comm]

/-- Full duplex enthalpy and entropy (stacking + both terminal initiation terms).
    Returns `none` if length < 2 or if any base is ambiguous. -/
def duplexThermo (s : Strand) : Option ThermoInt :=
  match s with
  | [] | [_] => none
  | first :: second :: tail =>
      let last := (second :: tail).getLast (by simp)
      match initTerm first, initTerm last, stackSum (first :: second :: tail) with
      | some i1, some i2, some st => some (ThermoInt.add (ThermoInt.add i1 i2) st)
      | _, _, _ => none

/-- Full duplex thermodynamics (stacking + terminal initiations) is strictly invariant
    under reverse complement for ALL DNA strands (zero floating-point tolerance). -/
theorem duplexThermo_revcomp (s : Strand) :
    duplexThermo (Strand.revcomp s) = duplexThermo s := by
  cases s with
  | nil => rfl
  | cons a rest =>
    cases rest with
    | nil => rfl
    | cons b tail =>
      have hlen : (Strand.revcomp (a :: b :: tail)).length = tail.length + 2 := by
        simp [Strand.revcomp_length]
      match hrc : Strand.revcomp (a :: b :: tail) with
      | [] => rw [hrc] at hlen; simp at hlen
      | [_] => rw [hrc] at hlen; simp at hlen
      | x :: y :: zs =>
        have hhead : x = ((b :: tail).getLast (by simp)).comp := by
          have h0 : (Strand.revcomp (a :: b :: tail))[0]'(by rw [hlen]; omega) = x := by
            simp [hrc]
          rw [Strand.getElem_revcomp] at h0
          rw [← h0]
          congr 1
          have hgl : (b :: tail).getLast (by simp) =
              (a :: b :: tail)[(a :: b :: tail).length - 1]'(by simp) := by
            rw [List.getLast_eq_getElem]
            simp
          rw [hgl]
          simp
        have hlast : (y :: zs).getLast (by simp) = a.comp := by
          have hfull : (x :: y :: zs).getLast (by simp) = (y :: zs).getLast (by simp) := rfl
          rw [← hfull]
          have hgl : (x :: y :: zs).getLast (by simp) =
              (Strand.revcomp (a :: b :: tail))[(Strand.revcomp (a :: b :: tail)).length - 1]'(by
                rw [hlen]; omega) := by
            rw [List.getLast_eq_getElem]
            simp [hrc]
          rw [hgl, Strand.getElem_revcomp]
          have hidx : (a :: b :: tail).length - 1 - ((Strand.revcomp (a :: b :: tail)).length - 1) = 0 := by
            rw [Strand.revcomp_length]; omega
          simp [hidx]
        have hst : stackSum (x :: y :: zs) = stackSum (a :: b :: tail) := by
          rw [← hrc, stackSum_revcomp]
        simp only [duplexThermo]
        rw [hst, hhead, hlast, initTerm_comp, initTerm_comp]
        cases initTerm a <;> cases initTerm ((b :: tail).getLast (by simp)) <;>
          cases stackSum (a :: b :: tail) <;>
          simp [ThermoInt.add_comm]

/-- Primer decomposition: 5' non-template tail + 3' template-binding core (both 5'→3'). -/
structure Primer where
  tail5 : Strand
  core3 : Strand
  deriving DecidableEq, Repr, BEq

namespace Primer

/-- Full 5'→3' oligonucleotide sequence as ordered for synthesis. -/
def fullOligo (p : Primer) : Strand := p.tail5 ++ p.core3

/-- Cycle-1 annealing thermodynamics MUST be computed on the 3' core ONLY (PRD Section 5 HARD rule). -/
def annealingThermo (p : Primer) : Option ThermoInt := duplexThermo p.core3

/-- Appending or modifying a 5' tail NEVER changes cycle-1 annealing thermodynamics. -/
theorem tail_does_not_affect_annealing_thermo (p : Primer) (newTail : Strand) :
    annealingThermo { p with tail5 := newTail } = annealingThermo p := rfl

/-- Hard rule: a primer core containing any ambiguous base is strictly rejected. -/
def hasDefiniteCore (p : Primer) : Bool := Strand.isDefinite p.core3

end Primer

end CloningSpec
