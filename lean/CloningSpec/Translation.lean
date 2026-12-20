import CloningSpec.Base
import CloningSpec.Topology

/-!
# Layer 5A: Standard 64-Codon Translation, Reading-Frame Preservation & ORF Boundaries

Formalizes:
* Complete 64-codon standard genetic code (`translateCodon`, `translate`) with strict handling
  of ambiguous IUPAC codes (`AminoAcid.Ambiguous`).
* **Codon-Aligned Concatenation Theorem** (`translate_append_in_frame`):
  When `s1.length % 3 = 0`, `translate (s1 ++ s2) = translate s1 ++ translate s2`.
* **In-Frame Fusion & Tag Preservation Theorem** (`in_frame_fusion_preserves_protein`):
  Inserting an in-frame payload (linker + tag / fusion domain) at a codon boundary preserves
  every upstream and downstream residue with zero frameshift.
* **Premature Stop Non-Introduction Theorem** (`in_frame_fusion_no_premature_stop`).
* **PRD T23 (Synonymous Substitution Non-Equivalence)**: identical protein translation does NOT
  imply DNA equality; a silent codon change is still a base-level mismatch.
* **Translation Boundary Invariants (Counterexample 7)**: E. coli RBS–ATG spacing (5–9 bp)
  and C-terminal tag stop-codon replacement.
-/

namespace CloningSpec

/-- Standard 20 amino acids plus `Stop` and `Ambiguous` (for codons containing IUPAC ambiguity). -/
inductive AminoAcid where
  | A | R | N | D | C | Q | E | G | H | I
  | L | K | M | F | P | S | T | W | Y | V
  | Stop | Ambiguous
  deriving DecidableEq, Repr

/-- Standard genetic code table across all 64 definite codons. -/
def translateCodon (b1 b2 b3 : Iupac) : AminoAcid :=
  match b1, b2, b3 with
  -- T**
  | .T, .T, .T | .T, .T, .C => .F
  | .T, .T, .A | .T, .T, .G => .L
  | .T, .C, .T | .T, .C, .C | .T, .C, .A | .T, .C, .G => .S
  | .T, .A, .T | .T, .A, .C => .Y
  | .T, .A, .A | .T, .A, .G => .Stop
  | .T, .G, .T | .T, .G, .C => .C
  | .T, .G, .A => .Stop
  | .T, .G, .G => .W
  -- C**
  | .C, .T, .T | .C, .T, .C | .C, .T, .A | .C, .T, .G => .L
  | .C, .C, .T | .C, .C, .C | .C, .C, .A | .C, .C, .G => .P
  | .C, .A, .T | .C, .A, .C => .H
  | .C, .A, .A | .C, .A, .G => .Q
  | .C, .G, .T | .C, .G, .C | .C, .G, .A | .C, .G, .G => .R
  -- A**
  | .A, .T, .T | .A, .T, .C | .A, .T, .A => .I
  | .A, .T, .G => .M
  | .A, .C, .T | .A, .C, .C | .A, .C, .A | .A, .C, .G => .T
  | .A, .A, .T | .A, .A, .C => .N
  | .A, .A, .A | .A, .A, .G => .K
  | .A, .G, .T | .A, .G, .C => .S
  | .A, .G, .A | .A, .G, .G => .R
  -- G**
  | .G, .T, .T | .G, .T, .C | .G, .T, .A | .G, .T, .G => .V
  | .G, .C, .T | .G, .C, .C | .G, .C, .A | .G, .C, .G => .A
  | .G, .A, .T | .G, .A, .C => .D
  | .G, .A, .A | .G, .A, .G => .E
  | .G, .G, .T | .G, .G, .C | .G, .G, .A | .G, .G, .G => .G
  | _, _, _ => .Ambiguous

/-- Translate a 5'→3' DNA strand into codons (groups of 3 bases from index 0). -/
def translate : Strand → List AminoAcid
  | b1 :: b2 :: b3 :: rest => translateCodon b1 b2 b3 :: translate rest
  | _ => []

/-- True iff the strand length is an exact multiple of 3 (whole number of codons). -/
def isInFrame (s : Strand) : Bool :=
  s.length % 3 == 0

/-- True iff the translated amino-acid list contains NO `Stop` codon anywhere. -/
def hasNoStop (aas : List AminoAcid) : Bool :=
  aas.all (fun aa => aa != AminoAcid.Stop)

/-- True iff `Stop` appears strictly before the final codon of the CDS. -/
def hasPrematureStop (cds : Strand) : Bool :=
  let aas := translate cds
  match aas.reverse with
  | [] => false
  | _ :: earlierRev => earlierRev.any (fun aa => aa == AminoAcid.Stop)

/-- Exact length law: `translate s` produces `s.length / 3` amino acids. -/
theorem translate_length (s : Strand) : (translate s).length = s.length / 3 := by
  match s with
  | [] => rfl
  | [_] => simp [translate]
  | [_, _] => simp [translate]
  | b1 :: b2 :: b3 :: rest =>
    simp only [translate, List.length_cons]
    rw [translate_length rest]
    omega

/-- **Codon-Aligned Concatenation Theorem**:
    When `s1` is an exact multiple of 3 bases (`s1.length % 3 = 0`), translation distributes
    homomorphically over concatenation: `translate (s1 ++ s2) = translate s1 ++ translate s2`. -/
theorem translate_append_in_frame (s1 s2 : Strand) (hmod : s1.length % 3 = 0) :
    translate (s1 ++ s2) = translate s1 ++ translate s2 := by
  match s1 with
  | [] => rfl
  | [_] => simp at hmod
  | [_, _] => simp at hmod
  | b1 :: b2 :: b3 :: rest =>
    have hrest : rest.length % 3 = 0 := by simp at hmod; omega
    simp only [List.cons_append, translate, List.cons.injEq, true_and]
    exact translate_append_in_frame rest s2 hrest

/-- **In-Frame Fusion & Tag Preservation Theorem**:
    Inserting an in-frame `payload` (`linker ++ tag` or fusion domain) at a codon boundary
    `pref` (`pref.length % 3 = 0 ∧ payload.length % 3 = 0`) yields the EXACT concatenated protein
    `translate pref ++ translate payload ++ translate suff` with ZERO downstream frameshift! -/
theorem in_frame_fusion_preserves_protein
    (pref payload suff : Strand)
    (hpref : pref.length % 3 = 0)
    (hpay : payload.length % 3 = 0) :
    translate (pref ++ payload ++ suff) =
      translate pref ++ translate payload ++ translate suff := by
  have h1 : (pref ++ payload).length % 3 = 0 := by simp; omega
  rw [translate_append_in_frame (pref ++ payload) suff h1,
      translate_append_in_frame pref payload hpref]

/-- **Frameshift Detection Theorem**:
    An insertion whose length is NOT a multiple of 3 ALWAYS breaks the total codon-multiple
    invariant of an in-frame CDS (`(pref ++ badIns ++ suff).length % 3 ≠ 0`). -/
theorem out_of_frame_insertion_breaks_frame
    (pref badIns suff : Strand)
    (hcds : (pref ++ suff).length % 3 = 0)
    (hbad : badIns.length % 3 ≠ 0) :
    (pref ++ badIns ++ suff).length % 3 ≠ 0 := by
  simp at hcds ⊢
  omega

/-- **Premature-Stop-Free Fusion Theorem**:
    If `pref` and `payload` are in-frame and stop-free, and `suff` contains no stop codons
    (e.g. interior coding sequence before the terminal stop), then `pref ++ payload ++ suff`
    contains NO internal stop codons. -/
theorem in_frame_fusion_stop_free
    (pref payload suff : Strand)
    (hpref : pref.length % 3 = 0)
    (hpay : payload.length % 3 = 0)
    (hs1 : hasNoStop (translate pref) = true)
    (hs2 : hasNoStop (translate payload) = true)
    (hs3 : hasNoStop (translate suff) = true) :
    hasNoStop (translate (pref ++ payload ++ suff)) = true := by
  rw [in_frame_fusion_preserves_protein pref payload suff hpref hpay]
  simp only [hasNoStop, List.all_append] at hs1 hs2 hs3 ⊢
  rw [hs1, hs2, hs3]
  rfl

/-- **PRD T23 (Synonymous Substitution Is Still a DNA Mismatch)**:
    `ATGGCTGCTTAA` and `ATGGCCGCCTAA` encode the EXACT SAME protein `[M, A, A, Stop]`,
    yet they are NOT equal DNA sequences (and NOT rotationally equivalent).
    Exact-target cloning validation MUST reject silent codon drift. -/
theorem example_synonymous_substitution_is_still_dna_mismatch :
    let wt     : Strand := [.A, .T, .G, .G, .C, .T, .G, .C, .T, .T, .A, .A]
    let silent : Strand := [.A, .T, .G, .G, .C, .C, .G, .C, .C, .T, .A, .A]
    translate wt = translate silent ∧
    translate wt = [.M, .A, .A, .Stop] ∧
    wt ≠ silent := by
  decide

/-- Counterexample 7 guard: E. coli Shine-Dalgarno (RBS) to start-codon spacing window (5–9 bp). -/
def rbsSpacingValid (spacerLen : Nat) : Bool :=
  5 ≤ spacerLen && spacerLen ≤ 9

/-- Counterexample 7 guard: C-terminal tag fusion replaces the original terminal stop codon
    rather than leaving it upstream of the tag (which would silently prevent tag translation). -/
def appendCTermTag (cdsWithStop tag : Strand) : Option Strand :=
  if cdsWithStop.length < 3 || cdsWithStop.length % 3 != 0 || tag.length % 3 != 0 then
    none
  else
    let body := cdsWithStop.take (cdsWithStop.length - 3)
    let origStop := cdsWithStop.drop (cdsWithStop.length - 3)
    if translate origStop == [AminoAcid.Stop] && hasNoStop (translate tag) then
      some (body ++ tag ++ origStop)
    else
      none

/-- Verified C-terminal tag replacement: original stop is moved AFTER the tag so the entire
    fusion protein translates cleanly without premature termination. -/
theorem example_cterm_tag_moves_stop_codon :
    let cds : Strand := [.A, .T, .G, .G, .C, .T, .T, .A, .A] -- M A *
    let tag : Strand := [.C, .A, .C, .C, .A, .C]             -- H H
    appendCTermTag cds tag = some [.A, .T, .G, .G, .C, .T, .C, .A, .C, .C, .A, .C, .T, .A, .A] ∧
    translate [.A, .T, .G, .G, .C, .T, .C, .A, .C, .C, .A, .C, .T, .A, .A] =
      [.M, .A, .H, .H, .Stop] ∧
    hasPrematureStop [.A, .T, .G, .G, .C, .T, .C, .A, .C, .C, .A, .C, .T, .A, .A] = false := by
  decide

end CloningSpec
