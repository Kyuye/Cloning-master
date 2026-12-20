import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Digestion

/-!
# Layer 4F: Site-Specific Recombination, Polymerase Chemistry, Annealed Oligos & BioBrick

Formalizes:
* **Gateway Cloning** (BP / LR / MultiSite): exact recombination algebra (`attB + attP ↔ attL + attR`),
  index orthogonality (`attB_i` never recombines with `attP_j` for `i ≠ j`), BP↔LR reversibility,
  and `ccdB` counterselection cassette elimination.
* **Cre-Lox / Flp-FRT & RMCE**: Direct-repeat excision with strict total base conservation,
  Inverted-repeat inversion with length preservation and involution, and heterospecific RMCE orthogonality.
* **Polymerase–Chemistry Coupling** (Deep Axiom 3): B-family proofreading stalling on `dU` (USER cloning),
  `Taq` 3'-A vs proofreading Blunt end generation, and `Add3A` restoration for TA cloning.
* **Annealed Oligo Duplex Cloning** (sgRNA / shRNA / Tag / Linker): exact core complementarity,
  CIP-vector phosphorylation requirement, and Pol III `TTTT` terminator check.
* **BioBrick RFC10 Idempotency**: XbaI + SpeI hybrid scar non-cleavability and outer Prefix/Suffix preservation.
-/

namespace CloningSpec

-- ---------------------------------------------------------------------------
-- Part 1: Gateway Cloning (BP / LR / MultiSite Recombination Algebra)
-- ---------------------------------------------------------------------------

/-- Gateway recombination site type. -/
inductive AttKind where
  | AttB | AttP | AttL | AttR
  deriving DecidableEq, Repr, BEq

/-- Indexed Gateway attachment site (e.g. `attB1` = `⟨AttB, 1⟩`, `attP2` = `⟨AttP, 2⟩`). -/
structure AttSite where
  kind : AttKind
  idx : Nat
  deriving DecidableEq, Repr, BEq

/-- Exact Gateway site-specific recombination rule (BP: `B × P → L × R`, LR: `L × R → B × P`).
    Sites with distinct indices NEVER cross-recombine. -/
def gatewayRecombine (a b : AttSite) : Option (AttSite × AttSite) :=
  if a.idx != b.idx then
    none
  else
    match a.kind, b.kind with
    | .AttB, .AttP => some (⟨.AttL, a.idx⟩, ⟨.AttR, a.idx⟩)
    | .AttP, .AttB => some (⟨.AttR, a.idx⟩, ⟨.AttL, a.idx⟩)
    | .AttL, .AttR => some (⟨.AttB, a.idx⟩, ⟨.AttP, a.idx⟩)
    | .AttR, .AttL => some (⟨.AttP, a.idx⟩, ⟨.AttB, a.idx⟩)
    | _, _ => none

/-- **Gateway Index Orthogonality Theorem**:
    `attB1` can NEVER recombine with `attP2` (or any site with `a.idx ≠ b.idx`),
    mathematically guaranteeing 100% directional cloning across BP, LR, and MultiSite chains. -/
theorem gateway_index_orthogonal (a b : AttSite) (hne : a.idx ≠ b.idx) :
    gatewayRecombine a b = none := by
  unfold gatewayRecombine
  simp [bne_iff_ne, hne]

/-- **BP ↔ LR Reversibility Theorem**:
    Running BP (`AttB_i × AttP_i → AttL_i × AttR_i`) followed by LR (`AttL_i × AttR_i → AttB_i × AttP_i`)
    recovers the exact original site pair (and symmetrically LR followed by BP). -/
theorem gateway_bp_lr_reversible (i : Nat) :
    gatewayRecombine ⟨.AttB, i⟩ ⟨.AttP, i⟩ = some (⟨.AttL, i⟩, ⟨.AttR, i⟩) ∧
    gatewayRecombine ⟨.AttL, i⟩ ⟨.AttR, i⟩ = some (⟨.AttB, i⟩, ⟨.AttP, i⟩) := by
  simp [gatewayRecombine]

/-- Two-site Gateway cassette exchange (e.g. BP reaction replacing `ccdB` in a donor vector
    with an `attB1-insert-attB2` PCR product, yielding an entry clone `attL1-insert-attL2`). -/
def gatewayCassetteSwap
    (insLeft insRight vecLeft vecRight : AttSite)
    (insertSeq ccdBCassette : Strand) : Option (AttSite × Strand × AttSite × Strand) :=
  match gatewayRecombine insLeft vecLeft, gatewayRecombine insRight vecRight with
  | some (outL, _), some (outR, _) =>
      -- `insertSeq` enters the vector; `ccdBCassette` is excised into the byproduct.
      some (outL, insertSeq, outR, ccdBCassette)
  | _, _ => none

/-- Reversed Gateway donor (`attB2` aligned to `attP1`) is strictly blocked by index orthogonality. -/
theorem gateway_inverted_orientation_blocked (ins ccdB : Strand) :
    gatewayCassetteSwap ⟨.AttB, 2⟩ ⟨.AttB, 1⟩ ⟨.AttP, 1⟩ ⟨.AttP, 2⟩ ins ccdB = none := by
  simp [gatewayCassetteSwap, gatewayRecombine]

/-- Correct BP orientation swaps `ccdB` for `insert` cleanly, producing `(attL1, insert, attL2)`. -/
theorem gateway_bp_forward_replaces_ccdb (ins ccdB : Strand) :
    gatewayCassetteSwap ⟨.AttB, 1⟩ ⟨.AttB, 2⟩ ⟨.AttP, 1⟩ ⟨.AttP, 2⟩ ins ccdB =
      some (⟨.AttL, 1⟩, ins, ⟨.AttL, 2⟩, ccdB) := by
  simp [gatewayCassetteSwap, gatewayRecombine]

-- ---------------------------------------------------------------------------
-- Part 2: Cre-Lox / Flp-FRT Orientation Algebra & RMCE Orthogonality
-- ---------------------------------------------------------------------------

/-- Orientation of a recombinase recognition site (`loxP` / `FRT`). -/
inductive RecombDir where
  | Fwd | Rev
  deriving DecidableEq, Repr

/-- DNA locus containing a payload flanked by two recombinase sites. -/
structure FlankedLocus where
  leftFlank : Strand
  leftSiteId : Nat
  leftDir : RecombDir
  payload : Strand
  rightSiteId : Nat
  rightDir : RecombDir
  rightFlank : Strand
  deriving DecidableEq, Repr

/-- Outcome of site-specific recombinase action (Cre or Flp). -/
inductive RecombOutcome where
  | NoReaction
  | Excised (remaining excisedCircle : Strand)
  | Inverted (result : FlankedLocus)
  deriving DecidableEq, Repr

/-- Exact Cre-Lox / Flp-FRT geometric action:
    * Heterospecific sites (`leftSiteId ≠ rightSiteId`, e.g. `loxP` vs `lox2272`): no intramolecular reaction.
    * Same-orientation homospecific sites (Direct repeats): **Excision** of `payload`.
    * Opposite-orientation homospecific sites (Inverted repeats): **Inversion** (`revcomp payload`). -/
def applyRecombinase (loc : FlankedLocus) : RecombOutcome :=
  if loc.leftSiteId != loc.rightSiteId then
    RecombOutcome.NoReaction
  else if loc.leftDir == loc.rightDir then
    RecombOutcome.Excised (loc.leftFlank ++ loc.rightFlank) loc.payload
  else
    RecombOutcome.Inverted { loc with payload := Strand.revcomp loc.payload }

/-- **RMCE Heterospecific Non-Cross-Reaction Theorem**:
    Distinct recombinase sites (`loxP = 0` vs `lox2272 = 1`) NEVER excise or invert the cassette. -/
theorem rmce_heterospecific_no_intramolecular_reaction (loc : FlankedLocus)
    (hdiff : loc.leftSiteId ≠ loc.rightSiteId) :
    applyRecombinase loc = RecombOutcome.NoReaction := by
  unfold applyRecombinase
  simp [bne_iff_ne, hdiff]

/-- **Cre-Lox Direct-Repeat Excision Base Conservation Theorem**:
    Excising a direct-flanked payload splits the molecule into `remaining` and `excisedCircle`
    while strictly conserving total base count. -/
theorem cre_direct_excision_conserves_bases (loc : FlankedLocus)
    (hsame : loc.leftSiteId = loc.rightSiteId)
    (hdir : loc.leftDir = loc.rightDir) :
    applyRecombinase loc = RecombOutcome.Excised (loc.leftFlank ++ loc.rightFlank) loc.payload ∧
    (loc.leftFlank ++ loc.rightFlank).length + loc.payload.length =
      loc.leftFlank.length + loc.payload.length + loc.rightFlank.length := by
  refine ⟨?_, ?_⟩
  · unfold applyRecombinase
    simp [hsame, hdir]
  · simp; omega

/-- **Cre-Lox Inverted-Repeat Length Preservation & Involution Theorem**:
    Inverting an opposite-flanked payload preserves total length, and applying Cre-Lox a second
    time restores the exact original locus (`revcomp (revcomp payload) = payload`). -/
theorem cre_inverted_length_and_involutive (loc : FlankedLocus)
    (hsame : loc.leftSiteId = loc.rightSiteId)
    (hopp : loc.leftDir ≠ loc.rightDir) :
    ∃ loc',
      applyRecombinase loc = RecombOutcome.Inverted loc' ∧
      loc'.payload.length = loc.payload.length ∧
      applyRecombinase loc' = RecombOutcome.Inverted loc := by
  let loc' : FlankedLocus := { loc with payload := Strand.revcomp loc.payload }
  have hneqBool : (loc.leftDir == loc.rightDir) = false := beq_eq_false_iff_ne.mpr hopp
  have hsameBool : (loc.leftSiteId != loc.rightSiteId) = false := by simp [hsame]
  refine ⟨loc', ?_, Strand.revcomp_length loc.payload, ?_⟩
  · unfold applyRecombinase
    simp only [hsameBool, hneqBool, Bool.false_eq_true, ↓reduceIte]; rfl
  · unfold applyRecombinase
    simp only [loc', hsameBool, hneqBool, Bool.false_eq_true, ↓reduceIte, Strand.revcomp_involutive]

-- ---------------------------------------------------------------------------
-- Part 3: Polymerase–Chemistry Coupling (Deep Axiom 3: USER dU & TA/Blunt)
-- ---------------------------------------------------------------------------

/-- DNA polymerase biochemical class. -/
inductive PolymeraseClass where
  | Taq                        -- Non-proofreading A-family: adds 3'-A, reads through dU
  | StandardProofreading       -- Archeal B-family (Q5/Phusion/KOD): Blunt ends, STALLS at dU!
  | UracilTolerantProofreading -- Engineered B-family (Q5U/Phusion U): Blunt ends, reads dU
  deriving DecidableEq, Repr, BEq

/-- Terminus geometry produced directly by PCR with this polymerase. -/
def polymeraseEndKind : PolymeraseClass → EndKind
  | PolymeraseClass.Taq => EndKind.Overhang3 [.A]
  | PolymeraseClass.StandardProofreading => EndKind.Blunt
  | PolymeraseClass.UracilTolerantProofreading => EndKind.Blunt

/-- True iff the polymerase can amplify primers containing deoxyuridine (`dU`) for USER cloning. -/
def polymeraseSupportsUracil : PolymeraseClass → Bool
  | PolymeraseClass.StandardProofreading => false
  | PolymeraseClass.Taq => true
  | PolymeraseClass.UracilTolerantProofreading => true

/-- Deep Axiom 3: Standard proofreading polymerases (Q5/Phusion/KOD) are strictly incompatible
    with `dU`-containing USER primers (uracil-stalling yields 0% amplicon). -/
theorem standard_proofreading_blocks_user_cloning :
    polymeraseSupportsUracil PolymeraseClass.StandardProofreading = false := rfl

/-- TA Cloning compatibility laws:
    * `Taq` PCR products directly pair with T-vectors (`Overhang3 [T]`).
    * Proofreading PCR products (`Blunt`) CANNOT pair with T-vectors until `Add3A` is applied. -/
theorem ta_cloning_polymerase_laws :
    let tVecEnd : EndState := ⟨EndKind.Overhang3 [.T], true, true⟩
    let taqEnd  : EndState := ⟨polymeraseEndKind PolymeraseClass.Taq, false, true⟩
    let pfEnd   : EndState := ⟨polymeraseEndKind PolymeraseClass.StandardProofreading, false, true⟩
    EndState.ligateCompat LigateMode.NickTolerant tVecEnd taqEnd = true ∧
    EndState.ligateCompat LigateMode.NickTolerant tVecEnd pfEnd = false ∧
    EndState.ligateCompat LigateMode.NickTolerant tVecEnd (pfEnd.modify EndModOp.Add3A) = true := by
  decide

/-- Directional TOPO (TOPO-D) 5'-`CACC` prefix requirement. -/
def isValidTopoDForwardTail (tail5 : Strand) : Bool :=
  tail5.take 4 == [.C, .A, .C, .C]

-- ---------------------------------------------------------------------------
-- Part 4: Annealed Oligo Duplex Cloning (sgRNA / shRNA / Tag / Linker)
-- ---------------------------------------------------------------------------

/-- Construct a dsDNA insert directly by annealing two synthetic single-stranded oligos:
    `top = topOh5 ++ topCore` and `bot = botOh5 ++ botCore` (both 5'→3').
    Succeeds iff the interior cores are exact definite reverse complements (`topCore = revcomp botCore`). -/
def annealOligoDuplex (topOh5 topCore botOh5 botCore : Strand)
    (top5P bot5P : Bool) : Option DsFragment :=
  if topCore.isEmpty || !Strand.isDefinite topCore || !Strand.isDefinite topOh5 ||
      !Strand.isDefinite botOh5 || topCore != Strand.revcomp botCore then
    none
  else
    some {
      core := topCore
      left := ⟨if topOh5.isEmpty then EndKind.Blunt else EndKind.Overhang5 topOh5, top5P, true⟩
      right := ⟨if botOh5.isEmpty then EndKind.Blunt else EndKind.Overhang5 botOh5, bot5P, true⟩
      methyl := MethylSource.InVitroUnmethylated
    }

/-- Standard unphosphorylated annealed synthetic oligos (`top5P = false, bot5P = false`)
    can NEVER ligate into a CIP-dephosphorylated vector! -/
theorem unphos_annealed_oligo_blocked_by_cip_vector
    (topOh5 topCore botOh5 botCore : Strand) (frag : DsFragment) (vecEnd : EndState) (mode : LigateMode)
    (hanneal : annealOligoDuplex topOh5 topCore botOh5 botCore false false = some frag) :
    EndState.ligateCompat mode (vecEnd.modify EndModOp.CIP) frag.left = false ∧
    EndState.ligateCompat mode frag.right (vecEnd.modify EndModOp.CIP) = false := by
  unfold annealOligoDuplex at hanneal
  split at hanneal
  · contradiction
  · injection hanneal with hfrag
    subst hfrag
    constructor
    · exact EndState.cip_and_unphos_cannot_ligate mode vecEnd _ rfl
    · rw [EndState.ligateCompat_symm]
      exact EndState.cip_and_unphos_cannot_ligate mode vecEnd _ rfl

/-- Pol III (U6/H1) sgRNA/shRNA safety predicate: forbids internal `TTTT` early transcription terminator. -/
def polIIIGuideSafe (guideCore : Strand) : Bool :=
  !containsExactSubseq guideCore [.T, .T, .T, .T]

-- ---------------------------------------------------------------------------
-- Part 5: BioBrick RFC10 Idempotency Verification
-- ---------------------------------------------------------------------------

/-- BioBrick SpeI (`A^CTAGT`) + XbaI (`T^CTAGA`) standard assembly produces the 6-bp hybrid scar
    `ACTAGA` (or `TCTAGT`), which is cleaved by NEITHER XbaI NOR SpeI, keeping the outer
    BioBrick Prefix/Suffix strictly idempotent for subsequent assembly rounds! -/
theorem example_biobrick_rfc10_scar_idempotent :
    let speI : Enzyme := { name := "SpeI", site := [.A, .C, .T, .A, .G, .T],
                           topCut := 1, botCut := 5, minFlank := 4 }
    let speRight := EndState.mk (EndKind.Overhang5 [.C, .T, .A, .G]) true true
    let xbaLeft  := EndState.mk (EndKind.Overhang5 [.C, .T, .A, .G]) true true
    let partA : DsFragment := ⟨[.A], ⟨EndKind.Blunt, true, true⟩, speRight, .InVitroUnmethylated⟩
    let partB : DsFragment := ⟨[.A], xbaLeft, ⟨EndKind.Blunt, true, true⟩, .InVitroUnmethylated⟩
    let scar : Strand := [.A, .C, .T, .A, .G, .A]
    (DsFragment.ligate LigateMode.FullSeal partA partB).map (·.core) = some scar ∧
    countLinearSites scar speI = 0 ∧
    countLinearSites scar Enzyme.xbaI = 0 := by
  decide

end CloningSpec
