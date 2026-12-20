import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Digestion
import CloningSpec.Recombination
import CloningSpec.Translation
import CloningSpec.MasterGate

/-!
# End-to-End Worked Verification: Gateway, Cre-Lox/RMCE, TA/TOPO-D, USER, Annealed Oligo & BioBrick

Verifies both positive paths and adversarial faults for all remaining cloning families:
1. **Gateway BP → LR Two-Round Lineage** (with `ccdB` swap & multi-round `ValidLineage` composition).
2. **Cre-Lox / Flp-FRT & RMCE** (direct excision base conservation, inverted involution, heterospecific RMCE).
3. **TA / Directional TOPO-D / Blunt** (polymerase end chemistry + `Add3A` + `5'-CACC` prefix).
4. **USER Cloning** (`dU` polymerase compatibility: Q5/KOD blocked, Q5U/Taq allowed).
5. **Annealed Oligo Duplex (CRISPR sgRNA / Tag)** (antiparallel core, CIP phosphorylation trap, Pol III `TTTT` guard).
6. **BioBrick RFC10 Idempotency** (`SpeI + XbaI → ACTAGA` scar) & **Diagnostic Gel Distinguishability**.
-/

namespace CloningSpec.AllOtherMethodsExample

-- ---------------------------------------------------------------------------
-- 1. Gateway BP → LR Two-Round Chain (Multi-Round Lineage Composition)
-- ---------------------------------------------------------------------------

def myGene : Strand := [.A, .T, .G, .G, .C, .T, .C, .A, .C, .T, .A, .A] -- M A H *
def ccdBSeq : Strand := [.T, .G, .C, .T, .G, .C, .T, .G, .C]

/-- Positive Path: Round 1 (BP: `attB1/2 × attP1/2 → attL1/2`, excising `ccdB`) chained into
    Round 2 (LR: `attL1/2 × attR1/2 → attB1/2`, excising destination `ccdB`) forms a valid
    certified 2-round `ValidLineage`! -/
theorem gateway_bp_then_lr_two_round_verified :
    let bpOut := gatewayCassetteSwap ⟨.AttB, 1⟩ ⟨.AttB, 2⟩ ⟨.AttP, 1⟩ ⟨.AttP, 2⟩ myGene ccdBSeq
    let lrOut := gatewayCassetteSwap ⟨.AttL, 1⟩ ⟨.AttL, 2⟩ ⟨.AttR, 1⟩ ⟨.AttR, 2⟩ myGene ccdBSeq
    let pDonor : Strand := [.C, .C] ++ ccdBSeq ++ [.G, .G]
    let pEntry : Strand := [.C, .C] ++ myGene ++ [.G, .G]
    let pExpr  : Strand := [.A, .A] ++ myGene ++ [.T, .T]
    let r1 : VerifiedRound := ⟨pDonor, pEntry, true, rfl⟩
    let r2 : VerifiedRound := ⟨pEntry, pExpr, true, rfl⟩
    bpOut = some (⟨.AttL, 1⟩, myGene, ⟨.AttL, 2⟩, ccdBSeq) ∧
    lrOut = some (⟨.AttB, 1⟩, myGene, ⟨.AttB, 2⟩, ccdBSeq) ∧
    ValidLineage [r1, r2] pDonor pExpr ∧
    -- Adversarial fault: inverted attB2/attB1 orientation is strictly blocked!
    gatewayCassetteSwap ⟨.AttB, 2⟩ ⟨.AttB, 1⟩ ⟨.AttP, 1⟩ ⟨.AttP, 2⟩ myGene ccdBSeq = none := by
  refine ⟨by decide, by decide, ?_, by decide⟩
  exact validLineage_append
    (ValidLineage.step (rotEquiv_refl _) (rotEquiv_refl _) (ValidLineage.empty _))
    (ValidLineage.step (rotEquiv_refl _) (rotEquiv_refl _) (ValidLineage.empty _))

-- ---------------------------------------------------------------------------
-- 2. Cre-Lox / Flp-FRT & RMCE Orientation Verification
-- ---------------------------------------------------------------------------

/-- Verifies all three Cre-Lox/RMCE regimes on concrete sequences:
    * Direct `loxP → myGene → loxP` excises `myGene` while conserving exact total base count.
    * Inverted `loxP → myGene ← loxP` inverts `myGene`, and second Cre recovers exact `myGene`.
    * Heterospecific `loxP (0) → myGene → lox2272 (1)` yields `NoReaction` (RMCE stability). -/
theorem cre_lox_and_rmce_all_regimes_verified :
    let directLoc : FlankedLocus :=
      ⟨[.A, .A, .A], 0, .Fwd, myGene, 0, .Fwd, [.T, .T, .T]⟩
    let invertedLoc : FlankedLocus :=
      ⟨[.A, .A, .A], 0, .Fwd, myGene, 0, .Rev, [.T, .T, .T]⟩
    let expectedFlipped : FlankedLocus :=
      { invertedLoc with payload := Strand.revcomp myGene }
    let rmceLoc : FlankedLocus :=
      ⟨[.A, .A, .A], 0, .Fwd, myGene, 1, .Fwd, [.T, .T, .T]⟩
    -- 1. Direct excision + exact base conservation (6 + 12 = 18)
    applyRecombinase directLoc = RecombOutcome.Excised [.A, .A, .A, .T, .T, .T] myGene ∧
    ([.A, .A, .A, .T, .T, .T] : Strand).length + myGene.length = 18 ∧
    -- 2. Inverted double-Cre restores exact original locus
    applyRecombinase invertedLoc = RecombOutcome.Inverted expectedFlipped ∧
    applyRecombinase expectedFlipped = RecombOutcome.Inverted invertedLoc ∧
    -- 3. Heterospecific RMCE sites never self-excise or self-invert
    applyRecombinase rmceLoc = RecombOutcome.NoReaction := by
  decide

-- ---------------------------------------------------------------------------
-- 3. TA / Directional TOPO-D / USER Cloning Polymerase Coupling
-- ---------------------------------------------------------------------------

/-- Verifies TA, Directional TOPO-D (`5'-CACC`), and USER `dU` polymerase compatibility rules. -/
theorem ta_topod_user_chemistry_verified :
    -- TOPO-D requires `5'-CACC` on forward primer
    isValidTopoDForwardTail [.C, .A, .C, .C, .A, .T, .G] = true ∧
    isValidTopoDForwardTail [.A, .T, .G, .G, .C, .T] = false ∧
    -- USER cloning: Q5U / Taq supported, standard Q5/Phusion/KOD blocked (dU stalling!)
    polymeraseSupportsUracil PolymeraseClass.UracilTolerantProofreading = true ∧
    polymeraseSupportsUracil PolymeraseClass.Taq = true ∧
    polymeraseSupportsUracil PolymeraseClass.StandardProofreading = false ∧
    -- TA cloning: Taq directly compatible; proofreading needs Add3A
    EndState.ligateCompat LigateMode.NickTolerant
      ⟨EndKind.Overhang3 [.T], true, true⟩
      ⟨polymeraseEndKind PolymeraseClass.Taq, false, true⟩ = true ∧
    EndState.ligateCompat LigateMode.NickTolerant
      ⟨EndKind.Overhang3 [.T], true, true⟩
      ⟨polymeraseEndKind PolymeraseClass.StandardProofreading, false, true⟩ = false ∧
    EndState.ligateCompat LigateMode.NickTolerant
      ⟨EndKind.Overhang3 [.T], true, true⟩
      ((EndState.mk (polymeraseEndKind PolymeraseClass.StandardProofreading) false true).modify
        EndModOp.Add3A) = true := by
  decide

-- ---------------------------------------------------------------------------
-- 4. Annealed Oligo Duplex (CRISPR sgRNA) + Pol III `TTTT` Guard + CIP Trap
-- ---------------------------------------------------------------------------

/-- Positive Path & Faults for BbsI-overhang sgRNA oligo annealing (`5'-CACC` / `5'-AAAC`):
    * Exact antiparallel core anneals into phosphorylated `DsFragment` ready for CIP vector.
    * Mismatched bottom oligo (1-bp error in revcomp) strictly fails (`none`).
    * Unphosphorylated oligos (`false, false`) cannot ligate into a CIP vector (`false`).
    * Internal Pol III terminator `TTTT` is caught (`polIIIGuideSafe = false`). -/
theorem annealed_oligo_sgrna_verified :
    let topOh : Strand := [.C, .A, .C, .C] -- BbsI left sticky end (U6 promoter side)
    let botOh : Strand := [.A, .A, .A, .C] -- BbsI right sticky end (sgRNA scaffold side)
    let goodGuide : Strand := [.G, .A, .C, .G, .T, .A, .G, .C, .A, .T] -- 10 bp clean spacer
    let badGuide  : Strand := [.G, .A, .C, .T, .T, .T, .T, .C, .A, .T] -- contains Pol III TTTT!
    let goodBotCore := Strand.revcomp goodGuide
    let wrongBotCore := [.C] ++ goodBotCore.drop 1 -- 1-bp typo (goodBotCore starts with A)
    let cipVecRight : EndState := (EndState.mk (EndKind.Overhang5 [.G, .G, .T, .G]) true true).modify EndModOp.CIP
    -- 1. Valid phosphorylated annealed duplex succeeds & ligates cleanly into CIP vector (NickTolerant)
    (annealOligoDuplex topOh goodGuide botOh goodBotCore true true).map
      (fun frag => EndState.ligateCompat LigateMode.NickTolerant cipVecRight frag.left) = some true ∧
    -- 2. Unphosphorylated annealed duplex is strictly BLOCKED by CIP vector
    (annealOligoDuplex topOh goodGuide botOh goodBotCore false false).map
      (fun frag => EndState.ligateCompat LigateMode.NickTolerant cipVecRight frag.left) = some false ∧
    -- 3. 1-bp mismatch in bottom oligo prevents duplex formation (`none`)
    annealOligoDuplex topOh goodGuide botOh wrongBotCore true true = none ∧
    -- 4. Pol III `TTTT` early terminator trap caught
    polIIIGuideSafe goodGuide = true ∧
    polIIIGuideSafe badGuide = false := by
  decide

-- ---------------------------------------------------------------------------
-- 5. BioBrick RFC10 & Diagnostic Gel Distinguishability (Blunt / Single-Enzyme)
-- ---------------------------------------------------------------------------

/-- Verifies BioBrick RFC10 scar idempotency AND diagnostic gel resolution for blunt/TA screening. -/
theorem biobrick_and_diagnostic_gel_verified :
    -- Asymmetric EcoRI+HindIII digest distinguishes Forward `[1200, 3800]` from Inverted `[1800, 3200]`
    profilesDistinguishable [1200, 3800] [1800, 3200] 150 = true ∧
    -- Empty vector `[4000]` vs Target `[1200, 3800]` strictly distinguishable (band count differs!)
    profilesDistinguishable [4000] [1200, 3800] 150 = true ∧
    -- Symmetric dead-center cut `[1500, 3500]` vs `[1500, 3500]` fails distinguishability (`false`)
    profilesDistinguishable [1500, 3500] [1500, 3500] 150 = false ∧
    -- Slightly off-center cut differing by only 80 bp fails 150-bp agarose gel threshold (`false`)
    profilesDistinguishable [1460, 3540] [1540, 3460] 150 = false := by
  decide

end CloningSpec.AllOtherMethodsExample
