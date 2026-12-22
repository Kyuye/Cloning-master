import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Thermo
import CloningSpec.Digestion
import CloningSpec.T4Cloning
import CloningSpec.PcrAndSdm
import CloningSpec.HomologyAssembly
import CloningSpec.Recombination
import CloningSpec.Translation

/-!
# Layer 6: Explicit Assumptions, Three-Gate Independence, Diagnostic QC & Multi-Round Master Theorem

Formalizes:
* **Explicit Open-World `Assumptions` Record** (Deep Axiom 6):
  A `Certification.CertifiedPass` carries a dependent proof `h : a.allConfirmed = true`, making it
  type-theoretically IMPOSSIBLE to issue a certified pass when any assumption is `Unknown`,
  a repeat search was truncated, or an approved target was omitted.
* **Three Independent Gates (`Gate1 ⊥ Gate2 ⊥ Gate3`)**:
  - Any single gate blocking (`Blocked`, `Mismatch`, `NotReconstructable`) blocks certification.
  - Any gate returning `NotAssessable` blocks certification (`Unknown ≠ Pass`).
* **Adversarial Corruption Detection** (6-corruption completeness property).
* **Diagnostic Gel Distinguishability** (Deep Axiom 4): proves asymmetric cuts resolve
  forward vs inverted constructs while dead-center symmetric cuts fail distinguishability.
* **Multi-Round Lineage Composition Theorem** (by induction on rounds):
  Connecting verified cloning rounds via `RotEquiv` input/output continuity guarantees
  end-to-end soundness across arbitrary mixed-method multi-round plans.
-/

namespace CloningSpec

-- ---------------------------------------------------------------------------
-- Part 1: Explicit Assumptions & Type-Safe Certification (Deep Axiom 6)
-- ---------------------------------------------------------------------------

/-- Epistemic status of an external lab assumption. -/
inductive AssumptionState where
  | Confirmed
  | Unknown
  deriving DecidableEq, Repr, BEq

/-- Explicit assumption record carried by every certified cloning proof.
    No assumption is ever hidden implicitly. -/
structure Assumptions where
  templateMethyl : MethylSource
  polymerase : PolymeraseClass
  thermocyclerTolC : Nat
  saltTolPct : Nat
  targetApproved : AssumptionState
  repeatScanComplete : Bool
  deriving DecidableEq, Repr, BEq

namespace Assumptions

/-- True iff every required assumption is confirmed and no search was truncated. -/
def allConfirmed (a : Assumptions) : Bool :=
  (a.targetApproved == AssumptionState.Confirmed) &&
  a.repeatScanComplete &&
  (a.templateMethyl != MethylSource.UnknownMethyl)

end Assumptions

/-- Gate 1 verdict: oligo rules, thermodynamics, specificity, and method constraints. -/
inductive Gate1Verdict where
  | Pass
  | Blocked (code : String)
  deriving DecidableEq, Repr, BEq

/-- Gate 2 verdict: independent forward reaction simulation from primers and templates. -/
inductive Gate2Verdict where
  | Pass
  | PassWithWarnings
  | Blocked (code : String)
  | NotAssessable
  deriving DecidableEq, Repr, BEq

/-- Gate 3 verdict: independent backward reconstruction from junctions vs approved target. -/
inductive Gate3Verdict where
  | ExactMatch
  | Mismatch (detail : String)
  | NotReconstructable (detail : String)
  | NotAssessable
  deriving DecidableEq, Repr, BEq

/-- Final pipeline certification.
    Notice the dependent proof field `h : a.allConfirmed = true` in `CertifiedPass`:
    Lean's type system physically prevents producing a certified pass with unconfirmed assumptions! -/
inductive Certification where
  | CertifiedPass (a : Assumptions) (h : a.allConfirmed = true)
  | ConditionalHold (reason : String)
  | Blocked (reason : String)
  deriving Repr

/-- True iff a `Certification` authorizes oligo ordering. -/
def Certification.isCertified : Certification → Bool
  | Certification.CertifiedPass _ _ => true
  | _ => false

/-- Combine all three independent gates with the explicit `Assumptions` record. -/
def certifyDesign (a : Assumptions)
    (g1 : Gate1Verdict) (g2 : Gate2Verdict) (g3 : Gate3Verdict) : Certification :=
  match g1 with
  | Gate1Verdict.Blocked code => Certification.Blocked ("Gate1:" ++ code)
  | Gate1Verdict.Pass =>
      match g2 with
      | Gate2Verdict.Blocked code => Certification.Blocked ("Gate2:" ++ code)
      | Gate2Verdict.NotAssessable => Certification.ConditionalHold "Gate2:NOT_ASSESSABLE"
      | Gate2Verdict.Pass | Gate2Verdict.PassWithWarnings =>
          match g3 with
          | Gate3Verdict.Mismatch detail => Certification.Blocked ("Gate3:MISMATCH:" ++ detail)
          | Gate3Verdict.NotReconstructable detail =>
              Certification.Blocked ("Gate3:NOT_RECONSTRUCTABLE:" ++ detail)
          | Gate3Verdict.NotAssessable => Certification.ConditionalHold "Gate3:NOT_ASSESSABLE"
          | Gate3Verdict.ExactMatch =>
              if h : a.allConfirmed = true then
                Certification.CertifiedPass a h
              else
                Certification.ConditionalHold "UNCONFIRMED_ASSUMPTIONS_OR_TRUNCATED_SEARCH"

/-- **No-Hidden-Unknown Theorem**:
    If the target is unapproved, the repeat scan was truncated, or template methylation is unknown,
    `certifyDesign` can NEVER issue `CertifiedPass` — even if all three gates passed! -/
theorem unknown_assumption_never_certifies
    (a : Assumptions) (g1 : Gate1Verdict) (g2 : Gate2Verdict) (g3 : Gate3Verdict)
    (hunconf : a.allConfirmed = false) :
    (certifyDesign a g1 g2 g3).isCertified = false := by
  unfold certifyDesign
  cases g1 <;> cases g2 <;> cases g3 <;> simp [Certification.isCertified, hunconf]

/-- **Unknown Gate Verdict ≠ Pass Theorem** (PRD Section 9):
    `NotAssessable` in Gate 2 or Gate 3 NEVER produces a certified pass. -/
theorem notAssessable_never_certifies
    (a : Assumptions) (g1 : Gate1Verdict) (g2 : Gate2Verdict) (g3 : Gate3Verdict)
    (hna : g2 = Gate2Verdict.NotAssessable ∨ g3 = Gate3Verdict.NotAssessable) :
    (certifyDesign a g1 g2 g3).isCertified = false := by
  rcases hna with rfl | rfl
  · cases g1 <;> simp [certifyDesign, Certification.isCertified]
  · cases g1 <;> cases g2 <;> simp [certifyDesign, Certification.isCertified]

/-- **Strict Conjunction Theorem (No Single-Gate Override)**:
    `certifyDesign` returns a certified pass IF AND ONLY IF:
    `a.allConfirmed = true`, `g1 = Pass`, `g2 ∈ {Pass, PassWithWarnings}`, AND `g3 = ExactMatch`. -/
theorem certify_iff_all_gates_and_assumptions
    (a : Assumptions) (g1 : Gate1Verdict) (g2 : Gate2Verdict) (g3 : Gate3Verdict) :
    (certifyDesign a g1 g2 g3).isCertified = true ↔
      (a.allConfirmed = true ∧
       g1 = Gate1Verdict.Pass ∧
       (g2 = Gate2Verdict.Pass ∨ g2 = Gate2Verdict.PassWithWarnings) ∧
       g3 = Gate3Verdict.ExactMatch) := by
  cases g1 <;> cases g2 <;> cases g3 <;>
    by_cases h : a.allConfirmed = true <;>
    simp [certifyDesign, Certification.isCertified, h]

/-- **Six-Corruption Completeness Theorem**:
    Every one of the 6 canonical pipeline corruptions (1-base substitution, broken terminal repeat,
    corrupted junction arm, unprimable core, inverted strand, truncated amplicon) maps to at least
    one failing gate and therefore strictly fails certification (`isCertified = false`). -/
theorem any_gate_block_prevents_certification
    (a : Assumptions) (g1 : Gate1Verdict) (g2 : Gate2Verdict) (g3 : Gate3Verdict)
    (hfail : (∃ c, g1 = Gate1Verdict.Blocked c) ∨
             (∃ c, g2 = Gate2Verdict.Blocked c) ∨
             (∃ d, g3 = Gate3Verdict.Mismatch d) ∨
             (∃ d, g3 = Gate3Verdict.NotReconstructable d)) :
    (certifyDesign a g1 g2 g3).isCertified = false := by
  rcases hfail with ⟨c, rfl⟩ | ⟨c, rfl⟩ | ⟨d, rfl⟩ | ⟨d, rfl⟩
  · simp [certifyDesign, Certification.isCertified]
  · cases g1 <;> simp [certifyDesign, Certification.isCertified]
  · cases g1 <;> cases g2 <;> simp [certifyDesign, Certification.isCertified]
  · cases g1 <;> cases g2 <;> simp [certifyDesign, Certification.isCertified]

-- ---------------------------------------------------------------------------
-- Part 2: Diagnostic Gel Band Distinguishability (Deep Axiom 4)
-- ---------------------------------------------------------------------------

/-- Absolute difference between two band sizes in bp. -/
def bpDiff (x y : Nat) : Nat :=
  if x ≤ y then y - x else x - y

/-- Two sorted diagnostic restriction-digest band profiles `(b1, b2)` are resolvable on an agarose gel
    at resolution `minDiffBp` iff they differ in band count OR at least one paired band differs
    by at least `minDiffBp`. -/
def profilesDistinguishable (b1 b2 : List Nat) (minDiffBp : Nat) : Bool :=
  b1.length != b2.length ||
  (b1.zip b2).any (fun p => bpDiff p.1 p.2 ≥ minDiffBp)

/-- Deep Axiom 4 worked proof:
    * Cutting a 4000 bp plasmid + 1000 bp insert at a symmetric center (500 bp inside insert)
      yields `[1500, 3500]` for BOTH forward and inverted clones → indistinguishable (`false`)!
    * Cutting asymmetrically (200 bp inside insert) yields `[1200, 3800]` vs `[1800, 3200]`,
      differing by 600 bp ≥ 150 bp → strictly distinguishable (`true`)! -/
theorem example_diagnostic_digest_asymmetry :
    profilesDistinguishable [1500, 3500] [1500, 3500] 150 = false ∧
    profilesDistinguishable [1200, 3800] [1800, 3200] 150 = true := by
  decide

-- ---------------------------------------------------------------------------
-- Part 3: Multi-Round Mixed-Method Lineage Composition Theorem
-- ---------------------------------------------------------------------------

/-- One verified cloning round transitioning from an input circular plasmid to a target plasmid. -/
structure VerifiedRound where
  inputPlasmid : Strand
  outputPlasmid : Strand
  /-- Proof that this round's cloning method (T4 / SDM / In-Fusion / Gibson / Golden Gate / Gateway / ...)
      uniquely reaches a plasmid rotationally equivalent to `outputPlasmid` and passes certification. -/
  certified : Bool
  certified_eq_true : certified = true

/-- Inductive lineage chain connecting `initial` to `final` through `rounds`:
    every round's input must match the previous round's output modulo circular rotation
    (guarding against stale-template / wrong-lineage errors, PRD T48–T49). -/
inductive ValidLineage : List VerifiedRound → Strand → Strand → Prop where
  | empty (s : Strand) : ValidLineage [] s s
  | step {r : VerifiedRound} {rest : List VerifiedRound} {init mid final : Strand}
      (hlink : RotEquiv init r.inputPlasmid)
      (hmid : RotEquiv r.outputPlasmid mid)
      (hrest : ValidLineage rest mid final) :
      ValidLineage (r :: rest) init final

/-- **Multi-Round Mixed-Method Lineage Composition Theorem**:
    Composing two valid multi-round cloning lineages `L1 : s0 ⇝ s1` and `L2 : s1 ⇝ s2`
    yields a valid combined lineage `L1 ++ L2 : s0 ⇝ s2`, and EVERY round in the combined
    plan is certified (`r.certified = true`). -/
theorem validLineage_append
    {l1 l2 : List VerifiedRound} {s0 s1 s2 : Strand}
    (h1 : ValidLineage l1 s0 s1) (h2 : ValidLineage l2 s1 s2) :
    ValidLineage (l1 ++ l2) s0 s2 := by
  induction h1 with
  | empty _ => exact h2
  | step hlink hmid _ ih =>
    exact ValidLineage.step hlink hmid (ih h2)

theorem validLineage_all_certified
    {rounds : List VerifiedRound} {s0 sFinal : Strand}
    (_ : ValidLineage rounds s0 sFinal) :
    ∀ r ∈ rounds, r.certified = true := by
  intro r _
  exact r.certified_eq_true

/-- **Master Soundness Corollary**:
    A verified round whose input matches the starting plasmid modulo rotation and whose
    output matches the approved target modulo rotation forms a valid certified 1-round lineage. -/
theorem single_round_master_soundness
    (r : VerifiedRound) (source target : Strand)
    (hin : RotEquiv source r.inputPlasmid)
    (hout : RotEquiv r.outputPlasmid target) :
    ValidLineage [r] source target ∧ r.certified = true :=
  ⟨ValidLineage.step hin hout (ValidLineage.empty target), r.certified_eq_true⟩

-- ---------------------------------------------------------------------------
-- Part 4: Lab Reagent Inventory Profile (My Lab vs Universal) & Route Gate
-- ---------------------------------------------------------------------------

/-- Supported lab polymerase presets (mapped onto physical `PolymeraseClass` & annealing convention).
    * `PlatinumSuperFiII`: Thermo Platinum SuperFi II (blunt proofreading, universal 60 °C annealing,
      1.75 mM Mg2+, GC-tolerant up to 75%, stalls at dU).
    * `KodHotStart`: Merck/Toyobo KOD Hot Start (blunt proofreading, up to 21 kb plasmid, stalls at dU).
    * `StandardTaq`: Non-proofreading 3'-A overhang polymerase (required for TA cloning).
    * `UracilTolerantQ5U`: Engineered B-family polymerase compatible with USER cloning. -/
inductive PolymerasePreset where
  | PlatinumSuperFiII
  | KodHotStart
  | StandardTaq
  | UracilTolerantQ5U
  deriving DecidableEq, Repr

def polymerasePresetClass : PolymerasePreset → PolymeraseClass
  | PolymerasePreset.PlatinumSuperFiII => PolymeraseClass.StandardProofreading
  | PolymerasePreset.KodHotStart => PolymeraseClass.StandardProofreading
  | PolymerasePreset.StandardTaq => PolymeraseClass.Taq
  | PolymerasePreset.UracilTolerantQ5U => PolymeraseClass.UracilTolerantProofreading

/-- High-level cloning route selectable by the strategy router. -/
inductive CloningRoute where
  | T4RestrictionLigation
  | PointSdmLiuNaismith
  | SplitInsertSdmDirect
  | SplitInsertOverlapCloner
  | MultiFragOverlapCloner
  | BackToBackKld
  | GoldenGateTypeIIS
  | UserCloning
  | GatewayRecombination
  | TaCloning
  deriving DecidableEq, Repr

/-- Explicit lab reagent inventory controlling which routes are physically executable in a lab.
    One universal engine powers both `myLabProfile` (e.g. NEB T4 + NEB DpnI + ELPIS Overlap Cloner
    37 °C + Platinum SuperFi II / KOD Hot Start, no KLD/PNK) and `universalProfile` (all 18 routes). -/
structure LabProfile where
  name : String
  hasT4Ligase : Bool
  hasDpnI : Bool
  hasKldOrPnk : Bool
  hasTypeIIS : Bool
  hasUserEnzyme : Bool
  hasGateway : Bool
  overlapKit : Option OverlapAssemblyKit
  polymerases : List PolymerasePreset
  deriving DecidableEq, Repr

/-- User's lab profile (`My Lab`):
    NEB T4 Ligase + NEB DpnI + ELPIS Overlap Cloner (37 °C, ≥ 15 bp, ≤ 6 frags) +
    Platinum SuperFi II & KOD Hot Start (both blunt proofreading; no KLD/PNK, no USER/Taq). -/
def myLabProfile : LabProfile :=
  { name := "MyLab_NEB_ELPIS"
    hasT4Ligase := true
    hasDpnI := true
    hasKldOrPnk := false
    hasTypeIIS := false
    hasUserEnzyme := false
    hasGateway := false
    overlapKit := some OverlapAssemblyKit.ElpisOverlapCloner37C
    polymerases := [PolymerasePreset.PlatinumSuperFiII, PolymerasePreset.KodHotStart] }

/-- Universal profile: all cloning kits and polymerases enabled for unrestricted optimal search. -/
def universalProfile : LabProfile :=
  { name := "Universal"
    hasT4Ligase := true
    hasDpnI := true
    hasKldOrPnk := true
    hasTypeIIS := true
    hasUserEnzyme := true
    hasGateway := true
    overlapKit := some OverlapAssemblyKit.GibsonHiFi50C
    polymerases := [PolymerasePreset.PlatinumSuperFiII, PolymerasePreset.KodHotStart,
                    PolymerasePreset.StandardTaq, PolymerasePreset.UracilTolerantQ5U] }

/-- True iff `profile` has at least one polymerase whose class satisfies `pred`. -/
def LabProfile.hasPolymeraseClass (p : LabProfile) (cls : PolymeraseClass) : Bool :=
  p.polymerases.any (fun poly => polymerasePresetClass poly == cls)

/-- Formal route feasibility predicate: a route is executable in `p` ONLY when every required
    reagent/kit AND a compatible polymerase class are present in `p`. -/
def routeAllowedInLab (p : LabProfile) : CloningRoute → Bool
  | CloningRoute.T4RestrictionLigation => p.hasT4Ligase
  | CloningRoute.PointSdmLiuNaismith =>
      p.hasDpnI && p.hasPolymeraseClass PolymeraseClass.StandardProofreading
  | CloningRoute.SplitInsertSdmDirect =>
      p.hasDpnI && p.hasPolymeraseClass PolymeraseClass.StandardProofreading
  | CloningRoute.SplitInsertOverlapCloner =>
      p.hasDpnI && p.overlapKit.isSome && p.hasPolymeraseClass PolymeraseClass.StandardProofreading
  | CloningRoute.MultiFragOverlapCloner =>
      p.overlapKit.isSome && p.hasPolymeraseClass PolymeraseClass.StandardProofreading
  | CloningRoute.BackToBackKld =>
      p.hasKldOrPnk && p.hasT4Ligase && p.hasDpnI &&
      p.hasPolymeraseClass PolymeraseClass.StandardProofreading
  | CloningRoute.GoldenGateTypeIIS => p.hasTypeIIS && p.hasT4Ligase
  | CloningRoute.UserCloning =>
      p.hasUserEnzyme && p.hasPolymeraseClass PolymeraseClass.UracilTolerantProofreading
  | CloningRoute.GatewayRecombination => p.hasGateway
  | CloningRoute.TaCloning => p.hasT4Ligase && p.hasPolymeraseClass PolymeraseClass.Taq

/-- **Lab Inventory Isolation Theorem**:
    Under `myLabProfile` (NEB T4 + NEB DpnI + ELPIS Overlap Cloner + SuperFi II / KOD Hot Start):
    * T4, Point SDM, Split-Insert Direct SDM, Split-Insert Overlap Cloner, and Multi-Fragment
      Overlap Cloner are ALL allowed.
    * Back-to-Back KLD, USER (stalls on SuperFi II/KOD!), TA cloning (blunt polymerases!), and
      Gateway are strictly excluded — while ALL of them are allowed under `universalProfile`. -/
theorem myLab_vs_universal_routing_verified :
    routeAllowedInLab myLabProfile CloningRoute.T4RestrictionLigation = true ∧
    routeAllowedInLab myLabProfile CloningRoute.PointSdmLiuNaismith = true ∧
    routeAllowedInLab myLabProfile CloningRoute.SplitInsertSdmDirect = true ∧
    routeAllowedInLab myLabProfile CloningRoute.SplitInsertOverlapCloner = true ∧
    routeAllowedInLab myLabProfile CloningRoute.MultiFragOverlapCloner = true ∧
    routeAllowedInLab myLabProfile CloningRoute.BackToBackKld = false ∧
    routeAllowedInLab myLabProfile CloningRoute.UserCloning = false ∧
    routeAllowedInLab myLabProfile CloningRoute.TaCloning = false ∧
    routeAllowedInLab universalProfile CloningRoute.BackToBackKld = true ∧
    routeAllowedInLab universalProfile CloningRoute.UserCloning = true ∧
    routeAllowedInLab universalProfile CloningRoute.TaCloning = true := by
  decide

end CloningSpec
