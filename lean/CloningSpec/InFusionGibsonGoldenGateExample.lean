import CloningSpec.Base
import CloningSpec.Topology
import CloningSpec.DsFragment
import CloningSpec.Digestion
import CloningSpec.PcrAndSdm
import CloningSpec.HomologyAssembly
import CloningSpec.MasterGate

/-!
# End-to-End Worked Verification: In-Fusion, Gibson & 4-Part Golden Gate (MoClo)

Verifies both positive paths and adversarial faults for:
1. **In-Fusion (3'→5' Exonuclease)**:
   - KpnI 3'-overhang chew-back trim vs EcoRI 5'-overhang preservation (`ExoChew3to5`).
   - 2-insert In-Fusion (`Vector + Insert1 + Insert2`, 3 fragments, 3 junctions) exact overlap
     collapse (`V ++ I1 ++ I2`, zero arm inflation) + `UniqueRingGraph 3`.
2. **Gibson Assembly (5'→3' T5 Exonuclease)**:
   - Opposite overhang symmetry: EcoRI 5'-overhang trimmed vs KpnI 3'-overhang preserved (`ExoChew5to3`).
   - 3-insert Gibson (`Vector + I1 + I2 + I3`, 4 fragments, 4 junctions) exact collapse.
3. **4-Part BsaI Golden Gate (MoClo: Vector + Promoter + CDS + Terminator)**:
   - External Type IIS cleavage, `UniqueRingGraph 4` (forced walk & zero short subcycles),
     and full Domestication (0 internal BsaI sites on both strands).
4. **Adversarial Faults**:
   - Corrupted junction homology arm → collapse returns `none`.
   - Inverted insert → same length yet strictly distinct DNA (`T30`).
   - Palindromic overhang (`AATT`) detected & rejected.
   - Hidden reverse-strand BsaI site (`GAGACC`) inside CDS caught (`countCircularSites = 1`).
-/

namespace CloningSpec.InFusionGibsonGoldenGateExample

-- ---------------------------------------------------------------------------
-- 1. In-Fusion (3'→5' Exo): Vector Overhang Trim & 2-Insert Exact Assembly
-- ---------------------------------------------------------------------------

/-- In-Fusion 3'→5' exonuclease trims KpnI's 3'-overhang (`GTAC`) to `Blunt` (preventing a 4 bp
    deletion bug!) while preserving EcoRI's 5'-overhang (`AATT`).
    Gibson 5'→3' T5 exonuclease exhibits the exact opposite symmetry! -/
theorem exonuclease_overhang_asymmetry_verified :
    let kpnEnd : EndState := ⟨EndKind.Overhang3 [.G, .T, .A, .C], true, true⟩
    let ecoEnd : EndState := ⟨EndKind.Overhang5 [.A, .A, .T, .T], true, true⟩
    -- In-Fusion (3'→5' exo): KpnI 3'-OH trimmed, EcoRI 5'-OH preserved
    (kpnEnd.modify EndModOp.ExoChew3to5).kind = EndKind.Blunt ∧
    (ecoEnd.modify EndModOp.ExoChew3to5).kind = EndKind.Overhang5 [.A, .A, .T, .T] ∧
    -- Gibson (5'→3' exo): EcoRI 5'-OH trimmed, KpnI 3'-OH preserved
    (ecoEnd.modify EndModOp.ExoChew5to3).kind = EndKind.Blunt ∧
    (kpnEnd.modify EndModOp.ExoChew5to3).kind = EndKind.Overhang3 [.G, .T, .A, .C] := by
  decide

def vecBody : Strand :=
  [.A, .T, .G, .C, .A, .G,  .T, .C, .A, .G, .C, .T, .G, .A,  .C, .G, .A, .T, .C, .A] -- 20 bp
def ins1Body : Strand :=
  [.G, .G, .T, .A, .C, .T,  .T, .A, .A, .G, .C, .G] -- 12 bp
def ins2Body : Strand :=
  [.C, .A, .A, .T, .G, .G,  .A, .C, .T, .T, .G, .C] -- 12 bp
def ins3Body : Strand :=
  [.T, .G, .C, .C, .A, .A,  .G, .T, .C, .C, .A, .T] -- 12 bp

/-- Positive Path: 2-insert In-Fusion (6 bp homology arms, single-side carry) collapses cleanly
    to exact 44 bp circular plasmid `vecBody ++ ins1Body ++ ins2Body` with a `UniqueRingGraph 3`! -/
theorem infusion_two_insert_end_to_end_verified :
    let ov := 6
    let vStart := vecBody.take ov
    let amps := buildMultiInsertAmplicons vStart ov vecBody [ins1Body, ins2Body]
    let j0 := vecBody.drop (vecBody.length - ov)
    let j1 := ins1Body.drop (ins1Body.length - ov)
    let j2 := vStart
    let graph : Fin 3 → PartEdge := fun i =>
      match i.val with
      | 0 => ⟨j2, j0⟩ -- Vector
      | 1 => ⟨j0, j1⟩ -- Insert 1
      | _ => ⟨j1, j2⟩ -- Insert 2
    -- 1. Amplicon lengths: Insert 1 carries 1 arm (+6 bp), Insert 2 carries 2 arms (+12 bp)
    amps.map List.length = [18, 24] ∧
    -- 2. Sequential homology collapse + terminal-repeat closure yields exact 44 bp construct
    collapseInserts vecBody ov amps = some (vecBody ++ ins1Body ++ ins2Body ++ vStart) ∧
    collapseTerminalRepeat (vecBody ++ ins1Body ++ ins2Body ++ vStart) ov =
      some (vecBody ++ ins1Body ++ ins2Body) ∧
    (vecBody ++ ins1Body ++ ins2Body).length = 44 ∧
    -- 3. Unique ring graph → unique Hamiltonian cycle & zero short subcycles!
    UniqueRingGraph 3 graph := by
  refine ⟨by decide, by decide, by decide, by decide,
          ⟨by omega, by decide, by decide, by decide⟩⟩

-- ---------------------------------------------------------------------------
-- 2. Gibson Assembly: 3-Insert (4 Fragments, 4 Junctions) Exact Collapse
-- ---------------------------------------------------------------------------

/-- Positive Path: 3-insert Gibson assembly (6 bp homology arms) collapses cleanly to exact
    56 bp circular plasmid `vecBody ++ ins1Body ++ ins2Body ++ ins3Body`. -/
theorem gibson_three_insert_end_to_end_verified :
    let ov := 6
    let vStart := vecBody.take ov
    let amps := buildMultiInsertAmplicons vStart ov vecBody [ins1Body, ins2Body, ins3Body]
    amps.map List.length = [18, 18, 24] ∧
    collapseInserts vecBody ov amps =
      some (vecBody ++ ins1Body ++ ins2Body ++ ins3Body ++ vStart) ∧
    collapseTerminalRepeat (vecBody ++ ins1Body ++ ins2Body ++ ins3Body ++ vStart) ov =
      some (vecBody ++ ins1Body ++ ins2Body ++ ins3Body) ∧
    (vecBody ++ ins1Body ++ ins2Body ++ ins3Body).length = 56 := by
  decide

-- ---------------------------------------------------------------------------
-- 3. 4-Part BsaI Golden Gate (MoClo: Vector + Promoter + CDS + Terminator)
-- ---------------------------------------------------------------------------

/-- Standard MoClo Level-1 4-part Golden Gate overhangs (`GCTT → GGAG → AATG → TTCG → GCTT`):
    * Proves `UniqueRingGraph 4` (guaranteeing via `walk_forced_mod` and `no_short_subcycle`
      that ALL 4 parts assemble in unique order with ZERO 2-part or 3-part short subcycles!).
    * Proves Domestication: 0 remaining BsaI (`GGTCTC` / `GAGACC`) sites in final plasmid. -/
theorem golden_gate_four_part_moclo_verified :
    let ohGctt : Strand := [.G, .C, .T, .T]
    let ohGgag : Strand := [.G, .G, .A, .G]
    let ohAatg : Strand := [.A, .A, .T, .G]
    let ohTtcg : Strand := [.T, .T, .C, .G]
    let parts : Fin 4 → PartEdge := fun i =>
      match i.val with
      | 0 => ⟨ohTtcg, ohGgag⟩ -- Vector backbone
      | 1 => ⟨ohGgag, ohAatg⟩ -- Promoter
      | 2 => ⟨ohAatg, ohGctt⟩ -- CDS
      | _ => ⟨ohGctt, ohTtcg⟩ -- Terminator
    let plasmid : Strand :=
      ohTtcg ++ [.A, .C, .A, .C] ++ ohGgag ++ [.C, .T, .C, .T] ++
      ohAatg ++ [.G, .C, .T, .A, .A, .A] ++ ohGctt ++ [.T, .A, .T, .A]
    UniqueRingGraph 4 parts ∧
    countCircularSites plasmid Enzyme.bsaI = 0 ∧
    -- Verify via general theorem: no valid walk starting at Vector (0) can return to 0 at k=1,2,3!
    (∀ w : Nat → Fin 4, (w 0).val = 0 → IsValidWalk parts w →
      (w 1).val ≠ 0 ∧ (w 2).val ≠ 0 ∧ (w 3).val ≠ 0 ∧ (w 4).val = 0) := by
  have hg : UniqueRingGraph 4 (fun i : Fin 4 =>
      match i.val with
      | 0 => ⟨[.T, .T, .C, .G], [.G, .G, .A, .G]⟩
      | 1 => ⟨[.G, .G, .A, .G], [.A, .A, .T, .G]⟩
      | 2 => ⟨[.A, .A, .T, .G], [.G, .C, .T, .T]⟩
      | _ => ⟨[.G, .C, .T, .T], [.T, .T, .C, .G]⟩) :=
    ⟨by omega, by decide, by decide, by decide⟩
  refine ⟨hg, by decide, ?_⟩
  intro w h0 hv
  have hns := no_short_subcycle hg w h0 hv
  exact ⟨hns.1 1 (by omega) (by omega),
         hns.1 2 (by omega) (by omega),
         hns.1 3 (by omega) (by omega),
         hns.2⟩

-- ---------------------------------------------------------------------------
-- 4. Adversarial Fault Injections (All 4 Faults Caught!)
-- ---------------------------------------------------------------------------

/-- Fault 1: Corrupting 1 base of an In-Fusion junction arm strictly fails reconstruction (`none`). -/
theorem infusion_fault1_corrupted_arm_blocked :
    let badAmp : Strand := [.A, .A, .A, .A, .A, .A] ++ ins1Body ++ vecBody.take 6
    collapseInserts vecBody 6 [badAmp] = none := by
  decide

/-- Fault 2 (PRD T30): Inverted insert has the exact same length (32 bp) yet strictly different DNA. -/
theorem infusion_fault2_inverted_insert_detected :
    (vecBody ++ ins1Body).length = (vecBody ++ Strand.revcomp ins1Body).length ∧
    vecBody ++ ins1Body ≠ vecBody ++ Strand.revcomp ins1Body := by
  decide

/-- Fault 3: Palindromic overhang (`AATT`) is immediately flagged as a palindrome (violates ring graph). -/
theorem golden_gate_fault3_palindromic_overhang_caught :
    Strand.isPalindrome [.A, .A, .T, .T] = true ∧
    Strand.isPalindrome [.G, .G, .A, .G] = false := by
  decide

/-- Fault 4: Hidden reverse-strand BsaI site (`GAGACC` = `revcomp GGTCTC`) inside CDS breaks
    Domestication (`countCircularSites = 1 ≠ 0`)! -/
theorem golden_gate_fault4_reverse_bsai_site_caught :
    let undomesticated : Strand :=
      [.A, .T, .G, .G, .A, .G, .A, .C, .C, .T, .A, .A, .C, .C, .G, .G]
    countCircularSites undomesticated Enzyme.bsaI = 1 := by
  decide

end CloningSpec.InFusionGibsonGoldenGateExample
