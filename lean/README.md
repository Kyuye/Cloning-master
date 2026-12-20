# CloningSpec (Lean 4 Formal Verification)

`CloningSpec` formalizes the mathematical specification defined in [`../SPEC_FORMAL.md`](../SPEC_FORMAL.md) in pure Lean 4 (zero external dependencies, `autoImplicit := false`, zero `sorry`, zero custom axioms).

## Build & Verify

```bash
cd lean
lake build
```

## Verified Module Map (11 Modules)

| Module | Layer | Key Proved Theorems |
| :--- | :--- | :--- |
| `CloningSpec.Base` | Layer 0 | 15-element IUPAC 4-bit lattice, complement involution, asymmetric pattern matching (`N` never matches definite sites), `revcomp` involution / anti-homomorphism / GC conservation |
| `CloningSpec.Topology` | Layer 1A | `Linear ≠ Circular` (`T03`), circular rotation monoid action, `RotEquiv` equivalence relation & `CircularDna` quotient, wrap-around `circularSlice` rotation invariance |
| `CloningSpec.DsFragment` | Layer 1B | Unified 5'→3' overhang compatibility, `FullSeal` vs `NickTolerant` phosphate/3'-OH ligation, In-Fusion 3'-overhang trim vs Gibson 5'-overhang trim, `MethylSource` DpnI guard, ligation base conservation |
| `CloningSpec.Thermo` | Layer 2A | Exact fixed-point SantaLucia (1998) nearest-neighbor table, 16-doublet and full-strand `revcomp` invariance, ambiguous-base refusal (`T33`), core-only annealing separation |
| `CloningSpec.Digestion` | Layer 4A | Unified Type II / Type IIS single-site digestion, top & bottom base conservation, rotation invariance, cut-and-religate reversibility (`RotEquiv`), BamHI+BglII scar & BsaI external cut examples |
| `CloningSpec.T4Cloning` | Layer 4B | T4 protective 5' cap, MCS sequential double-digest spacing, XbaI Dam methylation trap, **T4 Directional Double-Digest Uniqueness Theorem** (0 empty vector, 0 insert self-ligation, 0 inverted clone, exact base conservation) |
| `CloningSpec.PcrAndSdm` | Layer 3 / 4C | Two-strand circular primer binding rotation invariance, Cycle 2+ amplicon length law, linear divergent prohibition, **Circular Divergent Complementary-Arc Partition Theorem**, Inverse PCR T28, **Liu–Naismith SDM Terminal-Repeat Circularization Theorem** & corruption rejection |
| `CloningSpec.HomologyAssembly` | Layer 4D / 4E | Single- and arbitrary $k$-insert In-Fusion/Gibson overlap-collapsing reconstruction (`V ++ inserts.flatten`), inverted-insert length trap (`T30`), **Universal Forced-Walk Theorem**, **Unique Hamiltonian Order**, and **Zero Short Subcycle Theorem** (Golden Gate / In-Fusion / Gibson / CPEC / LCR / USER) |
| `CloningSpec.Recombination` | Layer 4F | **Gateway BP↔LR Reversibility & Index Orthogonality**, `ccdB` swap, **Cre-Lox / Flp-FRT** Direct-repeat excision base conservation & Inverted-repeat involution, **RMCE** heterospecific non-cross-reaction, **Polymerase–Chemistry Coupling** (USER `dU` stalling & TA/Blunt), Annealed Oligo CIP guard, BioBrick RFC10 idempotent scar |
| `CloningSpec.Translation` | Layer 5A | Complete 64-codon standard genetic code, **Codon-Aligned Concatenation Theorem**, **In-Frame Fusion & Tag Preservation**, frameshift detection, stop-free fusion, **PRD T23 synonymous mismatch**, RBS spacing & C-terminal stop replacement |
| `CloningSpec.MasterGate` | Layer 6 | Explicit `Assumptions` with dependent `CertifiedPass` proof term (`unknown_assumption_never_certifies`, `notAssessable_never_certifies`), strict 3-gate conjunction (`certify_iff_all_gates_and_assumptions`), 6-corruption blocking, **Diagnostic Gel Distinguishability**, and **Multi-Round Lineage Composition Theorem** |

## End-to-End Worked Example & Adversarial Fault Suites (4 Modules)

| Module | Covered Cloning Methods | Verified Positive Paths & Faults |
| :--- | :--- | :--- |
| `CloningSpec.T4WorkedExample` | T4 Directional Double-Digest (EcoRI + BamHI) | Full Gate 1–3 + SantaLucia (1998) exact `(dH, dS)` + 37 bp exact product + rotated target + ORF + `CertifiedPass` + 6 adversarial faults |
| `CloningSpec.SdmAndInversePcrExample` | Liu–Naismith SDM, Origin-Crossing SDM, Back-to-Back / KLD SDM, Inverse PCR | `TAC→TGG` (`Y→W`) mutation, unmutated source core binding, origin-crossing wrap edit, divergent arc partition, T28, + 6 adversarial faults |
| `CloningSpec.InFusionGibsonGoldenGateExample` | In-Fusion (3'→5' Exo), Gibson (5'→3' Exo), 4-Part MoClo Golden Gate (BsaI) | KpnI 3'-OH vs EcoRI 5'-OH chew-back asymmetry, 2-insert In-Fusion (44 bp), 3-insert Gibson (56 bp), 4-part MoClo `UniqueRingGraph 4` & zero short subcycles, + 4 adversarial faults |
| `CloningSpec.AllOtherMethodsExample` | Gateway (BP→LR), Cre-Lox/Flp-FRT/RMCE, TA/TOPO-D, USER, Annealed Oligo (sgRNA), BioBrick RFC10, Diagnostic Gel | Two-round Gateway `ValidLineage`, Cre excision/inversion involution & RMCE, Q5 `dU` stalling vs Q5U, sgRNA Pol III `TTTT` & CIP phosphorylation trap, asymmetric vs symmetric diagnostic gel resolution |
