# Cloning-Master 통합 형식 수학 명세서 (Formal Mathematical Specification v2.0)

> **목적**: 모든 분자 클로닝 시뮬레이션과 프라이머 설계에 대해 **반례가 없는 수학적 무결성**을 Lean 4로 형식 증명하고, 향후 Rust 구현의 절대 기준(Golden Specification)으로 삼는다.
>
> **설계 원칙**:
> 1. **2계층 공리 분리**: 위반 시 물리적 성공률이 0%인 **Tier 1 (절대 논리·화학 공리)**과, 모델 내 실패 확률을 0에 수렴시키는 **Tier 2 (정량 생물물리 안전 여유)**를 엄격히 분리한다.
> 2. **6대 원시 연산 통합**: 18개 분자 클로닝 기법을 6개의 직교 대수 원시 연산으로 환원하여 명세의 중복과 모순을 제거한다.
> 3. **명시적 전제와 정직한 미결정성**: 숨겨진 가정 없이 모든 정리에 `Assumptions`를 명시하며, `Unknown` / `Truncated` / `NotAssessable`은 절대 `PASS`로 환원하지 않는다.

---

## 0. 공리 계층 구조 (Tier 1 vs Tier 2)

| 계층 | 정의 | 위반 시 판정 | 완화 가능성 |
| :--- | :--- | :--- | :--- |
| **Tier 1 (Hard Invariants)** | 정보·토폴로지·화학 구조상 위반하면 목표 분자 생성이 논리적·물리적으로 불가능한 절대 불변식 | `IMPOSSIBLE / BLOCKED` | **불가 (완화 금지)** |
| **Tier 2 (Safety Margins)** | SantaLucia(1998) 열역학, DP 2차구조, NEB 충실도, $\epsilon$-섭동 내성 등 모델 내 실패 확률을 극소화하는 정량 부등식 | `PASS_SAFE` / `PASS_WITH_RISK` / `REPLAN` | 명시적 예외 기록 시에만 조건부 허용 |

---

## 1. Layer 0 — 염기 · IUPAC 4-bit 격자 · 단일가닥 대수

### 1.1 기본 정의
- 확정 염기 집합: $\mathcal{B} = \{A, C, G, T\}$.
- IUPAC 4-bit 비트마스크 격자: $\mathcal{I} = \{ m \in \mathbb{N} \mid 1 \le m \le 15 \}$ (`A=0b0001`, `C=0b0010`, `G=0b0100`, `T=0b1000`, `N=0b1111` 등 15종).
- 상보 연산 $\text{comp} : \mathcal{I} \to \mathcal{I}$: 비트 `0↔3` (`A↔T`), 비트 `1↔2` (`C↔G`) 교환 (`R↔Y`, `K↔M`, `B↔V`, `D↔H`, `S↔S`, `W↔W`, `N↔N`).
- 확정성 술어: $\text{isDefinite}(x) \iff x \in \{A, C, G, T\}$ (popcount = 1).
- **세 가지 관계의 엄격한 분리** (`primer-designer_v2` T33 / `motifs.rs` 교훈 반영):
  1. **동치 (`=`)**: $x = y$ (Exact-Target 비교 전용).
  2. **호환 (`compat`)**: $(x \mathbin{\&} y) \neq 0$ (모호 결합 경고용, 절대 동치로 취급 금지).
  3. **단방향 패턴 매칭 (`matches`)**: $(x \mathbin{\&} \neg p) = 0$ (즉 $x \subseteq p$). 패턴 `p`의 모호 코드는 허용을 넓히지만, 분자 서열 `x`의 `N`은 사이트 존재 증거가 아님.
- 단일가닥 서열: $\text{Strand} = \text{List}\ \mathcal{I}$ (항상 5'→3' 방향).
- 역상보: $\text{revcomp}(s) = (\text{map}\ \text{comp}\ s).\text{reverse}$.

### 1.2 필수 증명 정리 (Theorems — Layer 0)
- `comp_involutive`: $\forall x \in \mathcal{I},\ \text{comp}(\text{comp}(x)) = x$
- `comp_preserves_definite`: $\forall x \in \mathcal{I},\ \text{isDefinite}(\text{comp}(x)) = \text{isDefinite}(x)$
- `matches_definite_iff_eq`: $\forall x, p \in \mathcal{I},\ \text{isDefinite}(p) \implies (\text{matches}(x, p) \iff x = p)$
- `matches_N_pattern`: $\forall x \in \mathcal{I},\ \text{matches}(x, N) = \text{true}$, 그러나 $\text{isDefinite}(p) \implies \text{matches}(N, p) = \text{false}$
- `revcomp_length`: $|\text{revcomp}(s)| = |s|$
- `revcomp_append`: $\text{revcomp}(s_1 \mathbin{+\!\!+} s_2) = \text{revcomp}(s_2) \mathbin{+\!\!+} \text{revcomp}(s_1)$
- `revcomp_involutive`: $\text{revcomp}(\text{revcomp}(s)) = s$

---

## 2. Layer 1 — DNA 토폴로지 · 이중가닥 말단 · 화학적 상태

### 2.1 선형 / 원형 토폴로지 및 몫집합
- 좌표계: 내부는 **0-based half-open `[start, end)`**, UI/GenBank 경계에서만 1-based inclusive 변환.
- 토폴로지 타입: `Topology := Linear | Circular`.
- **토폴로지 비동치 공리 (T03)**: 서열과 길이가 같더라도 `Linear s ≠ Circular s`. 선형 분자에 회전 연산 금지.
- **순환 회전 연산**: $\text{rotate}(s, k) = s.\text{drop}(k \bmod |s|) \mathbin{+\!\!+} s.\text{take}(k \bmod |s|)$.
- **순환 동치관계**:
  $$s_1 \sim_{\text{rot}} s_2 \iff |s_1| = |s_2| \land \exists k \in \mathbb{N},\ \text{rotate}(s_1, k) = s_2$$
- **원형 DNA**: `CircularDna := Quotient rotSetoid`.

### 2.2 이중가닥 단편 (`DsFragment`) 및 말단 화학 상태 (`EndState`)
- 말단 기하학: `EndKind := Blunt | Overhang5 (seq : Strand) | Overhang3 (seq : Strand)`.
- 말단 화학 상태: `EndState := { kind : EndKind, has5P : Bool, has3OH : Bool }`.
- 메틸화 출처 (`MethylSource`, 반례 ⑥ 보강):
  - `DamPlusHost` (대장균 $dam^+$, `GATC` 메틸화 → DpnI 절단 가능)
  - `DamMinusHost` ($dam^-$ 균주 → DpnI 절단 불가)
  - `InVitroUnmethylated` (PCR 산물 / 합성 DNA → DpnI 절단 불가)
  - `UnknownMethyl` (미상 → DpnI 전제 `NotAssessable`)
- 말단 효소 수정 상태 전이 (`EndModify`):
  - `PNK`: `has5P := true`
  - `Dephosphorylate (CIP/rSAP)`: `has5P := false`
  - `BluntFillTrim`: `Overhang5 → Blunt` (fill-in), `Overhang3 → Blunt` (3'→5' trim)
  - `Add3A`: `Blunt → Overhang3 [A]` (Taq 비주형 A-tailing)
  - `ExoChew3to5` (In-Fusion): 3'-overhang 소실(trim), 5'-overhang 보존
  - `ExoChew5to3` (Gibson): 5'-overhang 소실(trim), 3'-overhang 보존

### 2.3 필수 증명 정리 (Theorems — Layer 1)
- `rotEquiv_refl`, `rotEquiv_symm`, `rotEquiv_trans`: $\sim_{\text{rot}}$는 동치관계이다.
- `rotEquiv_revcomp`: $s_1 \sim_{\text{rot}} s_2 \implies \text{revcomp}(s_1) \sim_{\text{rot}} \text{revcomp}(s_2)$.
- `circular_slice_rot_invariant`: 원형 DNA에서 origin을 가로지르는 부분서열 추출은 회전에 대해 좌표 이동만으로 불변이다.
- `ligateCompat_symm_and_sound`: `LigateCompat e1 e2`는 극성 일치, overhang 역상보 일치, 인산화(`has5P`) 및 3'-OH 조건을 모두 만족할 때만 성립하며, 탈인산화+미인산화 쌍은 절대 접합 불가하다.
- `blunt_idempotent`: `EndModify BluntFillTrim`은 멱등적(idempotent)이다.

---

## 3. Layer 2 — 프라이머 기본 설계 원리 · 고정소수점 열역학 · $\epsilon$-내성 ($\Phi_{\text{Primer}}$)

프라이머는 항상 $P = \text{tail}_5 \mathbin{+\!\!+} \text{core}_{3'}$로 분해한다.

### 3.1 서열 조성 · 복잡도 공리
1. **확정 염기 전용 (Tier 1)**: $\forall b \in \text{core},\ \text{isDefinite}(b)$ (모호 염기 평균화 절대 금지).
2. **길이 구간 (Tier 2)**: $18 \le |\text{core}| \le 27$ (권장), 전체 올리고 $|P| \le 60\text{ nt}$ (초장쇄 합성 `n-1` 결실 방지).
3. **정확 정수/유리수 GC 함량 (Tier 2)**: $40 \cdot |\text{core}| \le 100 \cdot \text{GC}(\text{core}) \le 60 \cdot |\text{core}|$.
4. **3'-말단 안정성 창 (Tier 2)**:
   - 끝 2 bp 중 G/C 개수 $\in [1, 2]$ (GC clamp).
   - 끝 5 bp 중 G/C 개수 $\in [1, 3]$ 및 $\Delta G_{\text{3' 5bp}} \ge -9.0\text{ kcal/mol}$.
5. **저복잡도·반복 금지 (Tier 2)**: Homopolymer 연속 $< 5$ (`GGGG` G-quadruplex 포함 차단), 이염기 반복 $< 4$.

### 3.2 고정소수점 SantaLucia(1998) 열역학 공리
- 모든 에너지 파라미터는 IEEE 754 부동소수점 대신 **스케일링된 정수(`cal/mol`, `0.1 cal/(mol·K)`)** 또는 유리수(`Rat`)로 정의한다.
- **SantaLucia(1998) 16-doublet 고정**: `AA/TT = (-7900, -222)` (2004 개정값 혼용 차단).
- **역상보 대칭 정리**: $\text{NN}(a, b) = \text{NN}(\text{comp}(b), \text{comp}(a)) \implies \text{duplexThermo}(s) = \text{duplexThermo}(\text{revcomp}(s))$.
- **염·농도 보정**: 인산기 개수 $(N - 1)$ 적용, $\text{Mg}^{2+}$–dNTP 킬레이션 차감($\max(0, [\text{Mg}^{2+}] - [\text{dNTP}])$), 자기상보 분모 분기($x=1$ vs $x=4$).
- **Wallace Rule 차단 (Tier 1)**: `2AT + 4GC`는 Tier/Gate 판정에 사용 불가.

### 3.3 Core vs Whole-Oligo 분리 · DP 2차구조 · $\epsilon$-내성 공리
1. **Core-Only $T_m$ (Tier 1)**: 어닐링 $T_m$과 쌍 간 $|\Delta T_m|$은 **오직 $\text{core}_{3'}$만으로 계산**.
2. **Whole-Oligo DP 2차 구조 (Tier 2 + Tier 1)**: Hairpin, Homodimer, Heterodimer는 **전체 서열($\text{tail}_5 + \text{core}$)**에 대해 `G:T` wobble 및 1~2 bp bulge/internal loop를 포함한 DP folding으로 계산.
3. **3'-말단 신장 가능 이량체 절대 차단 (Tier 1)**: $\Delta G < \Delta G_{\text{dimer}}$이면서 3'-말단 연속 상보 쌍 $\ge 4$이면 `Hard Block`.
4. **템플릿 자체 2차 구조 검사 (Tier 2, 반례 ② 보강)**: 프라이머 결합부 주변 템플릿 $\pm 50\text{ bp}$의 강한 stem-loop 및 국소 극단 GC(>75% / <25%) 배제.
5. **$\epsilon$-섭동 내성 공리 (Tier 2, 심화 ① 보강)**:
   - $\delta_T \in [-2^\circ\text{C}, +2^\circ\text{C}]$, 염 농도 $\pm 15\%$ 섭동 하에서도 양측 프라이머 결합이 유지되고 2차구조가 비활성인 **공통 어닐링 온도 창 $W_a$의 폭 $\ge 3^\circ\text{C}$** 존재.
   - 특이성 열역학 격차: $T_m(\text{on-target}) - \max_{j \neq i^*} T_m(\text{off-target}_j) \ge 8^\circ\text{C}$.
6. **Tm 등급(A/B/C/D)과 특이성의 직교 분리 (Tier 1)**: A등급이어도 특이성 실패 시 무조건 `Blocked`.

---

## 4. Layer 3 — 전역 특이성 & PCR 전수 시뮬레이션 ($\Phi_{\text{PCR}}$)

1. **원형/선형 양가닥 전수 결합 탐색**: origin wrap-around 포함.
   - `ExactHit`: `mismatches = 0 ∧ ambiguous = 0`.
   - `OffTargetHit`: (a) 3'-말단 10~12 bp 앵커 열역학 $\Delta G_{\text{off-target}}$ 기준, (b) 교정 중합효소(3'→5' exo) 사용 시 3'-끝 1~2 bp 미스매치 절삭 허용(반례 ① 보강), (c) 1-bp bulge 미끄러짐 결합(심화 ⑤ 보강).
2. **경쟁 산물 전수 열거**: `(F, R)`, `(F, F)` 단일 자기증폭, `(R, R)` 단일 자기증폭 모두 열거.
   - 중첩 footprint(`template_bp < |F_core| + |R_core|`) 제외.
   - 선형 divergent $\implies \emptyset$; 원형 divergent $\implies$ 보완 원호 생성(두 방향 원호 합 $= |T| + |F_{\text{core}}| + |R_{\text{core}}|$).
3. **Cycle 1 vs Cycle 2+ 길이 공리**: Cycle 1은 `core`만 결합, 최종 산물은 `tail_F ++ template_span ++ revcomp(tail_R)`.
4. **유일 증폭 정리 (Tier 1)**: 의도 산물 존재 $\land$ 완벽 결합(`mismatches = 0`) 경쟁 산물 개수 $= 0$.

---

## 5. Layer 4 — 6대 원시 연산 기반 전 18개 클로닝 기법 명세 ($\Phi_{\text{Method}}$)

### 5.1 6대 대수적 원시 연산
1. `PCR (T, P_F, P_R) → Set DsFragment`
2. `AnnealOligo (Top, Bot) → Option DsFragment`
3. `SiteCut (Dna, CutRule) → Multiset DsFragment`
4. `EndModify (EndState, Op) → EndState`
5. `JoinGraph (Multiset DsFragment, JoinRule) → Set Dna`
6. `SiteRecombine (Multiset Dna, RecombRule) → Set Dna`

### 5.2 효소 · 중합효소 화학 정합성 공리 (심화 ③ 보강)
- `hasUracil(P) ⟹ Polymerase ∈ {UracilTolerant_Q5U, PhusionU, Taq}` (표준 B-family 교정 효소의 `dU` 정지 차단).
- `Taq → Overhang3 [A]`, `Proofreading → Blunt` 말단 자동 태깅.
- 동시 투입 효소 간 공통 버퍼·온도 양립 검증(불일치 시 순차 절단 + 정제 강제).

### 5.3 계열 A: 절단 및 리가아제 접합 (5종)
1. **T4 Restriction-Ligation (Type II)**:
   - $P = \text{Cap}_5 + \text{Site}_E + \text{FrameSpacer} + \text{Core}$, $|\text{Cap}_5| \ge \text{min\_flank}(E)$.
   - 내부 절단 0개, 경계부 신규 사이트·Dam/Dcm/CpG 메틸화 간섭 부재.
   - **순차 이중절단 간격 공리 (반례 ④)**: $|cut_2 - cut_1| \ge \max(\text{min\_flank}(E_1), \text{min\_flank}(E_2))$; Type IIE/IIF `requires_two_sites` 검사.
   - 이중절단 비상보·비호환 말단 $\implies$ 역삽입 0개 + 빈 벡터 자가접합 0개 (유일 조립).
   - 호환 점착말단(BamHI+BglII 등) 하이브리드 scar 비재절단 판별.
2. **Blunt-End Cloning**: `EndModify(Blunt)` + `has5P` 필수(탈인산화 벡터 + 미인산화 인서트 접합 0개 차단); 정/역 2방향 비유일성 명시.
3. **TA / TOPO-TA / Directional TOPO-D**: TA는 3'-A + 3'-T 상보(교정효소 시 A-tailing 필수, 2방향 명시); TOPO-D는 `prefix(P_F, 4) = "CACC"` 방향성 유일 조립.
4. **Golden Gate (Type IIS: BsaI/BsmBI/BbsI/SapI/PaqCI, MoClo)**:
   - 방향 그래프의 **단일 연결 유일 해밀턴 순환** + **Short Subcycle 부재 (심화 ②)**.
   - 팔린드롬/충돌 금지 + **실측 Ligation Fidelity 행렬 하한 $\text{Fidelity}(O) \ge F_{\min}$ (반례 ③)**.
   - Domestication 불변식(최종 산물 내 사용 Type IIS 인식서열 0개) + 계층적 Level 전환 직교성.
5. **BioBrick (RFC10 등)**: 내부 하이브리드 scar 비재절단 + 외곽 Prefix/Suffix **멱등성 정리**.

### 5.4 계열 B: 엑소뉴클레아제 및 상동서열 기반 무흉터 조립 (6종)
6. **In-Fusion / SLIC / SLiCE (3'→5' Exo)**: 벡터 **3'-overhang trim**, 5'-overhang 보존; 단일 측 Homology Carry; 15~25 bp, $T_m \ge 48^\circ\text{C}$, ssDNA hairpin·팔린드롬 금지; 최소 단편 길이 $\ge 100\text{ bp}$ (반례 ⑤); 비증폭 절단 백본(`pcr_amplified = false`)과 역-PCR 백본(`pcr_amplified = true`, divergent 프라이머 통합 검증) 분리; 단일 연결 유일 해밀턴 순환 + Short Subcycle 부재.
7. **Gibson / NEBuilder HiFi (5'→3' Exo)**: 벡터 **5'-overhang trim**, 3'-overhang 보존; 20~40 bp, $T_m \ge 50^\circ\text{C}$, overlap 3'-끝 5 bp 안정성(반례 ⑤), 최소 단편 길이 $\ge 200\text{ bp}$, 유일 해밀턴 순환 + Short Subcycle 부재.
8. **CPEC**: 모든 오버랩 $H_i$가 자체적으로 $\Phi_{\text{Primer}}$ 충족($T_m \in [55, 70]^\circ\text{C}$, $|\Delta T_m| \le 5^\circ\text{C}$, 양쪽 3'-말단 hairpin/mispriming 부재).
9. **IVA / AQUA / FastCloning / Yeast TAR**: 숙주별 최소 상동 길이($\ge 15\text{--}25\text{ bp}$ / Yeast $\ge 40\text{--}60\text{ bp}$), 내부 직접 반복 재조합 결실 방지, Yeast `CEN/ARS` + 마커 공존.
10. **LCR (Ligase Cycling Reaction)**: 전 단편 양끝 `has5P = true`, 각 브릿징 올리고 좌/우 절반 $T_m \ge 65^\circ\text{C}$ 및 전역 유일 결합.
11. **USER Cloning**: 5' tail(6~12 bp) 내 `A...T` 앵커 규약에 따른 단일 `dU` 치환 + `UracilTolerant` 중합효소 강제 + 생성 3'-overhang 유일 해밀턴 순환.

### 5.5 계열 C: 부위 특이적 재조합 (2종)
12. **Gateway (BP / LR / MultiSite)**: $\text{attB}_i + \text{attP}_i \leftrightarrow \text{attL}_i + \text{attR}_i$ 인덱스 직교성, MultiSite 유일 경로, 25 bp `attB` 번역 프레임($\bmod 3$) 보정, `ccdB` 제거 불변식.
13. **Cre-Lox / Flp-FRT / RMCE**: 동일 방향(Direct) $\implies$ 절제(Excision, 염기 보존), 반대 방향(Inverted) $\implies$ 역위(Inversion, 길이 보존), 이종 직교 사이트(`loxP`/`lox2272`, `FRT`/`F3`) 단일 카세트 치환.

### 5.6 계열 D: PCR 기반 변이 · 융합 · 선형화 (3종)
14. **SDM (4종 통합)**:
    - *Liu–Naismith Partial Overlap*: `span + 2 <= ov`, 3' core **원본(`source`)** 완전 결합, 열역학 지배 부등식 $T_m(\text{core}_{3'}) \ge T_m(\text{overlap}) + \delta$, 말단 직접반복 원형화 = `Target`.
    - *Back-to-Back / Inverse PCR + KLD*: 원형 인접($i_R + 1 \equiv i_F \pmod N$), 3'-앵커 완전 일치, `has5P = true`.
    - *QuikChange Classic*: 변이 중앙 배치, $T_m \ge 78^\circ\text{C}$ (이량체 우세 경고 명시).
    - *Multi-Site SDM*: 변이 구간 비충돌 + 원형 순환/동일 가닥 정합성.
    - *공통*: `centre_on` origin 불변성 + **`source.methyl = DamPlusHost ∧ hasGATC(source)`** (반례 ⑥).
15. **SOE-PCR & RF Cloning**: SOE는 인접 오버랩(18~30 bp, $T_m \ge 55^\circ\text{C}$) + 외곽 프라이머 유일 융합; RF는 이중가닥 메가프라이머 양쪽 3'-말단 유일 어닐링 + DpnI 원형 치환.
16. **Inverse PCR**: 단독은 `LinearProductOnly`, 원형화 미지정 시 `NoAssemblyRoute` 차단(T28).

### 5.7 계열 E: 올리고 어닐링 및 유전자 합성 분할 (2종)
17. **Annealed Oligo Duplex (sgRNA/shRNA/Tag/Linker)**: $\text{core}(\text{Top}) = \text{revcomp}(\text{core}(\text{Bot}))$, 좌/우 overhang 극성·위치 일치, 탈인산화 벡터 시 `has5P = true` 필수, Pol III 가이드 RNA 시 5'-`G` 및 내부 `TTTT` 부재 옵션.
18. **de novo 합성 분할 (Synthesis Fragmentation)**: 분할 body 합 $=$ 목표 서열, 각 조각 합성 규격 충족, 경계 접합부의 계열 A/B 유일 해밀턴 순환 충족.

---

## 6. Layer 5 — 반복서열 · 원형 Diff · 복합 ORF · 선별/진단 · 계보 명세

1. **반복서열 정합성**: 원형 doubled-buffer 최단원호 상한 $L \le \min(d, n-d)$, 국소 점수(`+1/-3`) tandem 경계 확정, 커버리지($\ge 90\%$) 기본 주기 선별, 완전 결정론.
2. **원형 Diff 정합성**: 최소 footprint 회전 선택, 왕복 정리 `Apply(rotate(S, r), Diff(S, T)) = T`, 결과 동치(`Outcome Equivalence`) 기반 `AMBIGUOUS_TARGET_POSITION`.
3. **복합 생물학 피처 · 번역/ORF · 발현 경계 (반례 ⑦, 심화 ⑤)**:
   - 원형 ORF 종료 보장(`start + n`), `join`/인트론/origin-crossing 피처 및 대체 개시코돈(`GTG`/`TTG`) 지원.
   - 보호 피처(`ori`, 마커, 프로모터, 지정 CDS) 서열 생존 + **단일 원형 내 `ori`와 선택 마커 공존**.
   - RBS–ATG 간격(E. coli 5~9 bp) / Kozak 보존, N-말단 `ATG` 유지, C-말단 기존 종결코돈 제거 + 말단 종결코돈 보존.
   - **동의 치환 불일치 공리 (T23)**: Exact-Target 모드에서 아미노산이 같아도 염기 1개가 다르면 `Mismatch`.
   - 숙주 내 긴 직접 반복($\ge 50\text{--}100\text{ bp}$)에 의한 RecA 결실 경고(심화 ②).
4. **선별 대조 & 진단 구분 가능성 공리 (심화 ④)**:
   - **마커 충돌**: $\text{Marker}(\text{Donor}) = \text{Marker}(\text{Vector}) \implies \text{Requires}(\text{DpnI(if }dam^+\text{)} \lor \text{GelExtract} \lor \text{DonorUniqueCut})$.
   - **진단 구분**: 비유일/배경 산물 존재 시 진단 절단 또는 Colony PCR의 밴드 크기 분포가 아가로스 젤 해상도($\ge \Delta_{\text{gel}}$)로 `Target`, `Inverted`, `EmptyVector`를 엄격히 구분.
5. **다중 라운드 계보 · 정책 · 파서 메타 공리 (심화 ⑥)**:
   - `expect` 염기 검증(stale coordinate 차단), No-Op 금지, near-exact tandem 카피수 변경 거부, $\text{Round}_k.\text{in} = \text{Round}_{k-1}.\text{out}$, Hard Exclusion, Pin 불변, 동점 명시.
   - FASTA/GenBank/SnapGene `.dna` 파서 왕복 보존(`parse(serialize(M)) ~ M`).

---

## 7. Layer 6 — 3중 독립 게이트 · 명시적 전제 · 종단간 Master Theorem

1. **상호 비의존 3중 게이트**:
   - **Gate 1 (Oligo/Rule)**: $\Phi_{\text{Primer}}$ + 특이성/등급 직교 판정.
   - **Gate 2 (Forward Sim)**: 프라이머·템플릿·효소로부터 물리적으로 도달 가능한 **전체 산물 집합** 전수 열거.
   - **Gate 3 (Backward Reconstruct)**: Gate 2에 의존하지 않고 접합부/재조합부 축약만으로 독립 재조립 후 목표 분자와 1염기 단위 비교.
2. **6대 주입 오류 필수 검출 정리**: 1염기 변조, 말단 반복 파손, junction overlap 변조, 비결합 core, strand 반전, amplicon 절단 주입 시 최소 1개 게이트 차단.
3. **사후 시퀀싱 QC 커버리지**: 모든 접합부·변이부·반복배열을 margin 포함해 읽을 수 있는 유일 결합 검증 리드 존재.
4. **명시적 전제(`Assumptions`) & 종단간 Master Theorem**:
   - 모든 정리는 `A : Assumptions`를 명시 인자로 받으며, 미확인 전제가 있으면 `CertifiedPass` 생성 불가.
   - **유일 조립 방식**:
     $$\Phi_{\text{Core}}(A, P) \land \Phi_{\text{PCR}}(A, T, P) \land \Phi_{\text{Method}}(A, V, T, P) \land \text{Gate}_1 \land \text{Gate}_2 \land \text{Gate}_3$$
     $$\implies \big(\text{ReachableProducts}(V, T, P) = \{\text{Target}\}\big) \land \text{NoSynonymousDrift} \land \text{ProtectedIntact} \land \text{ORFValid}$$
   - **본질적 다중 산물 방식**(Blunt / 단일효소 / 비방향성 TA): `ReachableProducts = {Target, InvertedTarget, ...}` 집합 전체의 정확성과 `DiagnosticDistinguishable`을 증명.
   - **다중 라운드 귀납 정리**: 각 라운드 $1 \dots r$이 Master Theorem과 계보 연결을 만족하면 최종 산물 무결성이 귀납적으로 성립.

---

## 8. 실전 검증 보강 공리 (Split-Insert SDM · 37°C Overlap Cloner · 랩 프로파일)

실제 7,235 bp 플라스미드 `EL → (GGGGS)x3` (45 bp 치환·삽입) 실험의 저농도 PCR 및 1/2 실패 사례 역분석을 통해 도출되어 Lean 4 모듈([`PcrAndSdm.lean`](lean/CloningSpec/PcrAndSdm.lean), [`HomologyAssembly.lean`](lean/CloningSpec/HomologyAssembly.lean), [`MasterGate.lean`](lean/CloningSpec/MasterGate.lean), [`RealWorld45bpSdmExample.lean`](lean/CloningSpec/RealWorld45bpSdmExample.lean))에 정식 편입된 4개 보강 공리입니다.

1. **Split-Insert Partial-Overlap SDM 정식 분기 (`SdmMode.SplitInsertOverlap`)**:
   - 점돌연변이형(`editSpan + 2 ≤ ov`)과 별도로, 장쇄 삽입($\sim 13\text{--}50\text{ bp}$)을 Fwd/Rev 5'-tail에 나누어 싣고 내부 $ov \ge 15\text{ bp}$ overlap을 공유하는 분할 삽입형 SDM을 정식 경로로 지원(`splitInsert_amplicon_circularizes_to_target` 증명 완료).
2. **Liu–Naismith 프라이머 격리 방지 부등식 & 3단계 등급 (`evaluatePartialOverlapSdm`)**:
   - **Blocked**: $ov < 15\text{ bp}$, 합성 상한 초과, 또는 열역학 역전($T_m(\text{3' core}) \le T_m(\text{5' overlap})$).
   - **PassWithCaution**: $T_m(\text{3' core}) - T_m(\text{5' overlap}) < 5.0^\circ\text{C}$ (프라이머 격리·저농도 PCR 위험), 의도치 않은 내부 반복 슬리피지 $\Delta G_{37} < -9.0\text{ kcal/mol}$, 또는 플라스미드 비타깃 반복 영역과 $\ge 11\text{ bp}$ 연속 일치.
   - **CertifiedPass**: 위 3개 위험 조건을 모두 통과한 고수율·무슬리피지 설계.
3. **조립 키트 반응 온도 기반 2차 구조·슬리피지 게이트 (`OverlapAssemblyKit`)**:
   - **ELPIS Overlap Cloner (37°C, $\ge 15\text{ bp}$, $\le 6$조각)** vs **In-Fusion / Gibson HiFi (50°C)**: 노출된 단일가닥 말단의 최악 슬리피지/헤어핀 $T_m$은 반드시 $T_{\text{rxn}} - 5.0^\circ\text{C}$ 이하(37°C 키트는 $\le 32.0^\circ\text{C}$, 50°C 키트는 $\le 45.0^\circ\text{C}$)여야 함(`elpis_37c_catches_slippage_missed_at_50c` 증명 완료).
4. **단일 코어 + `LabProfile` 인벤토리 라우팅 (`myLabProfile` vs `universalProfile`)**:
   - **`myLabProfile` (우리 랩 프리셋)**: NEB T4 DNA Ligase + NEB DpnI + ELPIS Overlap Cloner (37°C) + Platinum SuperFi II (60°C universal annealing, blunt proofreading, dU stall) & KOD Hot Start (blunt proofreading, dU stall). 미보유 시약/비호환 경로(KLD/PNK, USER, TA, Gateway)는 전략 라우터에서 자동 제외.
   - **`universalProfile`**: 18종 전체 클로닝 경로 및 전 중합효소 계열 활성화.
