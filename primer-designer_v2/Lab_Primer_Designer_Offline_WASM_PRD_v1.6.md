# Lab Primer Designer — Offline-first Rust/WASM Cloning Design Studio

**기획·구현 명세서 (PRD v1.6, 2026-10-27)**  
**기준:** 랩 「260909_랩_cloning_종합가이드.docx」(rev.2, 2026-09-08 개정)  
**목표:** ① 원본 DNA→목표 DNA 자동 추천과 ② 사용자가 편집과 단계 순서를 고르는 가이드형 수동 설계 모두에서 프라이머를 자동 계산하고, **선호 Tm→조건부 완화→대체 클로닝 전략**을 탐색한 뒤, **3개의 독립적인 in-silico 검증 관문**을 통과한 후보마다 시약량·PCR cycle·후처리까지 명시된 실행용 프로토콜과 **오프라인 `.xlsx` 실험기록**을 생성하는 로컬 전용 설계기.  
**절대적 원칙:** 입력한 비공개 DNA 서열 및 파생물은 어떠한 외부 서버로도 전송하지 않는다. 서버에서 프라이머 설계 연산을 수행하지 않는다.

> **기술적으로 구별할 것:** CDN으로 최초 접속하는 경우 프로그램 파일을 다운로드하므로 '외부 인터넷과 절대 연결하지 않는' 조건과 동시에 충족할 수 없다. 가장 엄격한 운용은 서명된 정적 프로그램을 각 PC에 설치하고 `127.0.0.1`에서 구동하며 네트워크를 차단하는 **완전 오프라인 모드**이다. 네트워크 연결이 허용되는 별도 **CDN 배포 모드**에서도 서버가 서열을 받지 않도록 할 수 있지만, 실행 코드 공급망과 클라이언트 환경에 대한 신뢰가 필요하다. Rust/WASM만으로 기밀성은 보장되지 않는다.

---

> **v1.6 (2026-10-27) 최종 클로닝 분류 정책:** 사용자 선택 메뉴와 자동 추천은 최상위 범주를 **① SDM ② In-Fusion (Insert 1/2/3) ③ Inverse PCR**로 고정한다. 3개 방법은 **서로 동등한 추천 대상**이며 `Inverse PCR + In-Fusion`을 기본/핵심 우선 방법으로 정하지 않는다. 다만 **Inverse PCR은 PCR에 의한 선형화 기법이지 자체 원형화/조립 화학이 아니므로**, 실험 최종 산물이 원형 플라스미드여야 할 때에는 실제 검증된 재원형화 또는 후속 조립 단계가 반드시 필요하다. In-Fusion의 벡터 선형화 방법으로 inverse PCR을 필요 시 사용 가능하다. 전통적 `RE + T4 ligation`은 **지원 제외**이다. 이 규칙이 문서의 이전 method 우선순위/표기보다 우선한다.

> **v1.4 (2026-10-27) 최종선택/Freeze/Excel 정책:** 사용자 선택 전 후보 PASS와 선택 후 재검증 PASS는 분리한다. 선택한 최종 모든 primer·Round·donor·protocol을 **세 번 재검증**해 고정하고, 고정 스냅샷만으로 발주/실험기록 Excel을 생성한다. 설계 실패 시 원인별 **복수 대안**을 제시하고 사용자가 선택한다. [17장]이 기존 출력/상태 규칙보다 우선한다.

> **v1.3 · 2026-10-26 사용자 확정 랩 PCR 조성 및 연장시간 정책:** 기본 **50µL 고정**(2× MM 25µL, FW primer 2µL, RV primer 2µL, DNA 1~2µL, DW 20 또는 19µL). **랩 기본 Extension 40초/kb (SuperFi II·KOD 모두)**, 어려운 서열의 선택적 45초/kb. 60초/kb는 기본값에서 제외. **40/45초는 제조사 기본값이 아닌 사용자 정의 보수적 설정이며, wet-lab 검증 전에는 `LAB_PROVISIONAL`**. SuperFi II 제조사 15~30초/kb, KOD 해당 제품/랩 rev.2 25초/kb와 구분한다. KOD 실사용 SKU, initial/extension 온도는 반드시 확인. 기존 v1.2의 25/30초/kb 자동 기본값 및 20µL 예시보다 이 정책이 우선한다.

## 0. 사용자가 선택하는 **3개 클로닝 방법** — v1.6 단일 진실의 원천

**UI에서 보이는 최상위 방법 이름은 다음 세 가지뿐이다.** `Inverse PCR + In-Fusion`, `RE-linearization + In-Fusion`, `Insert PCR + In-Fusion`, `gBlock + In-Fusion`, `Multi-fragment In-Fusion`은 별개의 최상위 메뉴가 아니라 **하위 준비 방식·서열 출처·조립 전략**으로 분해한다.

| 최상위 Method ID | 화면 표시 | 하위 선택값 | 핵심 엔진 작업 |
|---|---|---|---|
| `SDM` | **SDM** | Liu–Naismith partial-overlap, mutation 종류, edit 크기, primer locking | SDM primer + overlap + 예상 최종 플라스미드 검증 |
| `INFUSION` | **In-Fusion** | `insert_count=1/2/3`, Insert 1..N donor/source, 순서·방향, vector linearization=`RE`/`INVERSE_PCR`, DNA 합성 여부 | donor PCR + backbone 준비 + 전체 조립 junction 검증 |
| `INVERSE_PCR` | **Inverse PCR** | 삭제/선형화 목적, 기대 선형 산물, 필요 시 후속 검증된 `recircularization_route` | back-to-back primer, 원형 템플릿 결합 및 PCR 산물·후처리 검증 |

### In-Fusion 1~3 Inserts의 정확한 의미

- **Insert 1개** = backbone 1 + insert 1 = DNA fragment 총 **2개**, 환형 연결 junction **2개**.
- **Insert 2개** = backbone 1 + insert 2 = fragment 총 **3개**, 환형 연결 junction **3개**.
- **Insert 3개** = backbone 1 + insert 3 = fragment 총 **4개**, 환형 연결 junction **4개**.
- Insert 각각 `source_id`, `source_type=donor_plasmid|PCR_product|synthetic_dsDNA`, `source_interval`, `orientation`, `source_sequence_sha256`, `derived_fragment_id`, 해당되는 F/R primer, 처리 순서를 필수 추적한다. 부재하는 insert 출처는 `NOT_PROVIDED` 처리한다.
- **Vector linearization은 In-Fusion 내부 준비 단계**이다. 가능한 방법은 `RE_DIGEST` 또는 `INVERSE_PCR`; 현재 보유 시약·전처리 가능성에 따라 자동 비교 또는 사용자가 고정한다. `RE_DIGEST`는 T4 ligation을 뜻하지 않는다.
- 3개 초과 Insert는 기본 원샷 선택 범위를 넘는다. 가능한 경우 **In-Fusion 복수 Round**로 분할하여 각 Round에 1~3 Insert만 넣는다. 동시 조립 4개 이상 Insert는 별도 검증된 프로필/범위 확장 시만 지원한다.

### Inverse PCR 독립 모드의 경계

- **Inverse PCR은 기본적으로 증폭·선형화 작업**이다. `Inverse PCR → DpnI/정제 → 선형 PCR 산물`까지만 지정되면 결과는 유효한 `LINEAR_PRODUCT_ONLY` 상태지만 **원형 플라스미드 cloning 완료로 선언하지 않는다**.
- 원형 plasmid 제작이 목표이면 `recircularization_route`를 필수로 지정한다. 허용 가능한 route는 랩에서 실제 검증된 상동성 기반 재원형화 또는 명시적 후속 **In-Fusion** 등이다. 검증된 route가 없으면 `NO_ASSEMBLY_ROUTE`이며 후보/Freeze를 차단한다. **T4 ligation을 자동 대안으로 추가하지 않는다.**
- 별도 Inverse PCR 화면에서 primer pair, 기질 원형 좌표, 절단될 구간, 선형 PCR 제품을 볼 수 있어야 하며, 후속 In-Fusion이 **불필요할 수도 있다**는 것이 UI의 핵심이다.

### 방법 추천 알고리즘 (중립성 필수)

1. `SDM`, `INFUSION`, `INVERSE_PCR`을 **모두 feasibility 탐색에 제출**한다. 특정 범주를 하드코딩해서 항상 1순위로 두지 않는다.
2. 목표 변경의 크기·종류, primer core 특이성, 반복서열, template availability, fragment/junction 수, round 수, 증폭 길이, 예상 오프타깃/오조립, 보유 시약, 비용·시간을 기준으로 **동일한 설명 가능한 점수 규칙**을 적용한다.
3. Inverse PCR이 후속 조립 없이 원형 목표를 완성할 수 없는 경우 `LINEAR_PRODUCT_ONLY`/`NO_ASSEMBLY_ROUTE` 처리하고, 필요한 경우 `INFUSION` 조립을 **사용자에게 선택 가능한 substep**으로 제시한다.
4. 자동 추천은 가용한 경로별 차선책을 제시하고, 수동 모드에서 방법을 lock한 경우 **실행 불가능한 이유만 보고**한다. 몰래 다른 방법으로 변경하지 않는다.
5. 최종 사용자가 선택한 후 **서열/primer → PCR·조립 시뮬레이션 → 독립적인 최종 재구성** 3회를 재실행하고, 고정 스냅샷 및 엑셀에 `method=SDM|INFUSION|INVERSE_PCR`, `insert_count`, `vector_linearization`, `recircularization_route`, 각 insert source/primer를 기록한다.

#### Rust 데이터 모델 예시

```rust
enum CloningMethod {
    Sdm { edits: Vec<EditOperation> },
    InFusion { inserts: Vec<InsertSpec>, vector_preparation: VectorPreparation },
    InversePcr { product_intent: InversePcrIntent, recircularization: Option<ValidatedAssemblyRoute> },
}
enum VectorPreparation { RestrictionDigest, InversePcr }
struct InsertSpec { source_id: String, fragment_id: String, orientation: Strand }
// Validate InFusion inserts.len() in 1..=3 on every Round.
// For circular final targets, InversePcr requires independently validated assembly.
// These enums describe UI design intents, not automatically successful wet-lab reactions.
```

## 1. 사용자 목표 및 비목표

### 반드시 하는 일
1. `.dna`(SnapGene; 지원 검증 후), GenBank, FASTA, 텍스트, CSV/TSV 서열과 annotation을 가져온다. 원형·선형 DNA를 구별한다.
2. `원본 서열`과 `목표 최종 서열`을 입력하면 변화를 식별한다. substitution, insertion, deletion, inversion, fusion, fragment reorder, repeated-unit change, multiple edits, circular-origin crossing을 지원한다.
3. 2~3개 이상의 가능한 제작 전략을 생성하고 랩 보유 시약·제약에 따라 우선순위를 매긴다. 선택 이유와 불가능한 이유를 모두 표시한다.
4. 유전자/서열 기준으로 프라이머를 설계·평가하고, 예상 PCR 생산물·경쟁 오프타깃 생산물·절단 조각·조립 산물을 열거한다.
5. 선호 Tm·ΔTm 기준을 충족하는 후보를 먼저 찾되 실패 시 B/C 완화 단계와 대체 방법을 제시한다. 완화는 열역학·특이성·실험 조건에 한하며 서열 정확성/보안/필수 화학 조건을 완화하지 않는다. **Validation 1/2/3 모두 PASS일 때만** 발주용 후보로 표시한다. C 등급은 명시적 사용자 승인까지 필요하다. 'PASS'는 **in-silico validation**이며 실제 wet-lab 성공 보증은 아니다.
6. 각 Round 및 모든 통과 후보에 대해 발주용 5′→3′ primer table, oligo tail/core 분리, **정확한 시약 분주량 계산·마스터믹스·PCR thermal program·정제/DpnI/assembly/transform/QC SOP**, 겔 예상 밴드, colony PCR/시퀀싱 검증 프라이머, 날짜·설계주제·설계자·Round 기록을 포함한 `.xlsx`, 최종 GenBank/FASTA·프로젝트 파일을 내보낸다.
7. 인터넷이 완전히 끊긴 상태에서도 모든 계산·파일 입출력·보고서 생성이 가능하다.

7. **수동 설계 모드:** source-only 상태에서 사용자가 삽입/치환/삭제/역위/도메인 fusion과 위치를 순차 지정하여 목표 서열을 만들거나, 이미 입력한 목표 서열에서 단계/방법/프라이머 부위만 수동 고정(잠금)할 수 있다. 매 Round마다 intermediate를 명확히 하고 독립 검증한다.

### 하지 않는 일
- 알려지지 않은 생물학적 template 출처를 추측하지 않는다. 신규 삽입 서열이 기존 plasmid/제공 template에 없으면 '합성 DNA/외부 donor 필요'라고 표시한다.
- 원본과 최종 서열의 **정확한 DNA 일치**가 요구되면 synonymous codon 변경을 무단 수행하지 않는다. 대안 최종 서열은 별도 승인 받아야 한다.
- PCR 증폭 효율, 실제 transformant 생성률, 정확한 band intensity를 보장하지 않는다.
- 외부 Primer-BLAST, NCBI, Tm 웹계산기, 실시간 enzyme database 등을 런타임에 호출하지 않는다.
- 사용자 비공개 plasmid나 primer를 원격 분석 서비스·로그·크래시 리포트·AI API·CDN endpoint로 보내지 않는다.

## 2. 제품 페이지/화면

| 페이지 | 입력 | 표시/기능 | 완료 조건 |
|---|---|---|---|
| 0. Workspace | 원본 파일/서열·기본 reagent profile | 원형/선형, features, 서열 뷰어, 프로젝트 일시 메모리 보관 | feature 및 방향/좌표 정확 |
| 1. **Auto Planner** | 원본·목표 최종 서열·허용 가능한 염기 차이 | circular-aware diff, 편집 이벤트, 경계, 방법 3안·rank와 위험/비용/일정, 자재 필요 | 목표 산물로 역조립 가능한 모든 단계 설명 |
| 1-1. **Guided Manual Designer** | 원본 서열 필수; 목표 DNA 또는 사용자 편집 단계 선택 | 삽입·치환·결실·fusion·방향 변경 위저드, Round 1..N, method/primer/junction 위치 lock, 제약 완화 승인 | Round별 primer는 엔진 계산, 검증 및 자동 생성 intermediate 보유 |
| 2. Standard Primer | 부위, 목적, 길이/Tm 제약 | PCR·colony PCR·sequencing·서열확인 프라이머 | template mismatch 및 타깃 특이성 검사 |
| 3. Mutation/SDM | plasmid, variant set | Liu–Naismith partial-overlap·deletion·multi-site | 정확한 junction/ORF 및 overlap 검증 |
| 4. Cloning Modes | 수정 목표, backbone, insert 0~3개 | **SDM / In-Fusion (Insert 1·2·3) / Inverse PCR** 3개 선택 카드; 각 방법에서 상세 하위 단계 선택 | 조립 후보·선형화 방법·재원형화 방법·최종 목표 일치 검증 |
| 5. Repeats & Difficult DNA | TRE/UAS/GS linker 등 | tandem repeat 지도, 비고유 annealing/off-target, 대체 경계·donor·DNA synthesis 제안 | 반복 단위 손실 위험 평가 |
| 6. In-silico Simulator | 전략 또는 기존 사용자 primer | 모든 PCR product·gel band·cut fragments·assembly graph·순환 plasmid·번역 | 1/2/3 검증 로그 |
| 7. Order / QC | PASS 설계 | primer 순서표, 정제 권장, 비용, 예상 PCR 세팅, colony PCR, Sanger primers | 서열·코어/테일·결과 검증 프라이머 내보내기 |
| 7-1. **Protocol Builder** | PASS된 Round, 시약/SKU·stock 농도·template 농도·반응 수/volume | 반응별 µL 표, master mix, PCR 사이클, 후처리, QC, 소모 시약 계산·검증 | 물량 부족/미확인 품목은 READY 금지 |
| 7-2. **Excel Export** | 날짜·주제·설계자·Round·선택 후보 | 실험 요약/Primer 주문표/Reaction mix/Cycler/Protocol/Round/QC/Rules/Change log 포함 `.xlsx` | 인터넷 없이 다운로드·수식/단위 검증, 입력 서열 엑셀에 노출 경고 |
| 8. Protocol / Rule Editor | 랩 가이드, 시약, SOP | 버전별 default & hard/soft checks, polymerase cycles, reagent inventory | 변경 이력·재현 가능한 실행 |
| 9. Offline Security | 실행 환경 | 네트워크 차단 모드, 빌드 해시, 데이터 지속성, 감사 시험 | 네트워크 요청 0건 통과 |

좌표는 **내부 0-based half-open**, 사용자 UI/GenBank 출력은 **1-based inclusive**를 쓰고, 모든 위치에 방향(strand)과 topology를 표시한다. 원형 plasmid에서 시작 지점이 다른 동일 서열은 circular rotation equivalent로 정규화하되 annotation 좌표를 보존한다. Reverse-complement 동일성은 사용자 의도·feature 방향에 따른 **선택적 판정**이다.

## 3. 지원해야 할 설계 시나리오 전체 지도

### A. 기본 PCR / 확인
- 일반 PCR, inverse PCR, colony PCR, nested PCR, diagnostic flanking PCR, Sanger forward/reverse, 반복 영역 밖의 양방향 sequencing, long-range PCR.
- high/low GC, AT-rich 구간, 3′ GC clamp, homopolymer, primer dimer/hairpin, primer pair mismatch, circular template wrap-around.
- multiplex PCR/degenerate primer/allele-specific PCR는 고급 기능으로 분리. qPCR/RT-PCR/probe 설계와 LAMP는 서로 다른 제약이 있으므로 **명확히 별도의 모듈**로 개발.

### B. 변이 생성
- Single base substitution, multi-base substitution, 1~n bp insertion/deletion, long deletion, block replacement, simultaneous multiple mutations.
- coding sequence/frame 유지, premature stop, frameshift, start/stop, epitope tag, signal peptide, linker length change, fusion junction 및 protease cleavage site.
- synonymous codon diversification **optional alternate target**, optimized repeat removal, guide-compliant Liu–Naismith partial-overlap; 필요 시 back-to-back + 적절한 assembly chemistry 대안.

### C. Cloning / DNA assembly
- Existing plasmid donor → recipient, donor PCR, RE single/double digestion for vector linearization, incompatible RE screening (no T4 ligation).
- **상위 방식 SDM**: Liu–Naismith partial-overlap 방식으로 점변이·치환·삽입·삭제를 수행하며, 실제 실험 프로토콜은 랩 SOP에 따른다.
- **상위 방식 In-Fusion**: Backbone + **Insert 1개 / 2개 / 3개**의 3개 서브모드. 벡터는 제한효소 절단 또는 inverse PCR로 선형화할 수 있다. Insert는 donor plasmid PCR, PCR product, 사용자 제공 합성 dsDNA(gBlock) 등에서 가져올 수 있다. Insert 3개는 vector 포함 총 4조각이며 junction 4개를 평가한다.
- **상위 방식 Inverse PCR**: 삭제/백본 선형화 등 원형 템플릿의 back-to-back PCR 설계를 직접 선택한다. **원형 최종 플라스미드를 만들려면 검증된 재원형화 기작을 명시**해야 하며, 미지정이면 `LINEAR_PRODUCT_ONLY`/`NO_ASSEMBLY_ROUTE`로 표시한다. 후속 In-Fusion은 필요한 경우에만 연결한다.
- 4개 이상 Insert가 필요하면 In-Fusion을 2단계 이상으로 나누거나 사용자 승인으로 별도 확장 프로필을 사용한다. 3개 초과 Insert를 기본 선택 메뉴에 임의 추가하지 않는다.
- **후속 확장 후보(이번 버전 제외):** Golden Gate / Type IIS+ligase; 별도 reagent·검증·전용 구현을 확보한 다음 명시적 승인으로만 추가한다.

### D. 고난도 및 반복 DNA
- TRE/tetO repeats, UAS/GAL4 repeats, tandem enhancers, GS-linker Gly/Ser low-complexity, homologous domains 2 copies, repeated promoters/terminators, duplicated gene segments.
- Near-perfect repeats with one-base changes, repeated-unit ±1, sequence swaps between identical domains, homopolymer runs, GC-rich repeats, palindromes, inverted repeats.
- 한 분자에서 특정 repeat copy를 지정했으나 주변 정보로 구별할 수 없으면 **모호성으로 차단**. source/target 서열이 동일한 여러 편집 경로를 허용하면 '결과적으로 동일한 경우'로 표현하되 의도된 위치의 증거를 별도 요구.
- ambiguous IUPAC bases, multiple ambiguous donor choices, heavily mutated targets, segments rearranged across circular origin.

## 4. 입력 데이터 모델

```rust
struct DnaMolecule { id: String, sequence: Vec<Base>, topology: Topology,
  features: Vec<Feature>, provenance: TemplateProvenance }
enum Topology { Linear, Circular }
struct DesignRequest { source: DnaMolecule, target: Option<DnaMolecule>,
  additional_templates: Vec<DnaMolecule>, fixed_dna_target: bool,
  permitted_edit_regions: Vec<Interval>, protected_features: Vec<FeatureId>,
  reagent_profile: ReagentProfile, constraints: DesignConstraints,
  mode: DesignMode, user_edits: Vec<ManualEdit>, rounds: Vec<RoundSpec>,
  relaxation_policy: RelaxationPolicy, experiment_meta: ExperimentMeta }
enum DesignMode { Auto, GuidedManual, Hybrid }
struct ManualEdit { op: EditOperation, region: Interval, new_sequence: Option<String>,
  target_feature: Option<FeatureId>, coordinate_space: String, intent: String }
struct RoundSpec { id: String, input_product_id: String, edits: Vec<ManualEdit>,
  method_preference: Option<CloningMethod>, locked_primers: Vec<String>,
  locked_junctions: Vec<Interval>, dependencies: Vec<String> }
struct RelaxationPolicy { tier: String, allowed_exception: bool, reason: Option<String> }
struct ExperimentMeta { experiment_date: String, design_topic: String,
  researcher: Option<String>, project_id: String }
struct Primer { id: String, strand: Strand, sequence_5to3: String,
  annealing_3prime: String, tail_5prime: String, source_template_id: String,
  binding_locations: Vec<Hit>, tm_annealing: f64, tm_full: Option<f64>,
  gc_percent: f64, hairpin: ThermoScore, homodimer: ThermoScore }
struct Plan { steps: Vec<CloningStep>, intermediate_products: Vec<DnaMolecule>,
  primer_list: Vec<Primer>, candidate_products: Vec<PredictedProduct>,
  score: PlanScore, validations: [ValidationReport; 3] }
```

파일 입력은 파일 선택 UI에서 **브라우저 로컬 File API로만** 읽는다. 지원 포맷은 FASTA/GenBank를 우선 확정하고 `.dna`는 공식적인 도구가 허용하는 parsing을 검증한 후 지원 상태를 명시한다. `.dna`를 지원 못하면 GenBank export 후 import하도록 안내하되 **인터넷 변환 사이트 이용을 안내하면 안 된다**. Import 속 DNA의 feature·topology·ambiguity·orientation 정보가 유실되면 보안과 별도로 경고 및 확인을 요구한다.

### Source → target 정렬 엔진
1. 두 원형 서열의 회전과 방향을 고려하여 shared k-mer anchors를 찾는다.
2. unique anchor 주변에서 banded/global alignment를 수행하고 edit blocks를 만든다. 단순 전역 DP `O(n*m)`만으로 긴 반복을 다루지 않는다.
3. 동일한 최소 편집이 여러 위치에서 가능한 경우 single '정답 diff'를 강요하지 않는다. 모든 plausible mappings를 관리하고 original annotations/feature border/context로 disambiguation한다.
4. 변이 blocks를 합칠지 나눌지, 증폭 가능한 fragment로 나눌지 탐색한다. source template이 없는 target segment는 de novo synthesis 필요로 표시.
5. 각 method route를 역방향 계획하여 primer, PCR, digestion, assembly, transformation, QC 단계로 구체화한다.

## 5. Lab SOP 기본 Rules (rev.2 + 2026-10-26 랩 실사용 기준 v1.2)

**중요:** 아래 수치는 **검증된 랩 기본값**이지 자연 법칙/보장 성공 조건이 아니다. `HARD` = 화학/서열 논리적 불가능·원하는 산물과 불일치; `SOFT` = 품질·실무 권고; `PROFILE` = 시약사 매뉴얼과 로컬 검증 결과에 따라 재설정 가능한 조건.

| Parameter | 랩 기본값 | 판정 |
|---|---|---|
| 3′ template-annealing | 18~22 nt | SOFT; 일반 PCR 18~27 nt까지 탐색 |
| Annealing Tm | **Preferred 60~65℃** | SOFT, salt/Mg²⁺/primer 농도 반영; 아래 A/B/C ladder 별도 운영 |
| Pair ΔTm | **Preferred ≤5℃** (가능하면 더 근접한 후보에 가산점) | SOFT, 3′ template-binding cores 기준; 단일 primer에는 해당 없음 |
| GC | 40~60% | SOFT |
| 3′ GC clamp | 1~2 G/C 선호 | SOFT, 무조건 필수 아님 |
| Hairpin | Tm <35℃ 랩 기준 | SOFT, full primer 구조 확인 |
| Dimer | 3′ end 상보성 및 thermodynamic penalty | SOFT, hetero-/homo-dimer 모두 |
| 올리고 길이 | 우선 ≤60 nt | SOFT, >60 시 경고/분할/합성 추천 |
| Primer Tm | 초기 cycle은 **3′ annealing region만** | HARD 계산 규칙. 전체 oligo 2차구조 계산도 함께 |
| Lab SDM overlap | Liu–Naismith F/R tail 부분 중복 합계 15 bp | METHOD-specific, end overlap 유일성 검사 |
| In-Fusion overlap | 15~20 bp, multi 20 bp 우선 | METHOD-specific; junction별 Tm/유일성 필요 |
| **PCR 반응 총량** | **50 µL/reaction 고정 (랩 표준)** | LAB_LOCK: 별도 승인 없는 한 20/25µL 프로토콜 생성 금지 |
| **2× Polymerase Master Mix** | **25 µL** | LAB_LOCK: KOD Hot Start **2× Master Mix** 또는 Platinum SuperFi II **2× Master Mix**; 순수 enzyme 원액 25µL로 오인 금지 |
| **F primer** | **2 µL** | LAB_LOCK: 실제 stock 농도 확인하여 최종 농도 검증. 10µM stock이면 최종 0.4µM |
| **R primer** | **2 µL** | LAB_LOCK: F+R 총 4µL. 10µM stock이면 각각 최종 0.4µM |
| **Template DNA** | **1~2 µL** | LAB_LOCK: 사용자 지정, stock ng/µL 기준 투입 ng 검증 |
| **DW/nuclease-free water** | **20µL(DNA 1µL) 또는 19µL(DNA 2µL)** | COMPUTED: `50−25−2−2−DNA`, 분주량 총합 50µL 필수 |
| **Extension 안정성 원칙** | **랩 기본 40초/kb, 어려운 경우 45초/kb 선택, 60초/kb 자동 기본 제외** | `LAB_PROVISIONAL`: 제조사 초과값이므로 경고 표시, 사용자 승인·실험 결과 기록. 산물 길이 및 비특이 결합 위험을 별도 평가 |
| SDM cycle | 17 | PROFILE default |
| KOD Hot Start MM | ≤약 6~8 kb, tail ≤약 20 nt일 때 우선 고려 | 랩 경험적 PROFILE; 초과=다른 효소 추천이지 물리적 불가능 판정 아님 |
| KOD thermal profile | 랩 rev.2 초기 98℃ 2분, extension 68℃ 유지(실제 SKU 교차확인). **랩 선택 기본 40초/kb**, 어려운 경우 45초/kb. 기존 rev.2 25초/kb는 제조사/기록용 기준값 | LAB_PROVISIONAL. 서로 다른 제품의 cycle 조건 혼용 금지 |
| SuperFi II | 긴 amplicon, 긴 tail, high-GC/구조 복잡성에서 우선 | PROFILE |
| SuperFi II thermal | 98℃ 30초; 98℃ 10초, 60℃ universal anneal, 72℃ **랩 선택 기본 40초/kb** (제조사 표준 15~30초/kb), 어려운 경우 45초/kb; final 72℃ 5분 | LAB_PROVISIONAL. 제조사 범위보다 길다는 점을 명시하고 실험 결과로 보정 |
| KOD 제품 구분 | 실제 보유한 **KOD Hot Start 2× Master Mix**의 SKU 확인 | EMD Millipore 문서상 별도 95℃/70℃ 조건도 존재. 랩 98℃/68℃ 실사용 프로필과 충돌하면 명시적 선택·승인 요구 |
| Vector inverse PCR | 25~30 cycles | PROFILE |
| 일반 PCR | KOD 25~30 / SuperFi II 34 cycles(랩 기본) | PROFILE |
| DpnI | 메틸화된 template 제거, lab 37℃ 1h | 기질 methylation/효소 처리 조건이 중요. 실제 digest의 완결 보증 불가 |
| Elpis In-Fusion | 37℃ 1h; vector:insert=1:2 기본 | PROFILE (제조사별 mix 대체 불가) |
| Conventional RE + T4 ligase cloning | **지원 제외**; 이 route의 primer·ligation SOP·Excel 옵션 자동 생성 금지 | EXCLUDED |
| Synthesis route | >120 bp 새 ins/sub에서 합성 dsDNA + In-Fusion 우선 | SOFT, 제조 가능 길이/반복제약은 provider profile에 따름 |

Liu–Naismith의 말단 중복과 In-Fusion의 fragment 사이 상동성은 기작이 다르므로 같은 코드를 사용해도 방법별 검증 규칙을 구분한다. **Inverse PCR로 선형화된 DNA는 자동 원형화되는 것이 아니므로**, 선택된 In-Fusion overlap 또는 검증된 별도 조립 기작이 없는 경우 결과를 `NO_ASSEMBLY_ROUTE`로 차단한다. 일반 RE/T4 ligation 및 KLD는 현재 지원하지 않는다.

## 5-A. 구현용 하위 작업 registry (v1.6; 상위 방법 메뉴가 아님)

**상위 `CloningMethod` enum과 UI method 선택의 유일한 원천은 0장의 `SDM | INFUSION | INVERSE_PCR` 3개이다.** 아래 ID는 프로토콜·시뮬레이터가 구성하는 **내부 작업 단계**로만 사용하며, 별도의 네 번째/다섯 번째 클로닝 방법으로 사용자에게 노출하지 않는다.

| Strategy ID | 구현 범위 | 의미 / 필수 검증 |
|---|---|---|
| `LIU_NAISMITH_SDM` | SDM 내부 구현 | Point mutation, insertion/deletion/substitution, partial-overlap 방식; SDM primer 및 예상 원형화 검증 |
| `INVERSE_PCR_INFUSION` | **In-Fusion 내부 선택적 조합** | In-Fusion의 벡터 선형화 옵션으로 inverse PCR을 사용하거나, Inverse PCR 이후 사용자가 후속 In-Fusion 조립을 선택한 경우에만 실행 |
| `RE_LINEARIZE_INFUSION` | In-Fusion 내부 전처리 | 제한효소로 vector를 선형화한 후 overlap-based In-Fusion; restriction site/sticky end는 선형화 검증용이며 T4 ligase route 불허 |
| `INSERT_PCR_INFUSION` | In-Fusion 내부 donor 준비 | 공여 plasmid/cDNA 등에서 insert PCR 후 In-Fusion 조립; vector linearization 방법은 별도 선택 |
| `GBLOCK_INFUSION` | In-Fusion 내부 Insert source | 긴 치환/삽입 서열 합성 또는 반복 영역을 통째로 교체, vector와 조립 |
| `MULTIFRAGMENT_INFUSION` | In-Fusion Insert 2/3 내부 조립 | 다중 fragment 및 반복 조립 가능 경로 탐색; junction 특이성 및 오조립 검사 |
| `SEQUENTIAL_ROUNDS` | 필수 workflow | 앞 Round product를 다음 Round template로 사용하는 단계별 조립 계획 (단일 chemical method가 아님) |
| `GOLDEN_GATE_FUTURE` | 이번 버전 **미구현** | 별도 enzyme/ligation 검증이 필요한 후속 확장; UI 기본 옵션에서는 숨김 |
| `RE_T4_LIGATION` | **지원 제외** | 기존 RE-cut → T4 ligase cloning은 추천·수동 강제·시뮬레이션·프로토콜·엑셀 내보내기 금지 |

**Implementation fail-closed:** 오래된 프로젝트에서 `RE_T4_LIGATION`을 읽으면 `UNSUPPORTED_METHOD` 오류와 **새 상위 선택지 `SDM` / `INFUSION` / `INVERSE_PCR` 중 사용자가 직접 선택하도록 하는 마이그레이션 안내**만 보여 준다. 대체 경로 선택 후 primer/reaction/protocol 모두 새로 계산하고 3중 재검증을 한다. 다른 경로로 조용히 변환하지 않는다.

## 6. 3′ 결합·열역학·특이성 엔진

- 각 primer의 3′ template-bound core와 5′ non-template tail을 **독립 데이터 필드**로 저장한다. 발주 서열은 항상 5′→3′로 출력한다. Reverse primer core는 template reverse-complement 기준.
- Tm 계산: nearest-neighbor thermodynamics(염농도/Mg²⁺/dNTP/oligo concentration/염기 ambiguity 모델)로 구현하고 Primer3 `ntthal`/reference fixture와 비교 시험한다. 단순 Wallace rule은 예비 UI 수치로만 사용할 것.
- Self-dimer, heterodimer, hairpin, homopolymers, clamp, 3′ end binding thermodynamics, GC profiles, local secondary structures를 평가한다. full-length oligo hairpin/dimer와 core-only binding Tm을 혼동하지 않는다.
- 원본 및 제공된 **모든 donor/vector 양방향**, 원형 경계, 전체 plasmid에서 exact hit와 제한적 mismatch hit를 열거한다. `3′ last 5/8/10 nt` 일치 여부와 3′ 불일치 위치별 위험도를 따로 계산한다.
- hit가 1개여도 2개 primer가 형성할 수 있는 unintended oriented product를 모두 탐색한다. hit가 여러 개여도 primer pair상 증폭 불가능한 binding은 별도 낮은 위험 등급으로 분류한다.
- 설계 결과가 반복서열을 피할 수 없으면 프라이머 결합 지점을 고유 flank까지 이동, amplicon fragment 분할, donor 합성/시퀀스 재코딩(사용자 승인 필요), RE-digest 대안을 우선 탐색한다.
- Sanger 검증 primer는 자체 결합 특이성, repeat에서 충분히 떨어진 읽기 시작점, 양방향 커버리지·read 경계를 평가한다. 반복 수가 불확실하면 '긴 읽기/추가 프라이머 필요' 표기.

## 7. Repeat-aware 알고리즘

1. 서열에서 exact/near-exact tandem repeat, low-complexity, reverse/inverted repeat를 탐지한다. motif length, copy count, variant positions, unique flanks, repeat entropy를 주석화한다.
2. 각 candidate annealing core의 binding list를 전체 template 및 제공 background에서 생성한다. 가능한 모든 3′ anchored hits를 열거한다.
3. 프라이머 쌍의 모든 상대적 위치에서 가능한 PCR fragment 길이/방향을 탐색한다(원형 경계 포함). 랩 표준 기대 product와 경쟁 product를 구분한다.
4. assembly에서는 homology graph를 만들고 각 junction overlap이 의도한 접합 외에 다른 곳에 붙는 가능한 edge를 탐지한다. 같은 15~30 nt 반복에서 의도치 않은 deletion·duplication·reordering을 **가상 산물로 기록**한다.
5. Repeat copy count change는 flank-to-flank primers를 우선 추천하고, plasmid가 너무 길면 분할/합성 옵션을 제시한다.
6. repeat 안에서 위치가 구별 불가능하면 UI에 `AMBIGUOUS_TARGET_POSITION`을 표시하고 이를 **PASS로 포장하지 않는다**.
7. Codon diversification은 amino acid equality, regulatory motif, splice motifs, restriction sites, RNA elements, codon usage trade-offs를 계산하고 **대안 최종 DNA**로만 출력한다.

## 8. 장거리 신규 서열·다중 조립 계획

- 1~50 bp 편집: **SDM을 후보로 포함**하되 특정 방법의 절대 우선권은 없다. primer 길이·특이성·반복 위험·시약·단계 수를 비교해 SDM / In-Fusion / Inverse PCR을 함께 평가한다.
- 50~120 bp: primer-encoded strategy와 synthetic donor strategy를 비교. 80~120 bp는 불필요한 아주 긴 oligo를 강요하지 않는다.
- >120 bp 신규 서열: In-Fusion의 donor PCR 또는 합성 dsDNA 경로를 **후보로 평가**한다. 신규 서열 출처·반복 위험·분할 필요성에 따라 Insert 1/2/3 및 multi-round 대안을 함께 비교한다.
- 제조 가능한 3 kb를 초과하는 새 조각: vendor max length는 프로필 값으로 두고 0.5~3 kb 단위로 분할 또는 제공 DNA PCR donor를 이용한다. repeat/hairpin/GC 제한이 있으면 분할 경계를 바꾼다.
- 여러 조각: graph 노드=fragment, edge=junction. overlap unique, length, Tm, 3′ binding, fragment stability를 jointly optimize한다. 4+ fragment에서 길이와 비특이 조립 위험을 고려해 2+2 hierarchical assembly를 제시한다.
- 각 route에 필요한 시약/효소/RE site/기질 methylation/In-Fusion assembly compatibility/cost/time/배양 단계 수/ sequencing 확인 위치를 생성한다.
- 골격 backbone의 ori, 항생제 내성, promoter, terminator/polyA, ORF, start-stop, signal peptide, cleavage site 등의 feature 보존을 판정한다. **부위별 허용된 변화**가 지정되어 있다면 그 예외를 정식 기록한다.

## 9. 3단계 검증 파이프라인 — 한 함수를 세 번 돌리지 말 것

### Validation 1. 설계 전제 및 primer 품질 검증 (`Sequence & Rules`)
- 파일 parsing, IUPAC, strand, topology, reverse complement, location, user target ambiguity 검사.
- 각 primer core/template exact binding, tail designation, Tm, GC, 3′ clamp, hairpin/dimers, synthesis length, reference constraints, overlap structure, exon/ORF/frame/기능성 site 영향 평가.
- **Hard fail**: 필수 template 없음, 원형/선형 모순, target 복수 해석 미해결, 정확히 일치하지 않는 primer-binding model, 허용 불가 요소 파괴.
- Soft warnings는 사용자가 확인하면 후보 유지, warn waiver 이유를 manifest에 기록.

### Validation 2. 독립 in-silico PCR + digestion + assembly (`Reaction Simulation`)
- Cycle 1 primer–template anchoring은 **3′ annealing core만** 사용. Primer 5′ tail을 반영하여 primer-derived PCR product를 구축. Cycle 2 이후 tail 포함 길이를 추적한다.
- 각 primer의 가능한 mispriming hits·orientation·amplicon size를 열거. 메인 밴드뿐 아니라 shorter/longer off-target product도 산출.
- 원형 whole-plasmid/inverse PCR, multi-template, RE recognition/cut for linearization and overlap/In-Fusion 가능한 조립 junction을 각각 해당 chemistry별로 simulation.
- DpnI/background와 실제 assembly yield 등 실제 kinetic 확률은 **증명하지 않는다**. 후보 결과와 불확실성을 표시.
- 의도치 않은 fragment assembly(반복서열 오조립, 뒤집힌 insert, 중복/결실, 빈 vector)를 별도로 시뮬레이션. 유효 ori/marker를 포함한 오산물 위험을 표시.

### Validation 3. **별도 재구성 경로**에서 목표 대조 (`Target Reconstruction & QC`)
- Validation 2와 독립적인 구현/코드 경로로 primer sequence, source fragment, overlap junction, enzyme cuts로부터 최종 생성물을 재구성(가능하면 참조 fixture 및 독립 테스트 오라클).
- 원형일 경우 rotation-aware exact alignment; 총 길이·완전 base equality·copy count·junction·orientation·frame·translated proteins·protected feature 비교.
- `desired_target_exact_match`는 필수. 사용자가 승인하지 않은 silent substitution 한 염기도 불합격. **한 가지 의도된 산물만 생성**된다는 보장은 하지 않으므로 competing products는 별도 risk check.
- Sanger/colony PCR primer의 기대 product/검출 가능한 변이 범위까지 평가. 의도된 차이를 Sanger가 구별 못 하면 `QC_INSUFFICIENT`로 차단.

**최종 상태:** `PASS_3X_IN_SILICO` / `PASS_WITH_WARNINGS` / `BLOCKED` / `NOT_ASSESSABLE`. 위험이 생물학적 수율 예측과 연결되는 경우 비율·성공확률 숫자를 근거 없이 만들지 않는다. 최종 발주 승인자는 연구자.

```text
User source + target + available template
  → circular-aware diff (multiple mappings, if ambiguous)
  → generate & rank strategies (all chemistries in local reagent profile)
  → design primer variants for each strategy
  → Gate 1: sequence/rules/thermodynamics
  → Gate 2: all possible in-silico PCR + assembly products
  → Gate 3: independent circular/exact target reconstruction + QC
  → all pass? yes: order-ready + alternative plans
             no: replan boundaries/primers/method, else BLOCKED with reasons
```

## 10. 전략 추천 점수 (예시·튜닝 가능)

- **Hard constraints first**: 최종 목표 DNA/기능 유지, 소스·reagent 존재, 올바른 3′ priming과 route-specific assembly 가능성.
- 그다음 Pareto rank: 특이성·반복 misassembly 위험, PCR 개수, fragment 개수, long-PCR 부담, 합성 조각 개수 및 가격, primer 개수/길이, expected sequencing burden, 랩 인력/시간.
- '가장 싼 것', '가장 성공 가능성이 높은 것', '가장 빠른 것'을 병렬 추천하되 cost/yield는 입력 근거가 있는 경우만 수치화.
- **권장안 A/B/C 각각** `왜 선택했는지`, `어떤 target coordinate를 바꾸는지`, `어디에서 primer가 붙는지`, `예상 최종 벡터는 무엇인지`, `제작 및 QC가 무엇인지` 설명.
- `Ruleset v2026-09-rev2` 해시, 계산 엔진 버전, 파라미터, 샘플 ID, 경고 waivers, 참고 문서 버전 기록. 그러나 사용자가 저장을 선택하지 않은 서열은 기록 금지.
- **사용자 조정가능:** 전략 자동/수동/혼합, Tm 완화 등급, 최적화 목적(시약비/프라이머 짧게/반복 안정성/단계 수), 사용자 고정 Primer 또는 junction, 단계별 구조. 고정한 것에 대해 불가능한 이유를 설명하며 자동으로 수정하지 않는다.


## 10-A. 핵심 개선: '선호 → 차선 → 예외' Primer 최적화

사용자는 **3′ template annealing core Tm 60~65℃, Forward/Reverse 간 차이 ≤5℃**를 희망한다. 이를 `PREFERRED`, `FALLBACK`, `CONDITIONAL` 구간으로 나누어야 한다. 모든 범위는 경험적 설정이며, 시약별 thermodynamics와 오프타깃 조건이 우선한다.

| 등급 | 3′ core Tm (각 primer) | core ΔTm(F-R) | 제품 동작 | 승인 |
|---|---|---|---|---|
| A / `PREFERRED` | 60~65℃ | ≤5℃, 3℃ 이하 가산점 | 자동 우선 추천 | 일반 승인 |
| B / `FALLBACK` | 58~67℃ | ≤5℃ | A 후보가 충분하지 않으면 검색, "권장 범위 이탈" 표시 | 사용자가 확인 |
| C / `CONDITIONAL` | 55~70℃ | ≤8℃ | B로도 해법 없고 제조사/SOP 조건이 허용할 때만; 경고·gradient/방법 변경 제안 | **명시적 예외 승인 필수** |
| D / `REPLAN` | C 외 또는 근거 없는 반응조건 | 초과/의미 없음 | 더 긴 unique flank, PCR fragment 분할, cloning chemistry 교체, 합성 donor 제시 | 실험 READY 불허 |

- B/C 범위는 **프라이머 개별 수치만으로 통과를 의미하지 않는다**. 3′ 결합·경쟁 산물·hairpin/dimer·시약 annealing profile을 확인해야 한다. `C`라는 등급 자체는 `PASS_3X_IN_SILICO`와 다른 축(`approved_exception`)으로 관리한다.
- A 후보가 존재할 때도 사용자는 랩 경험에 따라 B 또는 특정 method를 선호할 수 있다. A가 구조적으로 고위험이면 A를 강제하지 않는다. 안전성 및 특이성 > 방법 실행 가능성 > Tm 등급 > 편의 순으로 점수화.
- 정확한 DNA·보호 feature·원형 방향·클로닝 화학의 적법성·3단계 독립 검증은 어떤 tier에서도 절대 완화 금지.
- UI는 `Tm(F)`, `Tm(R)`, `ΔTm`, `A/B/C`, `이탈 원인`, `대체안`, `승인 사유`를 나란히 표시. 5′ tail 포함 total oligo Tm을 core Tm과 혼동 금지.
- 가급적 동일 계산 알고리즘/염 농도/primer 농도로 쌍을 비교한다. 고정 반응 조건의 SuperFi II universal annealing 60℃와 core Tm 60~65℃ 선호는 **별도 파라미터**다. 제조사 2-step PCR 조건을 length alone이 아닌 **annealing-only primer 길이**로 검증한다.
- 후보 검색이 실패하면 3′ annealing core 길이 ±1~8nt 변경, 시작 위치 이동, primer tail/junction 분배, 방법/fragment 분할의 순서로 재탐색. 사용자가 `A only`로 잠근 경우 자동 B/C 전환 금지.
- `force_pass` 금지: 사용자가 조건을 완화했더라도 최종 상태는 `PASS_3X_IN_SILICO + GRADE_C + APPROVED_EXCEPTION`, 또는 `BLOCKED`이다.

예시 내부 설정 (`config/primer_constraints.toml`; 값과 승인 사유를 프로젝트에 고정):

```toml
[primer_design]
core_tm_preferred_c = [60.0, 65.0]
pair_delta_tm_preferred_max_c = 5.0
core_tm_fallback_c = [58.0, 67.0]
pair_delta_tm_fallback_max_c = 5.0
core_tm_conditional_c = [55.0, 70.0]
pair_delta_tm_conditional_max_c = 8.0
conditional_requires_explicit_approval = true
relax_specificity_hard_fail = false
relax_final_sequence_equality = false
run_order = ["preferred", "fallback", "conditional", "replan"]
```

## 10-B. 신규 핵심 화면: 가이드형 수동 / 자동 / 혼합 설계

### 3개 진입 모드

1. **Automatic (Source→Target)**: 원본 DNA와 목표 DNA에서 diff를 찾아 method/round/primer 자동 작성, A/B/C 후보 비교.
2. **Guided Manual (Source + Edits)**: 원본만 넣어도 가능. 사용자에게 `Point mutation / Insertion / Substitution / Deletion / Inversion / Domain swap / Fusion / Repeat copy change / Add tag` 편집 명령을 안내. 프라이머는 프로그램이 계산한다.
3. **Hybrid (Source→Target + 사용자 경로 지정)**: 목표 DNA는 그대로 확정하되, 사용자가 라운드 개수, 개별 단계의 edit 집합, donor 선택, SDM/In-Fusion, primer anchor, junction 위치 등을 지정/잠금. 나머지만 프로그램이 설계한다.

### Guided Manual 위저드 단계

1. 플라스미드 import → 원형/선형 및 feature/strand/좌표 지도 표시.
2. 수정 방식 선택 → Sequence Viewer에서 시작/끝 클릭 또는 feature 선택; `G`/`C` 같은 1nt부터 길이가 긴 영역까지 지정. 원형 plasmid의 origin crossing은 시각적으로 연결.
3. **편집 내용** 입력: insertion 위치와 새 염기, substitution 원래/새 서열, deletion 시작·끝, domain swap donor/방향, repeat motif copy 숫자. 변경 전후 서열의 preview 및 amino acid/ORF 영향.
4. **Round Planner**: `+Round`, `Move earlier/later`, `Split step`, `Merge step`, `Branch` 등. Round 2 template는 Round 1의 특정 완료 clone과 연결. 매 단계 `intermediate plasmid` 생성.
5. **방법 선택**: `자동 비교`, `SDM`, `In-Fusion`, `Inverse PCR` 3개 범주. In-Fusion 선택 시 **Insert 1개 / 2개 / 3개** 중 선택하고 각 Insert source와 순서, backbone 선형화(`RE`/`Inverse PCR`)를 추가 지정한다. `Inverse PCR`은 별도 사용 화면을 가지며, 후속 재원형화·조립이 필요하면 명시적 substep으로 추가한다. 특정 방법을 잠그면 다른 방법으로 몰래 전환하지 않는다.
6. **자동 primer 후보 3~10개씩** 제시. 선택한 부분을 수동 고정하고 나머지 mate primer만 재설계하는 `Lock F`, `Lock R`, `Lock junction`, `Shift region`, `Try shorter oligos`, `Relax to B/C`, `Switch cloning method` 지원.
7. **Round별 3-check** → PCR 산물 목록/겔/조립 결과/중간 DNA 확인. 실패한 round와 개선 제안 노출. 마지막 Round 완료 후 전체 최종 플라스미드에 추가 exact comparison.
8. **승인 및 프로토콜 내보내기**: Ready 후보, 시약 및 stock 농도 확인, `.xlsx`, `.fasta`, `.gb`, 오프라인 프로젝트 파일로 내보내기.

### 반드시 처리할 수동 예외
- `수동 목표 DNA 미입력`: 단계별 edit로 target을 생성하고 사용자가 최종 DNA 확인.
- `목표 DNA도 입력`: 수동 단계 전체가 목표에 1bp까지 일치해야 통과.
- `수동 PCR primer 입력`: 반드시 3′ 결합부, 5′ tail, homodimer, off-target, 반응조건을 동일하게 재평가. **사용자 입력이라고 해서 무검증 발주 금지**.
- `Round 1 product unclear`: 여러 예상 plasmid가 존재하면 특정 clone을 자동으로 성공 가정하지 말고 각 branch를 비교하고 sequencing checkpoint 부여.
- `이미 사용 중인 primer`: primer ID/sequence와 기존 발주 이력 재사용 가능하나 각 Round의 source template에 다시 검증.
- 모든 상태 변경은 Undo/Redo 가능. 편집기에서는 DNA를 수동 키보드 입력할 수 있지만 5′→3′ 방향·서열 문법 검사를 반드시 수행.

## 10-C. 시약량·PCR cycle·후처리까지 계산하는 **실험 Protocol Builder**

**원칙:** 디자인 3단계 PASS와 **`WET_LAB_READY`**는 별도 상태이다. `WET_LAB_READY`는 계산된 설계가 실제 reagent profile, stock 농도, 반응 부피, 기질 출처, 장비 cycle 설정이 모두 채워졌다는 뜻이지 실제 성공을 보장한다는 뜻은 아니다.

### 입력하는 데이터 / 없으면 '알 수 없음'
- 개별 Round `experiment_date`, `design_topic`, 연구자/프로젝트, source template ID, version, expected bp, target product ID.
- 실제 시약명, 제조사, SKU, kit 유형(2× MM or standalone enzyme), 로컬 SOP revision, 보관 상태/활성, 전체 reaction volume(랩 표준 50µL로 잠금), 반응수/replicates, master-mix 과량 퍼센트, 가능한 피펫 최소 분주량.
- Primer stock concentration (µM; 발주 프라이머 FW/RV 각 2µL 고정 후 실제 final µM을 역산), DNA template stock (ng/µL), desired input (1~2µL; ng 환산), assembly vector/insert fragment length and ng/µL, buffer stock factor, enzyme units/µL, RE digestion compatible conditions.
- `KOD Hot Start MM`과 `Platinum SuperFi II MM`을 구분. 제품명이 불완전하거나 'lab validated'인지 확인되지 않으면 동일 조성으로 추정하지 않는다.
- 매 method `PCR`, `PCR cleanup`, `DpnI`(template methylation 확인), `RE digestion`, `gel extraction`, `In-Fusion`, `transformation`, `colony PCR`, `Sanger` 중 필요한 단계만 계획에 넣는다. 비필요 단계 자동 삽입 금지.

### 계산 엔진(모두 단위 검사)
- Stock dilution: `C_final(µM) = C_stock(µM) × 2µL / 50µL`로 **랩의 2µL/primer를 우선** 계산한다. 목표 농도와 다르면 묵시적으로 µL를 바꾸지 말고 stock 재희석/사용자 별도 승인 분기. `Template_ng = (1 또는 2 µL) × template_stock_ng_per_µL`이며 랩의 투입량 제한을 우선 검증한다.
- Master mix: 공통 용액은 `per_reaction_volume × N × (1 + overage_fraction)`; template/개별 Primer는 동일한 종류인지 확인한 뒤 개별 가산. 과량 취급·시료 낭비 경고.
- `V_water = 50 - (25 + 2 + 2 + V_template)` µL, `V_template ∈ {1,2}µL` 기본 정책 → DNA 1µL일 때 **20µL**, DNA 2µL일 때 **19µL**. 정확한 50µL를 만족하지 않거나 0/미상 primer·DNA stock, Mix 2×→1× 불일치, volume limit 문제가 있으면 **차단**. 새로운 첨가제를 허용하려면 water부터 차감하고 SOP 예외 승인.
- 이중가닥 DNA 몰수 `pmol = ng × 1000 / (bp × 660)` (근삿값; bp당 평균 660 g/mol). 따라서 **1kb DNA 660ng=1pmol**, 100ng≈0.1515pmol. 다른 분자 형태(oligo ssDNA)와 혼용 금지.
- PCR extension: `ceil(amplicon_bp / 1000 × seconds_per_kb)`로 초 단위 계산해 장비 허용 단위로 올림; 짧은 산물은 프로필 지정 최소 extension 시간 적용. **SuperFi II와 KOD Hot Start의 랩 기본 40초/kb (각각 제조사 기본 15~30초/kb 및 rev.2 기준 25초/kb보다 긴 사용자 정책)**, 어려운 template 대안 45초/kb, **60초/kb는 자동 선택 금지**. 5′ tail/whole-plasmid 포함 목표 **실제 PCR 산물 길이**로 재계산. 길고 고GC 또는 반복이 심한 template라도 자동으로 45초를 강제하지 말고 특이성과 PCR 경로를 먼저 검사하고 사용자에게 선택지를 제시한다. method별 cycle 프리셋 구분.
- In-Fusion 및 restriction enzyme의 **정확한 mix/enzyme volume**은 해당 브랜드·SKU·kit buffer 활성 조건이 프로필에 있어야만 기입한다. 랩 가이드의 '37℃ 1h' / 몰비 정보만으로 reagent µL를 임의 생성하지 않는다.
- `no water`, `impossible concentrations`, `not enough stock`, `too short reaction hold`, `unknown methylation`, `incompatible enzyme`, `unsupported T4 ligation route`는 구체적 이유 표시.

### 랩 표준 계산 예시: Platinum SuperFi II 또는 KOD Hot Start **2× PCR Master Mix (50µL 고정)**

**랩 입력 확정:** 1 reaction = **50µL**, 2× Master Mix **25µL**, F primer **2µL**, R primer **2µL**, template DNA **1~2µL**, nuclease-free water = **50−25−2−2−DNA**. *25µL는 순수 polymerase가 아닌 premixed 2× mix*. 각 primer stock을 10µM라고 가정할 때 최종은 **0.4µM each** (사용자 stock 농도는 확인 필수).

| Component | 계산식 | Template 1µL일 때 | Template 2µL일 때 |
|---|---|---:|---:|
| 2× Polymerase Master Mix | 50 / 2 | **25 µL** | **25 µL** |
| Forward primer | 랩 고정 분주량 | **2 µL** | **2 µL** |
| Reverse primer | 랩 고정 분주량 | **2 µL** | **2 µL** |
| Template DNA | 사용자 선택 | **1 µL** | **2 µL** |
| DW / nuclease-free water | 50 − (25+2+2+Template) | **20 µL** | **19 µL** |
| **합계** | `SUM(component volumes)` | **50 µL** | **50 µL** |

**제조사 조건과 사용자 정의 랩 정책 구분:** Platinum SuperFi II 제조사는 50µL 반응에서 2× Mix 25µL 및 72℃ 15~30초/kb를 제시한다. 사용자 요청으로 설정한 **40초/kb는 제조사 범위보다 긴 검증 전 랩 기본 정책**으로, 8kb=320초(5분20초), 8.2kb=328초(10초 단위 올림: 330초=5분30초)이다. KOD Hot Start의 랩 가이드 rev.2 기준은 68℃ 25초/kb이지만 새 사용자 정의 기본은 **40초/kb**, 기존 초기 98℃ 2분/extension 68℃는 랩 SOP에 따라 유지한다. EMD KOD Hot Start Master Mix 제품 자료에는 70℃ 25초/kb(>3kb), 초기 95℃ 2분 등 차이가 있으므로 실제 SKU 교차 검증 및 사용자 승인이 필요하다. 복잡한 서열의 45초/kb도 사용자 정의 옵션이고, **특히 >5kb에서 SuperFi II 제조사의 긴 extension 안전성 입증이 아니라는 점**을 표시한다. 온도와 반응 조성은 효소별로 섞지 않는다. PCR 효율은 in-silico PASS만으로 확정하지 않고 bench validation으로 평가한다.

**Cycle 구분:** 랩 SDM(Liu–Naismith)은 **17 cycles** 유지; vector inverse 및 insert PCR은 랩 가이드의 각 별도 cycle 수. SuperFi II 공식 일반 PCR은 25~35회이며 SDM 랩 표준 17과 혼동하지 않는다. 60초/kb(1분/kb)는 과거 보수적 설정으로 `LEGACY` 플래그에 보관할 수 있지만 기본 생성값이나 자동 탐색 첫 후보로 쓰지 않는다.

**준비상태:** DNA ng/µL 또는 primer stock µM이 미기입되었더라도 *정해진 µL*는 보여줄 수 있으나 최종 DNA ng와 primer final µM은 `UNKNOWN`, `WET_LAB_READY`는 차단. 사용자가 농도를 확인한 뒤 재검증하도록 한다.

출처(개발/오프라인 앱에 로컬 PDF/프로필 메타데이터만 동봉, 실행 중 HTTP 호출 금지): Thermo Fisher `MAN0018860`, https://assets.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018860_Platinum_SuperFi_II_PCR_MM_UG.pdf. 일반 PCR cycle 조건과 2-step 옵션 주의: 제조사 2-step은 **비상보적인 5′ tag를 제외한 template 결합 primer 길이 >30nt**를 확인할 것.

### 자동 출력되는 '실험 실행 카드'
- `ROUND 02 · NAME · DATE`, 조립 방식·enzyme/SKU·template ID·expected product length/bands, 사용 primer F/R 5′→3′+core/tail+Tm+ΔTm/tier.
- `PCR mixture` 단일 반응 µL와 n회 master-mix µL, stock→final 농도 및 분주 순서, 실험자 체크박스.
- `Thermal cycler`: initial/denaturation/annealing/extension/final/hold(temperature, seconds, cycles). gradient PCR는 B/C 경고의 옵션이며 적용 가능한 제조사 조건 검토 후에만 생성.
- `Post-PCR`: cleanup/DpnI/RE digest/In-Fusion/transform 중 필요 항목만; 각 항목의 정확한 µL·효소·시간·온도는 *해당 SKU validated local SOP 존재 시* 출력.
- `QC`: 예상 겔 크기, 예상 off-target band, colony PCR 조건, sequencing primer/검증 목표, '실제 결과' 입력 칸.
- `provenance`: 실험가이드 version, reagent profile hash, engine build, Tm relaxation waiver, 세 검증 결과.

### `READY` 상태 체계
`DESIGN_PASS_3X` / `PROTOCOL_INPUTS_MISSING` / `PROTOCOL_CALCULATED` / `WET_LAB_READY_AFTER_USER_CONFIRMATION` / `EXPERIMENT_PERFORMED` / `SEQUENCE_CONFIRMED`. `WET_LAB_READY`는 실제 성공 검증과 구분. 실험 후 Sanger 결과를 import하면 `SEQUENCE_CONFIRMED`가 될 수 있다.

## 10-D. 엑셀 `.xlsx` 내보내기 명세 (프로젝트별 1개 파일, **오프라인만**; 최종 Frozen 조건은 §17 우선)

기본 파일명: `YYYYMMDD_<safe_project_id>_<safe_design_topic>_Primer_and_Cloning_Plan.xlsx`. 엑셀 파일 자체에 원본 및 비공개 프라이머/서열이 포함되므로 저장·공유 정책을 명시한다. 원본 DNA 전체 서열은 기본적으로 **Excel에 생략**하고 `genbank/FASTA` 별도 사용자 선택 저장; 주문 프라이머 염기서열은 사용자의 요청에 따라 Excel에 포함.

| Sheet | 필수 컬럼 / 기능 |
|---|---|
| `00_Overview` | 날짜, 설계주제, 프로젝트, 연구자, 모드, 총 Round, 목적, lab SOP, 세 검증결과, 조건 완화 및 최종 상태 |
| `01_Primer_Order` | Round, primer ID, F/R, 서열 **5′→3′**, 길이, 5′ tail, 3′ core, core Tm, pair ΔTm, GC%, tier, binding site/strand, 3단계 결과, oligo purification, 발주 수량, 메모 |
| `02_Round_Plan` | Round 번호, source template ID, 편집 유형·좌표, 변경 전/후, 사용 method, 예상 intermediate 길이, 단계 의존성·QC |
| `03_PCR_Setup` | Reaction ID, Round, reagent, SKU, stock, computed final, **랩 잠금 50µL**, 2× Mix 25µL, FW+RV 각 2µL, DNA 1~2µL, DW 자동 잔량(20/19µL), 반응수, overage, master mix µL, 분주 메모; formula: C1V1, volume sum/water, 최종 농도 검증 |
| `04_Thermocycler` | Round/reaction, 단계, 온도 ℃, **amplicon bp×polymerase별 extension sec/kb의 계산식**, 시간 초, 반복 cycle, 산물 길이, polymerase profile/SOP 출처. 사용자 선택 랩 기본은 두 효소 모두 **40초/kb**, 어려운 서열 선택 옵션 **45초/kb**. manufacturer reference 25/30초/kb와 분리; 60초/kb 자동 추천 금지 |
| `05_Protocol` | 각 Round 순서대로 PCR·cleanup·DpnI·RE linearization·In-Fusion·transformation·colony PCR·sequencing 등의 단계, µL·온도·시간·체크박스·주의 |
| `06_InSilico_QC` | 단계별 Gate1/2/3, Tm tier, off-target 예상 band, 최종 target match, sequence length/ORF/repeats 보호 status 및 경고/승인 |
| `07_Sequencing` | seq primer, target region, predicted read span, 확인해야 할 junction/ORF/repeat, 실제 Sanger read 결과/관찰 |
| `08_Reagents` | 랩별 reagent/제조사/SKU/buffer/stock profile/SOP revision, 소스 PDF 출처 및 버전, 명시한 승인자 |
| `09_Change_Log` | date/time, user, change, before/after, parameter override, reason, validation rerun, approval |

- 각 Round의 PCR·후처리 시약량은 직접 하드코딩한 값이 아니라 **원본 입력과 단위·반응수에 연결된 수식 또는 계산 결과+검증 기록**이다. `10µM×2µL/50µL=0.4µM`처럼 고정 50µL 랩 조성에 대한 unit-aware 검증 수행. Excel을 편집해서 값이 바뀌면 앱의 과거 검증은 무효이며 재검증 필요.
- workbook 첫 화면에 실제 실험 수행 가능 여부와 `in-silico only` 표기를 표시. 누락 stock이 존재하면 `PROTOCOL_INPUTS_MISSING` 상태와 빨간 '미완성' 셀 노출. 입력 없이 재료량을 적당히 추정하는 '완성 프로토콜' 금지.
- xlsx는 **WASM/브라우저 내부**에서 OOXML ZIP 생성. 외부 export API, 서버 변환 도구, 원격 spreadsheet integration 불허. CSV export 보조 옵션.
- Excel **formula injection 방어**: 입력한 sample/project/primer 이름/annotation 문자열의 앞글자가 `=`, `+`, `-`, `@`일 때 실행식/수식으로 저장하지 않음. CSV escaping과 XLSX cell explicit type 유지.
- `Snapshot`: export 시 파일 안에 규칙/시약 버전, 앱 버전, timezone, 날짜, saved status, waiver 사유를 포함. 수동 프로토콜의 실제 측정·수정은 별도 필드에 저장하여 **계산값과 관찰값**을 혼동하지 않는다.
- 선택적 편의: `Unique Order List` (동일 primer 여러 round에 반복 사용하면 한 번 발주), `Master Mix Summary`, `Checklist Print`, `CSV for oligo ordering`, `project-only bundle`.
- 내보내기 시 **모든 줄에 '실험 바로 실행 가능한 상태'인지** `WET_LAB_READY_AFTER_USER_CONFIRMATION` 경고 필수. 데이터가 비밀인 경우 생성한 xlsx 파일의 저장 폴더도 보안 정책 대상임을 알린다.

## 11. 보안 / 배포 아키텍처

### 권장 A — 진정한 완전 오프라인(기본)
- 빌드 머신에서 Rust deterministic core + frontend를 vendor-lockfile 기반으로 빌드, 재현 가능한 release bundle 생성, SHA-256 서명/검증, 개발 소스/의존성 보안 스캔.
- 각 연구자 PC에 서명된 번들 설치. 127.0.0.1 로컬 정적 자산 서버 또는 package 내장 localhost server 실행. 컴퓨터 네트워크 어댑터/방화벽 정책으로 외부 egress 차단. **기본은 server-side sequence processing 없음**.
- HTML/JS/CSS/font/SVG/WASM/enzyme DB/codon table 모두 번들에 포함. 외부 폰트·이미지·패키지 CDN·Google Analytics·telemetry·sentry·기본 online help 없음.
- 입력한 서열·프라이머·결과는 Rust/WASM 브라우저 메모리에만 놓고, 명시적 '파일로 저장' 버튼에 한해 로컬 다운로드. localStorage/IndexedDB 자동 저장 OFF 기본. 민감 서열 및 실패 입력값은 콘솔/에러 로그에도 출력 금지.
- 엄격한 CSP를 적용한다. 로컬 서버의 `.wasm`을 `fetch()`로 읽는 일반적인 로더라면 `connect-src 'self'`가 필요하다(이때 origin은 반드시 `127.0.0.1`/`localhost`로 고정, 외부 host는 불허). 예: `default-src 'self'; connect-src 'self'; img-src 'self' blob: data:; object-src 'none'; frame-src 'none'; form-action 'none'; base-uri 'none'`. `connect-src 'none'`을 원하면 WASM을 네트워크 API 호출 없이 번들로 적재하는 별도 로더가 필요하다. 실제 WASM/Worker 작동을 해치지 않는 `script-src`/`worker-src` 최소 권한 조합을 테스트한다. **CSP는 보조통제**일 뿐 OS 네트워크 차단을 대체하지 않는다.
- Service Worker/PWA가 꼭 필요하지 않다면 오프라인 localhost package에서는 생략 가능. 필요한 경우 업데이트 네트워크 확인이 발생하지 않는지 시험.
- 개발 중에도 실제 기밀 서열로 원격 AI 코딩 에이전트, CI 서비스, 공용 issue tracker, 브라우저 extension을 사용하지 않는다. 모든 테스트 fixture는 인공 생성 서열.

### 대안 B — 제한 접근 CDN 정적 코드 + 로컬 계산(보안 요구 완화 시)
- 인터넷 최초 접속/앱 업데이트는 존재. static assets만 내려받고 사용자 DNA는 업로드하지 않는다. 클라이언트 권한 인증/CDN 접속 통제는 별개 문제.
- self-hosted 고정 버전 asset, immutable hash, CSP, 사전 감사를 실시하고 Service Worker offline-first cache 후 비밀 입력 전 **무선 네트워크 차단**을 사용자에게 요구.
- CDN 공급자가 악성 JS/WASM을 배포하면 입력 유출 가능성 존재. CDN '서열 업로드 없음'은 '코드 공급망으로부터 기밀성 보호'를 의미하지 않는다.
- 공개 URL로 서버에 배포하지 않더라도 CDN 요청에는 IP/UA 등 접속 metadata가 남을 수 있다. 완전 비연결성을 필요로 할 때 사용 금지.

### 보안 수용 시험
1. OS firewall에서 외부 egress DENY, DNS blocked 상태에서 모든 화면·프라이머 설계·export가 성공한다.
2. Playwright/network capture와 브라우저 DevTools를 함께 사용해 '서열 입력 전/후/내보내기 후' 외부 요청 0건. localhost의 최초 정적 asset 요청은 별도 집계.
3. 단위시험으로 fetch/XMLHttpRequest/WebSocket/EventSource/sendBeacon/비콘 이미지/iframe/form submit/리포팅 endpoint가 앱에 존재하지 않거나 브라우저·CSP에서 차단됨을 확인.
4. 비공개 DNA를 포함한 filename·annotation·오류 메시지·stack trace가 telemetry/log/cache에 남지 않음을 확인.
5. 공격시험: 악성 FASTA/GenBank annotation HTML injection, 대용량 입력, malformed `.dna`, wasm memory exhaustion, DOS, XSS, 경로 탐색(로컬 서버) 차단.
6. 배포 프로그램 해시·서명 검증 및 third-party dependency SBOM/라이선스 점검.

**중요한 한계:** 이미 손상된 OS, 악성 브라우저 extension, 로컬 악성코드, 물리적 PC 접근까지 Rust/WASM이나 CSP만으로 막을 수 없다. 연구자 PC의 endpoint 보안까지 통제해야 한다.

## 12. 기술 스택 / Rust workspace

```text
lab-primer-designer/
  crates/
    dna-core/           # base, topology, reverse complement, features, ORF, circular align
    sequence-diff/      # long-sequence anchors, repeated-region ambiguity
    primer-thermo/      # NN Tm, hairpin, homodimer, heterodimer, salt profiles
    specificity/        # exact+mismatch hit index, all primer-pair products
    repeat-analysis/    # tandem/approx/inverted repeats, unique flank map
    cloning-planner/    # method graph, constraint solver, strategy rank
    reaction-sim/       # independent PCR, restriction, assembly simulation
    product-validator/  # independent reconstruction, exact sequence & QC
    protocols/          # lab rev2 defaults, SKU-reagent inventories and stock schema
    reaction-calculator/# C1V1, mastermix, DNA fmol/pmol, volume/units
    manual-workflow/    # guided edit operations, per-round lineage, locks and branching
    relaxation-engine/  # preference levels, quality penalties, explicit overrides
    file-io/            # FASTA/GenBank (and validated SnapGene)
    report/             # .xlsx OOXML entirely local / CSV / JSON / FASTA / GenBank
    wasm-api/           # wasm-bindgen or Rust-first UI access
  web/
    src/                # UI only, no server requests/remote API
    static/             # self-hosted static resources and logos
  test-fixtures/        # SYNTHETIC DNA ONLY, known golden results
  tools/                # offline release packaging, SBOM, security tests
```

- **Rust core pure/deterministic**, WASM wrapper 얇게 구성. SPA UI는 Leptos/Yew 또는 최소 TS 중 선택 가능; 기밀 서열 처리는 서버가 아닌 WASM worker/브라우저 메모리. UI 라이브러리는 네트워크 기능이 없는 번들로 고정.
- `rust-bio`는 정렬/sequence API 후보. 의존성의 WASM target 호환성과 라이선스는 빌드 시 실증 검증. Primer3/ntthal 알고리즘 결과는 **참조 시험 데이터**로 활용. Primer3 코드를 직접 복사·링크할 때 GPL 조건 검토 필수.
- 브라우저 WASM CPU 처리 시간이 긴 경우 Web Worker로 이동하고 일정 time budget/memory limit을 둔다. 사용자가 취소할 수 있어야 한다. `wasm-pack`/`wasm-bindgen`, lockfile, local vendoring 사용.
- UI에서 모든 recommendation은 engine version + DNA source fingerprint(hash; 저장은 사용자 opt-in)를 포함한 순수 결과로 렌더링한다.

## 13. 최소 필수 테스트 매트릭스 (고장 유도 포함)

| ID | 시험 | 예상 결과 |
|---|---|---|
| T01 | forward/reverse complement 및 5′→3′ 역프라이머 | 정확한 서열 |
| T02 | circular origin shift된 동일 plasmid | 동등성 PASS |
| T03 | linear과 circular를 잘못 혼동 | BLOCKED |
| T04 | point mutation 1 bp | 목표 정확 일치 |
| T05 | 5/15/30/50 bp deletion | 목표 정확 일치 |
| T06 | 3 kb deletion | 목표 정확 일치 + 유지 feature 검사 |
| T07 | 5/30/50/100 bp insertion | route 적정 추천 |
| T08 | 150 bp 신규 insertion, donor 없음 | synthesis 필요 명시 |
| T09 | 2 kb 신규 donor insert, PCR template 있음 | PCR donor+assembly 제시 |
| T10 | 5 kb 신규 insert, donor 없음 | synthesis fragmentation candidate |
| T11 | 3 fragments and 6 fragments | correct assembly graph/alternatives |
| T12 | 8 kb vector SuperFi II lab profile | KOD 자동 추천 피함 |
| T13 | KOD 98℃ 2분/68℃ extension profile | guide와 일치 |
| T14 | SuperFi II 98℃ 30초/60℃/72℃ profile | guide와 일치 |
| T15 | 5′ tail 35 nt, core 20 nt | core-only Tm, whole oligo secondary check |
| T16 | primer reverse-complement 오기 | BLOCKED |
| T17 | primer pair가 off-target amplicon 생성 | 경쟁 밴드 경고/차단 |
| T18 | 2 copies of identical domain | repeat annotation, off-target enumeration |
| T19 | 9~14 repeats of TRE/UAS-like motif | 유일 flanking primers 선택 |
| T20 | repeat count one less/more | expected copy count와 gel/Sanger QC 구별 |
| T21 | exact-repeat 15 bp overlap elsewhere | wrong assembly risk 표시 |
| T22 | no unique annealing site anywhere | BLOCKED + synthesis/RE route 제시 |
| T23 | synonymous recoding candidate | target exact 모드에서 무단 변경 불가 |
| T24 | ORF frameshift / premature stop | protected CDS invalid |
| T25 | polyA/promoter/ori/antibiotic lost | critical feature fail |
| T26 | opposite strand inversion | exact target orientation 검사 |
| T27 | restriction site inside insert | 해당 RE strategy 차단 |
| T28 | inverse PCR만 수행하고 조립 단계 없이 원형 플라스미드로 판정 | NO_ASSEMBLY_ROUTE 차단 |
| T29 | Golden Gate nonunique overhang / internal site | warning/fail |
| T30 | donor orientation wrong | target exact fails |
| T31 | multiple equally valid edit mapping in repeats | ambiguity 표시 |
| T32 | source + target exactly same | NO_OP, primer 발주 불필요 |
| T33 | IUPAC ambiguity in 3′ seed | ambiguity handling/warning |
| T34 | human-readable sequence contains whitespace/comments | parser normalization |
| T35 | intentionally malformed FASTA/GenBank | 안전한 에러, no data logging |
| T36 | huge 100 kb plasmid / long 10 kb region | timeout/memory guard, no crash |
| T37 | Sanger primers bind twice | QC_INSUFFICIENT |
| T38 | Sanger primer does not cover junction | QC_INSUFFICIENT |
| T39 | offline with DNS blocked | full workflow PASS, network request 0 |
| T40 | CDN mode update/code tampering | hash/CSP/release policy alert |
| T41 | A 등급 60~65℃ + ΔTm 5℃ 이내 | A 우선 선택 |
| T42 | A 설계 불가, B 범위는 가능 | B 추천, 이탈항목 표시 |
| T43 | B도 없고 C는 가능한 경우 | 자동 발주 차단, C 수동 승인 요구 |
| T44 | ΔTm >8℃만 가능한 경우 | 기존 방법 차단, 재설계/다른 방법 추천 |
| T45 | 5′ tail 70 nt인 F와 짧은 R | 전체 Tm 아니라 core Tm 차이 판단 |
| T46 | Tm A이나 3′ repeat off-target 심각 | A라도 BLOCKED 또는 대안 추천 |
| T47 | 사용자가 삭제 15bp 한 Round | 수동 편집으로 목표 DNA/primer/검증 생성 |
| T48 | Round1 delete, Round2 insert, Round3 point | intermediate lineage와 최종 산물 일치 |
| T49 | Round2 template를 Round0로 잘못 지정 | dependency validation FAIL |
| T50 | 사용자가 primer core 잠금 | locked primer 재검사, 실패 시 충돌 이유 |
| T51 | 수동 선택 방법으로 assembly 불가능 | 자동 변경 금지, 대안 제시 |
| T52 | 수동 원본만 주고 편집 지시 | target 생성·확인·최종 이력 저장 |
| T53 | 원본+목표+수동 round plan 불일치 | 목표 일치 실패, 발주 차단 |
| T54 | 랩 50µL, SuperFi II 2× mix | mix 25µL, 고정/변동 볼륨 구분 |
| T55 | F/R 각 2µL, 10µM stock, 50µL | 각 최종 0.4µM 역산; stock 확인 필수 |
| T56 | template 5ng/µL, 1 또는 2µL DNA, 50µL | 5 또는 10ng; water 20 또는 19µL |
| T57 | 50µL 반응: 25+2+2+1+20 및 25+2+2+2+19 | 두 경우 모두 합계 50µL |
| T58 | unknown template conc 또는 reagent SKU | `PROTOCOL_INCOMPLETE` 발주 가능해도 wet-lab READY 차단 |
| T59 | 1kb DNA 660ng 및 100ng의 양 | 660ng=1pmol, 100ng≈0.1515pmol |
| T60 | 음수 water/최소 피펫팅량 미달 | 자동 오류 및 stock 희석/volume 변경 제안 |
| T61 | N회 반응 master mix + overage | common master와 individual template 분리 |
| T62 | SDM 17 cycles vs 일반 PCR 25~35 | user lab SDM rule 우선, method별 프로필과 출처 표시 |
| T63 | Round3 후처리로 DpnI/assembly 잘못 추가 | method chemistry validation 차단 |
| T64 | `.xlsx` 다중시트 export + 재수입 비교 | sample metadata/primer/protocol/units/alerts 일치 |
| T65 | Spreadsheet formula injection (`=`,`+`,`-`,`@`) | 임의 사용자 문자열을 수식으로 해석하지 않음 |
| T66 | Excel에 기밀 염기서열 포함 | 로컬 다운로드만, 저장 전 민감정보 경고 및 보호 옵션 |
| T67 | 같은 primer 여러 라운드에서 재사용 | unique order list + per-round usage 관계 보존 |
| T68 | 수동 4Round 중 3Round에서 실패 | 전체 PASS 불가, 실패한 Round/조건 표시 |
| T69 | user의 A-only lock 상태에서 B만 가능 | 조건 무단 완화 금지, 수동 정책 변경 요청 |
| T70 | amplicon 변경으로 extension 재계산 | 길이→초 계산, 최소값 상향 반올림/프로필 적용 |
| T71 | 1µL DNA variant 50µL | Master Mix 25 + FW2 + RV2 + DNA1 + DW20 = 50 |
| T72 | 2µL DNA variant 50µL | Master Mix 25 + FW2 + RV2 + DNA2 + DW19 = 50 |
| T73 | 랩 프로필에서 20µL 요청 | 기본 차단 또는 LAB_STANDARD_OVERRIDE 승인; 20µL 묵시적 생성 금지 |
| T74 | F/R 2µL씩 stock 10µM | final primer 각각 0.4µM 검증 |
| T75 | primer stock 미상 | 분주량 표시 가능하나 final concentration UNKNOWN/READY 차단 |
| T76 | SuperFi II 8000bp | 72℃ **320초(40초/kb)**; 제조사 240초(30초/kb)는 참조값에만 남음 |
| T77 | KOD 8000bp | 랩 온도 프로필 68℃ **320초(40초/kb)**, 제조사/랩 rev.2 200초(25초/kb)는 참조; 실제 SKU 확인 경고 |
| T78 | SuperFi II 8200bp + 10초 단위 cycler | 328초 계산→330초로 올림, 실제 bp 기준 |
| T79 | KOD vendor SKU temperature vs local SOP mismatch | 랩 68℃/vendor 70℃ 차이 명시, SILENT SUCCESS 금지 |
| T80 | 기존 Excel/프로토콜의 20µL 예시 잔존 탐색 | 사용자 운영 출력은 전부 50µL, 레거시 사례는 문서 참조로만 |

| T81 | 기본 두 효소 8000bp | 확정 프로필이면 extension 320초; 초기·annealing·extension **온도는 효소별로 분리** |
| T82 | 8200bp, 40초/kb, 장비 10초 step | 328초→330초(5분30초) |
| T83 | 8200bp, 45초/kb, 장비 10초 step | 369초→370초(6분10초) |
| T84 | 40초/kb 기본값의 제조사 범위 초과 | `LAB_PROVISIONAL` 경고·SOP/사용자 승인·실험 데이터 요청 |
| T85 | tandem repeat의 off-target 결합 존재 | 시간을 45초/kb로 늘려도 3-gate PASS 자동 부여 금지 |
| T86 | 이력에서 v1.2=25/30 vs v1.3=40 | 버전별 계획 재현 가능, 기존 결과 무단 덮어쓰기 금지 |
| T87 | 45초/kb 예외 선택 후 export | Excel의 extension 시간·사용자 승인·SOP 버전 동기화 |
| T88 | 60초/kb 요청 | 기본 검색·추천에서 제외하되 실험자 명시 override는 별도 사유/검증 기록 |

### 자동화 시험 전략
- `cargo test` for pure core, property-based testing (`proptest`) for reverse-complement, exact target, circular rotations, repeated-unit conservation, never alter protected features, invalid primer construction.
- Curated reference tests against locally installed Primer3/ntthal for Tm/dimers and SnapGene or other lab-validated known simulations where license permits; **공유 온라인 도구로 기밀 sequence 업로드 금지**.
- Synthetic random sequences 1,000+ and engineered edge cases 1,000+ for end-to-end; require 0 **false PASS** on defined exact sequence test fixtures. There is no defensible universal experimental success percentage for all DNA.
- Generate mutants in each successfully designed sequence and verify that invalid designs are rejected; test mutation of one primer base, circular origin rotation, repeat copy number changes, reversed fragments.
- Collect lab validation dataset with de-identified/opt-in local outcomes (worked/no PCR/multiple bands/no colonies/wrong clone). Use it to recalibrate heuristic weights; never overwrite deterministic exact-match acceptance gates.

## 14. 단계별 개발 계획

**Phase 0 — specification & safety (1주 수준의 작업 묶음, 일정 보장은 아님)**  
랩 rev.2 규칙 디지털화, profile versioning, topology/format definitions, threat model, code license, test fixture 생성. 반복서열·long-insert·PCR tail hard edge cases 우선.

**Phase 1 — MVP exact PCR/SDM + fully offline runtime**  
FASTA/GenBank import, sequence viewer, original-target diff, **A/B/C Tm fallback**, standard primers, SDM with Liu–Naismith, **guided manual edit MVP(한 Round)**, Tm/complement/dimer, circular in-silico PCR, 3 gates, **기본 프로토콜 계산 및 `.xlsx` export**, CSV/GenBank export. 로컬 서버 실행 및 no-egress 검증.

**Phase 2 — In-Fusion 1/2/3 Inserts + independent Inverse PCR (T4 ligation 제외)**  
In-Fusion with exactly 1/2/3 insert branches, inverse PCR as standalone user-visible mode, optional RE/inverse-PCR vector linearization, synthetic DNA and donor fragments, method-neutral ranking and QC, **multi-round guided manual & mixed automatic mode, stage-wise SOP**.

**Phase 3 — hard DNA planner**  
repeat-aware indexing, ambiguity diagnosis, alternative boundaries, multiple-off-target products, synonymous recoding with explicit approvals, hierarchical assembly graph, more robust long-sequence diff.

**Phase 4 — optional advanced modules / rollout**  
Golden Gate (separate deferred module, not part of current release); Sanger/colony-PCR completeness; qPCR/degenerate/multiplex are separate science-backed packages; lab outcomes feedback; signed offline updates; cross-browser regression, controlled distribution.

### 릴리스 수락 조건
1. `air-gapped` PC에서 전체 앱을 실행하며 소프트웨어와 데이터 모두 **외부 네트워크 요청 0건**.
2. **원형 topology, 방향, 좌표, 염기**가 완전 일치해야 `PASS_3X_IN_SILICO`.
3. 모든 primer의 `FULL / TAIL / ANNEAL_CORE / TM_CORE / template hit(s)`를 보여줌.
4. 여러 template-binding hit 또는 repeat misassembly를 숨기지 않음.
5. 기존 랩 사례의 SDM, 반복 linker, 8.2kb SuperFi II, TRE/UAS 같은 synthetic analog fixture가 모두 재현됨.
6. 검증 불가·정보 부족 시 **임의 성공 판정 금지**, 제한사항과 대안 경로 제시.
7. 모든 추천은 반드시 '사용한 reagent 프로필·룰 버전·시뮬레이션 세 단계 결과' 재현 가능.
8. 디자인을 위해 입력한 서열은 사용자가 명시적으로 저장하기 전 **디스크에 영구 저장되지 않음**.

---

## 15. 개발 에이전트에게 주는 실행 지시문

> **Role:** Rust/WASM computational biology engineer, synthetic DNA cloning pipeline designer, frontend engineer, security engineer, test engineer.  
> **Task:** 위 PRD에 기반하여 external API call 없는 오프라인 DNA primer/cloning design studio를 구현하라. **자동 추천 + 가이드형 수동/혼합 모드**, **A/B/C 조건완화**, **랩 고정 PCR 50µL(2× Mix25µL, FW/RV 각각 2µL, DNA1~2µL, DW19~20µL)**, **SuperFi II·KOD 랩 기본 40초/kb(제조사 기본보다 긴 검증 전 사용자 정책), 어려운 서열 선택 45초/kb**, **Round별 SOP와 `.xlsx` 발주·실험 기록**을 필수 구현하라. 가장 먼저 데이터 모델·랩 규칙·in-silico PCR simulator·3검증 테스트 오라클을 정의하고, UI와 실험 추천은 그 위에 구축하라.  
> **Never do:** secret DNA upload, runtime CDN for third-party assets, background telemetry, silent synonymous change to exact target, false successful build claims, Tm including non-annealing 5′ tail for initial PCR, silent ignoring of repeats, reporting wet-lab success from in-silico test.  
> **Security invariant:** for all runtime paths, user DNA and derived data cannot be sent to external hosts. Local bundle runs offline; build/test uses synthetic sequence only.  
> **Algorithm invariant:** Every recommended plan must generate at least one exact desired target circular molecule, expose predicted competing products, preserve protected annotations, and pass three DISTINCT validators before `order-ready`.  
> **Implement in increments:** commit/test at phases; maintain `RULES.md`, `ARCHITECTURE.md`, `THREAT_MODEL.md`, `TEST_MATRIX.md`, `REAGENT_PROFILE.toml`, `LICENSES.md`; show actual test output, no fabricated validations.  
> **Use core Rust:** sequence algorithms/test engine are pure Rust compiled native and `wasm32-unknown-unknown`, UI only handles file read and render. No backend. Must have offline integration/e2e test.  
> **Acceptance:** T01-T88 tests + property tests pass; run network-isolated browser test; simulate source-to-target with validated primer/reaction records and export 5′→3′ ordered primers and annotated final plasmid.  
> **If the algorithm is genuinely unable to pick a uniquely correct primer** due to repeats or missing template, return `BLOCKED/AMBIGUOUS` with concrete new constraints and alternative cloning methods, not a guessed sequence.

### v1.3 PCR extension 정책 (개발 구현 필수)
- **Default lab profile:** `extension_sec_per_kb = 40` (KOD Hot Start, Platinum SuperFi II 각각). 기본값은 제조사 표준을 대체하는 실험 결과가 아니라 `LAB_PROVISIONAL` 상태로 표시한다.
- **Hard-template preset:** `extension_sec_per_kb = 45` 사용자가 난이도(고GC, 충분한 길이, 구조 문제 등)와 PCR 특이성 결과를 확인 후 직접 선택. 반복서열만으로 자동 전환 금지. 60초/kb는 기본 검색에서 제외하고 문서화된 override에만 허용.
- **Calculation:** `ceil((amplicon_bp / 1000) * sec_per_kb / cycler_increment_sec) * cycler_increment_sec`. 앱 기본 cycler increment는 **10초**로 선택(장비에 따라 1초 또는 5초로 수정 가능). 원본 DNA가 아닌 실제 PCR 생성물 길이 적용. 3 kb→120초, 8 kb→320초, 8.2 kb→330초(default 40초/kb); 8.2 kb→370초(hard-template 45초/kb).
- **Controls:** 온도, initial denaturation, cycles, buffer는 기존의 효소별 검증된 SOP 우선. SuperFi II 제조사 15~30초/kb; EMD KOD >3kb 25초/kb 등 출처·SKU를 개별적으로 기록. 단순 extension 증가가 specificity 보증이라는 잘못된 PASS 로직 금지.
- **Excel export:** `08_Reagents`에 manufacturer 기준과 lab experimental override를 분리, `04_Thermocycler`는 profile setting을 실시간 참조, `09_Change_Log`에 v1.2→v1.3 정책 변경과 사용자 승인 기록, `10_Lab_PCR_Profile`에 각각 명시.

## 16. 참고 자료 및 라이선스 확인

- 랩 정식 기준: `260909_랩_cloning_종합가이드.docx` (internal, rev.2, 2026-09-08).
- Primer3 manual: https://primer3.org/manual.html (oligo selection, primer thermodynamics, pair max ΔTm, mispriming; GPL compliance when incorporating code).
- Platinum SuperFi II **Master Mix** user guide MAN0018860: https://assets.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018860_Platinum_SuperFi_II_PCR_MM_UG.pdf (제조사는 20/50µL 예시를 제시하나 **이 앱의 랩 기본 생성은 반드시 50µL**; 2× Mix 25µL; 72℃ 15~30초/kb).
- EMD KOD Hot Start Master Mix 참고(랩 SOP와 제품별 온도 차이를 **반드시 표시**): https://b2b.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/203/182/pr3366en-ms.pdf (23쪽: 50µL/2× MM 25µL, 70℃ 25초/kb (>3kb), 초기 95℃ 2분).
- NEB HiFi/Gibson design guidelines: https://www.neb.com/en-us/tools-and-resources/usage-guidelines/optimization-tips-for-nebuilder-hifi-dna-assembly-and-neb-gibson-assembly
- NEB NEBuilder Manual: https://intl.neb.com/en/-/media/nebus/files/manuals/manuale2621_e5520.pdf
- NEB SDM chemistry: https://www.neb.com/en-us/applications/cloning-and-synthetic-biology/site-directed-mutagenesis
- NEB Golden Gate: https://www.neb.com/en-us/applications/cloning-and-synthetic-biology/dna-assembly-and-cloning/golden-gate-assembly
- Rust Bio: https://docs.rs/bio/latest/bio/
- Rust/Wasm wasm-bindgen: https://rustwasm.github.io/docs/wasm-bindgen/introduction.html
- MDN offline PWA: https://developer.mozilla.org/en-US/docs/Web/Progressive_web_apps/Guides/Caching
- MDN CSP connect-src: https://developer.mozilla.org/en-US/docs/Web/HTTP/Reference/Headers/Content-Security-Policy/connect-src
- OWASP HTML5 security: https://cheatsheetseries.owasp.org/cheatsheets/HTML5_Security_Cheat_Sheet.html

**주의:** 랩 rev.2의 실험 조건은 그 랩에서 축적한 기본값이다. 외부 회사의 다른 시약과 혼용하지 않으며 실제 wet-lab에서 별도 검증해야 한다.

---

## 17. v1.4 최종 확정 워크플로우: 후보기획 → 사용자 선택 → **선택 후 3중 재검증** → Freeze → Excel

> **이 장은 v1.3 이하 문서에서 충돌하는 모든 상태전이·내보내기 규칙에 우선한다.** 설계 후보에 대한 초기 3단계 검증과 **사용자 최종 선택 후 다시 실시하는 3회 재검증**은 서로 별개의 절차다. 최종 확정된 DNA/프라이머가 아직 없다면 실제 발주용 엑셀을 만들었다고 표시하지 않는다.

### 17.1 실행 상태 기계

`PROJECT_DRAFT → CANDIDATES_GENERATED → CANDIDATES_PRECHECKED → USER_SELECTED → POST_SELECTION_REVERIFYING → VERIFIED_3X → FROZEN → EXPORTED`.

예외 상태:

- `NO_FEASIBLE_CANDIDATE`: 모든 후보가 hard gate를 통과하지 못함. **임의의 프라이머를 확정하지 말고** 차선의 방법을 제시한다.
- `NEEDS_HUMAN_DECISION`: 온도·효소·프라이머 길이 완화, 희귀/고가 방식 채택 또는 실제 최종 서열 변경을 승인해야 함.
- `REVERIFY_FAILED`: 선택 뒤 재검증 실패. Freeze 및 발주용 Excel 비활성화, 원인을 표시하고 다른 후보 또는 수정을 제안.
- `PROTOCOL_INCOMPLETE`: 서열 재검증 `VERIFIED_3X`일 수 있지만 SKU, 프라이머 stock 농도, DNA 원액, 방법별 후처리 등 실행에 필요한 값이 없어 `WET_LAB_READY`는 불가. 미확인량은 `미확인`으로 표시하고 임의 수치 추정 금지.
- `FROZEN_WITH_PROTOCOL_HOLD`: 프라이머 서열은 확정/봉인했지만 프로토콜 현장 확인이 남음. 발주용 데이터와 계획용 엑셀은 출력 가능하되, 실험용 최종 체크리스트에 `NOT READY` 표기.
- `SUPERSEDED`: 기존 설계를 복제하여 새 버전으로 수정·재검증한 경우 과거 버전은 재현을 위해 읽기전용 보존.

**Export gating:** `FROZEN`은 `USER_SELECTED`, 선택 후 검증 3회 통과, 모든 Round의 intermediate·source IDs 연결, 필수 sequence identifiers 확인, 변이 전후 nucleotide-level 목표 일치를 요구한다. `READY_FOR_WET_LAB`은 추가로 프로토콜 입력(실제 polymerase 제품/SKU, 2× mix 여부, primer stocks, DNA 양, 제한효소/assembly 시약, 장비 모델, 양성대조 및 예상 band/sequence plan) 승인까지 요구한다. `FROZEN_WITH_PROTOCOL_HOLD`는 결과 확인용 Excel만 허용하되 눈에 띄는 경고를 포함한다.

### 17.2 후보부터 확정까지 사용자 플로우

1. 프로젝트 생성: 작성일(로컬), 실험주제, 담당자, 기본 backbone plasmid ID + topology, insert donor plasmid ID 또는 synthetic donor ID, 각 donor 별 sequence source/version/feature table, 목표 final DNA.
2. 자동 / 수동 / 혼합 모드로 Round 1..N 설정. 각 Round가 `template_material_id`와 `intermediate_product_id`를 명시. Insert 출처가 없으면 추측하지 않음.
3. 초기 제약 선호값 A(3′ core Tm 60~65°C, F/R Δ≤5°C)로 후보 검색. 불가능하면 아래 대안 엔진 실행.
4. 각 *가능한* 대안에 대해 primer pair(s), 5′ tail·3′ annealing core, 원본/삽입 donor 결합점, 예상 PCR band/오프타깃, cloning steps, Round 수, 실패 원인/유의점, 사용 시약/추가 구매, in-silico 검증 결과, 정확한 target을 보존하는지 표시.
5. 사용자가 하나를 선택하고, 필요한 예외 승인(예: C 등급)과 목표 DNA 변경 승인(필요할 때만)을 별도로 기록. 최종 후보의 모든 라운드/올리고/시약 결정을 스냅샷.
6. **기존 후보 검증 캐시를 재사용하지 않고**, 선택된 최종 스냅샷으로 17.4의 검증 ①→②→③ 재실행. 모두 PASS, 경고·승인내역 일치, 최종 DNA 일치 확인 후 Freeze 가능.
7. Freeze는 Rust/WASM 엔진 안에서 모든 결과가 읽기 전용인 `FrozenDesignSnapshot`을 생성. 이후 임의 수정은 허용하지 않고 `Clone as revision`으로 새 설계 버전을 만들며 재검증.
8. 승인된 Snapshot 하나를 기준으로 출력: final-primer 주문표, source/backbone/insert provenance, 모든 Round의 PCR/assembly protocols, expected amplicon 및 sequencing QC, exception records, Excel(.xlsx), 선택적으로 GenBank/FASTA 및 JSON manifest.

### 17.3 차선책 생성 및 비교 알고리즘

**처음부터 Tm만 완화하거나 다른 방식으로 뛰지 않는다.** 실패한 원인을 분석하여 서로 다른 해법을 제시하고, 가능 후보 간 **일치성 우선** 다목적 최적화를 실시한다. 입력·목표 최종 DNA 고정이 기본이며, 변경될 가능성이 있는 대안은 `TARGET_CHANGE_REQUIRED` 상태로 분리한다.

| 분류 / 검색 순서(권장) | 대안 | 실행 조건 / 실험 영향 | 주의·게이트 |
|---|---|---|---|
| 0. 엄격 기준 유지 | 다른 3′ annealing anchor·길이·3′ 위치 재탐색 | 같은 클로닝 경로, 새 F/R pair 탐색 | repeat를 가로지르는 3′ hit 반드시 재검사 |
| 1. 짝/구성 개선 | F/R core 길이 불균형 재조정, 5′ tail/overlap 균등 분할 | 목표 서열·공정 유지 | annealing core와 tail의 Tm을 혼합 금지 |
| 2. 물성 완화 | B: Tm 58~67°C, Δ≤5°C; C: Tm 55~70°C, Δ≤8°C | 권고 범위 밖 이유·polymerase 호환성 표시 | C: 명시적 승인, hard specificity 및 assembly gate 완화 불가 |
| 3. 절단·접합점 이동 | 고유 flanking 위치로 primer 이동, vector linearization 경계 변경 | PCR 산물·primer 달라질 수 있음 | ori·marker·ORF·목표 DNA 보존 필수 |
| 4. 클로닝 방법 전환 | SDM ↔ In-Fusion(Insert 1·2·3) ↔ Inverse PCR | 시약·조립 조각 수·실험 단계 변경 | 필요 시 inverse PCR을 In-Fusion의 벡터 준비 substep으로 연결 |
| 5. 2회 이상으로 분해 | sequential editing, hierarchical 2+2 / 3+ fragments assembly | Round 증가, 실험은 더 안정적일 수 있음 | 중간 product별 새 template·3중 재검증 필수 |
| 6. 긴/반복 donor 변경 | 내부 반복 PCR 대신 unique-flank donor / 합성 dsDNA | 외주 합성/비용/납기 발생 | 목표 서열과 완전 일치하는 donor만 자동 승인 |
| 7. DNA 서열 변경 대안 | synonymous codon diversification 등 | 단백질 서열은 같아도 nucleotide 목표는 변경됨 | **원본 최종목표에 자동 합격 불가**. 변경된 목표서열을 명시적 승인 받아 새 프로젝트 목표로 저장 |

각 대안은 `alternative_id, parent_candidate_id, failure_reason_code, changed_constraint, target_preservation, reagent_additions, protocol_steps, round_count, primer_pairs, sim_summary, advantages, disadvantages, reproducibility_status`를 지닌다. 선택 UI는 최소한 **최선 원안 + 서로 다른 차선 2~4안**을 비교하도록 구성하되, 실현 불가능하면 불가능 사유만 표시한다. 대안이 하나도 검증을 통과하지 못하면 `NO_FEASIBLE_CANDIDATE`와 필요한 추가 시료/자료를 제시하고 멈춘다.

최적화 순서: `전체 목표 nucleotide 일치` + `feature 보존` + `특이성·조립 유효성`을 hard gate로 먼저 확인하고, 이후 인력·시약 가용성·예상 off-target·총 primer 수·Round 수·비용·추가 입고일을 soft ranking한다. 탐색 후보 수 상한·시간 상한·불확실성은 UI에 알린다. 통과 후보가 검색에 없다면 반드시 `발견 실패`라고 표현하고 논리적 불가능과 구별한다.

### 17.4 **최종 선택 후 다시 세 번 확인하는 독립 검증**

후보 설계 시 수행된 Validation 1/2/3과 별개로 선택된 설계가 확정되기 직전 **신규 입력 해시의 frozen candidate로 다시 실행**하며, 각 PASS 로그는 `snapshot_digest`, `algorithm_id`, `engine_version`, `ruleset_version`, `checked_at`, `pass/fail`, `failure_details`를 보관한다.

1. **PASS_FINAL_1 — 직접 서열·방향·규칙 검증:** 선택된 primer의 5′→3′ 정확성, reverse-complement와 좌표, tail/core 경계, source plasmid에 대한 3′ 결합 가능 위치와 mismatch, GC·Tm·ΔTm·hairpin/dimer, user-approved constraint tier, amplicon 길이와 template 연속성을 *원본 입력 파일부터 다시* 검사. 모든 Round, 모든 프라이머(확인용 primer 포함)를 포함. 저장된 후보 품질점수를 믿지 않음.
2. **PASS_FINAL_2 — 독립 PCR·클로닝 재실행:** 별도 primer-binding 구현으로 F/R의 양가닥·circular-binding·repeats 오프타깃 제품을 다시 열거; primer 5′ overhang 처리; method별 digestion, DpnI 의미, partial overlap SDM circularization 또는 In-Fusion fragment order·junction; 정방향/역방향·의도치 않은 deletion·repeat contraction product를 평가. 불확실한 경로는 `NOT_ASSESSABLE`, 통과로 대체 불가.
3. **PASS_FINAL_3 — 독립 target reconstruction:** 선택된 경로로부터 별도 순서 알고리즘으로 Round별 product sequence를 **재조립**하고 최종 plasmid 서열을 user-approved 목표 서열과 nucleotide 단위 일치 확인. Circular shift 동등성은 허용하되 방향성/feature orientation/ORF/protein/ori/marker/promoter/polyA/반복 개수와 접합부 모두 검증. 선택 후 변경된 source/donor와 protocol method를 검사하고 Gate 1,2 입력 fingerprint와 일치시킬 것.

**절대 통과 금지 사례:** 선택한 대안과 다른 primer 값이 주문표에 남음; insert donor가 불명확; template sequence/version이 다른데 이전 primer 재사용; mid-round product가 다음 Round template와 불일치; 의도하지 않은 restriction scar·deletion; Repeat hit ambiguity가 해결되지 않음; target을 변경하지 않았는데 codon-optimized variant를 통과로 표시함; Protocol Builder에 확인되지 않은 양을 임의 확정함.

**검증 레벨 분리:** `PRIMER_VERIFIED_3X`(서열·디자인 in silico 통과), `PROTOCOL_CALCULATED`(50µL 등의 수치 산출), `WET_LAB_READY`(시약 SKU·stock·SOP 실험자 확인). 세 번 통과는 실험 성공의 보증이 아니라 계산 모델의 일관성 확인이다.

### 17.5 확정(Frozen) 스냅샷과 버전 정책

```text
FrozenDesignSnapshot {
  design_id, project_id, revision, experiment_date_local, subject, owner,
  original_target_digest, approved_final_target_digest,
  backbone_id, backbone_name, backbone_source_version, backbone_topology,
  insert_sources[] { source_id, plasmid_name_or_synthetic, source_version,
                     template_coordinates, fragment_length_bp, strand, source_digest },
  rounds[] { round_id, input_template_id, edit_type, cloning_method,
             output_product_id, fragment_edges[], expected_amplicons[],
             primer_ids[], protocol_id, qc_plan_id },
  final_primers[] { primer_id, 5prime_to_3prime, direction, annealing_core,
                    five_prime_tail, binding_coordinates, length, gc, core_tm,
                    pair_delta_tm, grade, oligo_modification, cleanup },
  selected_alternative_id, alternative_rationale, explicit_approvals[],
  three_revalidation_reports[], reagent_inventory_version,
  pcr_profile { total_ul: 50, mix_2x_ul: 25, f_ul: 2, r_ul: 2,
                dna_ul: 1_or_2, water_ul: 20_or_19, extension_sec_per_kb: 40_or_45 },
  method_specific_protocols[], sequence_qc_plan[], freeze_timestamp_local,
  ruleset_version, app_version, canonical_payload_sha256, status
}
```

- `FrozenDesignSnapshot`은 직렬화된 **값(value snapshot)** 으로 유지하며 UI 입력 객체나 계산 중 `Formula`를 참조해 재계산으로 내용이 변하지 않도록 한다.
- Freeze 시 원본과 최종 서열 fingerprint, 라운드 template/donor fingerprints, 프라이머 문자열, 선택 대안 및 프로토콜 값을 모두 SHA-256 정규 입력으로 묶는다. 민감한 전체 DNA는 기본 XLSX에 넣지 않고 `include sequences`를 사용자가 별도로 선택한 경우에만 포함한다. Primer 서열은 발주 목적상 내보낸다.
- **XLSX 파일은 사용자가 편집 가능**하다. '고정'의 의미는 웹앱의 승인된 로컬 프로젝트 원본과 내보내기 시점의 내용이며, Excel 편집 제한만으로 위변조 방지가 되지는 않는다. 검증 신뢰가 중요하면 signed manifest + trusted local public key 기반 검증을 별도 제공하고, 단순 해시는 변조 탐지 보조 장치로만 명시.
- 어떤 수정을 하더라도 `revision + 1` 새 버전에서 재선택/3중 재검증 후 재-Freeze한다. 기존 보고서를 덮어쓰지 않는다. 변경로그에 설계자/시각/수정 내역/구버전 digest/새 digest/승인자 기록.
- 서열·설계 내용/파일명/Excel 주석·속성·메타데이터·로그를 외부 서버로 보내지 않는다. xlsx export는 브라우저 메모리에서 수행하는 로컬 파일 다운로드.

### 17.6 확정 Excel 출력 계약 (최종 기록물)

`.xlsx`의 모든 행은 같은 `design_id`, `revision`, `snapshot_sha256`에 연결되며, **동일한 선택 후 재검증 완료 스냅샷에서만** 생성한다. 다음 시트 이름은 v1.4 출력 기준이며 기존 00~10 v1.3 시트와의 병행 시 중복내용은 같은 값으로 동기화한다.

| 출력 시트 | 필수 정보 |
|---|---|
| `00_Overview` | 실험 일자, 실험주제, 설계자, selected alternative, Frozen 상태, 3중 재검증, 실행준비 상태 |
| `01_Primer_Order` | 확정 primer ID, 목적/Round, F/R 구분, **5′→3′ 전체 서열**, tail/core, 3′ core Tm, pair ΔTm, GC, 길이, 결합좌표·template, 정제, 발주수량 |
| `02_Round_Plan` | 시작 backbone/template → 단계별 donor → 예상 중간 플라스미드 → 다음 Round; 각 edit/방법/예상 산물 |
| `03_PCR_Setup` | **랩 고정 50µL**: 2× mix 25, FW 2, RV 2, template 1~2, DW 20~19; stock 농도/최종농도/반응 수/여유분/계산 검증 |
| `04_Thermocycler` | 각 Round와 PCR 반응별: polymerase/SKU, initial/cycle/final 조건, 40초/kb 기본·45초/kb 명시적 고난도 선택, extension 산물 bp, 계산 근거 |
| `05_Protocol` | 실제 Round별 전체 수행 순서, reagent별 분주량, 온도/시간, DpnI·cleanup·RE-linearization·In-Fusion·transformation·colony PCR/Sanger/QC, HOLD 값 표시 |
| `06_InSilico_QC` | 디자인 단계에서의 초기 검증 이력(초기 점검 != 최종 재점검) |
| `07_Sequencing` | 접합부/반복 단위/ORF/백본 검증 primer, 정확히 무엇을 확인하는지 |
| `08_Reagents` | 보유 제품/SKU, 농도, 출처 문서, SOP revision; 미확인은 실험준비 HOLD |
| `09_Change_Log` | 변경 이력 및 승인이유, 버전 관계 |
| `10_Lab_PCR_Profile` | 50µL 원칙, 효소별 extension 프로필, 실험실 provisional 경고 |
| **`11_Source_Plasmids`** | **Backbone, Insert donor plasmid**, 사용 fragment/좌표/방향, topology, seq digest 및 원본 파일 버전 |
| **`12_Alternatives`** | 최적 후보/차선 2~4건, 대안 ID, 탈락 사유/경고, 차이점/예상 단계 수, 실제 최종 선택 및 승인 여부 |
| **`13_Final_Record`** | 실험주제, 확정 날짜, 설계 ID/버전, 선택 프라이머 요약, 백본과 인서트 이름, 선택 대안, Frozen 여부/단계별 상태 |
| **`14_Cloning_Protocol`** | Round별 PCR 이후 실험 프로토콜: RE-linearization/DpnI/In-Fusion 등 해당 method, vector/insert/비율, 후처리, 확인 절차, 필요한 실제 reagent lot/SKU |
| **`15_PostSelection_QC`** | 사용자 선택 후 **3번 다시 검사**한 결과/일시/입력 hash/실패 원인; `PASS x3` 아니면 확정 금지 |
| **`16_Freeze_Manifest`** | `snapshot_sha256`, 전체 primer IDs, 대상 파일 version, 엔진/SOP version, Frozen/Export timestamp, 보호 수준·경고, revision, 검증자 |
| **`17_Round_PCRs`** | 복수 PCR/다중 Round별 template ID, F/R primer ID, polymerase/SKU, 50µL 분주표, Extension 40/45초/kb·온도·사이클, PCR별 검증/부족한 재고 정보 |
| **`18_Method_Registry`** | v1.6 상위 `SDM` / `In-Fusion` / `Inverse PCR` 세 가지와 하위 준비 작업·지원 제외 항목의 구분 |
| **`19_InFusion_Inserts`** | Round별 Insert 1·2·3의 source plasmid/합성 DNA, 좌표, 방향, fragment, FW/RV ID, 각 junction 검증 상태 |

**보고서 출력 유효성 테스트:** 1) JSON snapshot vs Excel primer 1개라도 다르면 실패; 2) backbone/insert 출처 누락 금지; 3) Round n product=Round n+1 template 검증; 4) PCR별 50µL mass balance 및 master mix 계산; 5) final PASS 3회/예외 승인 체크; 6) 양/stock 미확인 `NOT READY`; 7) export 후 다시 `.xlsx`를 읽어 필수 시트·필수 행·프라이머 문자열·3회 검증·manifest 참조가 보존되었는지 재검사.

### 17.7 수동/자동 모드별 규칙

- 자동 모드: 타깃을 분석하고 후보를 제안한 뒤 **사용자 1개 선택**을 기다리며, 선택 없이는 `FROZEN` 불가.
- 수동 모드: 연구자가 각 Round의 mutation/deletion/insertion·donor·cloning method를 지정해도 primer는 엔진이 생성하고 동일한 차선책·검증·Freeze workflow를 거친다. 사용자가 primer를 직접 입력할 수도 있지만 검사 생략은 불가.
- 혼합 모드: 특정 Round/primer binding zone만 사용자 lock, 나머지 자동 탐색. 선택된 모든 Round가 단일 스냅샷으로 확정되어야 한다.
- 변경된 대안에서 예상 최종 DNA가 원래 목표와 다르면 `target_change_request`의 승인 전에는 최종 선택·Freeze 금지.
- 후보 상태의 임시 계획용 Excel은 따로 `DRAFT / NOT FOR ORDER` 워터마크, Frozen 발주용 파일과 구분한다.

### 17.8 자동화 수락 테스트 (v1.4 신규)

- `LOCK-001` 선택 전 Excel은 `DRAFT`만 허용, Primer Order 확정 상태 불허.
- `LOCK-002` 검증 1/2/3 중 하나가 FAIL/UNKNOWN이면 Freeze 차단.
- `LOCK-003` 후보 precheck PASS 값을 복사하지 않고 반드시 선택 후 3회 재실행.
- `LOCK-004` 선택된 대안과 다른 후보 프라이머가 Excel에 1 nt라도 섞이면 export 실패.
- `LOCK-005` Round 2 template가 Round 1 intermediate와 다른 경우 실패.
- `LOCK-006` donor plasmid 이름/서열 버전/필요 fragment 중 하나라도 누락되면 Frozen 중단(필요하지 않은 donor는 `N/A`로 명시).
- `LOCK-007` target codon diversification 선택 시 새 final target 승인 없으면 실패.
- `LOCK-008` 최적 후보가 실패할 때 서로 다른 실질적 차선책을 rank별로 제시하고 불가능한 안은 고를 수 없게 처리.
- `LOCK-009` DNA 1µL/2µL에서 DW 20µL/19µL, 총량 50µL 유지.
- `LOCK-010` 8.2 kb @40초/kb = 328초 → 장비 10초 올림 330초; 45초/kb =369초 → 370초.
- `LOCK-011` protocol stock/SKU 누락 시 primer 서열 확정 가능하지만 `WET_LAB_READY` 금지.
- `LOCK-012` Frozen된 primer nucleotide 변경 시 묵시적 수정 금지, revision 증가 및 재검증.
- `LOCK-013` Excel 사후 임의 수정 후 원본 signed snapshot과 mismatch를 탐지하는 별도 offline 검사 제공.
- `LOCK-014` 네트워크 차단 환경에서 후보·선택·3중검증·xlsx 생성 및 manifest 확인 가능.
- `LOCK-015` DNA 서열을 Excel로 내보내는 옵션이 꺼져 있으면 donor full sequence는 포함하지 않되 primer 문자열은 포함.
- `LOCK-016` 새 v1.6 Excel을 다시 열어 schema/반응량/프라이머 ID/검증 결과 동기화를 검사.

**에이전트에 대한 구현 우선순위:** 먼저 `FrozenDesignSnapshot` 데이터 구조와 post-selection 3-verifier 및 상태기계를 구현하고, 이후 fallback ranking/selection UI, 마지막으로 고정 스냅샷 기반 Excel writer/round-trip test를 구현하라. Mock PASS와 실제 PASS를 절대 혼동하지 말 것.

### v1.5 method-registry 수락 테스트 (추가)

- `METHOD-001` 자동 추천 시 `RE_T4_LIGATION` 후보 수는 항상 0.
- `METHOD-002` 수동 모드에서 `RE_T4_LIGATION` 선택은 비활성화되고 잘못된 legacy 호출도 `UNSUPPORTED_METHOD`로 거절.
- `METHOD-003` Inverse PCR vector linearization은 원형화 단계가 별도로 없으면 조립 성공으로 판정하지 않는다.
- `METHOD-004` Inverse PCR을 In-Fusion의 `vector_linearization=INVERSE_PCR`로 선택한 경우에만 두 방법을 연결하고, 양 단계의 primer orientation, linear product, overlap, 최종 원형 타깃 서열을 재검증한다.
- `METHOD-005` restriction digestion은 `RE_LINEARIZE_INFUSION` 벡터 선형화 단계에서 계속 지원하되 T4 ligase volume/protocol 필드가 생성되지 않는다.
- `METHOD-006` Frozen snapshot 및 XLSX의 cloning method가 registry에 정의한 현재 지원 상태와 일치해야 함.
- `METHOD-007` 과거 RE/T4 프로젝트는 명시적 전략 교체 + 재계산 + 최종 3회 재검증 전까지 Frozen/export 금지.
- `METHOD-008` `GOLDEN_GATE_FUTURE`는 별도 feature flag가 없는 기본 배포에서 자동/수동 선택 불가.

### v1.6 Method UI/시뮬레이션/엑셀 수락 테스트 (추가)

- `METHOD-V16-001` 자동 추천 및 수동 선택의 **최상위 범주는 SDM·In-Fusion·Inverse PCR 정확히 3개**이고 순서는 우선순위가 아니다.
- `METHOD-V16-002` In-Fusion은 `insert_count=1,2,3`을 지원하고 각 경우 총 fragment=2/3/4, 환형 junction=2/3/4로 계산한다.
- `METHOD-V16-003` In-Fusion Insert 3개가 **모두 다른 donor plasmid**에 있어도 각 출처·방향·PCR·결과를 추적한다.
- `METHOD-V16-004` In-Fusion 벡터 선형화는 `RE_DIGEST`와 `INVERSE_PCR`을 모두 허용하지만 어느 것도 **별도의 최상위 우선 cloning method로 등록하지 않는다**.
- `METHOD-V16-005` Inverse PCR 단독 설계는 linear amplicon 상태에서 완료되며, 목표가 circular이면 검증된 재원형화가 없을 때 `NO_ASSEMBLY_ROUTE`가 된다.
- `METHOD-V16-006` Inverse PCR + In-Fusion이 선택적 조합 경로로만 발생하며, 자동 추천에서 무조건 1순위나 필수 경로가 아니다.
- `METHOD-V16-007` 수동 In-Fusion에서 insert 2개 선택 후 insert1/2를 서로 다른 source로 주면 각 source ID·interval·direction·oligo를 별도 기록한다.
- `METHOD-V16-008` insert 4개 요청 시 기본 단일 Round에서 실패하고, 1~3개씩 나누는 다중 Round 차선책을 제안한다.
- `METHOD-V16-009` user-selected method를 변경하거나 In-Fusion insert count를 바꾸면 이전 Frozen 스냅샷은 보존하고 신규 revision과 최종 3회 재검증을 요구한다.
- `METHOD-V16-010` Excel 모든 method dropdown/Final Record/Alternatives/Round Plan에는 최상위 3종만 사용하고, Insert 1/2/3·백본 준비·후속 조립 기법은 **별도 열**에 기록한다.
- `METHOD-V16-011` T4 ligation은 자동 추천·수동 입력·Protocol Builder·엑셀 옵션에서 제외한다. 기존 기록을 조용히 In-Fusion으로 변환하지 않는다.
- `METHOD-V16-012` SDM/In-Fusion/Inverse PCR 어떤 방법도 hardcoded 가중치 혜택을 받지 않으며, 동일한 충족 조건이라면 비용/안전성/단계 수 기준과 추천 근거가 UI에서 확인된다.
