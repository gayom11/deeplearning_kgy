---
name: screening-report
description: BRAF V600E 타겟 피부 흑색종 virtual screening 보고서 작성. experiment의 실측 파일을 읽고 후보 흐름과 근거를 재현한다.
---
저장소 루트 기준으로 작업한다. 먼저 experiment/counts.csv, metrics.csv, audit.csv를 직접 읽고 단계별 수, 모델 성능 지표, 최종 후보 수 및 최종 후보 ID를 출력한다. counts.csv는 `type` 열로 단계를 구분한다. `sequential`은 앞 단계의 출력이 다음 단계의 입력이 되는 순차 축소 단계이고, `parallel`은 ADMET 상위 300개에 동시에 적용한 독립 판정 기준이다. **parallel 행은 순차 funnel로 서술하지 않는다** (서로 포함관계가 아니라 수가 늘었다 줄었다 하는 것처럼 보인다). audit.csv의 status=FINAL_CANDIDATE 수와 counts.csv의 `type=sequential` 마지막 행이 일치하는지 확인한다. 없거나 불일치하면 보고서를 생성하지 말고 파일명을 반환한다.

최종 보고서 요청이면 아래 순서로 experiment 안의 실제 파일만 근거로 작성한다. 파일이 없으면 해당 섹션에서 중단한다.

## 과학적 근거 (탐색 완료, URL 검증 완료)

탐색 경로: 질병·하위유형 › 단백질·역할 › 조절 방향 › 근거 URL › 구조 ID

| 항목 | 내용 | 근거 URL |
|------|------|----------|
| 질병 | 흑색종 (melanoma, MONDO_0005105) | https://platform.opentargets.org/disease/MONDO_0005105/associations |
| 하위유형 | 피부 흑색종 (cutaneous melanoma, MONDO_0005012). BRAF V600E 돌연변이가 환자의 ~50%에서 발견 | https://platform.opentargets.org/disease/MONDO_0005012/associations |
| 단백질·역할 | BRAF (B-Raf proto-oncogene, serine/threonine kinase). cutaneous melanoma 연관 2위 (score 0.701, 3,674개 타겟 중). RAS/MAPK 신호전달 경로에서 MAP2K1을 인산화하여 세포 증식 촉진 | https://platform.opentargets.org/target/ENSG00000157764 |
| 후보 비교 | BRAF(0.701) vs CDKN2A(0.787, 1위). CDKN2A는 종양 억제 유전자로 소분자 억제제 개발 부적합. BRAF는 과활성 키나제로 직접 억제 가능하며 FDA 승인약 3종 존재 → BRAF 선정 | Open Targets 동일 |
| 조절 방향 | BRAF V600E 키나제 억제 — Vemurafenib(PLX4032)은 BRAF V600E를 선택적으로 억제하여 MAPK 신호전달 차단 → 종양 성장 억제 | https://www.cancer.gov/publications/dictionaries/cancer-drug/def/vemurafenib |
| UniProt | P15056 — Homo sapiens, 766 aa, Nucleus/Cell membrane, Serine/threonine-protein kinase | https://www.uniprot.org/uniprotkb/P15056/entry |
| ChEMBL Target | CHEMBL5145 (IC50 데이터 11,017건) | https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL5145/ |
| PDB 구조 | 3OG7 — BRAF V600E kinase domain + PLX4032(Vemurafenib), **V600E mutant**, 2.45 Å, Homo sapiens | https://www.rcsb.org/structure/3OG7 |

### 하위유형으로 좁힌 이유 (보고서 1절에 쓴다)

상위 개념인 melanoma가 아니라 cutaneous melanoma를 대상으로 삼았다. 근거는
experiment/00_data_collection/target_selection.csv 에 있다.

| 대상 | 연관 타겟 수 | BRAF 순위·점수 |
|---|---|---|
| melanoma (MONDO_0005105) | 13,667 | 2위 0.853 |
| cutaneous melanoma (MONDO_0005012) | 3,674 | 2위 0.701 |

melanoma는 발생 조직이 다른 하위유형을 함께 묶는 상위 개념이라 구동 유전자가 섞인다.
실제로 melanoma 연관 상위 12위 안에는 포도막 흑색종의 구동 유전자인 GNAQ(0.720)와
BAP1(0.816)이 들어 있으나, cutaneous melanoma 상위 12위에는 둘 다 없다.
하나의 타겟을 억제해 치료 효과를 기대하려면 그 타겟이 구동 유전자인 집단으로 좁혀야
하므로, BRAF V600E가 주된 구동 변이인 피부 흑색종으로 범위를 정했다.

여기에 더해 피부 흑색종은 (1) BRAF V600E가 환자의 약 50%에서 발견되어 대상 환자군이
크고, (2) FDA 승인 BRAF V600E 억제제가 3종 존재해 이 타겟이 소분자로 조절 가능함이
이미 입증되어 있으며, (3) ChEMBL에 IC50 11,017건이 축적되어 활성 분류 모델을 학습할
라벨 데이터를 확보할 수 있다. 세 번째는 이 과제의 파이프라인이 성립하기 위한 조건이다.

### PDB 구조를 3OG7로 정한 이유 (보고서 2절에 쓴다)

experiment/00_data_collection/structure_selection.csv 에 RCSB 조회 결과가 있다.
BRAF(P15056) X-ray 구조는 111건이며, 아래 기준을 순서대로 적용했다.

| 기준 | 이유 | 남은 구조 |
|---|---|---|
| V600E 돌연변이체 | 야생형은 억제 대상 상태가 아니다 | 21건 (리간드 보유 포함) |
| 약물성 리간드 공결정 | 결합 포켓을 리간드 좌표로 정의해야 임의성이 없다 | 〃 |
| FDA 승인약과의 복합체 | 임상에서 검증된 결합 부위를 그대로 쓴다 | 2건 |
| 해상도가 더 높은 쪽 | 좌표 정확도 | **3OG7 선택** |

| PDB | 해상도 | 결합 약물 |
|---|---|---|
| **3OG7** | **2.45 Å** | **Vemurafenib (2011년 최초 승인)** |
| 4XV2 | 2.50 Å | Dabrafenib |

도킹 탐색 박스는 3OG7에 들어 있는 Vemurafenib(리간드 코드 032)의 좌표를 기준으로
잡았다(`--autobox_ligand crystal_ligand.pdb --autobox_add 4`). 승인약이 실제로
결합해 있던 자리를 그대로 쓰므로 포켓 설정에 임의성이 없다.

한계도 함께 쓴다: 3OG7은 결정화를 위해 표면 잔기 16곳이 치환된 구성이며
(I544A, I551K, Q562R 등), 그래서 PDB의 mutation 주석에는 V600E가 아니라 이들이
기록되어 있다. 제목에만 V600E가 명시된다. 활성 부위는 영향을 받지 않으나,
구조 기반 예측의 전제로 언급한다.

참고 1: BRAF V600E 돌연변이 자체가 약물 타겟이므로 야생형이 아닌 mutant 구조(3OG7)를 도킹에 사용한다. 다른 타겟(EGFR 등)을 언급하지 않는다.

참고 2: 3OG7은 결정화를 위해 AKAP9-BRAF 융합 구성으로 해석된 구조여서 PDB의 UniProt 참조는 Q5IBP5이다. 도킹에 사용한 잔기 1175-1446 영역은 BRAF(P15056)의 키나제 도메인에 해당한다. 보고서 2절에 이 내용을 한 줄로 쓴다.

참고 3: Open Targets 점수와 RCSB 구조 목록은 2026-12-13에 재조회해 확인했다(selection_summary.json). DB 갱신으로 값이 바뀔 수 있으므로 보고서에 조회일을 함께 쓴다.

기존 FDA 승인 BRAF 억제제:
| 약물 | 세대 | 작용기전 | 승인 |
|------|------|---------|------|
| Vemurafenib (Zelboraf) | 1세대 | BRAF V600E 선택적 억제 | 2011 |
| Dabrafenib (Tafinlar) | 1세대 | BRAF V600E/K 선택적 억제 | 2013 |
| Encorafenib (Braftovi) | 2세대 | BRAF V600E 선택적 억제 | 2018 |

## 읽어야 할 파일과 용도
| 파일 | 용도 |
|------|------|
| experiment/00_data_collection/target_selection.csv | 질병별 연관 타겟 순위. 하위유형 선택 근거 |
| experiment/00_data_collection/structure_selection.csv | BRAF X-ray 구조 111건과 선별 기준 통과 여부 |
| experiment/00_data_collection/selection_summary.json | 1~2절에 인용할 확정 수치 |
| experiment/02_model_training/deeppurpose_failure.json | 미채택 모델의 실패 수치 (4절) |
| experiment/06_generation/generative_metrics.json | 생성 표준 지표 (5.9절) |
| experiment/06_generation/reinvent_docking_comparison.json | 생성물 재도킹 비교와 검정 (5.10절) |
| experiment/counts.csv | 단계별 후보 수 (stage, n, type). type=sequential / parallel 구분 |
| experiment/metrics.csv | 모델 성능 지표 (ROC-AUC, 학습 데이터 구성, 도킹 범위 등). 본문 수치는 여기서만 인용 |
| experiment/audit.csv | 후보별 단계 통과/탈락/이유 (ID 역추적) |
| experiment/05_final_candidates/final_candidates.csv | 최종 후보 ID·개별 모델 예측값·물성 |
| experiment/05_final_candidates/generated_molecules.csv | SELFIES 생성 분자 |
| experiment/05_final_candidates/generated_admet_evaluated.csv | 생성 분자 ADMET 재평가 |
| experiment/figures/*.png | 보고서 삽입 그림 (상대경로 명시) |

## 산출물 재현 스크립트 (실행 순서)
| 순서 | 스크립트 | 산출물 |
|------|----------|--------|
| 0 | experiment/00_data_collection/select_target_and_structure.py | target_selection.csv, structure_selection.csv, selection_summary.json |
| 1 | experiment/00_data_collection/fetch_braf_training.py | braf_training_data.csv |
| 1b | experiment/02_model_training/deeppurpose_dta_attempt.py (별도 conda 환경) | deeppurpose_predictions.csv, deeppurpose_failure.json, fig_deeppurpose_failure.png |
| 2 | experiment/00_data_collection/fetch_screening_library.py | screening_library.csv |
| 3 | experiment/01_preprocessing/preprocess.py | training_filtered.csv, screening_filtered.csv, fig01 |
| 4 | experiment/01_preprocessing/scaffold_select.py | screening_scaffold_selected.csv, fig01b |
| 5 | experiment/02_model_training/chemberta_screen.py | screening_top_hits.csv, fig02, fig03 |
| 6 | experiment/04_admet/admet_screen.py | admet_top_hits.csv, fig04~fig06 |
| 7 | experiment/02_model_training/solubility_predict.py | solubility_scored.csv, fig_solubility |
| 8 | experiment/02_model_training/gnn_activity_predict.py | activity_scored.csv, fig_gnn_activity |
| 9 | experiment/03_docking/prepare_docking.py → run_gnina.sh | docked.sdf |
| 10 | experiment/03_docking/plot_docking_results.py | fig07 |
| 11 | experiment/05_final_candidates/select_final.py | final_candidates.csv, fig08, fig09 |
| 12 | experiment/06_generation/generate_selfies.py | generated_molecules.csv |
| 13 | experiment/06_generation/evaluate_generated.py | generated_admet_evaluated.csv, fig11, fig12 |
| 13b | experiment/06_generation/reinvent/run_mol2mol.py (REINVENT_PRIOR_BASE 필요) | generated_reinvent.csv |
| 13c | experiment/06_generation/evaluate_reinvent.py | reinvent_admet_evaluated.csv, fig13 |
| 13d | experiment/06_generation/generative_metrics.py | generative_metrics.csv/json, fig14 |
| 13e | experiment/06_generation/prepare_reinvent_docking.py | reinvent_ligands.sdf, run_gnina_reinvent.sh |
| 13f | wsl -d Ubuntu -- bash .../docking/run_gnina_reinvent.sh | reinvent_docked.sdf |
| 13g | experiment/06_generation/analyze_reinvent_docking.py | reinvent_docking_comparison.json, fig15 |
| 14 | experiment/generate_audit.py | audit.csv |
| 15 | experiment/plot_funnel.py | counts.csv, fig10 |
| 16 | experiment/generate_metrics.py | metrics.csv |
| 17 | skill/screening-report/scripts/md_to_docx.py (report.md → docx 변환) | report/final.docx |

## 모델 9종 (각 모델의 결과를 하나의 점수로 임의 통합하지 않는다)

표의 DeepPurpose는 시도했으나 채택하지 않은 모델이다. 최종 후보 선정에는 쓰이지 않았고, 판정 기준 열에 그 사실을 적는다.
| 모델 | 유형 | 입력 | 출력 | 판정 기준 |
|------|------|------|------|------------|
| RDKit | 규칙 기반 | SMILES | Ro5 위반 수, scaffold | 위반 ≤ 1 |
| ChemBERTa | Transformer | SMILES → 임베딩 | 활성 확률 (0~1) | ≥ 0.8 |
| Solubility MLP | 회귀 (MLP) | 6개 기술자 | 예측 logS | logS ≥ -4 |
| pIC50 회귀 | GradientBoosting + Morgan FP (Chemprop MPNN 대체) | SMILES → 2048bit FP | 예측 pIC50 | pIC50 ≥ 6.0 |
| GNINA | CNN 도킹 (Docker) | SMILES + PDB | CNN affinity, Vina | CNN > 5.0 |
| DeepPurpose (MPNN_CNN_DAVIS) | 사전학습 DTA 모델 | SMILES + 단백질 서열 | 결합 친화도 | **미채택** — 실측과 무상관 |
| ADMET-AI | Chemprop 앙상블 | SMILES | 16속성 확률 | HIA ≥ 0.5, AMES ≤ 0.5 |
| SELFIES | 문법 기반 생성 (학습 불요) | 최종 후보 10개 시드 | 신규 분자 | MW 200~520, Ro5 위반 ≤ 1, PAINS 제거 |
| REINVENT 4.9.34 | Mol2Mol Transformer 생성 (사전학습 prior, CPU) | 최종 후보 10개 시드 (탈염) | 신규 분자 + 시드 대비 Tanimoto + NLL | SELFIES와 동일 필터 |

ChemBERTa는 미세조정하지 않고 CLS 토큰 임베딩만 추출해 RandomForest에 넣는다. 따라서 활성 분류 단계는 딥러닝 표현과 전통적 기계학습 분류기의 혼합 구성이며, 보고서에 "ChemBERTa 분류 모델"이 아니라 "ChemBERTa 임베딩 + RandomForest"로 쓴다.

## 최종 선정 방식 (임의 통합 금지)
각 모델의 판정 기준을 개별적으로 적용하여, 모든 기준을 통과한 화합물만 최종 후보로 선정한다.
experiment/05_final_candidates/select_final.py 참조.

## 시도와 실패 (보고서에 반드시 포함)
1. DeepDTA(DeepPurpose MPNN_CNN_DAVIS) 시도 → 실측 pChEMBL과 상관이 없어 GNINA 도킹으로 대체.
   재현 결과(experiment/02_model_training/deeppurpose_failure.json, n=368 층화 표본):
   Pearson r = -0.010, Spearman rho = 0.020, 항등 기준 R² = -3.10.
   예측 범위가 1.14~22.33으로 실측 범위(5.00~10.70)를 벗어나며, pKd 15를 넘는 값이 2건 나왔다.
   DAVIS 사전학습 모델은 키나제-억제제 쌍 전반으로 학습되어 있어, 타겟을 BRAF 하나로 고정하고
   화합물 순위를 매기는 용도로는 전이되지 않았다. 그림 fig_deeppurpose_failure.png 참조.
   설치 자체도 걸림돌이었다. pip install DeepPurpose만으로는 import되지 않아
   rdkit, six, pandas-flavor, descriptastorus를 따로 넣어야 했고, 시스템 Python을 오염시키지
   않도록 별도 conda 환경(python 3.11)에 격리했다.
2. ChemBERTa 회귀(pChEMBL 연속값 예측) 시도 → CV R²=-18.2, 이진 분류로 전환하여 ROC-AUC 달성.
3. ChEMBL 2,897,819개 전체 처리 시도 → CPU 환경에서 임베딩 추출 수일 소요 예상, drug-like 50,000개 샘플링으로 대응.
4. SELFIES 생성 분자 ADMET 재평가 → ADMET 점수가 시드 대비 전반적으로 낮음. 랜덤 돌연변이의 약물 적합성 한계 확인. experiment/05_final_candidates/generated_admet_evaluated.csv 참조.
5. REINVENT 설치 시 `install.py`가 `sys.executable -m pip`가 아니라 PATH의 `pip`를 호출(install.py 66행) → conda 환경이 아닌 시스템 Python에 설치되어 torch가 2.15.0에서 2.13.0으로 교체됨. 기존 파이프라인 동작은 재확인함.
6. REINVENT Mol2Mol이 염(salt) 형태 SMILES의 `.` 토큰을 지원하지 않아 중단 → RDKit `LargestFragmentChooser`로 시드 2개(CHEMBL280720, CHEMBL33334)를 탈염 후 해결.
7. `randomize_smiles = true` 경고 → 이 prior는 randomized SMILES로 학습되지 않아 false로 변경.

GPU 없이 REINVENT를 실행했다. README의 "if no GPU is installed in your computer the code will run on the CPU automatically"에 따라 CPU로 동작하며, 1,127개 생성에 6.2분이 걸렸다. "REINVENT는 GPU가 필요해 쓰지 못했다"고 쓰지 않는다.

## 보고서 구조 (최대 15쪽, 본문 11pt 고정, 한국어, 학술 문체)
제목: "딥러닝 기반 BRAF V600E 타겟 흑색종 신약 후보 물질 Virtual Screening"

1. 서론 (0.5쪽): 질병·타겟 근거 URL 표, 하위유형으로 좁힌 이유, 기존 BRAF 억제제 표.
2. 타겟 단백질 (0.5쪽): 구조 선별 기준 표(111건 → 3OG7), 승인약 공결정 2건 비교, 표면 변이 한계.
3. 파이프라인 (1쪽): counts.csv의 sequential 표와 parallel 표를 각각 작성. fig10 삽입.
4. 모델 선정 (1쪽): 모델 9종 표(REINVENT 포함, DeepPurpose는 미채택으로 표기). CPU+Docker 제약. 실패 기록. fig_deeppurpose_failure.png 삽입.
5. 실험 결과 (5쪽): 그림 중심, 각 절 5줄 이내. 5.9 생성 지표, 5.10 생성물 재도킹.
6. 최종 후보 (1.5쪽): final_candidates.csv에서 직접 읽은 ID·예측값을 **하나의 표**로 만든다.
   ID당 항목을 줄줄이 나열하지 않는다(분량이 늘고 읽기 어렵다). SMILES 열은 넣지 않고
   구조는 fig08로 보인다. 종합 점수·가중치를 쓰지 않았으므로 가중치를 언급하지 않는다.
7. 결론 (0.5쪽): 한계(실험 검증 부재). 예측은 실험 증명이 아님.

### 작성 모델 표기 (과제 요구사항, 빠뜨리면 감점)
제목 바로 아래에 보고서를 작성한 모델명을 한 줄로 적는다.
형식: `사용 모델: <모델 표시명> (<모델 ID>)`
예: `사용 모델: Solar Pro 4 (solar-pro-4)`
**지금 이 보고서를 작성하고 있는 자기 자신의 모델명을 적는다.**
추측하거나 다른 모델 이름을 적지 않는다. 모델명을 확신할 수 없으면
보고서를 생성하지 말고 "작성 모델을 확인할 수 없음"이라고 보고한다.

### 삽입할 그림 (아래 19장만. 이 목록에 없는 파일은 넣지 않는다)

| 절 | 파일 | width |
|---|---|---|
| 3 | fig10_pipeline_funnel.png | 14 |
| 4 | fig_deeppurpose_failure.png | 16.6 |
| 5.1 | fig01_preprocessing.png, fig01b_scaffold_selection.png | 14 |
| 5.2 | fig02_chemberta_training.png | 14 |
| 5.3 | fig03_screening_results.png | 14 |
| 5.4 | fig04_admet_heatmap.png, fig05_admet_radar.png, fig06_admet_distributions.png | 14, 16.6, 14 |
| 5.5 | fig_solubility.png, fig_gnn_activity.png | 13 |
| 5.6 | fig07_docking_results.png | 14 |
| 5.7 | fig11_generated_molecules.png, fig12_novel_generated.png | 14, 13 |
| 5.8 | fig13_reinvent_vs_selfies.png | 16.6 |
| 5.9 | fig14_generative_metrics.png | 16.6 |
| 5.10 | fig15_reinvent_docking.png | 16.6 |
| 6 | fig08_candidate_structures.png, fig09_scatter_analysis.png | 16.6, 14 |

figures 폴더의 19장이 보고서에 쓰는 전부다. 폴더에 있는 파일 수를 세어
삽입 수로 보고하지 말고, 위 표에 배정된 그림만 넣는다. fig05는 ADMET 평가 단계 상위 5개 화합물이며
최종 후보 10개가 아니므로, 캡션에 그 점을 밝힌다.

5.7은 SELFIES, 5.8은 REINVENT와 두 방법 비교로 나눈다. 비교는 metrics.csv의
gen_cmp_* 와 gen_admet_pass_* 값을 표로 만든다.

5.9는 생성 모델 표준 지표다. generative_metrics.json에서 Validity, Uniqueness,
Novelty, Tanimoto, SA score를 읽어 두 방법을 한 표로 비교한다.
Validity와 Uniqueness가 양쪽 모두 1.000인 것은 성과가 아니라 당연한 결과다.
REINVENT는 유효한 SMILES만 출력하고, SELFIES는 디코딩이 유효성을 보장하며,
두 경로 모두 중복 제거를 이미 거쳤다. 이 점을 밝히고, 변별력이 있는 지표는
Novelty, Tanimoto, SA score 세 가지임을 쓴다.

5.10은 연구 질문 "ChEMBL에서 찾은 물질보다 REINVENT 생성 물질의 예측 성능이
개선되었는가?"에 답하는 절이다. reinvent_docking_comparison.json의 verdict와
tests를 근거로 쓴다. 평균 차이가 작고 p가 0.05를 넘으면 "개선됐다"고 쓰지 않는다.
평균은 동등하되 상위 꼬리에서만 기존 최고치를 넘었다는 점을 구분해 서술한다.

## 저장소에 들어 있는 것과 들어 있지 않은 것

보고서 작성에 필요한 파일은 모두 저장소에 있다. 위 '읽어야 할 파일'과 그림 19장은
클론한 상태에서 바로 읽을 수 있으므로, 이 지침만으로 보고서를 재현할 수 있다.

반면 파이프라인을 처음부터 다시 돌리는 데 필요한 중간 산출물은 용량 때문에 제외했다.
screening_library.csv(5만 건), braf_training_data.csv, ChemBERTa 임베딩(.npy)과
모델 파일(.pkl), REINVENT prior(약 195MB)가 여기 해당한다.
전체 재계산이 필요하면 아래 재현 절차 표를 0번부터 순서대로 실행한다.
REINVENT prior는 Zenodo의 REINVENT4 priors에서 내려받아
experiment/06_generation/reinvent/priors/ 에 둔다.

보고서에 "모든 중간 파일이 저장소에 있다"고 쓰지 않는다.

## 중단 조건
- experiment/ 하위 CSV가 없으면 중단
- counts.csv(type=sequential 마지막 행) · audit.csv(FINAL_CANDIDATE) · final_candidates.csv 행 수가 불일치하면 중단
- 숫자를 임의로 만들지 않는다. 본문 수치는 counts.csv / metrics.csv / final_candidates.csv에서만 인용한다

## 저장 (반드시 아래 세 단계를 순서대로 실행한다)

보고서를 채팅창에 출력하는 것은 저장이 아니다. 본문을 답변에 길게 쓰지 말고, 파일로 쓴다.
docx는 바이너리이므로 직접 만들지 않는다. 마크다운을 쓴 뒤 변환 스크립트를 돌린다.

**0단계.** 이전 결과물을 먼저 지운다. 이 단계를 건너뛰면 변환을 실행하지 않고도
옛 파일이 남아 있어 "저장했다"고 잘못 보고하게 된다. 실제로 그런 일이 있었다.

```
rm -f report/final.docx
```

**1단계.** 파일 쓰기 도구로 `report/report.md`를 작성한다. 마크다운 문법은 아래만 쓴다.

| 쓸 것 | 표기 |
|---|---|
| 제목 / 절 / 소절 | `# 제목`, `## 1. 절`, `### 1.1 소절` |
| 표 | `\| 머리 \| 머리 \|` 파이프 표 |
| 그림 | `![그림 N. 캡션](../experiment/figures/fig01_preprocessing.png){width=14}` |
| 쪽 나눔 | `<!-- pagebreak -->` |

- 그림 경로는 `report/report.md` 기준 상대경로이므로 반드시 `../experiment/figures/` 로 시작한다.
- `width`는 cm이다. 본문 폭은 16.6cm이므로 14~16.6을 쓴다.
- 그림은 보고서 구조 절에 배정된 것만 넣는다. figures 폴더의 전체 파일 수를 삽입 수로 보고하지 않는다.

**2단계.** 변환한다. 이 명령을 실제로 실행한다.
명령을 실행하지 않고 파일 크기만 조회해서 보고하지 않는다.

```
python skill/screening-report/scripts/md_to_docx.py report/report.md report/final.docx
```

### SMILES 표기 주의
SMILES에는 `[nH]`, `[Na+]`, `[C@@H]`, `[O-]` 처럼 대괄호가 들어간다. 대괄호를 빠뜨리면 다른 화합물이 된다.
final_candidates.csv의 문자열을 **한 글자도 바꾸지 말고** 그대로 옮긴다. 표 안에 넣을 때는 `` `SMILES` `` 처럼 백틱으로 감싼다.

## 완료 점검 (추정하지 말고 세어서 보고한다)

`report/final.docx`는 0단계에서 지웠으므로, 2단계를 실행하지 않았다면 존재하지 않는다.
파일이 없으면 "변환 실패"라고 보고한다. 저장했다고 쓰지 않는다.
크기를 보고할 때는 2단계 실행 **후에** 조회한 값을 쓴다.

저장한 뒤 `report/final.docx`를 **다시 열어** 아래를 확인하고 최종 답변에 쓴다.
파일을 열 수 없으면 "저장 실패"라고 보고한다. 저장했다고 쓰지 않는다.

- `report/final.docx`의 존재 여부와 바이트 크기
- 삽입된 그림 수 (본문에 실제로 넣은 수. 나열한 이름의 개수와 일치해야 한다)
- 본문 글꼴 크기가 11pt인지
- counts.csv의 sequential 마지막 수와 보고서 최종 후보 수가 같은지

확인에는 아래를 실행해도 된다.

```
python -c "from docx import Document; d=Document('report/final.docx'); print(d.styles['Normal'].font.size.pt,'pt', sum(1 for r in d.part.rels.values() if 'image' in r.reltype),'figs', len(d.tables),'tables')"
```

문체 수정 요청은 이 지침 수정 후 새 세션에서 재생성한다. report.md나 final.docx를 직접 손으로 고치지 않는다.
