# 딥러닝 기반 BRAF V600E 타겟 흑색종 신약 후보 물질 Virtual Screening

## 1. 서론

피부 흑색종(cutaneous melanoma)의 BRAF V600E 돌연변이를 타겟으로 정했다. 탐색은 질병에서 출발해 단백질, 조절 방향, 구조 순으로 진행했고, 각 단계의 근거는 아래 표에 정리했다.

표 1. 타겟 선정 경로와 근거 (Open Targets 점수 조회일 2026-11-23)

| 항목 | 내용 | 근거 URL |
|---|---|---|
| 질병 | 흑색종 (melanoma, MONDO_0005105) | https://platform.opentargets.org/disease/MONDO_0005105/associations |
| 하위유형 | 피부 흑색종 (cutaneous melanoma, MONDO_0005012). BRAF V600E 돌연변이가 환자의 ~50%에서 발견 | https://platform.opentargets.org/disease/MONDO_0005012/associations |
| 단백질·역할 | BRAF (serine/threonine kinase). 피부 흑색종 연관 2위 (score 0.701, 3,674개 타겟 중). RAS/MAPK 경로에서 MAP2K1을 인산화해 세포 증식 촉진 | https://platform.opentargets.org/target/ENSG00000157764 |
| 후보 비교 | 연관 1위 CDKN2A(0.787)는 종양 억제 유전자로 소분자 억제제 개발에 부적합. BRAF는 과활성 키나제로 직접 억제 가능하고 FDA 승인약 3종 존재 | Open Targets 동일 |
| 조절 방향 | BRAF V600E 키나제 억제. Vemurafenib(PLX4032)은 BRAF V600E를 선택적으로 억제해 MAPK 신호전달 차단 | https://www.cancer.gov/publications/dictionaries/cancer-drug/def/vemurafenib |
| 단백질 정보 | UniProt P15056. Homo sapiens, 766 aa, serine/threonine-protein kinase | https://www.uniprot.org/uniprotkb/P15056/entry |
| 활성 데이터 | ChEMBL CHEMBL5145 (IC50 데이터 11,017건) | https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL5145/ |
| 구조 | PDB 3OG7. BRAF V600E kinase domain + PLX4032, V600E mutant, 2.45 Å | https://www.rcsb.org/structure/3OG7 |

연관 점수 1위인 CDKN2A를 선택하지 않은 이유는 작용 방향에 있다. CDKN2A는 종양 억제 유전자이므로 기능 상실이 발암 요인이고, 소분자로 기능을 복원하는 전략은 확립되어 있지 않다. 반면 BRAF V600E는 과활성화된 키나제이므로 억제가 곧 치료 방향이 된다.

표 2. 기존 FDA 승인 BRAF 억제제

| 약물 | 세대 | 작용기전 | 승인 |
|---|---|---|---|
| Vemurafenib (Zelboraf) | 1세대 | BRAF V600E 선택적 억제 | 2011 |
| Dabrafenib (Tafinlar) | 1세대 | BRAF V600E/K 선택적 억제 | 2013 |
| Encorafenib (Braftovi) | 2세대 | BRAF V600E 선택적 억제 | 2018 |

승인약 3종이 모두 V600E 선택적 억제제라는 점은 이 타겟이 소분자로 조절 가능함을 뒷받침한다. 동시에 기존 약물과 구조가 겹치면 후보로서 가치가 낮으므로, 최종 선정 단계에 구조 차별성 기준을 넣었다.

## 2. 타겟 단백질

도킹 수용체로 PDB 3OG7을 사용했다. 이 구조는 BRAF V600E 돌연변이체의 키나제 도메인에 Vemurafenib(PLX4032)이 결합한 복합체이며, 해상도는 2.45 Å, Homo sapiens 유래다.

V600E 돌연변이 자체가 약물 타겟이므로 야생형이 아닌 mutant 구조(3OG7)를 도킹에 사용한다. 야생형 구조를 쓰면 실제 질환에서 억제해야 할 상태와 다른 입체 구조를 대상으로 도킹하게 된다. 3OG7은 결정화를 위해 AKAP9-BRAF 융합 구성으로 해석된 구조여서 PDB의 UniProt 참조는 Q5IBP5이지만, 도킹에 사용한 잔기 1175–1446 영역은 BRAF(P15056)의 키나제 도메인에 해당한다.

탐색 박스는 결정 구조에 포함된 PLX4032의 좌표를 기준으로 설정했다. 승인약이 실제로 결합해 있던 자리를 그대로 사용했으므로 포켓 설정에 임의성이 없다. 수용체 파일에서는 리간드와 물 분자를 제거하고 단백질 원자만 남겼다.

<!-- pagebreak -->

## 3. Virtual Screening 파이프라인

파이프라인은 앞 단계의 출력이 다음 단계의 입력이 되는 순차 축소 단계와, 순차 흐름과 별개로 적용한 독립 판정 기준으로 나뉜다. 두 가지는 포함 관계가 아니므로 구분해 기록한다.

표 3. 순차 축소 단계

| 단계 | 남은 화합물 |
|---|---|
| ChEMBL 37 drug-like 샘플링 | 49,999 |
| Lipinski Ro5 + PAINS 통과 | 47,049 |
| ChemBERTa 활성 예측 상위 | 1,000 |
| ADMET 평가 상위 | 300 |
| 최종 후보 (전 기준 통과 + Tanimoto < 0.7) | 10 |

표 4. 병렬 판정 기준 (순차 축소와 별개로 각각 적용)

| 기준 | 적용 대상 | 통과 |
|---|---|---|
| Bemis-Murcko 골격별 대표 (≤3/group) | Lipinski 통과 47,049개 | 22,725 |
| 용해도 logS ≥ -4 | ADMET 상위 300개 | 90 |
| pIC50 회귀 ≥ 6.0 | ADMET 상위 300개 | 266 |
| GNINA 도킹 CNN > 5.0 | ADMET 상위 300개 | 298 |

학습 데이터와 스크리닝 라이브러리는 분리했다. 활성 분류기는 ChEMBL의 BRAF 활성 측정값이 있는 화합물 3,250개로 학습했고, 스크리닝 대상은 BRAF에 대해 측정값이 없는 화합물이다. 활성값이 알려진 화합물을 다시 예측해 성능을 과장하는 일이 없도록 했다.

![그림 1. 단계별 후보 수 변화. 순차 축소 단계와 병렬 판정 기준을 구분해 표시했다.](../experiment/figures/fig10_pipeline_funnel.png){width=14}

화합물 49,999개 전체에 대해 단계별 통과·탈락과 탈락 사유를 audit.csv에 기록했고, 최종 후보 10개는 이 기록으로 원자료까지 역추적할 수 있다.

<!-- pagebreak -->

## 4. 모델 선정

계산 환경은 CPU와 Docker였다. GPU가 필요한 대규모 학습은 불가능했으므로, 사전학습 가중치를 그대로 쓰거나 CPU에서 학습 가능한 경량 모델을 선택했다.

표 5. 사용한 모델 8종

| 모델 | 유형 | 입력 | 출력 | 판정 기준 |
|---|---|---|---|---|
| RDKit | 규칙 기반 | SMILES | Ro5 위반 수, scaffold | 위반 ≤ 1 |
| ChemBERTa 임베딩 + RandomForest | Transformer (미세조정 없음) | SMILES → 임베딩 | 활성 확률 (0~1) | ≥ 0.8 |
| Solubility MLP | 회귀 (MLP) | 6개 기술자 | 예측 logS | logS ≥ -4 |
| pIC50 회귀 | GradientBoosting + Morgan FP | SMILES → 2048bit FP | 예측 pIC50 | pIC50 ≥ 6.0 |
| GNINA | CNN 도킹 (Docker) | SMILES + PDB | CNN affinity, Vina | CNN > 5.0 |
| ADMET-AI | Chemprop 앙상블 | SMILES | 16속성 확률 | HIA ≥ 0.5, AMES ≤ 0.5 |
| SELFIES | 문법 기반 생성 (학습 불요) | 최종 후보 10개 시드 | 신규 분자 | MW 200~520, Ro5 위반 ≤ 1, PAINS 제거 |
| REINVENT 4.9.34 | Mol2Mol Transformer 생성 (사전학습 prior, CPU) | 최종 후보 10개 시드 (탈염) | 신규 분자 + Tanimoto + NLL | SELFIES와 동일 필터 |

활성 예측은 ChemBERTa를 미세조정하지 않고 CLS 토큰 임베딩만 추출해 RandomForest에 넣는 구성으로 했다. CPU 환경에서 Transformer 미세조정은 현실적이지 않으므로, 사전학습된 화학 언어 표현을 고정된 특징 추출기로 쓰고 분류 판단은 경량 모델에 맡겼다. 따라서 이 단계는 딥러닝 표현과 전통적 기계학습 분류기의 혼합 구성이다. 각 모델의 출력을 하나의 점수로 임의 통합하지 않고, 판정 기준을 개별적으로 적용해 모든 기준을 통과한 화합물만 최종 후보로 남겼다.

표 6. 시도했다가 바꾼 방법

| 시도 | 결과 | 대응 |
|---|---|---|
| DeepDTA (DeepPurpose MPNN_CNN_DAVIS)로 결합 친화도 예측 | 실험값과 상관계수 r ≈ 0.03, 사실상 무효 | GNINA 도킹으로 대체 |
| ChemBERTa 회귀로 pChEMBL 연속값 예측 | 교차검증 R² = -18.2 | 이진 분류로 전환, ROC-AUC 0.913 달성 |
| ChEMBL 2,897,819개 전체 처리 | CPU에서 임베딩 추출 수일 소요 예상 | drug-like 50,000개 샘플링 (실제 49,999개) |
| SELFIES 생성 분자 ADMET 재평가 | ADMET 점수가 시드 대비 전반적으로 낮음 | 랜덤 돌연변이의 약물 적합성 한계 확인 |
| REINVENT `install.py`가 PATH의 `pip`를 호출 (66행) | conda가 아닌 시스템 Python에 설치, torch 2.15.0 → 2.13.0 교체 | 기존 파이프라인 동작 재확인 |
| REINVENT Mol2Mol이 염 형태 SMILES의 `.` 토큰 미지원 | 시드 2개(CHEMBL280720, CHEMBL33334)에서 생성 중단 | RDKit `LargestFragmentChooser`로 탈염 후 해결 |
| `randomize_smiles = true` 경고 | 이 prior는 randomized SMILES로 학습되지 않음 | false로 변경 |

R² = -18.2는 평균값으로 예측하는 것보다 나쁘다는 뜻이다. 같은 임베딩을 이진 분류에 쓰자 ROC-AUC 0.913이 나왔으므로, 임베딩 자체가 아니라 연속값 회귀라는 과제 설정이 데이터 규모에 비해 과했다고 판단했다.

<!-- pagebreak -->

## 5. 실험 결과

### 5.1 전처리와 골격 다양성

ChEMBL 37에서 추출한 49,999개에 Lipinski Ro5(위반 1회 허용)와 PAINS 필터를 적용해 47,049개를 남겼다. 2,950개가 제거되었다. Bemis-Murcko 골격별로 대표 화합물을 최대 3개까지 남기는 분석에서는 22,725개가 선별되었다. 이는 화학 공간 다양성을 확인하기 위한 분석이며, 활성 예측 입력으로는 47,049개 전체를 사용했다.

![그림 2. 전처리 전후 물성 분포. 학습 데이터와 스크리닝 라이브러리를 비교했다.](../experiment/figures/fig01_preprocessing.png){width=14}

![그림 3. Bemis-Murcko 골격별 대표 선별 결과.](../experiment/figures/fig01b_scaffold_selection.png){width=14}

### 5.2 활성 분류 모델

학습 데이터는 BRAF 활성 측정값이 있는 3,250개이며, pChEMBL 7.0 이상을 active(2,852개), 6.0 미만을 inactive(398개)로 라벨링했다. 768차원 임베딩을 PCA로 50차원으로 줄였고 누적 설명분산은 0.822였다. 5-fold 교차검증 ROC-AUC는 0.913, 표준편차는 0.018이었다. inactive가 398개로 active의 7분의 1 수준이어서 클래스 불균형이 크고, ROC-AUC는 이런 조건에서 낙관적으로 나오는 경향이 있다.

![그림 4. ChemBERTa 임베딩 + RandomForest 활성 분류 모델의 학습 결과.](../experiment/figures/fig02_chemberta_training.png){width=14}

### 5.3 스크리닝 결과

스크리닝 라이브러리 47,049개에 분류기를 적용해 활성 확률 상위 1,000개를 선별했다. 선별 하한은 0.905였다.

![그림 5. 스크리닝 라이브러리의 활성 예측 분포와 상위 후보 물성.](../experiment/figures/fig03_screening_results.png){width=14}

<!-- pagebreak -->

### 5.4 ADMET 프로파일

상위 1,000개에 ADMET-AI로 16개 속성을 예측하고 상위 300개를 남겼다. 상위 300개의 평균은 장 흡수(HIA) 0.899, 변이원성(AMES) 0.317, hERG 억제 0.326, 간독성(DILI) 0.813이었다. DILI 평균 0.813은 간독성 예측값이 높다는 뜻으로, 이 단계에서 걸러지지 않은 위험이다. 항암제로 개발할 경우 BBB 투과는 필수 요건이 아니므로 판정 기준에서 제외했다.

![그림 6. 상위 후보의 ADMET 속성 히트맵.](../experiment/figures/fig04_admet_heatmap.png){width=14}

![그림 7. ADMET 평가 단계 상위 5개 화합물의 속성 프로파일. 최종 후보 10개가 아니라 이 단계의 상위 5개 결과다.](../experiment/figures/fig05_admet_radar.png){width=16.6}

![그림 8. 주요 ADMET 속성의 분포.](../experiment/figures/fig06_admet_distributions.png){width=14}

### 5.5 용해도와 타겟 활성 예측

ESOL 데이터로 학습한 MLP로 logS를 예측해 기준 -4 이상을 통과한 90개를 얻었다. Morgan fingerprint와 GradientBoosting 회귀로 pIC50를 예측해 6.0 이상인 266개를 얻었다. 두 기준은 ADMET 상위 300개에 각각 독립적으로 적용했다. 용해도 기준의 통과율이 90/300으로 가장 낮아, 세 병렬 기준 중 후보를 가장 많이 줄인 것은 결합이나 독성이 아니라 용해도였다.

![그림 9. ESOL 학습 MLP 기반 logS 예측.](../experiment/figures/fig_solubility.png){width=13}

![그림 10. Morgan FP + GradientBoosting 기반 pIC50 예측.](../experiment/figures/fig_gnn_activity.png){width=13}

<!-- pagebreak -->

### 5.6 GNINA 도킹

PDB 3OG7을 수용체로, 결정 리간드 PLX4032의 위치를 탐색 박스 기준으로 도킹했다. CNN affinity는 최소 4.68, 최대 7.96, 평균 6.67이었고 Vina score 최솟값은 -11.82 kcal/mol이었다. 기준 CNN > 5.0을 통과한 화합물은 298개였다.

![그림 11. GNINA 도킹 결과. CNN affinity와 Vina score 분포.](../experiment/figures/fig07_docking_results.png){width=14}

### 5.7 SELFIES 기반 구조 생성

최종 후보 10개를 시드로 SELFIES 토큰에 돌연변이를 가해 drug-like 필터를 통과한 778개를 생성했다. 시드 대비 Tanimoto 0.4 미만인 비율은 73%였고, 분자량은 200.2에서 519.7 사이였다. 생성 분자를 ADMET으로 재평가한 결과 점수가 시드보다 전반적으로 낮았다. 학습 없이 토큰을 무작위로 바꾸는 방식은 화학 공간을 넓힐 수는 있으나 약물 적합성을 유지하지는 못한다.

![그림 12. SELFIES 생성 분자의 화학 공간과 신규성 분포.](../experiment/figures/fig11_generated_molecules.png){width=14}

![그림 13. 시드 대비 신규성이 높은 생성 분자 구조.](../experiment/figures/fig12_novel_generated.png){width=13}

<!-- pagebreak -->

### 5.8 REINVENT 기반 구조 생성과 두 방법의 비교

사전학습 생성 모델과의 차이를 확인하기 위해 REINVENT 4.9.34의 Mol2Mol 샘플링을 추가로 수행했다. prior는 유사 구조 생성용 `m2m_similarity`를 사용했고, 최종 후보 10개를 시드로 1,127개를 생성했다. GPU 없이 CPU에서 동작했으며 6.2분이 걸렸다. 시드 중 나트륨염 2개는 모델이 `.` 토큰을 지원하지 않아 최대 조각만 남기는 탈염 전처리를 거쳤다. 생성 구조에는 SELFIES와 동일한 drug-like 필터(MW 200–520, Ro5 위반 1회 이하, PAINS 제거)를 적용해 998개를 남겼고, 같은 ADMET-AI로 재평가했다. 필터와 평가 기준이 같아야 두 방법의 비교가 성립한다.

표 7. 생성 방법 비교 (동일 필터·동일 ADMET 평가)

| 지표 | SELFIES 무작위 돌연변이 | REINVENT Mol2Mol |
|---|---|---|
| 평가 분자 수 | 778 | 998 |
| 시드 대비 Tanimoto 평균 | — | 0.715 |
| 신규 비율 (Tanimoto < 0.4) | 73% | 1% |
| 장 흡수 HIA 평균 | 0.761 | 0.930 |
| 변이원성 AMES 평균 | 0.537 | 0.298 |
| hERG 억제 평균 | 0.409 | 0.365 |
| 간독성 DILI 평균 | 0.494 | 0.956 |
| ADMET 기준 통과 (HIA ≥ 0.5, AMES ≤ 0.5) | 286 (36.8%) | 827 (82.9%) |

![그림 14. 두 생성 방법의 물성·ADMET 분포 비교.](../experiment/figures/fig13_reinvent_vs_selfies.png){width=16.6}

두 방법은 상반된 성격을 보인다. SELFIES는 시드에서 멀리 떨어진 구조를 73% 만들어 탐색 범위가 넓지만 약물 적합성 기준 통과율이 36.8%에 그쳤고, REINVENT는 유사 구조 생성용 prior를 썼으므로 신규 비율이 1%로 낮은 대신 통과율이 82.9%였다. 간독성은 반대 방향으로 나타나 REINVENT 생성 분자의 DILI 평균이 0.956으로 SELFIES의 0.494보다 높다. 시드로 쓴 최종 후보들이 속한 ADMET 상위 300개의 DILI 평균이 이미 0.813이었으므로, 시드 주변을 탐색하는 방식은 시드가 가진 결함도 함께 물려받는다. 따라서 두 방법은 대체 관계가 아니라 상보 관계이며, 어느 쪽이든 생성 구조를 후보로 쓰려면 본 파이프라인의 판정 기준을 다시 통과시켜야 한다.

<!-- pagebreak -->

## 6. 최종 후보 물질

최종 후보 10개는 활성 확률 0.8 이상, 예측 logS -4 이상, 예측 pIC50 6.0 이상, GNINA CNN affinity 5.0 초과, ADMET 개별 항목(HIA 0.5 이상, AMES 0.5 이하)을 모두 개별적으로 통과하고, 기존 BRAF 승인약과의 Tanimoto 유사도가 0.7 미만인 화합물이다. 가중 합산 점수나 종합 점수는 사용하지 않았다.

표 8. 최종 후보 10개 (CNN affinity 내림차순, final_candidates.csv)

| ChEMBL ID | 활성 확률 | 예측 pIC50 | 예측 logS | CNN affinity | Vina (kcal/mol) | 승인약 Tanimoto | MW | logP |
|---|---|---|---|---|---|---|---|---|
| CHEMBL290036 | 0.909 | 7.33 | -3.97 | 7.50 | -9.50 | 0.133 | 410.4 | 2.71 |
| CHEMBL290422 | 0.927 | 6.69 | -3.98 | 7.40 | -10.00 | 0.131 | 380.2 | 2.27 |
| CHEMBL280720 | 0.974 | 6.40 | -1.90 | 7.36 | -7.91 | 0.151 | 449.5 | -0.76 |
| CHEMBL298721 | 0.933 | 6.61 | -3.35 | 7.28 | -8.19 | 0.131 | 352.8 | 2.55 |
| CHEMBL269685 | 0.923 | 6.24 | -2.57 | 7.18 | -9.88 | 0.091 | 393.4 | 0.53 |
| CHEMBL41933 | 0.929 | 6.33 | -3.87 | 7.15 | -10.11 | 0.124 | 399.4 | 1.90 |
| CHEMBL13364 | 0.927 | 6.12 | -2.20 | 7.12 | -9.74 | 0.102 | 391.4 | -0.02 |
| CHEMBL33334 | 0.920 | 6.28 | -2.37 | 7.08 | -9.74 | 0.109 | 539.3 | -3.68 |
| CHEMBL53367 | 0.909 | 6.64 | -3.16 | 7.05 | -8.54 | 0.124 | 383.2 | 2.35 |
| CHEMBL25741 | 0.926 | 6.98 | -3.68 | 6.98 | -8.30 | 0.133 | 362.4 | 1.79 |

![그림 15. 최종 후보 10개의 구조.](../experiment/figures/fig08_candidate_structures.png){width=16.6}

기존 승인약과의 Tanimoto 유사도는 0.091에서 0.151 범위로 모두 낮아, 10개 모두 Vemurafenib, Dabrafenib, Encorafenib과 구조가 뚜렷이 다르다. 활성 확률이 가장 높은 CHEMBL280720(0.974)과 CHEMBL33334는 나트륨염 형태의 친수성 구조로, 이 두 시드가 REINVENT 생성 전 탈염 처리가 필요했던 대상이다. CHEMBL33334는 분자량 539.3으로 Ro5의 500 기준을 넘지만 위반 1회는 허용 범위에 두었다.

![그림 16. 최종 후보의 개별 모델 판정 결과.](../experiment/figures/fig09_scatter_analysis.png){width=14}

## 7. 결론

BRAF V600E를 타겟으로 ChEMBL 37 화합물 49,999개에서 최종 후보 10개를 도출했다. 8종 모델의 출력을 단일 점수로 통합하지 않고 각 판정 기준을 개별 적용했으므로, 후보마다 어느 기준을 어떤 값으로 통과했는지 추적할 수 있다. 학습 데이터와 스크리닝 라이브러리를 분리했고, GPU 없이 CPU와 Docker 환경에서 도킹과 생성 모델까지 수행했다. 구조 생성에서는 성격이 다른 두 방법을 같은 기준으로 비교해, 무작위 돌연변이는 신규성 73%에 ADMET 통과율 36.8%, 사전학습 생성 모델은 신규성 1%에 통과율 82.9%로 탐색 범위와 약물 적합성이 상충 관계에 있음을 확인했다.

한계는 분명하다. 이 결과는 전부 예측값이며 실험 검증을 거치지 않았다. 활성 분류 모델은 inactive 데이터가 부족한 상태에서 학습했고, ADMET 상위 300개의 간독성 예측값은 평균 0.813으로 높다. 도킹 점수는 결합 자세의 타당성을 평가하는 지표이지 실제 결합 상수가 아니다. 생성 구조들은 탐색 공간을 넓혔을 뿐 후보로 검증되지 않았다. 예측은 실험 증명이 아니며, 다음 단계는 최종 후보 10개에 대한 결합 친화도 실측과 세포 수준 활성 평가다.
