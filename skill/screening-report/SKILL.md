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

참고: EGFR(1M17)은 wild-type이지만, BRAF(3OG7)는 V600E mutant 구조를 사용한다. BRAF V600E 돌연변이 자체가 약물 타겟이므로 mutant 구조가 도킹에 적합하다.

기존 FDA 승인 BRAF 억제제:
| 약물 | 세대 | 작용기전 | 승인 |
|------|------|---------|------|
| Vemurafenib (Zelboraf) | 1세대 | BRAF V600E 선택적 억제 | 2011 |
| Dabrafenib (Tafinlar) | 1세대 | BRAF V600E/K 선택적 억제 | 2013 |
| Encorafenib (Braftovi) | 2세대 | BRAF V600E 선택적 억제 | 2018 |

## 읽어야 할 파일과 용도
| 파일 | 용도 |
|------|------|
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
| 1 | experiment/00_data_collection/fetch_braf_training.py | braf_training_data.csv |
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
| 14 | experiment/generate_audit.py | audit.csv |
| 15 | experiment/plot_funnel.py | counts.csv, fig10 |
| 16 | experiment/generate_metrics.py | metrics.csv |
| 17 | generate_report.py (SOLAR_API_KEY 필요) | report/final.docx |

## 모델 7종 (각 모델의 결과를 하나의 점수로 임의 통합하지 않는다)
| 모델 | 유형 | 입력 | 출력 | 판정 기준 |
|------|------|------|------|------------|
| RDKit | 규칙 기반 | SMILES | Ro5 위반 수, scaffold | 위반 ≤ 1 |
| ChemBERTa | Transformer | SMILES → 임베딩 | 활성 확률 (0~1) | ≥ 0.8 |
| Solubility MLP | 회귀 (MLP) | 6개 기술자 | 예측 logS | logS ≥ -4 |
| pIC50 회귀 | GradientBoosting + Morgan FP (Chemprop MPNN 대체) | SMILES → 2048bit FP | 예측 pIC50 | pIC50 ≥ 6.0 |
| GNINA | CNN 도킹 (Docker) | SMILES + PDB | CNN affinity, Vina | CNN > 5.0 |
| ADMET-AI | Chemprop 앱샘블 | SMILES | 16속성 확률 | HIA ≥ 0.5, AMES ≤ 0.5 |
| SELFIES | 문법 기반 생성 (학습 불요) | 최종 후보 10개 시드 | 신규 분자 | MW 200~520, Ro5 위반 ≤ 1, PAINS 제거 |
| REINVENT 4.9.34 | Mol2Mol Transformer 생성 (사전학습 prior, CPU) | 최종 후보 10개 시드 (탈염) | 신규 분자 + 시드 대비 Tanimoto + NLL | SELFIES와 동일 필터 |

ChemBERTa는 미세조정하지 않고 CLS 토큰 임베딩만 추출해 RandomForest에 넣는다. 따라서 활성 분류 단계는 딥러닝 표현과 전통적 기계학습 분류기의 혼합 구성이며, 보고서에 "ChemBERTa 분류 모델"이 아니라 "ChemBERTa 임베딩 + RandomForest"로 쓴다.

## 최종 선정 방식 (임의 통합 금지)
각 모델의 판정 기준을 개별적으로 적용하여, 모든 기준을 통과한 화합물만 최종 후보로 선정한다.
experiment/05_final_candidates/select_final.py 참조.

## 시도와 실패 (보고서에 반드시 포함)
1. DeepDTA(DeepPurpose MPNN_CNN_DAVIS) 시도 → 실험값과 상관계수 r≈0.03, 사실상 무효하여 GNINA로 대체.
2. ChemBERTa 회귀(pChEMBL 연속값 예측) 시도 → CV R²=-18.2, 이진 분류로 전환하여 ROC-AUC 달성.
3. ChEMBL 2,897,819개 전체 처리 시도 → CPU 환경에서 임베딩 추출 수일 소요 예상, drug-like 50,000개 샘플링으로 대응.
4. SELFIES 생성 분자 ADMET 재평가 → ADMET 점수가 시드 대비 전반적으로 낮음. 랜덤 돌연변이의 약물 적합성 한계 확인. experiment/05_final_candidates/generated_admet_evaluated.csv 참조.
5. REINVENT 설치 시 `install.py`가 `sys.executable -m pip`가 아니라 PATH의 `pip`를 호출(install.py 66행) → conda 환경이 아닌 시스템 Python에 설치되어 torch가 2.15.0에서 2.13.0으로 교체됨. 기존 파이프라인 동작은 재확인함.
6. REINVENT Mol2Mol이 염(salt) 형태 SMILES의 `.` 토큰을 지원하지 않아 중단 → RDKit `LargestFragmentChooser`로 시드 2개(CHEMBL280720, CHEMBL33334)를 탈염 후 해결.
7. `randomize_smiles = true` 경고 → 이 prior는 randomized SMILES로 학습되지 않아 false로 변경.

GPU 없이 REINVENT를 실행했다. README의 "if no GPU is installed in your computer the code will run on the CPU automatically"에 따라 CPU로 동작하며, 1,127개 생성에 6.2분이 걸렸다. "REINVENT는 GPU가 필요해 쓰지 못했다"고 쓰지 않는다.

## 보고서 구조 (최대 15쪽, 본문 11pt 고정, 한국어, 학술 문체)
제목: "딥러닝 기반 BRAF V600E 타겟 흑색종 신약 후보 물질 Virtual Screening"

1. 서론 (0.5쪽): 질병·타겟 근거 URL 표, 기존 BRAF 억제제 표.
2. 타겟 단백질 (0.5쪽): PDB 3OG7, V600E mutant vs wild-type 설명.
3. 파이프라인 (1쪽): counts.csv의 sequential 표와 parallel 표를 각각 작성. fig10 삽입.
4. 모델 선정 (1쪽): 모델 7종 표. CPU+Docker 제약. 실패 기록.
5. 실험 결과 (4쪽): 그림 중심, 각 절 5줄 이내. 그림마다 원본 상대경로 명시.
   5.1 전처리·골격 다양성(fig01, fig01b) / 5.2 ChemBERTa(fig02) / 5.3 스크리닝(fig03) /
   5.4 ADMET(fig04~06) / 5.5 용해도·pIC50(fig_solubility, fig_gnn_activity) /
   5.6 도킹(fig07) / 5.7 분자 생성 — SELFIES(fig11, fig12)와 REINVENT 비교(fig13)
6. 최종 후보 (1.5쪽): final_candidates.csv에서 직접 읽은 ID·예측값 표. 구조 그림(fig08, fig09).
   종합 점수·가중치를 쓰지 않았으므로 가중치를 언급하지 않는다.
7. 결론 (0.5쪽): 한계(실험 검증 부재). 예측은 실험 증명이 아님.

## 중단 조건
- experiment/ 하위 CSV가 없으면 중단
- counts.csv(type=sequential 마지막 행) · audit.csv(FINAL_CANDIDATE) · final_candidates.csv 행 수가 불일치하면 중단
- 숫자를 임의로 만들지 않는다. 본문 수치는 counts.csv / metrics.csv / final_candidates.csv에서만 인용한다

## 저장
report/final.docx (최대 15쪽, 본문 11pt). 저장 후 파일명·그림 수·counts.csv의 sequential 마지막 수를 다시 출력한다.
문체 수정 요청은 이 지침 수정 후 새 세션에서 재생성한다.
