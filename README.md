# BRAF V600E 타겟 흑색종 신약 후보 물질 가상 스크리닝

딥러닝 기말 프로젝트. ChEMBL에서 받은 화합물 라이브러리를 여러 모델로 좁혀
최종 후보 10개를 고르고, 생성 모델로 새 분자를 만들어 같은 조건에서 다시
평가한다. 후보물질의 약효 및 ADMET 관련 평가 결과는 계산 기반 예측값이며
실험으로 확인하지 않았다.

## 파이프라인

```
ChEMBL 37 drug-like 샘플링            49,999
  └ Lipinski Ro5 + PAINS              47,049
      └ ChemBERTa 활성 예측 상위        1,000
          └ ADMET 평가 상위              300
              └ 최종 후보                 10
```

ADMET 상위 300은 임계값 통과가 아니라 `0.5 × 활성확률 + 0.5 × admet_score`
순 상위 300개다. 최종 10개는 아래 기준을 모두 통과한 분자다.

| 기준 | 값 |
|---|---|
| Lipinski 위반 | ≤ 1 |
| ChemBERTa 활성 확률 | ≥ 0.8 |
| 예측 logS | ≥ -4 |
| 예측 pIC50 | ≥ 6.0 |
| GNINA CNNaffinity | > 5.0 |
| ADMET | HIA_Hou ≥ 0.5, AMES ≤ 0.5 |
| 기존 승인약과의 Tanimoto | < 0.7 |

Lipinski 위반은 전처리 단계(49,999 → 47,049)에서 걸렀고, 나머지 다섯 기준은
`select_final.py` 가 개별로 판정한다. 다섯 기준을 모두 통과한 분자는 **48개**이고,
여기에 승인약 Tanimoto < 0.7 을 적용한 뒤 **CNNaffinity 내림차순으로 정렬해 상위
10개**를 최종 후보로 삼았다. 후보물질 서로 간의 구조 다양성 기준은 적용하지 않았다.

기준별 통과 수는 ChemBERTa ≥ 0.8 이 300, pIC50 ≥ 6.0 이 266, logS ≥ -4 가 90,
CNNaffinity > 5.0 이 298, HIA·AMES 가 218, 다섯 개 모두 통과가 48이다.

## 쓴 모델

| 모델 | 역할 | 비고 |
|---|---|---|
| RDKit | 기술자 계산, Ro5/PAINS, 골격 분석 | |
| ChemBERTa (seyonec/ChemBERTa-zinc-base-v1) | CLS 임베딩 768차원 | 미세조정하지 않음 |
| PCA(50) + RandomForest | 활성 이진 분류 | ROC-AUC 0.913 |
| Morgan FP(2048) + GradientBoosting | pIC50 회귀 | Chemprop MPNN 대체 |
| MLP | 용해도 logS 회귀 | |
| ADMET-AI (Chemprop 앙상블) | 16개 ADMET 속성 | |
| GNINA | CNN 도킹 | Docker, PDB 3OG7 |
| SELFIES | 무작위 변이 생성 | |
| REINVENT 4.9.34 Mol2Mol | 시드 기반 생성 | CPU, prior는 Zenodo |
| DeepPurpose MPNN_CNN_DAVIS | — | **미채택**, 실측과 무상관 |

ChemBERTa는 임베딩만 꺼내 쓰고 분류는 RandomForest가 한다. pIC50 회귀는
그래프 신경망이 아니라 지문 기반 회귀다.

## 시도했다가 바꾼 것

1. **ChemBERTa 회귀** — pChEMBL 연속값 예측에서 5-fold CV R² = -18.2.
   평균 예측만도 못해 이진 분류로 바꿨다.
2. **ChEMBL 전체 290만 건** — GPU 없이 CPU만 쓸 수 있어 전체 임베딩 추출에
   수일이 걸릴 것으로 보여, drug-like로 거른 뒤 시드 42로 5만 개를 뽑았다.
3. **DeepPurpose MPNN_CNN_DAVIS** — 실측 pChEMBL과 Pearson r = -0.010
   (n=368). 예측이 pKd 15를 넘기도 했다. GNINA 도킹으로 대체했다.
4. **Chemprop MPNN** — CPU 학습 시간이 과도해 지문 기반 회귀로 대체했다.

## 생성 모델 비교

| 지표 | REINVENT | SELFIES |
|---|---|---|
| 평가 분자 수 | 998 | 778 |
| HIA·AMES 통과 | 827 (82.9%) | 286 (36.8%) |
| DILI 평균 | 0.956 | 0.494 |
| 시드와의 Tanimoto | 0.715 | 0.172 |
| SA score 평균 | 3.13 | 4.47 |

출발 시드 10개의 SA score 평균은 2.96이다 (비교 기준).

시드인 최종 후보 10개의 DILI 평균이 0.974다. REINVENT 생성물은 시드와
가까워 시드와 비슷하게 높은 간독성 위험 예측값을 보였고, SELFIES 생성물은
시드에서 멀어 그 값은 낮았지만 합성 난이도가 올라갔다.

REINVENT 생성물 상위 100개를 같은 조건으로 다시 도킹했다. 평균 CNNaffinity
7.227로 최종 후보 10개의 7.209와 통계적으로 유의한 차이는 관찰되지 않았다
(Mann-Whitney U, p = 0.783). 생성물 25개가 최종 후보 최고값 7.505를 넘었다.

## 알려진 한계

- 학습 데이터는 ChEMBL 타겟 CHEMBL5145(BRAF)의 IC50이며, 측정이 V600E
  변이체에서 나온 것인지 야생형인지 구분하지 않았다. 분류 모델이 배운 것은
  BRAF 저해 활성이지 V600E 선택성이 아니다. V600E인 것은 도킹 구조(3OG7)뿐이다.
- ChemBERTa 분류에 scaffold split을 쓰지 않아 유사 골격이 학습과 검증에
  함께 들어갔을 수 있다. 실제 일반화 성능은 ROC-AUC 0.913보다 낮을 수 있다.
- 3OG7은 결정화를 위해 표면 잔기 16곳이 치환된 구성이다(I544A, I551K,
  Q562R 등). 이 치환이 도킹 결과에 주는 영향은 평가하지 않았다.
- Bemis-Murcko 골격 선별(47,049 → 22,725)은 후속 단계에 반영하지 않았다.
  ChemBERTa는 47,049개 전체를 입력으로 받았다.
- 최종 후보 10개는 계산 기준을 모두 통과한 분자이지 검증된 후보가 아니다.

## 실행 순서

```
experiment/00_data_collection/fetch_braf_training.py
experiment/00_data_collection/fetch_screening_library.py
experiment/01_preprocessing/preprocess.py
experiment/02_model_training/chemberta_screen.py
experiment/02_model_training/solubility_predict.py
experiment/02_model_training/activity_regression.py
experiment/04_admet/admet_screen.py
experiment/03_docking/prepare_docking.py  →  run_gnina.sh (WSL + Docker)
experiment/05_final_candidates/select_final.py
experiment/05_final_candidates/structure_analysis.py
experiment/06_generation/generate_selfies.py  /  reinvent/run_mol2mol.py
experiment/06_generation/evaluate_generated.py  /  evaluate_reinvent.py
experiment/06_generation/prepare_reinvent_docking.py  →  run_gnina_reinvent.sh
experiment/06_generation/analyze_reinvent_docking.py
experiment/generate_metrics.py   (metrics.csv 61개 수치 갱신)
experiment/plot_funnel.py        (counts.csv)
```

REINVENT prior(195 MB)는 저장소에 넣지 않았다. Zenodo에서 받아
`experiment/06_generation/reinvent/priors/`에 둔다.
https://zenodo.org/records/20701824

## 보고서

`skill/screening-report/SKILL.md`가 보고서 작성 지침이다. 이 스킬을 실행하면
`report/report.md`가 만들어지고, `scripts/md_to_docx.py`가 `report/final.docx`로
바꾼다. 변환 스크립트는 세 가지를 거부한다.

| 거부 사유 | 이유 |
|---|---|
| 작성 지시문이 본문에 남음 | 보고서가 프롬프트처럼 읽힌다 |
| 자료 파일명이 본문에 노출 | 연구 보고서가 아니라 작업 메모가 된다 |
| 20쪽 초과 | 분량 상한 |

현재 보고서는 19쪽, 본문 11pt, 그림 19장이다.

## 참고문헌

보고서 마지막 절에 정리되어 있다. 주요 출처는 아래와 같다.

- Chithrananda et al. (2020) ChemBERTa. arXiv:2010.09885
- Huang et al. (2020) DeepPurpose. Bioinformatics 36(22-23), 5545-5547
- Krenn et al. (2020) SELFIES. Mach. Learn.: Sci. Technol. 1, 045024
- Loeffler et al. (2024) Reinvent 4. J. Cheminform. 16, 20
