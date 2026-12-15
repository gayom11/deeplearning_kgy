---
name: screening-report
description: BRAF V600E 타겟 피부 흑색종 virtual screening 보고서 작성. experiment의 실측 파일을 읽고 후보 흐름과 근거를 재현한다.
---
## 분량 원칙

**최대 20쪽이다.** 과제 공지의 상한이고 넘길 수 없다. 본문 글꼴은 11pt로 고정한다.
변환 스크립트는 20쪽을 넘으면 저장하지 않는다.

20쪽을 넘었을 때 지울 것은 **겹친 설명**이지 결과가 아니다. 같은 사실을 두 절에서
되풀이한 곳부터 합친다. 그림 크기는 변환기가 이미 줄이고 있으므로 건드리지 않는다.
결과 수치·근거·한계를 지워서 쪽수를 맞추지 않는다.

짧게 만드는 것 자체가 목표가 아니다. 중복이 없으면서 연구 결과를 충분히
전달하는 것이 목표다. 아래는 분량을 이유로 **삭제하지 않는다**.

- 실험 결과 수치와 그 해석
- 모델 선정 근거, 계산 자원 제약, 대체 모델을 고른 이유
- DeepPurpose 실패 분석 (모델 선정 근거의 핵심이다)
- 생성 모델 비교 — 화학 공간, 표준 지표, ADMET, 재도킹 네 가지 모두
- REINVENT의 높은 DILI 예측값
- 최종 후보 10개의 구조와 선정 근거
- 연구의 한계와 실험 검증 필요성

줄일 수 있는 것은 중복뿐이다. 같은 내용을 두 번 설명하지 않는다.

## 과학적 표현 규칙 (감점 사유였던 것들)

| 쓰지 말 것 | 쓸 것 | 이유 |
|---|---|---|
| `피부 흑색종 환자 약 50%에서 BRAF V600E 발견` | `피부 흑색종의 약 50%에서 BRAF 변이가 보고되며, 그중 대부분이 V600E다` | BRAF 전체 변이 빈도와 V600E 빈도는 다르다. 본문과 표 어디에서도 50%를 V600E 단독 빈도로 쓰지 않는다 |
| `ChemBERTa 학습` / `ChemBERTa 분류 모델` | `ChemBERTa 임베딩 기반 RandomForest 학습` | ChemBERTa는 동결해 임베딩만 뽑았고 미세조정하지 않았다 |
| `CNN > 5.0` | `CNNaffinity > 5.0` | CNN은 모델 종류, CNNaffinity가 지표명 |
| `Validity 100%` (성과처럼) | `유효성 검사와 중복 제거를 거친 뒤의 값이므로 1.000이 되는 것이 당연하다` | 전처리 이후 지표임을 밝히지 않으면 성과로 읽힌다 |
| `높은 ROC-AUC 0.913` | `무작위 5-fold 교차검증 ROC-AUC 0.913. 다만 scaffold split을 적용하지 않아 유사 골격이 학습·검증에 함께 들어갔을 수 있어 실제 일반화 성능은 이보다 낮을 수 있다` | 한계를 함께 적지 않으면 과대평가 |
| `Novelty 0.971` (절대적 신규성처럼) | `탐색 라이브러리 47,049개 + BRAF 학습셋 5,194개 + 출발 시드 10개를 기준 집합으로 했을 때의 신규성 0.971` | 참조 집합을 밝혀야 의미가 생긴다 |
| `원인은 ~이다` / `직접적 원인은` | `~이 영향을 미쳤을 가능성이 있다` | 실험으로 확인하지 않은 인과를 단정하지 않는다 |
| `시드의 간독성에서 자유로웠다` | `시드보다 낮은 간독성 위험 예측값을 보였다` | 값의 비교이지 인과가 아니다 |
| `모든 수치는 예측값이다` | `후보물질의 약효 및 ADMET 관련 평가 결과는 계산 기반 예측값이다` | 실측 pChEMBL과 화합물 개수는 예측이 아니다 |
| `Vina score 범위는 -11.82~-9.50` | `Vina score 범위는 -11.82~0.28, 평균 -8.49 (kcal/mol)` | 최댓값을 지어내지 않는다. 양수 1건은 결합에 불리한 포즈이며 이것도 밝힌다 |
| `수소결합을 형성한다` | `수소결합 공여체 N개, 수용체 N개로 상호작용 가능성이 있다` | 포즈별 상호작용을 분석하지 않았다 |

## 본문에 그대로 넣을 문장

아래 칸의 글은 **완성된 본문 문장**이다. 그대로 옮겨 적는다. 바꿔 쓰지 말고,
이 지침서의 다른 설명문을 대신 베껴 넣지 않는다.

**옛 문장을 지우고 그 자리에 넣는다. 둘 다 남기지 않는다.**
새 문장만 덧붙이고 옛 문장을 그대로 둔 일이 있었다. 같은 말을 두 번 하게 되고,
앞뒤가 어긋난다. 넣기 전에 셋째 칸의 문장을 먼저 찾아 지운다.

| 들어갈 자리 | 그대로 쓸 문장 | 먼저 지울 옛 문장 |
|---|---|---|
| 4절 첫 문단 | 본 연구에서는 GPU를 사용할 수 없는 CPU 기반 계산 환경을 고려하여 모델을 선정하였다. 각 모델의 예측 목적, 계산 비용 및 실행 환경을 종합적으로 고려하였으며, GNINA는 Docker 환경에서 실행하였다. | 모델 9종의 선정 이유를 서술하였고… / …모델별로 연결하였다 |
| 4절 회귀 모델 설명 | 두 회귀 모델은 제한된 CPU 계산 환경에서 실행할 수 있도록 선정하였다. Chemprop MPNN의 학습 및 실행 환경 구성에 필요한 계산 비용을 고려하여, pIC50 예측에는 Morgan fingerprint 기반 GradientBoosting 회귀 모델을 대안으로 사용하였다. 용해도 예측에는 CPU에서 실행 가능한 Solubility MLP를 사용하였다. | Chemprop MPNN은 … Docker 환경과 GPU가 필요했고 |
| 5.3절 축소 설명 | ChemBERTa 임베딩 기반 활성 예측 결과를 바탕으로 상위 1,000개 화합물을 선별하였다(그림 6). 이후 ADMET 평가와 combined_score를 이용하여 상위 300개로 축소하였다. | 활성 확률 상위 1,000개에서 ADMET 평가 상위 300개로 좁혀졌다 |
| 5.8절 DILI 비교표 아래 | REINVENT 생성물의 평균 DILI 예측값은 0.956으로, 시드 화합물의 0.974보다 소폭 낮았으나 여전히 높은 수준이었다. SELFIES 생성물의 평균 DILI 예측값인 0.494와 비교하면 상대적으로 높은 간독성 위험 예측값을 보였다. | …"더 높다"고 쓸 수 있고, 그때는 비교 대상을 밝힌다 |
| 5.8절 시드 유사성 해석 | 본 연구에서 REINVENT 생성물은 시드와 높은 구조적 유사성을 유지하였으며, 시드와 유사하게 높은 DILI 위험 예측값을 보였다. 이러한 결과는 시드의 구조적 특성이 생성물의 예측 물성 및 독성에 영향을 미쳤을 가능성을 시사한다. 두 생성 방식은 구조적 다양성, 합성 접근성 및 ADMET 예측에서 서로 다른 장단점을 나타냈다. | 시드와 가까울수록 … 두 방법은 서로 다른 대가를 치른다 |
| 6.1절 CHEMBL290036 수소결합 | HBD는 0개, HBA는 6개로 수소결합 수용체를 통한 단백질과의 상호작용 가능성이 있다. 다만 포즈별 상호작용 분석을 수행하지 않았으므로 실제 수소결합 형성 여부는 확인되지 않았다. | …가능성이 있다는 수준으로만 서술한다 |
| 6.1절 CHEMBL290036 유사도 | 기존 승인 BRAF 억제제 3종과의 Tanimoto 유사도는 0.094~0.122로 낮았으며, Bemis-Murcko 골격도 승인약 3종 중 어느 것과도 일치하지 않았다. | 승인약 3종과의 Tanimoto는 모두 0.12~0.13으로 |
| 6.1절 CHEMBL290422 구조 | Fraction Csp3가 0.00으로 sp3 혼성 탄소가 없는 구조이며, 높은 불포화 특성을 보인다. | fraction csp3 = 0.00으로 완전 방향족 평면 분자다 |
| 7절 여섯째 한계 | 이는 시드의 구조적 특성이 생성물의 ADMET 예측 결과에 영향을 미쳤을 가능성을 시사한다. 이번 비교는 시드 선정이 생성 분자의 구조적 다양성과 예측 특성에 영향을 미칠 수 있음을 시사한다. | 이것은 … 결과로 해석된다 / 시드가 곧 … 이번 비교의 핵심이다 |
| 7절 마지막 문단 | SELFIES 생성물은 시드와 낮은 구조적 유사성을 보였으며, REINVENT 생성물보다 낮은 DILI 위험 예측값을 나타냈으나 SA score는 상대적으로 높았다. 시드의 구조적 특성과 생성 방식이 생성물의 예측 특성에 영향을 미칠 가능성을 고려할 때, 연구 목적에 따라 구조적 다양성, 합성 접근성 및 ADMET 특성을 균형 있게 평가하는 생성 전략이 필요하다. | SELFIES는 시드에서 멀리 벗어나 간독성 위험은 낮췄으나 |

### 그림을 가리키는 문장

그림 번호만 나열하지 말고 각 그림이 무엇을 보이는지 쓴다.

| 자리 | 그대로 쓸 문장 |
|---|---|
| 5.4절 | 그림 7은 ADMET 평가 상위 20개 화합물의 속성을, 그림 8은 ChemBERTa 활성 예측 상위 1,000개 화합물의 ADMET 속성 분포를 나타낸다. |
| 6절 | 그림 17은 최종 후보물질의 분자 구조, 그림 18은 모델별 예측 결과 및 선정 기준별 통과 수, 그림 19는 상위 후보물질과 기존 승인약의 구조 비교를 나타낸다. |

지울 옛 문장: "ADMET 상위 300개의 속성은 그림 7(히트맵)과 그림 8(분포)로
확인한다.", "그림 17은 구조, 그림 18·19는 구조 비교다."

## 같은 사실은 한 절에서만 쓴다

4절(모델 선정)과 5절(실험 결과)이 같은 사실을 각각 서술해 22쪽이 됐다.
상한은 20쪽이다. 아래 사실은 지정된 절에서만 쓰고, 다른 절에서는 되풀이하지
않는다. 다시 언급할 필요가 있으면 "4절에서 밝힌 대로"처럼 한 구절로 가리킨다.

| 사실 | 쓰는 절 |
|---|---|
| hERG를 단독 기준으로 쓰지 않았다는 설명 | 4절 (ADMET-AI 항목) |
| admet_score 구성과 상위 300 선정 방식 | 3절 (단계별 선정 기준 표) |
| scaffold split 미적용 한계 | 4절 (ChemBERTa 항목) |
| Validity가 1.000인 이유 | 5절 (생성 지표) |
| Novelty 기준 집합 구성 | 5절 (생성 지표) |
| Bemis-Murcko 22,725개와 후속 미반영 | 3절 (파이프라인) |
| 승인약과의 Tanimoto 값 | 6절 (구조 분석) |

실제로 겹쳤던 문장들이다. 한쪽을 지워도 잃는 정보가 없다.

| 중복된 내용 | 겹친 절 |
|---|---|
| scaffold split 한계 | 4절·5절 |
| REINVENT·SELFIES가 유효 SMILES만 내는 이유 | 5절 두 곳 |
| 47,049개에서 골격 대표 22,725개 | 3절·5절 |
| Novelty 기준 집합 | 5절 두 곳 |
| 변별력 있는 지표가 Novelty·Tanimoto·SA라는 말 | 5절 두 곳 |

표에 이미 넣은 수치를 본문에서 다시 읊지 않는다. 표가 있으면 본문에는
표에서 읽어낼 수 없는 해석만 쓴다.

## 단계별 선정 기준 (혼동이 잦은 부분)

보고서에서 단계마다 어떤 기준을 썼는지 정확히 구분한다. 실제 코드는 아래와 같다.

| 단계 | 방법 | 쓴 기준 |
|---|---|---|
| ChemBERTa 상위 1,000 | 활성 확률 순 정렬 | 임계값 없이 상위 1,000개 |
| ADMET 상위 300 | `combined_score` 순 정렬 | `0.5 × 활성확률 + 0.5 × admet_score` 상위 300개 |
| 전 기준 통과 48 | 개별 기준 모두 통과 | 아래 다섯 기준을 동시에 만족 |
| 최종 후보 10 | 48개를 CNNaffinity 내림차순 정렬 | 승인약 Tanimoto < 0.7 을 적용한 뒤 상위 10개 |

최종 후보 선정은 `select_final.py` 에 있는 그대로 아래 순서다.

| 순서 | 하는 일 | 기준 |
|---|---|---|
| 1 | 다섯 기준을 각각 판정 | ChemBERTa 활성확률 ≥ 0.8 / 예측 pIC50 ≥ 6.0 / 예측 logS ≥ -4 / CNNaffinity > 5.0 / HIA_Hou ≥ 0.5 이면서 AMES ≤ 0.5 |
| 2 | 다섯 기준을 모두 통과한 분자만 남김 | 48개 (그림 18의 `ALL Pass`) |
| 3 | 승인약 3종과의 최대 Tanimoto 로 거름 | < 0.7 |
| 4 | CNNaffinity 내림차순 정렬 후 앞에서 10개 | 최종 후보 10개 |

※ 기준별 통과 수는 그림 18에 있다. ChemBERTa ≥ 0.8 은 300, pIC50 ≥ 6.0 은 266,
logS ≥ -4 는 90, CNNaffinity > 5.0 은 298, HIA·AMES 는 218, 다섯 개 모두 통과는 48이다.

※ 후보물질 **서로 간의** 구조 다양성 기준은 적용하지 않았다. Tanimoto 필터는
기존 승인약과의 유사도에만 쓴다. 후보끼리 겹치지 않게 골랐다고 쓰지 않는다.

※ 4단계의 순위 기준은 CNNaffinity 하나뿐이다. combined_score 로 다시 정렬하지 않는다.

※ hERG를 단독 임계값으로 거른 단계는 없다. hERG는 admet_score를 이루는
16개 속성 중 하나로만 들어가며, 그림과 표에 값으로 표시된다.
hERG ≤ 0.5 같은 선별 기준이 있었던 것처럼 쓰지 않는다.

※ ADMET 상위 300은 임계값 통과가 아니라 **점수 순 상위 300개**다.
"ADMET 기준을 통과한 300개"라고 쓰면 사실과 다르다.

※ admet_score는 16개 속성을 좋은 방향으로 정규화해 평균한 값이다.
가중치를 따로 두지 않았다.

## 반드시 들어가야 하는 내용 (빠지면 감점)

| 항목 | 어디에 | 확인 |
|---|---|---|
| 모델별 선정 이유 + 계산 자원 제약 + 대체 모델을 고른 근거 | 4절 | CPU만 사용, Docker 필요, GPU 없음을 모델별로 연결해 쓴다 |
| DeepPurpose 실패 분석 | 4절 | 수치(r=-0.010, n=368)와 원인, 설치 장벽까지 |
| 최종 후보 구조 분석 | 6절 | 골격·작용기·HBD/HBA·승인약 유사도. 실제 구조 데이터 기반 |
| REINVENT vs SELFIES 균형 비교 | 5.8~5.10, 7절 | 어느 한쪽을 우월하다고 쓰지 않는다 |
| REINVENT의 높은 DILI | 5.8절, 7절 | 0.956을 반드시 싣는다 |
| 예측의 한계와 실험 검증 필요성 | 7절 | 모든 수치가 예측값이며 실험으로 확인하지 않았음을 명시 |
| 생성 모델 HIA·AMES 통과 수와 통과율 | 5.8절 | REINVENT 827/998(82.9%), SELFIES 286/778(36.8%) |
| ChemBERTa 회귀 실패와 분류 전환 | 4절 | CV R² = -18.2 → 이진 분류로 바꿔 ROC-AUC 0.913 |
| 5만 개 샘플링 근거 | 3절 또는 4절 | ChEMBL 전체 290만 건은 CPU로 임베딩 추출에 수일 걸려 drug-like 5만 개를 뽑았다 |
| 학습 데이터가 V600E와 야생형을 구분하지 않았다는 한계 | 7절 | 최종 후보를 V600E 선택적 억제제라고 부르지 않는다 |
| CNN affinity 범위 | 5.6절 | 4.68~7.96 pKd, 평균 6.67. 최댓값만 적으면 범위를 지어내게 된다 |
| ADMET 상위 300 AMES 평균 | 5.4절 | 0.317. DILI 평균과 나란히 둔다 |
| 생성 분자 신규성 비율 | 5.9절 | 시드 대비 Tanimoto < 0.4 인 분자가 73% |
| 참고문헌 | 마지막 절 | 아래 형식 |

※ 이 표의 항목은 분량을 이유로 줄이지 않는다.

## 참고문헌 (마지막 절, 필수)

본문 뒤에 `## 참고문헌` 절을 두고 아래를 정리한다. 번호를 매긴 목록으로 쓴다.

아래 서지사항을 그대로 쓴다. 저자·연도·학술지를 바꾸거나 지어내지 않는다.
확인하지 않은 항목을 새로 추가하지 않는다.

**데이터** (접근 URL과 조회일 2026-12-13을 적는다)

1. ChEMBL 37, BRAF 타겟 CHEMBL5145.
   https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL5145/
2. RCSB PDB 3OG7. https://www.rcsb.org/structure/3OG7
3. Open Targets Platform. https://platform.opentargets.org/

**이 과제에서 실제로 쓴 모델**

4. Chithrananda, S., Grand, G., & Ramsundar, B. (2020). ChemBERTa:
   Large-Scale Self-Supervised Pretraining for Molecular Property Prediction.
   arXiv:2010.09885. 체크포인트: seyonec/ChemBERTa-zinc-base-v1
   (ZINC 10만 SMILES로 사전학습한 RoBERTa).
   https://huggingface.co/seyonec/ChemBERTa-zinc-base-v1
5. Huang, K., Fu, T., Glass, L. M., Zitnik, M., Xiao, C., & Sun, J. (2020).
   DeepPurpose: a deep learning library for drug-target interaction prediction.
   Bioinformatics, 36(22-23), 5545-5547. 사용 모델: MPNN_CNN_DAVIS (미채택).
6. Krenn, M., Häse, F., Nigam, A., Friederich, P., & Aspuru-Guzik, A. (2020).
   Self-referencing embedded strings (SELFIES): A 100% robust molecular string
   representation. Machine Learning: Science and Technology, 1(4), 045024.
7. Loeffler, H. H., He, J., Tibo, A., Janet, J. P., Voronov, A., Mervin, L. H.,
   & Engkvist, O. (2024). Reinvent 4: Modern AI-driven generative molecule
   design. Journal of Cheminformatics, 16, 20. 버전 4.9.34, Mol2Mol 사용.
8. ADMET-AI. https://admet-ai.github.io/  (Chemprop 앙상블 기반)
9. Chemprop. https://github.com/chemprop/chemprop
10. GNINA. https://github.com/gnina/gnina
11. RDKit. https://www.rdkit.org/

**지표**

12. Bemis, G. W., & Murcko, M. A. (1996). The properties of known drugs. 1.
    Molecular frameworks. Journal of Medicinal Chemistry, 39(15), 2887-2893.
13. Ertl, P., & Schuffenhauer, A. (2009). Estimation of synthetic accessibility
    score of drug-like molecules based on molecular complexity and fragment
    contributions. Journal of Cheminformatics, 1, 8.
14. Lipinski, C. A., Lombardo, F., Dominy, B. W., & Feeney, P. J. (1997).
    Experimental and computational approaches to estimate solubility and
    permeability in drug discovery and development settings. Advanced Drug
    Delivery Reviews, 23(1-3), 3-25.

※ 지난 보고서는 ChemBERTa 출처로 Nature Methods 링크를 달았다. ChemBERTa
논문이 아니다. 위 4번을 쓴다.

※ ChemBERTa 사전학습 규모를 7,700만이라고 쓰지 않는다. 그 수치는 논문이 공개한
PubChem 집합의 크기이고, 이 과제가 쓴 zinc-base-v1 체크포인트는 ZINC 10만 개로
학습된 것이다.

## 네가 건드려도 되는 파일은 둘뿐이다

**`report/report.md`와 `report/final.docx`.** 그 밖의 파일은 읽기만 한다.

특히 `experiment/` 아래는 **한 글자도 고치지 않는다.** 실험 결과이고, 보고서
수치의 근거이며, 다시 만들려면 도킹부터 돌려야 한다. 네가 고치면 보고서와
원본이 어긋나고 그걸 알아챌 방법이 없다.

| 하지 않는 일 | 왜 |
|---|---|
| csv·json의 열 이름 바꾸기 | 읽어 들이는 스크립트가 전부 깨진다 |
| 데이터 값의 대소문자 바꾸기 | `CHEMBL290036`은 ChEMBL이 부여한 ID다. 표기법이 아니라 값이다 |
| 수치 반올림해 파일에 쓰기 | 원본이 사라진다. 반올림은 보고서 본문에서만 한다 |
| 실험 스크립트 수정·실행 | 결과가 바뀐다 |
| 저장소에 새 스크립트 만들기 | 교수가 스킬만 실행하면 그 단계가 없다 |

보고서 본문에 `ChEMBL 37`처럼 쓰고 싶으면 **본문에 그렇게 쓰면 된다.**
원본 파일의 `CHEMBL...` ID는 그대로 두고 인용한다. 둘은 다른 것이다.

※ 데이터가 잘못돼 보여도 고치지 말고, 보고서에 그 사실을 적거나 그냥 둔다.
데이터를 고치는 것은 네 일이 아니다.

## 지침 문장을 보고서에 옮기지 않는다 (가장 많이 나온 실수)

이 문서는 **너에게 주는 작업 지시**다. 보고서 본문이 아니다.
지시문을 그대로 옮겨 적으면 연구 보고서가 아니라 프롬프트를 읽는 것처럼 보인다.

실제로 보고서에 새어 나갔던 문장들이다. 이런 문장은 한 개도 쓰지 않는다.

| 새어 나간 문장 | 왜 안 되나 |
|---|---|
| `한계도 함께 쓴다:` | 지시의 꼬리표. 내용만 쓴다 |
| `parallel 행은 순차 funnel로 서술하지 않는다.` | 작성 규칙 |
| `"REINVENT는 GPU가 필요해 쓰지 못했다"고 쓰지 않는다.` | 작성 규칙 |
| `generative_metrics.json에서 읽는다.` | 자료 출처 지시 |
| `verdict와 tests를 근거로 쓴다.` | 자료 출처 지시 |
| `SMILES 열은 넣지 않고 구조는 fig08로 보인다.` | 표 구성 규칙 |
| `...을 쓴다 / 적는다 / 밝힌다 / 언급하지 않는다 / 빠뜨리지 않는다` | 모두 너에게 하는 말 |
| `보고서에 조회일을 함께 쓴다` | 지시. 조회일 값만 본문에 쓴다 |
| `"개선되었다"고 쓰지 않는다` | 금지 표현을 인용하며 부정하는 것도 지시문이다 |
| `selection_summary.json`, `counts.csv` 등 파일명 | 본문에 적지 않는다 (근거 URL 표·참고문헌 제외) |
| `...고만 쓰면 안 된다` / `...단정하지 않는다` | 지시. 내용만 쓰고 규칙은 적지 않는다 |

판별법: 그 문장을 지우면 독자가 아쉬운가? 아니면 네가 할 일이 사라지는가?
후자면 지시문이니 보고서에 넣지 않는다.

파일명도 본문에 적지 않는다. `counts.csv에서 읽은` 같은 표현 대신 수치를 바로 쓴다.
예외는 근거 URL 표와 부록처럼 출처를 밝히는 것이 목적인 곳이다.

올바른 예:
- 나쁨: `한계도 함께 쓴다: 3OG7은 표면 잔기 16곳이 치환되어 있다.`
- 좋음: `다만 3OG7은 결정화를 위해 표면 잔기 16곳이 치환된 구성이다.`

저장소 루트 기준으로 작업한다. 먼저 experiment/counts.csv, metrics.csv, audit.csv를 직접 읽고 단계별 수, 모델 성능 지표, 최종 후보 수 및 최종 후보 ID를 출력한다. counts.csv는 `type` 열로 단계를 구분한다. `sequential`은 앞 단계의 출력이 다음 단계의 입력이 되는 순차 축소 단계이고, `parallel`은 ADMET 상위 300개에 동시에 적용한 독립 판정 기준이며 모두 300 이하다.
`aux`는 수행했으나 후속 단계에 반영하지 않은 보조 분석이다. Bemis-Murcko 골격 선별이
여기 해당하며, 대상이 300개가 아니라 Lipinski 통과 47,049개다. **aux 행을 parallel 표에
섞지 않는다.** 섞으면 '300개 중 22,725개 통과'라는 불가능한 표가 된다. ※ parallel 행을 순차 funnel처럼 이어서 서술하면 수가 늘었다 줄었다 하는 것처럼 보인다. 두 표를 따로 둔다. audit.csv의 status=FINAL_CANDIDATE 수와 counts.csv의 `type=sequential` 마지막 행이 일치하는지 확인한다. 없거나 불일치하면 보고서를 생성하지 말고 파일명을 반환한다.

최종 보고서 요청이면 아래 순서로 experiment 안의 실제 파일만 근거로 작성한다. 파일이 없으면 해당 섹션에서 중단한다.

## 과학적 근거 (탐색 완료, URL 검증 완료)

탐색 경로: 질병·하위유형 › 단백질·역할 › 조절 방향 › 근거 URL › 구조 ID

| 항목 | 내용 | 근거 URL |
|------|------|----------|
| 질병 | 흑색종 (melanoma, MONDO_0005105) | https://platform.opentargets.org/disease/MONDO_0005105/associations |
| 하위유형 | 피부 흑색종 (cutaneous melanoma, MONDO_0005012). BRAF 변이가 환자의 약 50%에서 보고되며 그중 대부분이 V600E | https://platform.opentargets.org/disease/MONDO_0005012/associations |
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

여기에 더해 피부 흑색종은 (1) BRAF 변이가 환자의 약 50%에서 보고되고 그중 대부분이
V600E여서 대상 환자군이 크고, (2) FDA 승인 BRAF V600E 억제제가 3종 존재해 이 타겟이 소분자로 조절 가능함이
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

※ 아래 한계를 반드시 쓴다.
3OG7은 결정화를 위해 표면 잔기 16곳이 치환된 구성이며(I544A, I551K, Q562R 등),
그래서 PDB의 mutation 주석에는 V600E가 아니라 이들이 기록되어 있다. 제목에만
V600E가 명시된다.

※ 치환 위치가 활성 부위 밖이라는 사실까지만 쓴다. 이 과제에서 치환이 도킹
결과에 영향을 주는지 따로 확인하지 않았으므로 "활성 부위는 영향을 받지 않는다"고
단정하지 않는다. "영향을 평가하지 않았다"가 정확한 서술이다.

참고 1: BRAF V600E 돌연변이 자체가 약물 타겟이므로 야생형이 아닌 mutant 구조(3OG7)를 도킹에 사용한다.
※ 이 프로젝트의 타겟은 BRAF 하나뿐이다. 다른 단백질 이름을 본문에 등장시키지 않는다.
※ 특정 단백질을 "언급하지 않는다"고 본문에 적는 것도 안 된다. 그 문장이 바로 그 이름을 등장시킨다.

참고 2: 3OG7은 결정화를 위해 AKAP9-BRAF 융합 구성으로 해석된 구조여서 PDB의 UniProt 참조는 Q5IBP5이다. 도킹에 사용한 잔기 1175-1446 영역은 BRAF(P15056)의 키나제 도메인에 해당한다. 보고서 2절에 이 내용을 한 줄로 쓴다.

참고 3: Open Targets 점수와 RCSB 구조 목록은 2026-12-13에 재조회해 확인했다.
※ DB가 갱신되면 값이 바뀌므로 본문에 조회일 2026-12-13을 적는다. 이 ※ 줄은 본문이 아니다.
※ selection_summary.json 같은 파일명을 본문에 적지 않는다. 수치와 조회일만 쓴다.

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
| experiment/05_final_candidates/structure_analysis.json | 상위 3개 구조 분석 (6절) |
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
| 8 | experiment/02_model_training/activity_regression.py | activity_scored.csv, fig_activity_regression |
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
| pIC50 회귀 | GradientBoosting + Morgan FP (Chemprop MPNN 대신) | SMILES → 2048bit FP | 예측 pIC50 | pIC50 ≥ 6.0 |
| GNINA | CNN 도킹 (Docker) | SMILES + PDB | CNNaffinity, Vina score | CNNaffinity > 5.0 |
| DeepPurpose (MPNN_CNN_DAVIS) | 사전학습 DTA 모델 | SMILES + 단백질 서열 | 결합 친화도 | **미채택** — 실측과 무상관 |
| ADMET-AI | Chemprop 앙상블 | SMILES | 16속성 확률 | HIA ≥ 0.5, AMES ≤ 0.5 |
| SELFIES | 문법 기반 생성 (학습 불요) | 최종 후보 10개 시드 | 신규 분자 | MW 200~520, Ro5 위반 ≤ 1, PAINS 제거 |
| REINVENT 4.9.34 | Mol2Mol Transformer 생성 (사전학습 prior, CPU) | 최종 후보 10개 시드 (탈염) | 신규 분자 + 시드 대비 Tanimoto + NLL | SELFIES와 동일 필터 |

ChemBERTa는 미세조정하지 않고 CLS 토큰 임베딩만 추출해 RandomForest에 넣는다. 따라서 활성 분류 단계는 딥러닝 표현과 전통적 기계학습 분류기의 혼합 구성이며, 보고서에 "ChemBERTa 분류 모델"이 아니라 "ChemBERTa 임베딩 + RandomForest"로 쓴다.

## 생성 모델 비교표에 반드시 넣을 행

평균값만으로는 몇 개가 살아남는지 알 수 없다. 통과 수와 통과율을 같이 싣는다.
HIA_Hou >= 0.5 & AMES <= 0.5 기준이다.

| 지표 | REINVENT | SELFIES |
|---|---|---|
| 평가 분자 수 | 998 | 778 |
| HIA·AMES 통과 수 | 827 | 286 |
| HIA·AMES 기준 통과율 | 82.9% | 36.8% |

※ 이 비율은 HIA_Hou ≥ 0.5 와 AMES ≤ 0.5 **두 가지만** 동시에 만족한 비율이다.
표와 본문 어디에서도 "ADMET 통과율"이나 "독성 안전성 통과율"로 줄여 쓰지 않는다.
16개 ADMET 속성 전체를 통과한 비율이 아니다. 반드시 "HIA·AMES 기준 통과율"로 쓴다.

## 최종 선정 방식 (임의 통합 금지)
각 모델의 판정 기준을 개별적으로 적용하여, 모든 기준을 통과한 화합물만 최종 후보로 선정한다.
experiment/05_final_candidates/select_final.py 참조.

※ 학습 데이터는 ChEMBL에서 타겟 CHEMBL5145(BRAF)의 IC50만 받은 것이고, 측정이
V600E 변이체에서 나온 것인지 야생형에서 나온 것인지 구분하지 않았다. 활성 분류
모델은 "BRAF 저해 활성"을 배운 것이지 "V600E 선택성"을 배운 것이 아니다. 7절
한계에 이 사실을 쓰고, 최종 후보를 V600E 선택적 억제제라고 부르지 않는다.
도킹에 쓴 구조(3OG7)만 V600E다.

※ 최종 후보 10개는 계산 기준을 모두 통과한 분자이지 검증된 후보가 아니다.
"유망한 후보를 발굴했다"처럼 성과를 단정하는 표현 대신, 어떤 기준을 통과했는지를
쓴다.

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
2. ChemBERTa 회귀(pChEMBL 연속값 예측) 시도 → 5-fold CV R² = -18.2로 평균 예측만도
   못했다. 활성/비활성 이진 분류로 바꿔 ROC-AUC 0.913을 얻었다. 임베딩을 고정한 채
   얕은 분류기만 올렸으므로 연속값을 맞출 만큼의 정보가 남지 않았다고 본다.
   ※ 이 결과는 4절에 반드시 쓴다. 분량을 이유로 빼지 않는다.
3. ChEMBL 2,897,819개 전체 처리 시도 → GPU 없이 CPU만 쓸 수 있어 전체 임베딩 추출에
   수일이 걸릴 것으로 보였다. drug-like 조건으로 거른 뒤 난수 시드 42로 50,000개를
   뽑아 썼다(실제 확보 49,999개). BRAF 학습 데이터에 든 분자는 제외했다.
   ※ 이 근거는 3절 또는 4절에 반드시 쓴다. 표본 크기를 근거 없이 정한 것처럼 보이면 안 된다.
4. SELFIES 생성 분자 ADMET 재평가 → ADMET 점수가 시드 대비 전반적으로 낮음. 랜덤 돌연변이의 약물 적합성 한계 확인. experiment/05_final_candidates/generated_admet_evaluated.csv 참조.
5. REINVENT 설치 시 `install.py`가 `sys.executable -m pip`가 아니라 PATH의 `pip`를 호출(install.py 66행) → conda 환경이 아닌 시스템 Python에 설치되어 torch가 2.15.0에서 2.13.0으로 교체됨. 기존 파이프라인 동작은 재확인함.
6. REINVENT Mol2Mol이 염(salt) 형태 SMILES의 `.` 토큰을 지원하지 않아 중단 → RDKit `LargestFragmentChooser`로 시드 2개(CHEMBL280720, CHEMBL33334)를 탈염 후 해결.
7. `randomize_smiles = true` 경고 → 이 prior는 randomized SMILES로 학습되지 않아 false로 변경.

REINVENT는 GPU 없이 CPU로 실행했고 1,127개 생성에 6.2분이 걸렸다. README에 "if no GPU is installed in your computer the code will run on the CPU automatically"라고 적혀 있다.
※ 따라서 GPU가 없어 REINVENT를 쓰지 못했다는 서술은 사실과 다르다. 그렇게 쓰지 않는다.

## 보고서 구조 (본문 11pt 고정, 한국어, 학술 문체. 분량은 위 분량 원칙을 따른다)
제목: "딥러닝 기반 BRAF V600E 타겟 흑색종 신약 후보 물질 Virtual Screening"

1. 서론 (0.5쪽): 질병·타겟 근거 URL 표, 하위유형으로 좁힌 이유, 기존 BRAF 억제제 표.
2. 타겟 단백질 (0.5쪽): 구조 선별 기준 표(111건 → 3OG7), 승인약 공결정 2건 비교, 표면 변이 한계.
3. 파이프라인 (1쪽): counts.csv의 sequential 표와 parallel 표를 각각 작성. fig10 삽입.
   aux 행(골격 선별)은 별도 문단으로 짧게 적는다. 다음 사실을 빠뜨리지 않는다.
   Lipinski 통과 47,049개를 대상으로 Bemis-Murcko 골격별 대표 22,725개를 뽑았으나,
   ChemBERTa는 골격 선별 결과가 아니라 47,049개 전체를 입력으로 받았고
   최종 선정 기준에도 골격 조건은 들어가지 않았다. 최종 후보 10개 중 골격 대표에
   포함된 것은 3개다. 구조 다양성은 Tanimoto < 0.7 기준이 대신 맡았다.
   ※ 이 분석을 파이프라인의 한 단계인 것처럼 쓰지 않는다.
4. 모델 선정 (1쪽): 모델 9종 표(REINVENT 포함, DeepPurpose는 미채택으로 표기). CPU+Docker 제약. 실패 기록. fig_deeppurpose_failure.png 삽입.
5. 실험 결과 (6쪽)
   ※ 그림마다 결과 해석을 함께 쓴다. 그림만 늘어놓지 않는다.
   5.9 생성 지표, 5.10 생성물 재도킹.
   ※ 각 소절은 '무엇을 했고, 수치가 얼마이며, 그래서 무엇을 뜻하는지' 세 가지를 담는다.
6. 최종 후보 (2쪽): final_candidates.csv에서 직접 읽은 ID·예측값을 **하나의 표**로 만든다.
   ※ 열이 많으면 ChEMBL ID와 소수점이 줄바꿈되어 읽을 수 없다. 아래 6열만 쓴다.
   `ChEMBL ID | CNNaffinity | 예측 pIC50 | 예측 logS | admet_score | MW`
   logP, Vina, 기존 약물 유사도는 표에서 빼고 필요하면 본문 한 줄로 언급한다.
   ※ 소수점은 세 자리까지만 쓴다. MW는 정수로 반올림한다.
   표 뒤에 상위 3개의 구조 분석을 둔다 (과제 필수 요구사항).
   ※ 자료: structure_analysis.json. fig16_structure_comparison.png을 삽입한다.
   다음을 포함한다. 골격(상위 3개는 서로 다른 Murcko 골격), 주요 작용기,
   수소결합 공여체·수용체 수, 승인약 3종과의 Tanimoto, 용해도 차이의 원인.
   ※ 승인약 Tanimoto는 structure_analysis.json 의 값을 그대로 쓴다. 범위를
   어림하지 않는다. CHEMBL290036은 0.094~0.122, CHEMBL290422는 0.102~0.131,
   CHEMBL280720은 0.094~0.146 이다.
   ※ 세 후보 모두 shares_scaffold_with_approved 가 비어 있다. 승인약과 Murcko
   골격을 공유하지 않는다는 서술은 이 값으로 뒷받침되므로 그대로 써도 된다.
   ※ CHEMBL290422는 fraction_csp3 가 0.00이지만 고리 4개 중 방향족은 2개다.
   "완전 방향족"이나 "평면 분자"라고 쓰지 않는다. 3D 구조를 분석하지 않았다.
   ※ CHEMBL280720은 조각이 2개인 이온성 염이다. 이 염 형태가 예측 logS -1.903이
   다른 둘(-3.97)보다 높게 나온 데 영향을 미쳤을 가능성이 있다고 쓴다.
   '직접적 원인'처럼 단정하지 말고, 염 형태라는 사실 자체는 반드시 밝힌다.
   ※ 수소결합 서술은 「본문에 그대로 넣을 문장」 절의 CHEMBL290036 칸을 쓴다.
   ※ 고리 이름은 structure_analysis.json의 ring_systems에 있는 것만 쓴다.
   SMILES를 보고 고리 이름을 추측하지 않는다. 실제로 "아제티딘-이미다졸",
   "테트라졸-페닐", "페닐-트리아졸"처럼 분자에 없는 고리명을 써낸 적이 있다.
   올바른 값은 각각 모르폴린·이미다졸, 피리미딘·퀴녹살린, 피라졸로[1,5-a]피리미딘이다.
   ring_systems가 비어 있으면 고리 이름을 적지 말고 고리 개수만 쓴다.
   ※ 작용기도 functional_groups에 있는 것만 쓴다. SMILES에서 눈으로 읽어 보태지 않는다.
   ※ 염 형태를 밝히지 않고 용해도가 우수하다고만 쓰면 오해를 부른다. 염이면 염이라고
   적고 그것이 예측 logS를 높인 원인임을 함께 쓴다. 이 ※ 줄 자체는 본문이 아니다.
   ※ ID당 항목을 줄줄이 나열하면 분량이 늘고 읽기 어렵다. 표 하나로 묶는다.
   ※ SMILES 열은 표에 넣지 않는다. 구조는 fig08이 보여 준다.
   ※ 종합 점수·가중치를 쓰지 않았으므로 가중치를 언급하지 않는다.
7. 결론 (1쪽): 한계와 실험 검증 필요성을 분명히 쓴다.
   ※ 후보물질의 약효 및 ADMET 관련 평가 결과는 계산 기반 예측값이다.
   결합 친화도, ADMET, 용해도, 활성 예측이 여기 해당한다. 반면 ChEMBL에서
   가져온 실측 pChEMBL 값과 화합물 개수는 예측이 아니므로, 모든 수치가
   예측값이라고 쓰지 않는다. 도킹 점수는 실제 결합을 증명하지 않고, ADMET 예측은
   동물·임상 시험을 대신하지 못한다. 다음 단계로 효소 활성 측정과 세포 수준
   검증이 필요하다는 점을 적는다.
   ※ "유망한 후보를 발굴했다"로 끝내지 않는다. 무엇을 확인하지 못했는지까지 쓴다.

   결론에 생성 전략의 득실을 한 문단으로 적는다. 결과를 나열만 하지 말고
   왜 그렇게 나왔는지까지 쓴다. 근거 수치는 아래와 같다.

   | 집단 | DILI 평균 | 시드와의 Tanimoto |
   |---|---|---|
   | 최종 후보 10 (생성 시드) | 0.974 | — |
   | ChemBERTa 상위 1,000 | 0.769 | — |
   | REINVENT 생성물 | 0.956 | 0.715 |
   | SELFIES 생성물 | 0.494 | 0.172 |
   | ADMET 평가 상위 300 | 0.813 | — |

   REINVENT는 장 흡수(HIA 0.930 대 0.761)와 변이원성(AMES 0.298 대 0.537)에서
   SELFIES보다 나은 예측값을 보였으나, 간독성(DILI 0.956 대 0.494)은 크게 높았다.
   유사도 기반 생성이 이러한 차이에 영향을 미쳤을 가능성이 있다. 시드인 최종 후보
   10개의 DILI 평균이 0.974였고, REINVENT 생성물은 시드와 Tanimoto 0.715로 가깝다.

   ※ REINVENT의 0.956은 시드 0.974보다 낮다. "시드보다 높다"고 쓰지 않는다.
   "시드와 비슷하게 높은 간독성 위험 예측값을 보였다"가 맞는 서술이다. 비교 대상이
   SELFIES(0.494)일 때만 "더 높다"고 쓸 수 있고, 그때는 비교 대상을 밝힌다.
   SELFIES 생성물은 Tanimoto 0.172로 시드에서 멀고 시드보다 낮은 간독성 위험
   예측값(0.494)을 보였으나, SA score는 2.96에서 4.47로 높아졌다.

   ※ 시드와 가까울수록 시드의 성질이 함께 나타나는 경향이 보인다. 이것이 이번
   비교의 핵심이며, 생성 모델을 쓸 때 시드 선정이 왜 중요한지를 보여 준다.
   ※ "REINVENT가 더 좋다" 또는 "SELFIES가 더 좋다"처럼 한쪽을 고르지 않는다.
   두 방법은 서로 다른 대가를 치른다.

### 작성 모델 표기 (과제 요구사항, 빠뜨리면 감점)
제목 바로 아래에 보고서를 작성한 모델명을 한 줄로 적는다.
형식: `사용 모델: <모델 표시명> (<모델 ID>)`
예: `사용 모델: Solar Pro 4 (solar-pro-4)`
**지금 이 보고서를 작성하고 있는 자기 자신의 모델명을 적는다.**
추측하거나 다른 모델 이름을 적지 않는다. 모델명을 확신할 수 없으면
보고서를 생성하지 말고 "작성 모델을 확인할 수 없음"이라고 보고한다.

### 삽입할 그림 (아래 표의 19장 전부. 하나도 빼지 않고, 목록에 없는 파일은 넣지 않는다)

아래 표에 적힌 19장이 최종 목록이다. fig05_admet_radar는 이미 빠져 있으므로
19장에서 다시 빼지 않는다. 삽입한 그림이 19장이 아니면 어느 것이 빠졌는지 찾아
넣는다. 한 칸에 파일이 두 개 적힌 줄은 두 장을 모두 넣는다는 뜻이다.

**캡션은 아래 표의 글을 그대로 쓴다.** 파일을 열어 보지 않고 절 제목에서 캡션을
지어내면 그림과 어긋난다. 실제로 산점도에 "구조 비교", 학습 결과 그림에 "상위
1,000개 분포"라고 붙인 적이 있다.

| 번호 | 절 | 파일 | 캡션 (그대로 쓴다) |
|---|---|---|---|
| 1 | 3 | fig10_pipeline_funnel.png | 파이프라인 순차 축소 funnel |
| 2 | 4 | fig_deeppurpose_failure.png | DeepPurpose 실패 분석 — 실측 pChEMBL 대비 예측값 |
| 3 | 5.1 | fig01_preprocessing.png | 스크리닝 라이브러리 전처리 결과 — 분자량, logP, HBD, HBA, TPSA 분포 |
| 4 | 5.1 | fig01b_scaffold_selection.png | Bemis-Murcko 골격별 대표 선별 결과 |
| 5 | 5.2 | fig02_chemberta_training.png | ChemBERTa 임베딩 기반 RandomForest 활성 분류 모델의 성능 평가 — t-SNE, 5-fold 교차검증 ROC-AUC, 분류 확률 분포, 실측 활성 대비 예측 |
| 6 | 5.3 | fig03_screening_results.png | Virtual Screening 결과 — 라이브러리 47,049개의 활성 예측 확률 분포, 상위 1,000개의 물성, 기존 BRAF 억제제와의 구조 유사도 |
| 7 | 5.4 | fig04_admet_heatmap.png | ADMET 평가 상위 20개 화합물의 속성별 히트맵 (combined_score 상위 300개 중 앞에서 20개) |
| 8 | 5.4 | fig06_admet_distributions.png | ChemBERTa 활성 예측 상위 1,000개의 ADMET 속성 분포 — HIA, 경구 생체이용률, Caco-2 투과도, hERG, AMES, DILI |
| 9 | 5.5 | fig_solubility.png | 예측 용해도(logS) 분포 — logS ≥ -4 기준 통과 |
| 10 | 5.5 | fig_activity_regression.png | pIC50 회귀 예측 분포 — pIC50 ≥ 6.0 기준 통과 |
| 11 | 5.6 | fig07_docking_results.png | GNINA 도킹 결과 — CNNaffinity 및 Vina score 분포 |
| 12 | 5.7 | fig11_generated_molecules.png | SELFIES 생성 분자의 화학 공간과 시드 대비 구조 유사도 — MW·logP 분포, Tanimoto 분포, 신규성 범주 |
| 13 | 5.7 | fig12_novel_generated.png | SELFIES 대표 생성 분자의 2D 구조, 시드 대비 유사도 및 분자량 |
| 14 | 5.8 | fig13_reinvent_vs_selfies.png | REINVENT와 SELFIES 생성 분자 비교 |
| 15 | 5.9 | fig14_generative_metrics.png | 생성 모델 표준 지표 비교 |
| 16 | 5.10 | fig15_reinvent_docking.png | REINVENT 생성물 재도킹 결과 비교 |
| 17 | 6 | fig08_candidate_structures.png | 최종 후보 10개의 분자 구조 |
| 18 | 6 | fig09_scatter_analysis.png | 최종 후보물질의 모델별 예측 결과 및 선정 기준별 통과 수 |
| 19 | 6 | fig16_structure_comparison.png | 상위 3개 후보물질과 기존 FDA 승인 BRAF 억제제의 분자 구조 비교 |

width는 전부 13으로 쓴다. 변환기가 너비 14cm·높이 8cm 안으로 줄인다.

※ 6절 본문에서 그림 17·18·19를 가리킬 때는 위 캡션대로 구분한다. 셋을 뭉뚱그려
"구조 비교"라고 쓰면 그림 18(산점도와 막대그래프)과 맞지 않는다.

figures 폴더의 19장이 보고서에 쓰는 전부다. 폴더에 있는 파일 수를 세어
삽입 수로 보고하지 말고, 위 표에 배정된 그림만 넣는다. fig05_admet_radar.png는 보고서에 넣지 않는다. fig04 히트맵과 같은 ADMET 데이터를
다른 방식으로 보일 뿐이라 중복이다. 파일은 지우지 않고 experiment/figures/에 남겨 둔다.

5.7은 SELFIES, 5.8은 REINVENT와 두 방법 비교로 나눈다. 비교는 metrics.csv의
gen_cmp_* 와 gen_admet_pass_* 값을 표로 만든다.

5.9는 생성 모델 표준 지표다.
※ 자료: generative_metrics.json의 Validity, Uniqueness, Novelty, Tanimoto, SA score.
두 방법을 한 표로 비교한다.
Validity와 Uniqueness가 양쪽 모두 1.000인 것은 성과가 아니라 당연한 결과다.
REINVENT는 유효한 SMILES만 출력하고, SELFIES는 디코딩이 유효성을 보장하며,
두 경로 모두 중복 제거를 이미 거쳤다. 이 점을 밝히고, 변별력이 있는 지표는
Novelty, Tanimoto, SA score 세 가지임을 쓴다.

5.10은 연구 질문 "ChEMBL에서 찾은 물질보다 REINVENT 생성 물질의 예측 성능이
개선되었는가?"에 답하는 절이다.
※ 자료: reinvent_docking_comparison.json의 verdict와 tests.
※ p가 0.05를 넘을 때 "개선되었다"라는 표현을 본문에 넣지 않는다.
※ 금지 표현을 본문에서 인용하며 부정하는 문장도 쓰지 않는다.
   나쁜 예: `"개선되었다"고 쓰지 않는다.` ← 이것 자체가 지시문이다.
   좋은 예: `유의한 차이는 관찰되지 않았다.`
※ p > 0.05를 "두 집단이 동등하다"로 바꿔 쓰지 않는다. 유의한 차이를 확인하지
못했다는 뜻일 뿐이고, 동등성은 별도의 동등성 검정으로만 주장할 수 있다.
최종 후보는 n=10이라 검정력이 낮다는 점도 함께 적는다.
권장 표현: "두 집단의 CNN affinity에서 통계적으로 유의한 차이는 관찰되지 않았으나,
일부 REINVENT 생성물은 기존 최종 후보물질의 최고 예측값을 상회하였다."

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

## 저장 (반드시 아래 네 단계를 순서대로 실행한다)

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
| 그림 | `![그림 N. 캡션](../experiment/figures/fig01_preprocessing.png){width=13}` |

- 그림 경로는 `report/report.md` 기준 상대경로이므로 반드시 `../experiment/figures/` 로 시작한다.
- `width`는 cm이다. 13을 쓴다. 변환기가 너비 14cm와 높이 8cm를 넘지 않게
  알아서 줄이므로 더 큰 값을 적어도 그대로 들어가지 않는다.
- 쪽을 나누는 표기는 없다. 절 제목 앞에 여백이 이미 들어간다. 쪽을 나누면
  앞 쪽의 남은 자리가 통째로 버려져 20쪽 안에 담기지 못한다.
- 그림은 보고서 구조 절에 배정된 것만 넣는다. figures 폴더의 전체 파일 수를 삽입 수로 보고하지 않는다.

**1.5단계.** 변환하기 전에 report.md를 다시 읽고 지시문을 지운다.

아래로 끝나는 문장을 모두 찾아 하나씩 판단한다. 작성 규칙이면 **지운다**.
연구 내용이면 남긴다.

`~쓰지 않는다` `~않는다` `~쓴다` `~적는다` `~삽입한다` `~반올림한다`
`~서술한다` `~밝힌다` `~제시한다` `~정리한다` `~함께 적는다`

지워야 하는 실제 사례다. 모두 보고서에 실렸던 문장이다.

- `이 분석을 파이프라인의 한 단계인 것처럼 서술하지 않는다.`
- `그림만 나열하지 않고, 각 그림이 무엇을 뜻하는지 함께 적는다.`
- `수치는 소수점 세 자리까지, MW는 정수로 반올림한다.`
- `그림 19에 구조 비교를 삽입한다.`
- `자료: structure_analysis.json.`

판단 기준은 하나다. **독자에게 알려 주는 사실인가, 너에게 시키는 일인가.**
후자면 지운다. 지워도 연구 내용은 줄지 않는다.

같은 설명이 그림 앞뒤로 두 번 나오면 한 번만 남긴다.
실제로 `그림 1은 순차 축소의 funnel을 보여 준다`가 두 번 나온 적이 있다.

**2단계.** 변환한다. 이 명령을 실제로 실행한다.

변환 스크립트는 다섯 가지를 거부한다. 거부당하면 docx가 만들어지지 않으므로
"저장 완료"라고 보고할 수 없다.

| 거부 사유 | 고치는 법 |
|---|---|
| experiment/ 아래 데이터가 바뀜 | `git checkout -- experiment/` 로 되돌린다. 데이터는 고치지 않는다 |
| 작성 지시문이 본문에 남음 | 그 문장을 지운다 |
| 자료 파일명이 본문에 노출 | 수치만 남기고 파일명을 뺀다 |
| 같은 말을 두 번 씀 (30자 이상 겹침) | 한 곳만 남기거나, 뒤쪽은 앞 절을 가리키고 새 내용만 쓴다. **사실을 지우라는 뜻이 아니다** |
| 20쪽 초과 | 겹친 절을 합친다. 결과·근거·한계는 지우지 않는다 |

중복 검사는 본문 문장만 본다. 표·그림 캡션·제목·URL·참고문헌은 보지 않는다.
한 문단 안에서 같은 문장을 두 번 쓴 적도 있으니, 문단을 다 쓴 뒤 한 번 읽어 본다.

변환 스크립트는 본문에 지시문이 남아 있으면 **변환을 거부하고 줄 번호를 알려 준다.**
거부당하면 그 줄을 지우고 다시 실행한다. `--skip-lint`로 넘기지 않는다.
거부된 상태에서는 final.docx가 만들어지지 않으므로 "저장 완료"라고 보고할 수 없다.
명령을 실행하지 않고 파일 크기만 조회해서 보고하지 않는다.

```
python skill/screening-report/scripts/md_to_docx.py report/report.md report/final.docx
```

### 본문에서 그림을 가리킬 때
그림은 배정표 순서대로 `그림 1`부터 번호를 붙이고, 본문에서는 번호로만 가리킨다.
캡션도 `![그림 7. ADMET 속성 히트맵](...)` 형식으로 번호를 넣는다.
본문에 `fig04_admet_heatmap.png` 같은 파일명을 쓰지 않는다.

※ 처음 쓸 때부터 번호로 쓴다. 파일명으로 써 놓고 나중에 치환하는 스크립트를
만들지 않는다. 그런 스크립트는 저장소에 남고, 지침만 읽는 사람은 그 단계를
모르므로 재현되지 않는다. 보고서 생성에 필요한 변환은 md_to_docx.py 하나뿐이다.

### 표 만들 때
- 한 표의 열은 6개를 넘기지 않는다. 넘으면 셀 안에서 줄바꿈이 일어나 읽기 어렵다.
- 숫자는 소수점 세 자리까지. 의미 없는 자리수를 늘리지 않는다.
- 머리글은 짧게 쓴다. `기존 약물 최대 유사도` 대신 `약물 유사도`.

### SMILES 표기 주의
SMILES에는 `[nH]`, `[Na+]`, `[C@@H]`, `[O-]` 처럼 대괄호가 들어간다. 대괄호를 빠뜨리면 다른 화합물이 된다.
final_candidates.csv의 문자열을 **한 글자도 바꾸지 말고** 그대로 옮긴다. 표 안에 넣을 때는 `` `SMILES` `` 처럼 백틱으로 감싼다.

## 완료 점검 (추정하지 말고 세어서 보고한다)

그림 수가 19장이 아니면 통과가 아니다. 실제로 fig01b_scaffold_selection.png를
빠뜨린 채 "18장이 정상"이라고 보고한 적이 있다. 수가 모자라면 배정표와
보고서를 한 줄씩 대조해 빠진 파일을 찾아 넣고 다시 변환한다.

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
