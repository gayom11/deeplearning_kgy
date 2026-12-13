"""
Step 2-X: DeepPurpose(DeepDTA 계열) 결합 친화도 예측 시도 — 실패 기록

이 스크립트는 채택된 파이프라인의 일부가 아니다. 보고서 '시도와 실패' 1번 항목
"DeepDTA(DeepPurpose MPNN_CNN_DAVIS) 시도 → 실험값과 상관계수 r≈0.03"의
근거를 experiment/에 남기기 위해 재현한다. 결과가 나쁘다는 것이 이 기록의 내용이다.

왜 실패했는지에 대한 해석:
  DAVIS 사전학습 모델은 키나제 억제제-키나제 쌍의 Kd로 학습되었으나, 특정 타겟
  하나(BRAF)에 대한 화합물 순위를 매기는 용도로 그대로 쓰기에는 전이가 되지 않는다.
  타겟 서열이 고정되면 모델 출력의 분산이 주로 화합물 쪽에서만 나오는데,
  그 신호가 실측 pChEMBL과 거의 무관했다.

실행 환경 (시스템 Python과 분리한다):
  conda create --name deeppurpose python=3.11 -c conda-forge
  C:/Users/KKY/miniconda3/envs/deeppurpose/python.exe -m pip install DeepPurpose torch
  C:/Users/KKY/miniconda3/envs/deeppurpose/python.exe experiment/02_model_training/deeppurpose_dta_attempt.py

출력:
  deeppurpose_predictions.csv   화합물별 실측 pChEMBL과 DeepPurpose 예측값
  deeppurpose_failure.json      상관계수 등 요약
  ../figures/fig_deeppurpose_failure.png
"""
import json
import os
import sys
import urllib.request
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.dirname(HERE)
FIG_DIR = os.path.join(EXPERIMENT, "figures")
TRAIN_CSV = os.path.join(EXPERIMENT, "00_data_collection", "braf_training_data.csv")

PRED_CSV = os.path.join(HERE, "deeppurpose_predictions.csv")
SUMMARY = os.path.join(HERE, "deeppurpose_failure.json")

N_SAMPLE = 400          # CPU에서 MPNN_CNN 추론이 느려 층화 표본만 쓴다
RANDOM_STATE = 42
MODEL_NAME = "MPNN_CNN_DAVIS"


def braf_v600e_sequence():
    """UniProt P15056(야생형)을 받아 600번 잔기를 E로 치환한다."""
    url = "https://rest.uniprot.org/uniprotkb/P15056.fasta"
    with urllib.request.urlopen(url, timeout=60) as fh:
        lines = fh.read().decode().splitlines()
    seq = "".join(l.strip() for l in lines if not l.startswith(">"))
    assert len(seq) == 766, f"예상과 다른 길이: {len(seq)}"
    assert seq[599] == "V", f"600번 잔기가 V가 아님: {seq[599]}"
    return seq[:599] + "E" + seq[600:]


def stratified_sample(df, n, seed):
    """pChEMBL 구간별로 고르게 뽑아 상관계수가 표본 치우침 때문에 깨지지 않게 한다."""
    bins = pd.cut(df["pchembl_value"], bins=6, labels=False, duplicates="drop")
    per = max(1, n // bins.nunique())
    out = (df.assign(_b=bins)
             .groupby("_b", group_keys=False)
             .apply(lambda g: g.sample(min(len(g), per), random_state=seed)))
    return out.drop(columns="_b").reset_index(drop=True)


def main():
    print("=" * 62)
    print("DeepPurpose MPNN_CNN_DAVIS — BRAF 결합 친화도 예측 시도 (실패 기록)")
    print("=" * 62)

    if not os.path.exists(TRAIN_CSV):
        sys.exit(f"중단: {TRAIN_CSV} 가 없습니다. fetch_braf_training.py 를 먼저 실행하십시오.")

    df = pd.read_csv(TRAIN_CSV).dropna(subset=["canonical_smiles", "pchembl_value"])
    df = df.drop_duplicates("canonical_smiles")
    print(f"BRAF 실측 데이터 {len(df)}건")

    sample = stratified_sample(df, N_SAMPLE, RANDOM_STATE)
    print(f"층화 표본 {len(sample)}건 (pChEMBL {sample.pchembl_value.min():.2f}~"
          f"{sample.pchembl_value.max():.2f})")

    seq = braf_v600e_sequence()
    print(f"타겟 서열 {len(seq)} aa, 600번 잔기 = {seq[599]} (V600E 치환 적용)")

    from DeepPurpose import DTI as models
    from DeepPurpose import utils

    print(f"\n사전학습 모델 로드: {MODEL_NAME}")
    net = models.model_pretrained(model=MODEL_NAME)
    drug_enc, target_enc = "MPNN", "CNN"

    smiles = sample["canonical_smiles"].tolist()
    y_true = sample["pchembl_value"].to_numpy(dtype=float)

    print("전처리 및 추론 (CPU, 수 분 소요)...")
    X = utils.data_process(
        X_drug=smiles,
        X_target=[seq] * len(smiles),
        y=y_true,
        drug_encoding=drug_enc,
        target_encoding=target_enc,
        split_method="no_split",
    )
    y_pred = np.asarray(net.predict(X), dtype=float)

    ok = np.isfinite(y_pred) & np.isfinite(y_true)
    y_true, y_pred = y_true[ok], y_pred[ok]
    smiles = [s for s, k in zip(smiles, ok) if k]

    pearson = float(np.corrcoef(y_true, y_pred)[0, 1])
    from scipy.stats import spearmanr
    spearman = float(spearmanr(y_true, y_pred).statistic)
    r2 = float(1 - np.sum((y_true - y_pred) ** 2) / np.sum((y_true - y_true.mean()) ** 2))

    print(f"\n--- 결과 ---")
    print(f"  n              : {len(y_true)}")
    print(f"  Pearson r      : {pearson:.3f}")
    print(f"  Spearman rho   : {spearman:.3f}")
    print(f"  R^2 (항등 기준): {r2:.2f}")
    print(f"  실측 범위      : {y_true.min():.2f} ~ {y_true.max():.2f}")
    print(f"  예측 범위      : {y_pred.min():.2f} ~ {y_pred.max():.2f}")

    pd.DataFrame({"canonical_smiles": smiles,
                  "pchembl_experimental": y_true,
                  "deeppurpose_predicted": y_pred}).to_csv(PRED_CSV, index=False)

    summary = {
        "model": MODEL_NAME, "n": int(len(y_true)),
        "pearson_r": round(pearson, 3), "spearman_rho": round(spearman, 3),
        "r2_identity": round(r2, 2),
        "experimental_range": [round(float(y_true.min()), 2), round(float(y_true.max()), 2)],
        "predicted_range": [round(float(y_pred.min()), 2), round(float(y_pred.max()), 2)],
        "verdict": "사용하지 않음. 실측과 상관이 사실상 없어 GNINA 도킹으로 대체했다.",
    }
    json.dump(summary, open(SUMMARY, "w", encoding="utf-8"), ensure_ascii=False, indent=1)

    make_figure(y_true, y_pred, pearson, spearman)
    print(f"\n저장: {PRED_CSV}\n      {SUMMARY}")


def make_figure(y_true, y_pred, pearson, spearman):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = "Malgun Gothic"
    plt.rcParams["axes.unicode_minus"] = False

    os.makedirs(FIG_DIR, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

    ax = axes[0]
    ax.scatter(y_true, y_pred, s=16, alpha=0.5, color="#B4553A", edgecolor="none")
    lo = min(y_true.min(), y_pred.min()) - 0.3
    hi = max(y_true.max(), y_pred.max()) + 0.3
    ax.plot([lo, hi], [lo, hi], "--", color="#888", linewidth=1, label="y = x")
    ax.set_xlabel("실측 pChEMBL")
    ax.set_ylabel("DeepPurpose 예측")
    ax.set_title(f"상관 없음  (Pearson r = {pearson:.3f}, Spearman = {spearman:.3f})",
                 fontsize=11)
    ax.legend(fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    ax.hist(y_true, bins=25, alpha=0.6, label="실측 pChEMBL", color="#2F6F8F", density=True)
    ax.hist(y_pred, bins=25, alpha=0.6, label="DeepPurpose 예측", color="#B4553A", density=True)
    ax.set_xlabel("값")
    ax.set_ylabel("밀도")
    ax.axvspan(15, max(y_pred.max(), 23), color="#B4553A", alpha=0.10)
    ax.set_title("예측 분포가 실측과 어긋나고 pKd 15 초과까지 나온다", fontsize=11)
    ax.legend(fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle("DeepPurpose MPNN_CNN_DAVIS 전이 실패 — 채택하지 않음",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig_deeppurpose_failure.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"      {out}")


if __name__ == "__main__":
    main()
