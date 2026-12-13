"""
Step 6-2: 생성 모델 표준 지표 — Validity / Uniqueness / Novelty / Tanimoto / SA score

REINVENT Mol2Mol와 SELFIES 무작위 변이를 같은 기준으로 비교한다.
두 방법은 출발점(최종 후보 10개)과 후속 필터가 같으므로 직접 비교가 성립한다.

지표 정의 (이 보고서에서 쓰는 뜻을 고정한다):
  Validity    RDKit이 파싱하는 SMILES 비율. 생성 원본 전체를 분모로 쓴다.
  Uniqueness  유효 분자 중 서로 다른 정규 SMILES 비율.
  Novelty     유효·중복제거 분자 중, 탐색 라이브러리(50,000)와 BRAF 학습셋(5,194),
              그리고 출발 시드에 없던 구조의 비율. 세 집합 모두와 대조한다.
  Tanimoto    Morgan(r=2, 2048bit) 기준 시드와의 유사도.
  SA score    RDKit Contrib sascorer. 1(쉬움)~10(어려움).

출력:
  generative_metrics.csv          방법별 지표 한 줄씩
  generative_metrics.json         보고서 인용용
  ../figures/fig14_generative_metrics.png
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, RDConfig
from rdkit.DataStructs import BulkTanimotoSimilarity

RDLogger.DisableLog("rdApp.*")
sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
import sascorer  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.dirname(HERE)
FIG_DIR = os.path.join(EXPERIMENT, "figures")

REINVENT_RAW = os.path.join(HERE, "reinvent", "generated_reinvent.csv")
SEEDS = os.path.join(HERE, "reinvent", "seeds.smi")
SELFIES_RAW = os.path.join(EXPERIMENT, "05_final_candidates", "generated_molecules.csv")
LIBRARY = os.path.join(EXPERIMENT, "00_data_collection", "screening_library.csv")
TRAINING = os.path.join(EXPERIMENT, "00_data_collection", "braf_training_data.csv")

OUT_CSV = os.path.join(HERE, "generative_metrics.csv")
OUT_JSON = os.path.join(HERE, "generative_metrics.json")


def canonical(smi):
    """정규 SMILES. 파싱 실패면 None."""
    if not isinstance(smi, str) or not smi.strip():
        return None
    m = Chem.MolFromSmiles(smi)
    return Chem.MolToSmiles(m) if m is not None else None


def fingerprint(mol):
    return AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)


def smiles_column(df, *candidates):
    for c in candidates:
        if c in df.columns:
            return c
    raise KeyError(f"SMILES 열을 찾지 못했습니다. 보유 열: {list(df.columns)[:8]}")


def reference_sets():
    """Novelty 판정용 기준 집합 세 가지를 정규 SMILES로 만든다."""
    lib = pd.read_csv(LIBRARY)
    tr = pd.read_csv(TRAINING)
    lib_col = smiles_column(lib, "canonical_smiles", "smiles", "SMILES")
    tr_col = smiles_column(tr, "canonical_smiles", "smiles", "SMILES")

    print("  기준 집합 정규화 중 (5만여 건이라 시간이 걸립니다)...")
    library = {c for c in (canonical(s) for s in lib[lib_col]) if c}
    training = {c for c in (canonical(s) for s in tr[tr_col]) if c}
    seeds = {c for c in (canonical(l.split()[0]) for l in open(SEEDS) if l.strip()) if c}
    print(f"  라이브러리 {len(library):,} · 학습셋 {len(training):,} · 시드 {len(seeds)}")
    return library, training, seeds


def evaluate(name, raw_smiles, seed_tanimoto, refs):
    """한 생성 방법에 대한 지표 일습."""
    library, training, seeds = refs
    total = len(raw_smiles)

    canon = [canonical(s) for s in raw_smiles]
    valid = [c for c in canon if c]
    validity = len(valid) / total if total else 0.0

    unique = sorted(set(valid))
    uniqueness = len(unique) / len(valid) if valid else 0.0

    known = library | training | seeds
    novel = [c for c in unique if c not in known]
    novelty = len(novel) / len(unique) if unique else 0.0

    mols = [Chem.MolFromSmiles(c) for c in unique]
    sa = np.array([sascorer.calculateScore(m) for m in mols if m is not None])

    # 시드와의 Tanimoto. REINVENT는 자체 열이 있고, SELFIES는 직접 계산한다.
    if seed_tanimoto is not None:
        tan = np.asarray(pd.Series(seed_tanimoto).dropna(), dtype=float)
    else:
        seed_fps = [fingerprint(Chem.MolFromSmiles(s)) for s in seeds]
        tan = np.array([max(BulkTanimotoSimilarity(fingerprint(m), seed_fps))
                        for m in mols if m is not None])

    row = {
        "method": name,
        "generated_raw": total,
        "validity": round(validity, 4),
        "valid_n": len(valid),
        "uniqueness": round(uniqueness, 4),
        "unique_n": len(unique),
        "novelty": round(novelty, 4),
        "novel_n": len(novel),
        "tanimoto_mean": round(float(tan.mean()), 3) if tan.size else None,
        "tanimoto_median": round(float(np.median(tan)), 3) if tan.size else None,
        "sa_mean": round(float(sa.mean()), 3) if sa.size else None,
        "sa_median": round(float(np.median(sa)), 3) if sa.size else None,
        "sa_le_4_5_frac": round(float((sa <= 4.5).mean()), 4) if sa.size else None,
    }
    return row, {"tanimoto": tan, "sa": sa}


def seed_reference(refs):
    """출발 시드 자체의 SA score. 생성물이 더 어려워졌는지 보려면 기준이 필요하다."""
    _, _, seeds = refs
    mols = [Chem.MolFromSmiles(s) for s in seeds]
    sa = np.array([sascorer.calculateScore(m) for m in mols if m is not None])
    return sa


def main():
    print("=" * 62)
    print("생성 모델 표준 지표 — REINVENT Mol2Mol vs SELFIES 무작위 변이")
    print("=" * 62)

    for p in (REINVENT_RAW, SELFIES_RAW, LIBRARY, TRAINING, SEEDS):
        if not os.path.exists(p):
            sys.exit(f"중단: 필요한 파일이 없습니다 — {p}")

    refs = reference_sets()

    rv = pd.read_csv(REINVENT_RAW)
    sf = pd.read_csv(SELFIES_RAW)
    sf_col = smiles_column(sf, "smiles", "SMILES", "canonical_smiles")

    print("\nREINVENT Mol2Mol 평가 중...")
    rv_row, rv_dist = evaluate("REINVENT Mol2Mol", rv["SMILES"].tolist(),
                               rv["Tanimoto"], refs)
    print("SELFIES 무작위 변이 평가 중...")
    sf_row, sf_dist = evaluate("SELFIES 무작위 변이", sf[sf_col].tolist(), None, refs)

    seed_sa = seed_reference(refs)
    print(f"\n출발 시드 10개의 SA score 평균: {seed_sa.mean():.2f}")

    table = pd.DataFrame([rv_row, sf_row])
    table.to_csv(OUT_CSV, index=False)

    summary = {
        "methods": [rv_row, sf_row],
        "seed_sa_mean": round(float(seed_sa.mean()), 3),
        "note": ("Novelty 기준 집합 = 탐색 라이브러리 + BRAF 학습셋 + 출발 시드. "
                 "Tanimoto는 Morgan r=2, 2048bit."),
    }
    json.dump(summary, open(OUT_JSON, "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)

    print("\n" + "-" * 62)
    cols = ["method", "generated_raw", "validity", "uniqueness", "novelty",
            "tanimoto_mean", "sa_mean"]
    print(table[cols].to_string(index=False))
    print("-" * 62)

    make_figure(rv_row, sf_row, rv_dist, sf_dist, seed_sa)
    print(f"\n저장: {OUT_CSV}\n      {OUT_JSON}")


def make_figure(rv_row, sf_row, rv_dist, sf_dist, seed_sa):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = "Malgun Gothic"
    plt.rcParams["axes.unicode_minus"] = False

    os.makedirs(FIG_DIR, exist_ok=True)
    RV, SF = "#2F6F8F", "#B4553A"
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3))

    # (1) 비율 지표 세 가지
    ax = axes[0]
    labels = ["Validity", "Uniqueness", "Novelty"]
    rv_v = [rv_row["validity"], rv_row["uniqueness"], rv_row["novelty"]]
    sf_v = [sf_row["validity"], sf_row["uniqueness"], sf_row["novelty"]]
    x = np.arange(3)
    ax.bar(x - 0.2, rv_v, 0.4, label="REINVENT", color=RV)
    ax.bar(x + 0.2, sf_v, 0.4, label="SELFIES", color=SF)
    for xi, (a, b) in enumerate(zip(rv_v, sf_v)):
        ax.text(xi - 0.2, a + 0.02, f"{a:.2f}", ha="center", fontsize=10)
        ax.text(xi + 0.2, b + 0.02, f"{b:.2f}", ha="center", fontsize=10)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylim(0, 1.15); ax.set_ylabel("비율")
    ax.set_title("유효성·고유성·신규성", fontsize=11)
    ax.legend(fontsize=10); ax.spines[["top", "right"]].set_visible(False)

    # (2) 시드와의 Tanimoto 분포
    ax = axes[1]
    ax.hist(rv_dist["tanimoto"], bins=30, alpha=0.6, density=True,
            label=f"REINVENT (중앙값 {rv_row['tanimoto_median']})", color=RV)
    ax.hist(sf_dist["tanimoto"], bins=30, alpha=0.6, density=True,
            label=f"SELFIES (중앙값 {sf_row['tanimoto_median']})", color=SF)
    ax.set_xlabel("시드와의 Tanimoto 유사도"); ax.set_ylabel("밀도")
    ax.set_title("출발 구조에서 얼마나 멀어졌나", fontsize=11)
    ax.legend(fontsize=10); ax.spines[["top", "right"]].set_visible(False)

    # (3) 합성 접근성
    ax = axes[2]
    ax.hist(rv_dist["sa"], bins=30, alpha=0.6, density=True,
            label=f"REINVENT (평균 {rv_row['sa_mean']})", color=RV)
    ax.hist(sf_dist["sa"], bins=30, alpha=0.6, density=True,
            label=f"SELFIES (평균 {sf_row['sa_mean']})", color=SF)
    ax.axvline(seed_sa.mean(), color="#444", linestyle="--", linewidth=1.2,
               label=f"출발 시드 평균 {seed_sa.mean():.2f}")
    ax.set_xlabel("SA score (낮을수록 합성 쉬움)"); ax.set_ylabel("밀도")
    ax.set_title("합성 접근성", fontsize=11)
    ax.legend(fontsize=10); ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle("생성 모델 표준 지표 비교 — 동일 시드·동일 필터 조건",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig14_generative_metrics.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"      {out}")


if __name__ == "__main__":
    main()
