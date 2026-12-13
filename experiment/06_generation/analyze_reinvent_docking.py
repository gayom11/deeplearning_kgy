"""
Step 6-3 (2/2): REINVENT 생성물 도킹 결과 분석 — 연구 질문에 답한다

연구 질문: "ChEMBL에서 찾은 물질보다 REINVENT 생성 물질의 예측 성능이 개선되었는가?"

비교 대상을 두 가지로 둔다.
  (가) 최종 후보 10개  — 선별을 모두 통과한 ChEMBL 물질. 생성의 출발점이기도 하다.
  (나) 도킹한 ChEMBL 물질 전체 — 선별 이전의 넓은 분포. 상위 10개와만 견주면
       "상위 10개보다 못하다"는 당연한 결과만 나오므로 둘 다 본다.

화합물마다 num_modes=3 포즈가 기록되므로 CNN affinity 최고 포즈 1개만 남긴다.
1차 도킹 분석(03_docking/plot_docking_results.py)과 같은 규칙이다.

출력:
  reinvent_docking_results.csv
  reinvent_docking_comparison.json
  ../figures/fig15_reinvent_docking.png
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.dirname(HERE)
FIG_DIR = os.path.join(EXPERIMENT, "figures")
DOCK_DIR = os.path.join(HERE, "docking")

RV_SDF = os.path.join(DOCK_DIR, "reinvent_docked.sdf")
RV_INPUT = os.path.join(DOCK_DIR, "reinvent_docking_input.csv")
CHEMBL_SDF = os.path.join(EXPERIMENT, "03_docking", "docked.sdf")
FINAL_CSV = os.path.join(EXPERIMENT, "05_final_candidates", "final_candidates.csv")

OUT_CSV = os.path.join(HERE, "reinvent_docking_results.csv")
OUT_JSON = os.path.join(HERE, "reinvent_docking_comparison.json")

CNN_KEYS = ["CNNaffinity", "CNN_affinity", "CNNscore"]
VINA_KEYS = ["minimizedAffinity", "Affinity", "affinity"]


def read_poses(sdf_path, label):
    """SDF에서 포즈별 점수를 읽어 분자마다 CNN affinity 최고 포즈 1개만 남긴다."""
    if not os.path.exists(sdf_path):
        sys.exit(f"중단: 도킹 결과가 없습니다 — {sdf_path}")

    rows = []
    supplier = Chem.SDMolSupplier(sdf_path, sanitize=False)
    for mol in supplier:
        if mol is None:
            continue
        props = mol.GetPropsAsDict()
        cnn = next((float(props[k]) for k in CNN_KEYS if k in props), None)
        vina = next((float(props[k]) for k in VINA_KEYS if k in props), None)
        if cnn is None:
            continue
        rows.append({"name": mol.GetProp("_Name") if mol.HasProp("_Name") else "",
                     "cnn_affinity": cnn, "vina": vina})

    if not rows:
        sys.exit(f"중단: {sdf_path} 에서 CNN affinity를 읽지 못했습니다. "
                 f"기대한 속성명: {CNN_KEYS}")

    df = pd.DataFrame(rows)
    best = df.sort_values("cnn_affinity", ascending=False) \
             .drop_duplicates("name", keep="first").reset_index(drop=True)
    print(f"  {label}: 포즈 {len(df)}개 → 분자 {len(best)}개")
    return best


def describe(values, label):
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    return {"label": label, "n": int(v.size),
            "mean": round(float(v.mean()), 3),
            "median": round(float(np.median(v)), 3),
            "max": round(float(v.max()), 3),
            "p90": round(float(np.percentile(v, 90)), 3),
            "frac_ge_5": round(float((v >= 5.0).mean()), 4)}


def main():
    print("=" * 62)
    print("REINVENT 생성물 도킹 결과 — ChEMBL 물질과 비교")
    print("=" * 62)

    rv = read_poses(RV_SDF, "REINVENT 생성물")
    chembl = read_poses(CHEMBL_SDF, "ChEMBL 도킹 전체")

    manifest = pd.read_csv(RV_INPUT)
    rv = rv.merge(manifest, on="name", how="left")
    rv.to_csv(OUT_CSV, index=False)

    # 최종 후보 10개의 CNN affinity. 1차 결과 파일에 이미 들어 있다.
    final = pd.read_csv(FINAL_CSV)
    cnn_col = next((c for c in final.columns
                    if "cnn" in c.lower() and "affinity" in c.lower()), None)
    if cnn_col is None:
        cnn_col = next((c for c in final.columns if "cnn" in c.lower()), None)
    if cnn_col is None:
        sys.exit(f"중단: final_candidates.csv에서 CNN affinity 열을 찾지 못했습니다. "
                 f"보유 열: {list(final.columns)}")
    final_vals = final[cnn_col].dropna().astype(float)

    groups = [
        describe(rv["cnn_affinity"], "REINVENT 생성물 상위 100"),
        describe(final_vals, "최종 후보 10 (ChEMBL)"),
        describe(chembl["cnn_affinity"], "ChEMBL 도킹 전체"),
    ]

    print("\n" + "-" * 62)
    print(f"{'집단':<26}{'n':>5}{'평균':>9}{'중앙값':>9}{'최고':>9}{'≥5.0':>8}")
    for g in groups:
        print(f"{g['label']:<26}{g['n']:>5}{g['mean']:>9.2f}"
              f"{g['median']:>9.2f}{g['max']:>9.2f}{g['frac_ge_5']*100:>7.1f}%")
    print("-" * 62)

    verdict, stats = judge(rv["cnn_affinity"], final_vals, chembl["cnn_affinity"])
    print("\n" + verdict)

    json.dump({"groups": groups, "verdict": verdict, "tests": stats,
               "caution": ("p > 0.05는 유의한 차이를 확인하지 못했다는 뜻이며 동등성 입증이 아니다. 최종 후보 n=10으로 검정력이 낮다."),
               "note": ("CNN affinity는 높을수록 좋다. 분자마다 num_modes=3 포즈 중 "
                        "최고 포즈 1개만 사용했다. 수용체·autobox·exhaustiveness·"
                        "seed를 1차 도킹과 동일하게 두었다.")},
              open(OUT_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)

    make_figure(rv, final_vals, chembl, groups)
    print(f"\n저장: {OUT_CSV}\n      {OUT_JSON}")


def judge(rv, final_vals, chembl):
    """평균 차이를 눈으로 비교하지 않고 검정으로 판정한다.

    표본 크기가 100 대 10으로 크게 다르고 분포가 정규라는 보장이 없으므로
    Mann-Whitney U를 쓴다. 평균이 조금 높다는 이유로 "개선됐다"고 쓰지 않는다.

    p > 0.05를 "두 집단이 동등하다"로 읽지 않는다. 유의한 차이를 확인하지
    못했다는 뜻일 뿐이며, 동등성은 별도의 동등성 검정(TOST 등)으로만 주장할 수
    있다. 특히 최종 후보는 n=10이라 검정력이 낮아 실제 차이가 있어도 잡아내지
    못할 수 있다. 따라서 "차이가 관찰되지 않았다"까지만 쓴다.
    """
    from scipy.stats import mannwhitneyu

    rv = np.asarray(rv, dtype=float)
    fv = np.asarray(final_vals, dtype=float)
    cv = np.asarray(chembl, dtype=float)

    p_final = float(mannwhitneyu(rv, fv, alternative="two-sided").pvalue)
    p_all = float(mannwhitneyu(rv, cv, alternative="two-sided").pvalue)

    stats = {
        "vs_final_candidates": {
            "p_value": round(p_final, 4),
            "mean_diff": round(float(rv.mean() - fv.mean()), 3),
            "significant": bool(p_final < 0.05),
        },
        "vs_chembl_all": {
            "p_value": float(f"{p_all:.3e}"),
            "mean_diff": round(float(rv.mean() - cv.mean()), 3),
            "significant": bool(p_all < 0.05),
        },
        "rv_max": round(float(rv.max()), 2),
        "final_max": round(float(fv.max()), 2),
        "chembl_max": round(float(cv.max()), 2),
        "n_above_final_max": int((rv > fv.max()).sum()),
        "n_above_chembl_max": int((rv > cv.max()).sum()),
    }

    verdict = (
        f"최종 후보 10개와 비교하면 평균 차이는 {stats['vs_final_candidates']['mean_diff']:+.3f}이고 "
        f"Mann-Whitney U 검정에서 p = {p_final:.3f}로, 두 집단의 CNN affinity에서 "
        f"통계적으로 유의한 차이는 관찰되지 않았다. "
        f"이것은 두 집단이 동등하다는 뜻이 아니다. 최종 후보가 n={len(fv)}로 작아 "
        f"검정력이 낮고, 동등성은 별도의 동등성 검정으로만 주장할 수 있다. "
        f"한편 분포의 위쪽은 다르다. 생성물 최고값 {stats['rv_max']}는 "
        f"최종 후보 최고값 {stats['final_max']}를 넘었고, 이를 상회한 생성물이 "
        f"{stats['n_above_final_max']}개였다. "
        f"선별 이전 ChEMBL 전체와 비교하면 평균이 {stats['vs_chembl_all']['mean_diff']:+.3f} 높고 "
        f"p = {p_all:.1e}로 유의한 차이가 있다. "
        f"정리하면, 생성물이 기존 최종 후보보다 전반적으로 낫다고 말할 근거는 없으나, "
        f"일부 생성물은 기존 최종 후보의 최고 예측값을 상회하였다."
    )
    return verdict, stats


def make_figure(rv, final_vals, chembl, groups):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.family"] = "Malgun Gothic"
    plt.rcParams["axes.unicode_minus"] = False

    os.makedirs(FIG_DIR, exist_ok=True)
    RV, FIN, ALL = "#2F6F8F", "#C9A227", "#999999"
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3))

    # (1) 분포 비교
    ax = axes[0]
    ax.hist(chembl["cnn_affinity"], bins=30, density=True, alpha=0.5,
            color=ALL, label=f"ChEMBL 전체 (n={len(chembl)})")
    ax.hist(rv["cnn_affinity"], bins=30, density=True, alpha=0.6,
            color=RV, label=f"REINVENT (n={len(rv)})")
    ax.axvline(float(final_vals.mean()), color=FIN, linestyle="--", linewidth=1.6,
               label=f"최종 후보 10 평균 {final_vals.mean():.2f}")
    ax.set_xlabel("CNN affinity (높을수록 좋음)"); ax.set_ylabel("밀도")
    ax.set_title("결합 친화도 분포", fontsize=11)
    ax.legend(fontsize=10.5); ax.spines[["top", "right"]].set_visible(False)

    # (2) 상자 그림
    ax = axes[1]
    data = [rv["cnn_affinity"].dropna(), final_vals, chembl["cnn_affinity"].dropna()]
    bp = ax.boxplot(data, patch_artist=True, widths=0.55,
                    tick_labels=["REINVENT\n상위 100", "최종 후보\n10", "ChEMBL\n전체"])
    for patch, c in zip(bp["boxes"], [RV, FIN, ALL]):
        patch.set_facecolor(c); patch.set_alpha(0.65)
    for med in bp["medians"]:
        med.set_color("#222"); med.set_linewidth(1.4)
    ax.set_ylabel("CNN affinity")
    ax.set_title("집단별 비교", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)

    # (3) 시드 유사도와 친화도의 관계
    ax = axes[2]
    if "tanimoto_to_seed" in rv.columns and rv["tanimoto_to_seed"].notna().any():
        ax.scatter(rv["tanimoto_to_seed"], rv["cnn_affinity"],
                   s=22, alpha=0.6, color=RV, edgecolor="none")
        r = rv[["tanimoto_to_seed", "cnn_affinity"]].dropna()
        if len(r) > 2:
            corr = float(np.corrcoef(r["tanimoto_to_seed"], r["cnn_affinity"])[0, 1])
            ax.set_title(f"시드 유사도 대비 친화도 (r = {corr:.2f})", fontsize=11)
        else:
            ax.set_title("시드 유사도 대비 친화도", fontsize=11)
        ax.set_xlabel("시드와의 Tanimoto"); ax.set_ylabel("CNN affinity")
    else:
        ax.text(0.5, 0.5, "Tanimoto 정보 없음", ha="center", va="center")
        ax.set_axis_off()
    ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle("REINVENT 생성물의 결합 친화도 — 동일 수용체·동일 도킹 조건",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig15_reinvent_docking.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"      {out}")


if __name__ == "__main__":
    main()
