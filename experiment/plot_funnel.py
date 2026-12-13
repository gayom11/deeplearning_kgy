"""
파이프라인 단계별 수 집계 (counts.csv) + funnel 그림 (fig10)

중요: 이 파이프라인에는 두 종류의 단계가 있다.
  - sequential : 앞 단계의 출력이 다음 단계의 입력이 되는 순차 축소 단계
                 49,999 → 47,049 → 1,000 → 300 → 10
  - parallel   : ADMET 상위 300개에 '동시에' 적용한 독립 판정 기준
                 (용해도 / pIC50 / 도킹). 서로 포함관계가 아니므로
                 순차 funnel에 섞어 그리면 수가 늘었다 줄었다 하는 것처럼 보인다.
                 분모가 모두 300이어야 한다.
  - aux        : 수행했으나 후속 단계에 반영하지 않은 보조 분석.
                 Bemis-Murcko 골격 선별(22,725)이 여기 해당한다. 대상이
                 ADMET 상위 300개가 아니라 Lipinski 통과 47,049개이고,
                 ChemBERTa는 골격 선별 결과가 아니라 47,049개 전체를 입력으로
                 받았다. 최종 후보 10개 중 골격 대표에 든 것은 3개뿐이다.
                 parallel에 넣으면 '300개 중 22,725개 통과'라는 불가능한 표가
                 되므로 반드시 분리한다.

입력: experiment/audit.csv, experiment/05_final_candidates/all_ranked.csv
출력: experiment/counts.csv, experiment/figures/fig10_pipeline_funnel.png
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

BASE = os.path.dirname(os.path.abspath(__file__))
FIGURES_DIR = os.path.join(BASE, "figures")


def build_counts():
    audit = pd.read_csv(os.path.join(BASE, "audit.csv"))
    ranked = pd.read_csv(os.path.join(BASE, "05_final_candidates", "all_ranked.csv"))
    final = pd.read_csv(os.path.join(BASE, "05_final_candidates", "final_candidates.csv"))

    seq = [
        ("ChEMBL 37 drug-like 샘플링", len(audit)),
        ("Lipinski Ro5 + PAINS 통과", int(audit["step1_lipinski"].sum())),
        ("ChemBERTa 활성 예측 상위", int(audit["step2_chemberta"].sum())),
        ("ADMET 평가 상위", int(audit["step3_admet"].sum())),
        ("최종 후보 (전 기준 통과 + Tanimoto < 0.7)", len(final)),
    ]

    par = []
    for label, col in [("용해도 logS ≥ -4", "pass_solubility"),
                       ("pIC50 회귀 ≥ 6.0", "pass_pIC50"),
                       ("GNINA 도킹 CNN > 5.0", "pass_docking")]:
        if col in ranked.columns:
            par.append((label, int(ranked[col].sum())))

    aux = [
        ("Bemis-Murcko 골격별 대표 (≤3/group, 47,049 대상, 후속 미반영)",
         int(audit["step1b_scaffold"].sum())),
    ]

    rows = [{"stage": s, "n": n, "type": "sequential"} for s, n in seq]
    rows += [{"stage": s, "n": n, "type": "parallel"} for s, n in par]
    rows += [{"stage": s, "n": n, "type": "aux"} for s, n in aux]
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(BASE, "counts.csv"), index=False, encoding="utf-8-sig")
    print("counts.csv 갱신:")
    print(df.to_string(index=False))
    return df


def plot_funnel(df):
    seq = df[df["type"] == "sequential"].reset_index(drop=True)
    par = df[df["type"] == "parallel"].reset_index(drop=True)

    fig = plt.figure(figsize=(14, 7))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1], wspace=0.35)
    fig.suptitle("BRAF V600E Virtual Screening: Candidate Funnel",
                 fontsize=15, fontweight="bold")

    # --- (a) 순차 축소 funnel ---
    ax = fig.add_subplot(gs[0, 0])
    colors = ["#1f6fc4", "#2e86de", "#f39c12", "#e74c3c", "#8e44ad"]
    n_max = seq["n"].max()
    for i, row in seq.iterrows():
        # 10 ~ 50,000 범위를 한 그림에 담기 위해 폭은 log 스케일로 그린다.
        w = max(np.log10(row["n"]) / np.log10(n_max), 0.08)
        ax.add_patch(FancyBboxPatch((0.5 - w / 2, -i - 0.33), w, 0.66,
                                    boxstyle="round,pad=0.006",
                                    facecolor=colors[i % len(colors)],
                                    edgecolor="white", linewidth=1.5))
        if w > 0.28:
            ax.text(0.5, -i, f"{row['n']:,}", ha="center", va="center",
                    color="white", fontsize=13, fontweight="bold")
        else:
            ax.text(0.5 + w / 2 + 0.02, -i, f"{row['n']:,}", ha="left", va="center",
                    color=colors[i % len(colors)], fontsize=13, fontweight="bold")
        ax.text(1.03, -i, row["stage"], ha="left", va="center", fontsize=11.5)
        if i > 0:
            ax.annotate("", xy=(0.5, -i + 0.36), xytext=(0.5, -i + 0.64),
                        arrowprops=dict(arrowstyle="-|>", color="#999", lw=1.2))
            ax.text(0.47, -i + 0.5, f"-{seq.loc[i-1,'n'] - row['n']:,}",
                    ha="right", va="center", fontsize=10, color="#777")

    ax.set_xlim(-0.05, 2.0)
    ax.set_ylim(-len(seq) + 0.4, 0.75)
    ax.axis("off")
    ax.set_title("(a) 순차 축소 단계 (sequential, 막대 폭은 log 스케일)",
                 fontsize=11, fontweight="bold", loc="left")

    # --- (b) ADMET 상위 300개에 병렬 적용한 독립 기준 ---
    ax2 = fig.add_subplot(gs[0, 1])
    n_in = int(seq.loc[seq["stage"].str.startswith("ADMET"), "n"].iloc[0])
    crit = par[~par["stage"].str.startswith("Bemis")].reset_index(drop=True)
    scaf = par[par["stage"].str.startswith("Bemis")]

    labels = list(crit["stage"])[::-1]
    values = list(crit["n"])[::-1]
    bar_colors = ["#95a5a6", "#27ae60", "#7dc67d"][:len(labels)]
    ax2.barh(range(len(labels)), values, color=bar_colors, edgecolor="white", height=0.55)
    ax2.axvline(n_in, color="#e74c3c", linestyle="--", lw=1.3)
    ax2.text(n_in, len(labels) - 0.35, f" 입력 {n_in}", color="#e74c3c",
             fontsize=11, va="bottom")
    for i, v in enumerate(values):
        ax2.text(v + n_in * 0.02, i, f"{v:,}", va="center", fontsize=11, fontweight="bold")
    ax2.set_yticks(range(len(labels)))
    ax2.set_yticklabels(labels, fontsize=10)
    ax2.set_xlabel("통과 화합물 수")
    ax2.set_xlim(0, n_in * 1.18)
    ax2.set_ylim(-0.6, len(labels) - 0.1)
    ax2.set_title(f"(b) ADMET 상위 {n_in}개에 병렬 적용한 독립 기준",
                  fontsize=11, fontweight="bold", loc="left")
    ax2.spines[["top", "right"]].set_visible(False)

    note = ("세 기준은 서로 포함관계가 아니며, 모두 통과한 화합물만 최종 후보가 된다.")
    if len(scaf):
        note += (f"\nBemis-Murcko 골격별 대표 {int(scaf['n'].iloc[0]):,}개는 "
                 "ChemBERTa 입력으로 사용하지 않은 별도 다양성 분석이다.")
    fig.text(0.60, 0.015, note, fontsize=10.5, color="#666", va="top")

    fig.text(0.28, 0.015, "Source: experiment/counts.csv", ha="center",
             fontsize=10, style="italic", color="#888")
    out = os.path.join(FIGURES_DIR, "fig10_pipeline_funnel.png")
    plt.savefig(out, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Figure: {out}")


def main():
    matplotlib.rcParams["font.family"] = ["Malgun Gothic", "DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False
    df = build_counts()
    plot_funnel(df)


if __name__ == "__main__":
    main()
