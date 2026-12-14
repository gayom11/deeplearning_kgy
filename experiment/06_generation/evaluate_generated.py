"""
Step 6-B: 생성 분자 ADMET 재평가 + 시각화 (fig11, fig12)

1) generated_molecules.csv의 SELFIES 생성 분자를 ADMET-AI로 재평가
   → generated_admet_evaluated.csv, generated_top20_admet.csv
2) 화학 공간 확장 시각화 → fig11_generated_molecules.png
3) 신규성 상위 분자 구조 → fig12_novel_generated.png

ADMET 종합 점수는 04_admet/admet_screen.py의 compute_admet_score를 그대로 재사용하여
스크리닝 후보와 생성 분자를 같은 척도로 비교한다.

ADMET 재평가는 CPU에서 수 분 걸리므로, generated_admet_evaluated.csv가 이미 있으면
재평가를 건너뛰고 그림만 다시 그린다 (--force 로 강제 재평가).
"""
import os
import sys
import argparse
import io
import importlib.util
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw, AllChem
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RDLogger.DisableLog("rdApp.*")

BASE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.join(BASE, "..")
FINAL_DIR = os.path.join(EXPERIMENT, "05_final_candidates")
FIGURES_DIR = os.path.join(EXPERIMENT, "figures")

GEN_FILE = os.path.join(FINAL_DIR, "generated_molecules.csv")
EVAL_FILE = os.path.join(FINAL_DIR, "generated_admet_evaluated.csv")
TOP20_FILE = os.path.join(FINAL_DIR, "generated_top20_admet.csv")
SEED_FILE = os.path.join(FINAL_DIR, "final_candidates.csv")

# 신규성 구간 (시드 대비 최대 Tanimoto)
NOVELTY_BINS = [("Novel", 0.0, 0.4), ("Moderate", 0.4, 0.6),
                ("Similar", 0.6, 0.8), ("Very Similar", 0.8, 1.01)]


def load_admet_score_fn():
    """04_admet/admet_screen.py의 compute_admet_score 재사용"""
    path = os.path.join(EXPERIMENT, "04_admet", "admet_screen.py")
    spec = importlib.util.spec_from_file_location("admet_screen", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["admet_screen"] = mod
    spec.loader.exec_module(mod)
    return mod.compute_admet_score


def run_admet(df):
    from admet_ai import ADMETModel
    print(f"Predicting ADMET for {len(df)} generated molecules...")
    model = ADMETModel()
    res = model.predict(smiles=df["smiles"].tolist())
    if isinstance(res, pd.DataFrame):
        res = res.reset_index(drop=True)
        df = pd.concat([df.reset_index(drop=True), res], axis=1)
    df["admet_score"] = load_admet_score_fn()(df)
    return df


def plot_chemical_space(df, seeds, out_path):
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    fig.suptitle("Generated Molecules — Chemical Space Exploration",
                 fontsize=14, fontweight="bold")

    axes[0].scatter(df["MW"], df["logP"], alpha=0.35, s=18, c="#2ca02c",
                    label=f"Generated ({len(df)})")
    axes[0].scatter(seeds["MW"], seeds["logP"], marker="*", s=180, c="red",
                    zorder=5, label="Seed")
    axes[0].set_xlabel("MW")
    axes[0].set_ylabel("logP")
    axes[0].set_title("Chemical Space")
    axes[0].legend(fontsize=11)

    axes[1].hist(df["max_sim_to_candidates"], bins=30, color="#ff7f0e",
                 edgecolor="white", alpha=0.9)
    axes[1].set_xlabel("Tanimoto Sim. to Seeds")
    axes[1].set_ylabel("Count")
    axes[1].set_title("Novelty Distribution")

    sims = df["max_sim_to_candidates"]
    sizes, labels, colors = [], [], ["#2ca02c", "#ff7f0e", "#1f77b4", "#d62728"]
    for name, lo, hi in NOVELTY_BINS:
        n = int(((sims >= lo) & (sims < hi)).sum())
        if n:
            sizes.append(n)
            labels.append(name)
    axes[2].pie(sizes, labels=labels, colors=colors[:len(sizes)],
                autopct="%1.0f%%", startangle=90,
                wedgeprops=dict(edgecolor="white"))
    axes[2].set_title("Novelty Categories")

    plt.tight_layout()
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Figure: {out_path}")



def draw_grid(mols, legends, out_path, ncols, panel=(4.2, 3.6)):
    """분자 격자를 matplotlib로 그린다.

    RDKit MolsToGridImage는 범례 자리를 한 줄 높이로만 잡는다. 줄바꿈이 든
    범례를 넘기면 둘째 줄이 아래 칸 분자 위로 흘러넘쳐 글자가 겹친다.
    분자는 RDKit으로 그리고 글자는 축 바깥에 따로 두어 간격을 직접 잡는다.
    """
    import math
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from rdkit.Chem.Draw import rdMolDraw2D
    from PIL import Image

    nrows = math.ceil(len(mols) / ncols)
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(panel[0] * ncols, panel[1] * nrows))
    axes = [axes] if nrows * ncols == 1 else list(axes.ravel())

    for ax, mol, legend in zip(axes, mols, legends):
        drawer = rdMolDraw2D.MolDraw2DCairo(520, 420)
        drawer.drawOptions().clearBackground = False
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
        drawer.FinishDrawing()
        ax.imshow(Image.open(io.BytesIO(drawer.GetDrawingText())))
        ax.axis("off")
        # 글자는 축 아래 바깥에 둔다. 분자 그림과 겹칠 자리가 없다.
        ax.text(0.5, -0.06, legend, transform=ax.transAxes,
                ha="center", va="top", fontsize=10, linespacing=1.5)

    for ax in axes[len(mols):]:
        ax.axis("off")

    # 줄 간격을 넉넉히 둬 아랫줄 분자가 윗줄 글자에 닿지 않게 한다.
    fig.subplots_adjust(hspace=0.42 if nrows > 1 else 0.1, wspace=0.05)
    fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_novel_structures(df, out_path, n_show=4):
    """신규성 상위 분자 구조.

    10개를 5열로 늘어놓으면 보고서 폭(16.6cm)에 맞출 때 구조식이 뭉개진다.
    대표 4개만 2열로 보이고, 전체 분포는 fig11이 맡는다.
    """
    novel = df.nsmallest(n_show, "max_sim_to_candidates")
    mols, legends = [], []
    for _, r in novel.iterrows():
        mol = Chem.MolFromSmiles(r["smiles"])
        if mol is None:
            continue
        AllChem.Compute2DCoords(mol)
        mols.append(mol)
        legends.append(f"Sim={r['max_sim_to_candidates']:.2f}\nMW={r['MW']:.0f}")
    if not mols:
        return
    draw_grid(mols, legends, out_path, ncols=2)
    print(f"Figure: {out_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="ADMET 재평가를 다시 실행")
    args = ap.parse_args()

    if not os.path.exists(GEN_FILE):
        print(f"ERROR: {GEN_FILE} 없음. generate_selfies.py를 먼저 실행하세요.")
        return

    if os.path.exists(EVAL_FILE) and not args.force:
        print(f"ADMET 재평가 결과 재사용: {EVAL_FILE}")
        df = pd.read_csv(EVAL_FILE)
    else:
        df = run_admet(pd.read_csv(GEN_FILE))
        df.to_csv(EVAL_FILE, index=False)
        print(f"Saved: {EVAL_FILE}")

    top20 = df.sort_values("admet_score", ascending=False).head(20)
    top20.to_csv(TOP20_FILE, index=False)
    print(f"Saved: {TOP20_FILE}")

    seeds = pd.read_csv(SEED_FILE)
    plot_chemical_space(df, seeds, os.path.join(FIGURES_DIR, "fig11_generated_molecules.png"))
    plot_novel_structures(df, os.path.join(FIGURES_DIR, "fig12_novel_generated.png"))

    sims = df["max_sim_to_candidates"]
    print("\n=== Generated Molecules Summary ===")
    print(f"Total: {len(df)}")
    for name, lo, hi in NOVELTY_BINS:
        n = int(((sims >= lo) & (sims < hi)).sum())
        print(f"  {name:13s} ({lo}-{hi}): {n:4d} ({n/len(df)*100:.0f}%)")
    if "admet_score" in df.columns:
        print(f"ADMET score - generated mean: {df['admet_score'].mean():.3f}, "
              f"top20 mean: {top20['admet_score'].mean():.3f}")


if __name__ == "__main__":
    main()
