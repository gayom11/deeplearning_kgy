"""
Step 4-B: GNINA 도킹 결과 시각화 (fig07)

입력: experiment/03_docking/docked.sdf (run_gnina.sh 실행 결과)
출력: experiment/figures/fig07_docking_results.png

화합물마다 num_modes=3 포즈가 기록되므로, CNN affinity 최고 포즈 1개만 남긴다.
"""
import os
import pandas as pd
from rdkit import Chem
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.join(BASE, "..")
FIGURES_DIR = os.path.join(EXPERIMENT, "figures")
DOCKED_SDF = os.path.join(BASE, "docked.sdf")


def parse_docked_sdf(sdf_path):
    """docked.sdf → 화합물별 최고 CNN affinity 포즈"""
    suppl = Chem.SDMolSupplier(sdf_path)
    records = []
    for mol in suppl:
        if mol is None:
            continue
        props = mol.GetPropsAsDict()
        records.append({
            "molecule_chembl_id": mol.GetProp("_Name") if mol.HasProp("_Name") else "",
            "minimizedAffinity": float(props.get("minimizedAffinity", 0)),
            "CNNaffinity": float(props.get("CNNaffinity", 0)),
            "CNNscore": float(props.get("CNNscore", 0)),
        })
    df = pd.DataFrame(records)
    return (df.sort_values("CNNaffinity", ascending=False)
              .drop_duplicates("molecule_chembl_id", keep="first")
              .reset_index(drop=True))


def main():
    if not os.path.exists(DOCKED_SDF):
        print(f"ERROR: {DOCKED_SDF} 없음. run_gnina.sh를 먼저 실행하세요.")
        return

    df = parse_docked_sdf(DOCKED_SDF)
    print(f"Docked compounds: {len(df)}")
    print(f"CNN affinity: {df['CNNaffinity'].min():.2f} - {df['CNNaffinity'].max():.2f}")
    print(f"Vina score:   {df['minimizedAffinity'].min():.2f} - {df['minimizedAffinity'].max():.2f}")
    print(f"CNN > 5.0: {(df['CNNaffinity'] > 5.0).sum()}")

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    fig.suptitle("GNINA Docking Results", fontsize=14, fontweight="bold")

    axes[0].hist(df["CNNaffinity"], bins=40, color="#2ca02c", edgecolor="white", alpha=0.85)
    axes[0].set_xlabel("CNN Affinity (pKd)")
    axes[0].set_ylabel("Count")
    axes[0].set_title("CNN Affinity Distribution")

    axes[1].hist(df["minimizedAffinity"], bins=40, color="#1f77b4", edgecolor="white", alpha=0.85)
    axes[1].set_xlabel("Vina Score (kcal/mol)")
    axes[1].set_ylabel("Count")
    axes[1].set_title("Vina Score Distribution")

    axes[2].scatter(df["minimizedAffinity"], df["CNNaffinity"],
                    alpha=0.6, s=20, c="#ff7f0e")
    axes[2].set_xlabel("Vina Score (kcal/mol)")
    axes[2].set_ylabel("CNN Affinity (pKd)")
    axes[2].set_title("Vina vs CNN Affinity")

    plt.tight_layout()
    out = os.path.join(FIGURES_DIR, "fig07_docking_results.png")
    plt.savefig(out, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Figure: {out}")


if __name__ == "__main__":
    main()
