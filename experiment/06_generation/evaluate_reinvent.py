"""
Step 6-C: REINVENT Mol2Mol 생성 분자 평가 + SELFIES 결과와 비교

generate_selfies.py와 '동일한' drug-like 필터를 적용한 뒤 ADMET-AI로 재평가한다.
필터 기준이 같아야 두 생성 방법의 비교가 성립한다.

입력 : experiment/06_generation/reinvent/generated_reinvent.csv
출력 : experiment/06_generation/reinvent/reinvent_filtered.csv
       experiment/06_generation/reinvent/reinvent_admet_evaluated.csv
       experiment/figures/fig13_reinvent_vs_selfies.png
"""
import os
import sys
import importlib.util

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Lipinski, Draw
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.DataStructs import TanimotoSimilarity
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.dirname(HERE)
RDIR = os.path.join(HERE, "reinvent")
FINAL_DIR = os.path.join(EXPERIMENT, "05_final_candidates")
FIG_DIR = os.path.join(EXPERIMENT, "figures")

GEN_FILE = os.path.join(RDIR, "generated_reinvent.csv")
FILTERED = os.path.join(RDIR, "reinvent_filtered.csv")
EVALUATED = os.path.join(RDIR, "reinvent_admet_evaluated.csv")
SELFIES_EVAL = os.path.join(FINAL_DIR, "generated_admet_evaluated.csv")

MW_MIN, MW_MAX = 200.0, 520.0   # generate_selfies.py와 동일


def descriptors(mol):
    return {
        "MW": Descriptors.MolWt(mol),
        "logP": Descriptors.MolLogP(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
    }


def lipinski_violations(d):
    v = 0
    if d["MW"] > 500: v += 1
    if d["logP"] > 5: v += 1
    if d["HBD"] > 5: v += 1
    if d["HBA"] > 10: v += 1
    return v


def load_admet_score_fn():
    path = os.path.join(EXPERIMENT, "04_admet", "admet_screen.py")
    spec = importlib.util.spec_from_file_location("admet_screen", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["admet_screen"] = mod
    spec.loader.exec_module(mod)
    return mod.compute_admet_score


def filter_druglike(df):
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    catalog = FilterCatalog(params)

    rows, reasons = [], {"invalid": 0, "identical": 0, "mw": 0, "lipinski": 0, "pains": 0}
    for _, r in df.iterrows():
        if r["Tanimoto"] >= 0.999:
            reasons["identical"] += 1
            continue
        mol = Chem.MolFromSmiles(r["SMILES"])
        if mol is None:
            reasons["invalid"] += 1
            continue
        d = descriptors(mol)
        if not (MW_MIN <= d["MW"] <= MW_MAX):
            reasons["mw"] += 1
            continue
        if lipinski_violations(d) > 1:
            reasons["lipinski"] += 1
            continue
        if catalog.HasMatch(mol):
            reasons["pains"] += 1
            continue
        rows.append({
            "smiles": Chem.MolToSmiles(mol),
            "seed_smiles": r["Input_SMILES"],
            "tanimoto_to_seed": r["Tanimoto"],
            "NLL": r["NLL"],
            **d,
            "ro5_violations": lipinski_violations(d),
        })

    out = pd.DataFrame(rows).drop_duplicates("smiles").reset_index(drop=True)
    return out, reasons


def main():
    print("=" * 60)
    print("REINVENT Mol2Mol 생성 분자 평가")
    print("=" * 60)

    gen = pd.read_csv(GEN_FILE)
    print(f"생성 원본: {len(gen)}개")

    filtered, reasons = filter_druglike(gen)
    print("\n필터 결과 (generate_selfies.py와 동일 기준)")
    for k, v in reasons.items():
        print(f"  제외 {k:10s}: {v}")
    print(f"  통과            : {len(filtered)}")
    filtered.to_csv(FILTERED, index=False)
    print(f"저장: {FILTERED}")

    if os.path.exists(EVALUATED):
        print(f"\n기존 ADMET 결과 사용: {EVALUATED}")
        ev = pd.read_csv(EVALUATED)
    else:
        print("\nADMET-AI 재평가 (CPU, 수 분 소요)...")
        from admet_ai import ADMETModel
        model = ADMETModel()
        preds = model.predict(smiles=filtered["smiles"].tolist())
        preds = preds.reset_index(drop=True)
        ev = pd.concat([filtered.reset_index(drop=True), preds], axis=1)
        score_fn = load_admet_score_fn()
        ev["admet_score"] = score_fn(ev)
        ev.to_csv(EVALUATED, index=False)
        print(f"저장: {EVALUATED}")

    print(f"\nADMET 평가 완료: {len(ev)}개")
    for col in ["HIA_Hou", "AMES", "hERG", "DILI"]:
        if col in ev.columns:
            print(f"  {col:10s} 평균 {ev[col].mean():.3f}")

    # SELFIES 결과와 비교
    if os.path.exists(SELFIES_EVAL):
        sel = pd.read_csv(SELFIES_EVAL)
        make_comparison_figure(ev, sel)
    else:
        print(f"\nSELFIES 평가 파일 없음: {SELFIES_EVAL} — 비교 그림 생략")


def make_comparison_figure(rein, sel):
    os.makedirs(FIG_DIR, exist_ok=True)
    plt.rcParams["font.family"] = "Malgun Gothic"
    plt.rcParams["axes.unicode_minus"] = False
    fig, axes = plt.subplots(1, 4, figsize=(17, 3.6))

    def col(df, *names):
        """ADMET-AI가 MW 등 일부 기술자를 함께 반환해 컬럼명이 중복될 수 있다.
        중복이면 첫 번째 열만 쓴다."""
        for n in names:
            if n in df.columns:
                s = df[n]
                if isinstance(s, pd.DataFrame):
                    s = s.iloc[:, 0]
                return s.dropna()
        return pd.Series(dtype=float)

    pairs = [
        ("분자량 (MW)", col(rein, "MW"), col(sel, "MW")),
        ("logP", col(rein, "logP"), col(sel, "logP")),
        ("장 흡수 (HIA)", col(rein, "HIA_Hou"), col(sel, "HIA_Hou")),
        ("변이원성 (AMES)", col(rein, "AMES"), col(sel, "AMES")),
    ]
    for ax, (title, a, b) in zip(axes, pairs):
        if len(a) == 0 and len(b) == 0:
            ax.set_visible(False)
            continue
        bins = 30
        ax.hist(b, bins=bins, alpha=0.55, label=f"SELFIES (n={len(b)})", color="#C0703A", density=True)
        ax.hist(a, bins=bins, alpha=0.55, label=f"REINVENT (n={len(a)})", color="#2F6F8F", density=True)
        ax.set_title(title, fontsize=11)
        ax.set_ylabel("밀도" if ax is axes[0] else "")
        ax.legend(fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle("생성 방법 비교: SELFIES 무작위 돌연변이 vs REINVENT Mol2Mol", fontsize=12)
    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig13_reinvent_vs_selfies.png")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"\n그림 저장: {out}")


if __name__ == "__main__":
    main()
