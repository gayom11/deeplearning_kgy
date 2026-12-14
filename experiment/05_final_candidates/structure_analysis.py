"""
Step 5-2: 최종 후보 상위 3개의 구조 분석

과제 필수 요구사항 "최종적으로 찾아낸 후보물질의 구조에 대한 설명"에 답한다.
예측값 표만으로는 '어떤 분자인가'를 알 수 없으므로, 골격·작용기·수소결합
가능성·기존 BRAF 억제제와의 차이를 계산해 기록한다.

단정하지 않는 것:
  수소결합 '공여체/수용체 개수'는 분자 구조에서 바로 세는 값이지만,
  그것이 실제로 단백질과 수소결합을 '형성한다'는 뜻은 아니다. 포즈별 상호작용을
  분석하지 않았으므로 '가능성'까지만 쓴다. 출력의 hbond_note에 이 점을 박아 둔다.

출력:
  structure_analysis.json   보고서 인용용
  structure_analysis.csv    후보별 구조 지표
  ../figures/fig16_structure_comparison.png
"""
import json
import io
import os
import sys

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Draw
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.DataStructs import TanimotoSimilarity

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.dirname(HERE)
FIG_DIR = os.path.join(EXPERIMENT, "figures")

FINAL_CSV = os.path.join(HERE, "final_candidates.csv")
OUT_JSON = os.path.join(HERE, "structure_analysis.json")
OUT_CSV = os.path.join(HERE, "structure_analysis.csv")

TOP_N = 3

# 승인된 BRAF V600E 억제제. 구조 비교의 기준점이다.
REFERENCE_DRUGS = {
    "Vemurafenib": "CCCS(=O)(=O)Nc1ccc(F)c(C(=O)c2c[nH]c3ncc(-c4ccc(Cl)cc4)cc23)c1F",
    "Dabrafenib": "CC(C)(C)c1nc(-c2cccc(NS(=O)(=O)c3c(F)cccc3F)c2F)c(-c2ccnc(N)n2)s1",
    "Encorafenib": "COC(=O)NC(C)c1nc2cc(-c3cnc(NC(C)C)nc3)c(F)cc2[nH]1",
}

# SMARTS로 세는 작용기. 약물 설계에서 흔히 언급되는 것만 추린다.
FUNCTIONAL_GROUPS = [
    ("술폰아미드", "[NX3][SX4](=[OX1])(=[OX1])"),
    ("아미드", "[CX3](=[OX1])[NX3]"),
    ("카복실산", "[CX3](=O)[OX2H1]"),
    ("1차/2차 아민", "[NX3;H1,H2;!$(NC=O);!$(NS(=O)=O)]"),
    ("방향족 질소", "[nX2,nX3]"),
    ("할로젠", "[F,Cl,Br,I]"),
    ("에터", "[OD2]([#6])[#6]"),
    ("나이트릴", "[NX1]#[CX2]"),
    ("하이드록실", "[OX2H][#6]"),
]


# 고리계 판별용 SMARTS. 모델이 고리 이름을 지어내지 못하도록 계산해서 준다.
# 실제로 보고서가 "아제티딘-이미다졸", "테트라졸-페닐", "페닐-트리아졸"처럼
# 존재하지 않는 고리명을 써낸 적이 있다. 이름은 여기서만 나온다.
RING_SYSTEMS = [
    ("모르폴린", "C1COCCN1"),
    ("피페라진", "C1CNCCN1"),
    ("피페리딘", "C1CCNCC1"),
    ("아제티딘", "C1CNC1"),
    ("사이클로프로페인", "C1CC1"),
    ("1,2,4-옥사다이아졸", "c1nonc1"),
    ("1,3,4-옥사다이아졸", "c1nnco1"),
    ("테트라졸", "c1nnnn1"),
    ("1,2,3-트라이아졸", "c1cnnn1"),
    ("1,2,4-트라이아졸", "c1ncnn1"),
    ("피라졸", "c1ccnn1"),
    ("이미다졸", "c1cncn1"),
    ("싸이아졸", "c1cscn1"),
    ("옥사졸", "c1cocn1"),
    ("퓨란", "c1ccoc1"),
    ("싸이오펜", "c1ccsc1"),
    ("피롤", "c1cc[nH]c1"),
    ("피리딘", "c1ccncc1"),
    ("피리미딘", "c1cncnc1"),
    ("피라진", "c1cnccn1"),
    ("피리다진", "c1ccnnc1"),
    ("벤젠 고리", "c1ccccc1"),
    ("퀴녹살린", "c1ccc2nccnc2c1"),
    ("퀴나졸린", "c1ccc2ncncc2c1"),
    ("퀴놀린", "c1ccc2ncccc2c1"),
    ("인돌", "c1ccc2[nH]ccc2c1"),
    ("벤즈이미다졸", "c1ccc2[nH]cnc2c1"),
    ("퓨린 유사 융합고리", "c1ncc2ncnn2c1"),
    ("피라졸로[1,5-a]피리미딘", "c1ccn2nccc2n1"),
    ("이미다조[1,5-a]융합고리", "c1cn2cncc2n1"),
]


def ring_systems(mol):
    """분자에 실제로 들어 있는 고리계 이름만 돌려준다.

    큰 융합고리가 맞으면 그것을 구성하는 작은 고리는 빼서 중복을 줄인다.
    """
    found = []
    for name, smarts in RING_SYSTEMS:
        patt = Chem.MolFromSmarts(smarts)
        if patt is not None and mol.HasSubstructMatch(patt):
            found.append(name)
    # 융합고리가 잡혔으면 그 부분고리는 이름에서 뺀다
    fused = {"퀴녹살린": ["벤젠 고리", "피라진"],
             "퀴나졸린": ["벤젠 고리", "피리미딘"],
             "퀴놀린": ["벤젠 고리", "피리딘"],
             "인돌": ["벤젠 고리", "피롤"],
             "벤즈이미다졸": ["벤젠 고리", "이미다졸"],
             "피라졸로[1,5-a]피리미딘": ["피라졸", "피리미딘"]}
    drop = set()
    for big, smalls in fused.items():
        if big in found:
            drop.update(smalls)
    return [f for f in found if f not in drop]


def fingerprint(mol):
    return AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)


def analyze(mol):
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    groups = {}
    for name, smarts in FUNCTIONAL_GROUPS:
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            continue
        n = len(mol.GetSubstructMatches(patt))
        if n:
            groups[name] = n
    return {
        "ring_systems": ring_systems(mol),
        "murcko_scaffold": Chem.MolToSmiles(scaffold) if scaffold else "",
        "ring_count": Descriptors.RingCount(mol),
        "aromatic_rings": Descriptors.NumAromaticRings(mol),
        "hbd": Descriptors.NumHDonors(mol),
        "hba": Descriptors.NumHAcceptors(mol),
        "tpsa": round(Descriptors.TPSA(mol), 1),
        "rotatable_bonds": Descriptors.NumRotatableBonds(mol),
        "fraction_csp3": round(Descriptors.FractionCSP3(mol), 3),
        "functional_groups": groups,
    }


def main():
    print("=" * 62)
    print(f"최종 후보 상위 {TOP_N}개 구조 분석")
    print("=" * 62)

    if not os.path.exists(FINAL_CSV):
        sys.exit(f"중단: {FINAL_CSV} 가 없습니다.")

    df = pd.read_csv(FINAL_CSV)
    top = df.sort_values("CNNaffinity", ascending=False).head(TOP_N).reset_index(drop=True)

    ref_mols = {k: Chem.MolFromSmiles(v) for k, v in REFERENCE_DRUGS.items()}
    ref_fps = {k: fingerprint(m) for k, m in ref_mols.items() if m is not None}
    ref_scaffolds = {k: Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
                     for k, m in ref_mols.items() if m is not None}

    records, mols, legends = [], [], []
    for _, row in top.iterrows():
        mol = Chem.MolFromSmiles(row["canonical_smiles"])
        if mol is None:
            continue
        info = analyze(mol)
        fp = fingerprint(mol)
        sims = {k: round(TanimotoSimilarity(fp, v), 3) for k, v in ref_fps.items()}
        frags = Chem.GetMolFrags(mol, asMols=True)
        salt_form = len(frags) > 1
        info.update({
            "is_salt": salt_form,
            "n_fragments": len(frags),
            "molecule_chembl_id": row["molecule_chembl_id"],
            "smiles": row["canonical_smiles"],
            "CNNaffinity": round(float(row["CNNaffinity"]), 3),
            "pred_pIC50": round(float(row["pred_pIC50"]), 3),
            "pred_logS": round(float(row["pred_logS"]), 3),
            "MW": round(float(row["MW"]), 1),
            "logP": round(float(row["logP"]), 2),
            "tanimoto_to_approved": sims,
            "max_tanimoto_to_approved": max(sims.values()) if sims else None,
            "shares_scaffold_with_approved": [
                k for k, sc in ref_scaffolds.items() if sc == info["murcko_scaffold"]
            ],
        })
        records.append(info)
        mols.append(mol)
        legends.append(f"{row['molecule_chembl_id']}\nCNNaffinity {info['CNNaffinity']}")

    # 공통 골격 확인. 셋이 같은 골격을 공유하는지 본다.
    scaffolds = [r["murcko_scaffold"] for r in records]
    shared = scaffolds[0] if len(set(scaffolds)) == 1 and scaffolds[0] else None

    for r in records:
        print(f"\n{r['molecule_chembl_id']}  CNNaffinity {r['CNNaffinity']}  "
              f"pIC50 {r['pred_pIC50']}  logS {r['pred_logS']}")
        print(f"  고리계     : {', '.join(r['ring_systems']) or '판별 안 됨'}")
        print(f"  골격 SMILES: {r['murcko_scaffold']}")
        print(f"  고리 {r['ring_count']}개 (방향족 {r['aromatic_rings']}) | "
              f"HBD {r['hbd']} HBA {r['hba']} | TPSA {r['tpsa']} | "
              f"회전결합 {r['rotatable_bonds']}")
        print(f"  작용기     : {', '.join(f'{k}×{v}' for k, v in r['functional_groups'].items())}")
        print(f"  승인약 유사도: {r['tanimoto_to_approved']}")
        if r["is_salt"]:
            print(f"  염 형태     : 조각 {r['n_fragments']}개. 이온성 염이라 예측 용해도가 높게 나온다.")

    print(f"\n상위 {len(records)}개 공통 Murcko 골격: "
          f"{shared if shared else '없음 (서로 다른 골격)'}")

    summary = {
        "top_n": len(records),
        "candidates": records,
        "shared_scaffold": shared,
        "reference_drugs": REFERENCE_DRUGS,
        "ring_name_note": (
            "ring_systems는 SMARTS로 확인한 고리계 이름이다. 여기 없는 고리 이름을 "
            "추측해서 쓰지 않는다. 목록이 비면 고리 이름을 적지 말고 고리 개수와 "
            "방향족 고리 수만 쓴다."
        ),
        "hbond_note": (
            "HBD/HBA는 분자 구조에서 센 수소결합 공여체·수용체의 개수이며, "
            "단백질과 실제로 수소결합을 형성한다는 뜻이 아니다. 포즈별 상호작용을 "
            "분석하지 않았으므로 '형성한다'가 아니라 '가능성이 있다'까지만 서술한다."
        ),
        "salt_note": (
            "조각이 2개 이상인 후보는 이온성 염 형태다. 예측 logS가 높게 나오는 "
            "직접적 원인이므로, 용해도 우위를 설명할 때 염 형태를 함께 밝힌다."
        ),
        "novelty_note": (
            "승인약과의 Tanimoto는 Morgan r=2, 2048bit 기준이다. "
            "최종 후보는 선정 단계에서 기존 약물과 Tanimoto < 0.7을 요구했다."
        ),
    }
    json.dump(summary, open(OUT_JSON, "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)

    flat = []
    for r in records:
        f = {k: v for k, v in r.items()
             if k not in ("functional_groups", "tanimoto_to_approved",
                          "shares_scaffold_with_approved")}
        f["functional_groups"] = "; ".join(f"{k}×{v}" for k, v in r["functional_groups"].items())
        f.update({f"tanimoto_{k}": v for k, v in r["tanimoto_to_approved"].items()})
        flat.append(f)
    pd.DataFrame(flat).to_csv(OUT_CSV, index=False, encoding="utf-8-sig")

    make_figure(mols, legends, ref_mols)
    print(f"\n저장: {OUT_JSON}\n      {OUT_CSV}")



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

def make_figure(mols, legends, ref_mols):
    """후보 3개와 승인약 3종을 나란히 그려 구조 차이를 눈으로 보이게 한다."""
    os.makedirs(FIG_DIR, exist_ok=True)
    all_mols = list(mols) + [m for m in ref_mols.values() if m is not None]
    # RDKit 그림 범례는 한글 폰트를 쓰지 못해 빈칸이 된다. 영문으로 쓴다.
    all_legends = list(legends) + [f"{k} (approved)" for k, m in ref_mols.items() if m is not None]
    for m in all_mols:
        AllChem.Compute2DCoords(m)

    out = os.path.join(FIG_DIR, "fig16_structure_comparison.png")
    draw_grid(all_mols, all_legends, out, ncols=3)
    print(f"      {out}")


if __name__ == "__main__":
    main()
