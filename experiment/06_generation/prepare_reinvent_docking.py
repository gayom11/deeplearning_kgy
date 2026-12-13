"""
Step 6-3 (1/2): REINVENT 생성물 GNINA 재도킹 준비

연구 질문은 "ChEMBL에서 찾은 물질보다 REINVENT 생성 물질의 예측 성능이
개선되었는가?"이다. ADMET만으로는 답할 수 없고, 같은 수용체·같은 조건으로
도킹해 CNN affinity를 비교해야 한다.

조건을 1차 도킹과 동일하게 둔다. 수용체 3OG7(rec.pdb), autobox는 결정 리간드
기준 +4 Å, exhaustiveness 8, num_modes 3, seed 42. 조건이 다르면 비교가 성립하지
않으므로 여기서 값을 바꾸지 않는다.

전수 도킹은 하지 않는다. ADMET을 통과한 생성물 가운데 상위 N개만 도킹한다.
비교 대상인 최종 후보 10개는 이미 1차 도킹 결과가 있으므로 다시 돌리지 않는다.

출력:
  reinvent_ligands.sdf        3D 구조가 생성된 리간드
  reinvent_docking_input.csv  도킹에 넣은 분자 목록
  run_gnina_reinvent.sh       WSL에서 실행할 스크립트
"""
import os
import sys

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.dirname(HERE)
DOCK_DIR = os.path.join(EXPERIMENT, "03_docking")
OUT_DIR = os.path.join(HERE, "docking")

ADMET_CSV = os.path.join(HERE, "reinvent", "reinvent_admet_evaluated.csv")
TOP_N = 100
EMBED_SEED = 42


def pick_column(df, *names):
    for n in names:
        if n in df.columns:
            s = df[n]
            if isinstance(s, pd.DataFrame):   # ADMET-AI가 같은 이름을 중복 반환할 수 있다
                s = s.iloc[:, 0]
            return s
    return None


def rank_candidates(df):
    """ADMET 기준으로 상위 TOP_N을 고른다.

    admet_score 열이 있으면 그대로 쓰고, 없으면 독성 위험이 낮고 흡수가 좋은 쪽을
    선호하는 간단한 순위를 만든다. 어느 쪽을 썼는지는 출력에 남긴다.
    """
    score = pick_column(df, "admet_score")
    if score is not None:
        return df.assign(_rank_basis="admet_score", _score=score) \
                 .sort_values("_score", ascending=False)

    dili = pick_column(df, "DILI")
    ames = pick_column(df, "AMES")
    qed = pick_column(df, "QED")
    parts, used = [], []
    if dili is not None:
        parts.append(1 - dili.astype(float)); used.append("1-DILI")
    if ames is not None:
        parts.append(1 - ames.astype(float)); used.append("1-AMES")
    if qed is not None:
        parts.append(qed.astype(float)); used.append("QED")
    if not parts:
        sys.exit("중단: 순위를 매길 ADMET 열을 찾지 못했습니다.")
    composite = sum(parts) / len(parts)
    basis = " + ".join(used)
    print(f"  admet_score 열이 없어 임시 순위를 만들었습니다: ({basis}) / {len(parts)}")
    return df.assign(_rank_basis=basis, _score=composite) \
             .sort_values("_score", ascending=False)


def embed_3d(smiles):
    """ETKDG로 3D 좌표를 만들고 MMFF로 정리한다. 실패하면 None."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = EMBED_SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass            # 최적화 실패해도 좌표 자체는 쓸 수 있다
    return mol


def main():
    print("=" * 62)
    print("REINVENT 생성물 GNINA 재도킹 준비")
    print("=" * 62)

    if not os.path.exists(ADMET_CSV):
        sys.exit(f"중단: {ADMET_CSV} 가 없습니다. evaluate_reinvent.py 를 먼저 실행하십시오.")
    for f in ("rec.pdb", "crystal_ligand.pdb"):
        p = os.path.join(DOCK_DIR, f)
        if not os.path.exists(p):
            sys.exit(f"중단: 1차 도킹 파일이 없습니다 — {p}")

    os.makedirs(OUT_DIR, exist_ok=True)

    df = pd.read_csv(ADMET_CSV)
    smi_col = "smiles" if "smiles" in df.columns else df.columns[0]
    df = df.dropna(subset=[smi_col]).drop_duplicates(smi_col)
    print(f"ADMET 평가를 마친 생성물 {len(df)}건")

    ranked = rank_candidates(df)
    basis = ranked["_rank_basis"].iloc[0]
    top = ranked.head(TOP_N).reset_index(drop=True)
    print(f"순위 기준: {basis} → 상위 {len(top)}건 선택")

    records, mols = [], []
    for i, row in top.iterrows():
        smi = row[smi_col]
        mol = embed_3d(smi)
        if mol is None:
            continue
        name = f"RV{i + 1:03d}"
        mol.SetProp("_Name", name)
        mols.append(mol)
        records.append({"name": name, "smiles": smi,
                        "rank_basis": basis, "rank_score": float(row["_score"]),
                        "tanimoto_to_seed": row.get("tanimoto_to_seed")})

    failed = len(top) - len(mols)
    print(f"3D 좌표 생성: 성공 {len(mols)}건, 실패 {failed}건")
    if not mols:
        sys.exit("중단: 3D 좌표를 만든 분자가 없습니다.")

    sdf = os.path.join(OUT_DIR, "reinvent_ligands.sdf")
    w = Chem.SDWriter(sdf)
    for m in mols:
        w.write(m)
    w.close()

    manifest = os.path.join(OUT_DIR, "reinvent_docking_input.csv")
    pd.DataFrame(records).to_csv(manifest, index=False)

    write_runner(len(mols))
    print(f"\n저장: {sdf}\n      {manifest}")
    print("\n다음 단계 — WSL에서 실행하십시오:")
    print("  wsl -d Ubuntu -- bash /mnt/c/Users/KKY/deeplearning_kgy/"
          "experiment/06_generation/docking/run_gnina_reinvent.sh")


def write_runner(n):
    """1차 도킹과 같은 조건으로 고정한 실행 스크립트."""
    path = os.path.join(OUT_DIR, "run_gnina_reinvent.sh")
    script = f"""#!/bin/bash
# REINVENT 생성물 GNINA 재도킹
# 조건은 1차 도킹(experiment/03_docking/run_gnina.sh)과 동일하게 맞춘다.
# 하나라도 다르면 CNN affinity 비교가 성립하지 않는다.
set -e

BASE="/mnt/c/Users/KKY/deeplearning_kgy/experiment"
DOCK="$BASE/03_docking"
OUT="$BASE/06_generation/docking"

echo "=== GNINA Docking — REINVENT 생성물 {n}개 ==="
echo "Receptor : 3OG7 (rec.pdb)"
echo "Autobox  : crystal_ligand.pdb (Vemurafenib 결합 부위) +4 A"
echo ""

docker run --rm \\
    -v "$DOCK":/rec \\
    -v "$OUT":/scr \\
    gnina/gnina \\
    gnina \\
    -r /rec/rec.pdb \\
    -l /scr/reinvent_ligands.sdf \\
    --autobox_ligand /rec/crystal_ligand.pdb \\
    --autobox_add 4 \\
    -o /scr/reinvent_docked.sdf \\
    --exhaustiveness 8 \\
    --num_modes 3 \\
    --cpu 6 \\
    --seed 42 \\
    2>&1 | tee /scr/gnina_reinvent_log.txt

echo ""
echo "=== 완료 ==="
echo "출력: $OUT/reinvent_docked.sdf"
"""
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(script)
    os.chmod(path, 0o755)
    print(f"      {path}")


if __name__ == "__main__":
    main()
