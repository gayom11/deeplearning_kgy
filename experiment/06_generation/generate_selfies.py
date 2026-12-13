"""
Step 6-A: SELFIES 기반 분자 생성 — 화학 공간 확장

최종 후보 10개를 시드로 삼아 SELFIES 토큰 단위 랜덤 돌연변이(치환/삽입/삭제)를
반복하여 새로운 구조를 만든다. SELFIES는 문법상 100% 유효한 SMILES로 복호화되므로
생성 분자가 파싱 불가능해지는 문제가 없다.

REINVENT(강화학습 생성 모델) 대신 SELFIES를 쓴 이유:
  REINVENT는 사전학습 + RL 에이전트 학습에 GPU가 필요하다. 본 프로젝트는 CPU 환경이므로
  학습이 필요 없는 문법 기반 생성(SELFIES)으로 탐색 공간 확장을 대체하였다.

필터: 유효성 → MW 200~520 → Lipinski 위반 ≤ 1 → PAINS 제거 → 중복 제거

입력: experiment/05_final_candidates/final_candidates.csv (시드 10개)
출력: experiment/05_final_candidates/generated_molecules.csv

주의: 레포에 커밋된 generated_molecules.csv는 보고서에 사용된 버전이다.
      --force 없이 실행하면 덮어쓰지 않는다.
"""
import os
import random
import argparse
import pandas as pd
import selfies as sf
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Lipinski, AllChem, DataStructs
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

BASE = os.path.dirname(os.path.abspath(__file__))
EXPERIMENT = os.path.join(BASE, "..")
FINAL_DIR = os.path.join(EXPERIMENT, "05_final_candidates")
SEED_FILE = os.path.join(FINAL_DIR, "final_candidates.csv")
OUTPUT_FILE = os.path.join(FINAL_DIR, "generated_molecules.csv")

TARGET_N = 778          # 보고서에 사용된 생성 분자 수
MUTATIONS_PER_MOL = 3   # 시드 1개당 적용할 돌연변이 횟수 범위 상한
RANDOM_SEED = 42

MW_MIN, MW_MAX = 200.0, 520.0


def mutate_selfies(selfies_str, alphabet, rng, n_mutations=1):
    """SELFIES 토큰 리스트에 치환/삽입/삭제 돌연변이 적용"""
    tokens = list(sf.split_selfies(selfies_str))
    for _ in range(n_mutations):
        if not tokens:
            return None
        op = rng.choice(["replace", "insert", "delete"])
        i = rng.randrange(len(tokens))
        if op == "replace":
            tokens[i] = rng.choice(alphabet)
        elif op == "insert":
            tokens.insert(i, rng.choice(alphabet))
        elif op == "delete" and len(tokens) > 3:
            tokens.pop(i)
    return "".join(tokens)


def descriptors(mol):
    return {
        "MW": Descriptors.MolWt(mol),
        "logP": Descriptors.MolLogP(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
        "TPSA": Descriptors.TPSA(mol),
    }


def lipinski_violations(d):
    v = 0
    if d["MW"] > 500: v += 1
    if d["logP"] > 5: v += 1
    if d["HBD"] > 5: v += 1
    if d["HBA"] > 10: v += 1
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true",
                    help="기존 generated_molecules.csv를 덮어쓴다")
    ap.add_argument("--n", type=int, default=TARGET_N)
    ap.add_argument("--seed", type=int, default=RANDOM_SEED)
    args = ap.parse_args()

    if os.path.exists(OUTPUT_FILE) and not args.force:
        print(f"이미 존재: {OUTPUT_FILE}")
        print("재생성하려면 --force 를 붙이세요. (보고서에 쓰인 분자 집합이 바뀝니다)")
        return

    rng = random.Random(args.seed)

    seeds = pd.read_csv(SEED_FILE)
    seed_smiles = seeds["canonical_smiles"].tolist()
    print(f"Seeds: {len(seed_smiles)} final candidates")

    # 시드 SELFIES + 알파벳 구성
    seed_selfies, seed_fps = [], []
    for smi in seed_smiles:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            seed_selfies.append(sf.encoder(Chem.MolToSmiles(mol)))
        except Exception:
            continue
        seed_fps.append(AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048))

    alphabet = sorted(sf.get_alphabet_from_selfies(seed_selfies) |
                      sf.get_semantic_robust_alphabet())
    print(f"SELFIES alphabet: {len(alphabet)} tokens")

    # PAINS 카탈로그
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog(params)

    seen = set(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in seed_smiles
               if Chem.MolFromSmiles(s))
    records = []
    attempts = 0
    max_attempts = args.n * 400

    print(f"Generating (target {args.n})...")
    while len(records) < args.n and attempts < max_attempts:
        attempts += 1
        parent = rng.choice(seed_selfies)
        mutated = mutate_selfies(parent, alphabet, rng,
                                 n_mutations=rng.randint(1, MUTATIONS_PER_MOL))
        if mutated is None:
            continue
        try:
            smi = sf.decoder(mutated)
        except Exception:
            continue
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None or mol.GetNumAtoms() < 10:
            continue

        canon = Chem.MolToSmiles(mol)
        if canon in seen:
            continue

        d = descriptors(mol)
        if not (MW_MIN <= d["MW"] <= MW_MAX):
            continue
        if lipinski_violations(d) > 1:
            continue
        if pains.HasMatch(mol):
            continue

        fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
        max_sim = max(DataStructs.TanimotoSimilarity(fp, f) for f in seed_fps)

        seen.add(canon)
        records.append({"smiles": canon, **d, "max_sim_to_candidates": round(max_sim, 6)})
        if len(records) % 100 == 0:
            print(f"  {len(records)}/{args.n}  (attempts: {attempts})")

    df = pd.DataFrame(records)
    df.to_csv(OUTPUT_FILE, index=False)

    print(f"\n=== SELFIES Generation Summary ===")
    print(f"Attempts: {attempts}, accepted: {len(df)} ({len(df)/max(attempts,1)*100:.1f}%)")
    print(f"MW:   {df['MW'].min():.1f} - {df['MW'].max():.1f}")
    print(f"logP: {df['logP'].min():.2f} - {df['logP'].max():.2f}")
    print(f"Novel (Tanimoto < 0.4): {(df['max_sim_to_candidates'] < 0.4).sum()} "
          f"({(df['max_sim_to_candidates'] < 0.4).mean()*100:.0f}%)")
    print(f"Output: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
