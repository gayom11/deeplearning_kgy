#!/bin/bash
# REINVENT 생성물 GNINA 재도킹
# 조건은 1차 도킹(experiment/03_docking/run_gnina.sh)과 동일하게 맞춘다.
# 하나라도 다르면 CNN affinity 비교가 성립하지 않는다.
set -e

BASE="/mnt/c/Users/KKY/deeplearning_kgy/experiment"
DOCK="$BASE/03_docking"
OUT="$BASE/06_generation/docking"

echo "=== GNINA Docking — REINVENT 생성물 100개 ==="
echo "Receptor : 3OG7 (rec.pdb)"
echo "Autobox  : crystal_ligand.pdb (Vemurafenib 결합 부위) +4 A"
echo ""

docker run --rm \
    -v "$DOCK":/rec \
    -v "$OUT":/scr \
    gnina/gnina \
    gnina \
    -r /rec/rec.pdb \
    -l /scr/reinvent_ligands.sdf \
    --autobox_ligand /rec/crystal_ligand.pdb \
    --autobox_add 4 \
    -o /scr/reinvent_docked.sdf \
    --exhaustiveness 8 \
    --num_modes 3 \
    --cpu 6 \
    --seed 42 \
    2>&1 | tee /scr/gnina_reinvent_log.txt

echo ""
echo "=== 완료 ==="
echo "출력: $OUT/reinvent_docked.sdf"
