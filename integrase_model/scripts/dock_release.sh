#!/bin/bash
# Re-dock the four INSTIs into the released-state composite receptor.
# IDENTICAL settings to 2026-11-24/25: 24 A box at results/box_fiv_model.txt,
# exhaustiveness 32, num_modes 9, seed 42.
set -e
TAG=$1
cd /workspace/molmodel/integrase_model
REC=data/release/receptor_composite_${TAG}.pdbqt
OUT=results/release/dock_${TAG}_e32
mkdir -p $OUT
for d in dolutegravir bictegravir raltegravir cabotegravir; do
  vina --receptor $REC --ligand /workspace/molmodel/integrase/data/${d}.pdbqt \
       --config results/box_fiv_model.txt --exhaustiveness 32 --num_modes 9 --seed 42 \
       --cpu 4 --out $OUT/${d}_out.pdbqt > $OUT/${d}.log 2>&1
  echo "$d: $(grep -A3 '^   1 ' $OUT/${d}.log | head -1)"
done
