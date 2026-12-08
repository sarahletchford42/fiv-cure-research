#!/bin/bash
set -e
source /workspace/molmodel/env.sh
cd /workspace/molmodel/mutant
for v in WT I37V V59I I37V_V59I 6s98S; do
  if [ ! -f rec_${v}.pdbqt ]; then
    mk_prepare_receptor.py --read_pdb rec_${v}.pdb -o rec_${v} -p \
      --box_enveloping /workspace/molmodel/docking/ligand_xtal.pdb --padding 8 \
      --charge_model gasteiger --compute_charges --default_altloc A > prep_${v}.log 2>&1
  fi
done
echo PREP_DONE
for v in WT I37V V59I I37V_V59I 6s98S; do
  for L in indinavir saquinavir darunavir lopinavir TL3; do
    out=dock_${v}_${L}
    [ -f ${out}.log ] && continue
    vina --receptor rec_${v}.pdbqt --ligand /workspace/molmodel/hivpi/${L}.pdbqt \
      --config /workspace/molmodel/docking/box_tight.txt --out ${out}.pdbqt \
      --exhaustiveness 16 --num_modes 9 --seed 42 --cpu 8 > ${out}.log 2>&1
    echo "done ${v} ${L}"
  done
done
echo ALL_DONE
