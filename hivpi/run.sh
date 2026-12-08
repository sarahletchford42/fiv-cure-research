set -e
source /workspace/molmodel/env.sh
cd /workspace/molmodel/hivpi
for n in darunavir lopinavir atazanavir saquinavir ritonavir indinavir nelfinavir tipranavir; do
  mk_prepare_ligand.py -i $n.sdf -o $n.pdbqt > $n.prep.log 2>&1 || echo "PREPFAIL $n"
done
cp /workspace/molmodel/docking/ligand.pdbqt TL3.pdbqt
for n in TL3 darunavir lopinavir atazanavir saquinavir ritonavir indinavir nelfinavir tipranavir; do
  [ -f $n.pdbqt ] || continue
  vina --receptor /workspace/molmodel/docking/fiv_rec.pdbqt --ligand $n.pdbqt \
    --config /workspace/molmodel/docking/box_tight.txt --out ${n}_out.pdbqt \
    --exhaustiveness 16 --num_modes 9 --seed 42 --cpu 8 > ${n}.vina.log 2>&1 || echo "DOCKFAIL $n"
  echo "done $n"
done
