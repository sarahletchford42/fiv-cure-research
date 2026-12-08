"""Composite receptor with the RELEASED (restraint-free relaxed) FIV CCD.
Same recipe as build_composite_holo.py, except the two Mg2+ are the RELEASED
ones (they moved during the free relaxation), not 6PUW's.
Usage: pymol -cq scripts/build_composite_release.py -- <run_tag>"""
import sys, os
from pymol import cmd
tag=sys.argv[1]
src=f'results/release/{tag}/quench.pdb'
outpdb=f'data/release/FIV_CCD_{tag}_in_6PUW_context.pdb'
outqt=f'data/release/receptor_composite_{tag}.pdbqt'
os.makedirs('data/release',exist_ok=True)
cmd.load(src,'rel')
cmd.remove('rel and hydro')
cmd.create('fivccd','rel and polymer')
cmd.create('relmg','rel and resn MG')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.remove('solvent')
cmd.remove('hiv and resn KLQ')                              # crystal bictegravir out
cmd.remove('hiv and chain A and polymer and resi 50-212')   # HIV CCD out
cmd.remove('hiv and resn MG')                               # 6PUW metals out (released ones used)
cmd.alter('fivccd','chain="A"'); cmd.alter('fivccd','segi="FIV"')
cmd.alter('relmg','chain="A"'); cmd.alter('relmg','segi="FIV"')
cmd.create('composite','fivccd or relmg or hiv')
cmd.save(outpdb,'composite')
print('composite atoms:',cmd.count_atoms('composite'),'MG:',cmd.count_atoms('composite and resn MG'))
print('clash <2.0A FIV-vs-HIV-context:',cmd.count_atoms('hiv within 2.0 of fivccd'))
