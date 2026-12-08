"""Composite receptor: HOLO-refined 4PA1 crystal CCD inside the 6PUW intasome context.
Same recipe as the Nov30 build.pml / Nov25 build_composite_holo.py."""
from pymol import cmd
cmd.load('results/holo/4PA1_holo_refined.pdb','fivx')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.remove('solvent')
cmd.remove('hiv and resn KLQ')                             # remove crystal bictegravir
cmd.remove('hiv and chain A and polymer and resi 50-212')  # remove HIV CCD (keep its 2 Mg in chain A)
cmd.alter('fivx','chain="A"')
cmd.alter('fivx','segi="FIV"')
cmd.create('composite','fivx or hiv')
cmd.save('data/holo/4PA1_holo_in_6PUW_context.pdb','composite')
print('composite atoms:',cmd.count_atoms('composite'))
print('clash <2.0A FIV-vs-rest:',cmd.count_atoms('hiv within 2.0 of fivx'))
print('MG kept:',cmd.count_atoms('composite and resn MG'))
