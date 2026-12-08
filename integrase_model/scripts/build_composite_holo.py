"""Composite receptor with the HOLO-refined FIV CCD, same recipe as build_composite.pml."""
from pymol import cmd
cmd.load('results/holo/FIV_CCD_holo_refined.pdb','fivccd')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.remove('solvent')
cmd.remove('hiv and resn KLQ')                       # remove crystal bictegravir
cmd.remove('hiv and chain A and polymer and resi 50-212')  # remove HIV CCD (keep its Mg in chain A)
cmd.alter('fivccd','chain="A"')
cmd.alter('fivccd','segi="FIV"')
cmd.create('composite','fivccd or hiv')
cmd.save('data/holo/FIV_CCD_holo_in_6PUW_context.pdb','composite')
print('composite atoms:',cmd.count_atoms('composite'))
print('clash <2.0A FIV-vs-rest:',cmd.count_atoms('hiv within 2.0 of fivccd'))
print('MG kept:',cmd.count_atoms('composite and resn MG'))
