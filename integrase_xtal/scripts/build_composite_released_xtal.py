"""2026-12-04: composite receptor from the RELEASED (restraint-free MD) FIV IN CCD
crystal structures, placed in the 6PUW intasome context. Same recipe as the Dec-1
build, EXCEPT the two Mg2+ come from the released structure itself, not from 6PUW."""
import sys
from pymol import cmd
tag = sys.argv[1]
src = 'results/release/%s/quench.pdb' % tag
cmd.load(src,'fivx')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.remove('solvent')
cmd.remove('hydrogens')
cmd.remove('hiv and resn KLQ')
cmd.remove('hiv and chain A and polymer and resi 50-212')
cmd.remove('hiv and resn MG')                     # released Mg replace 6PUW's
cmd.alter('fivx','chain="A"')
cmd.alter('fivx','segi="FIV"')
cmd.create('composite','fivx or hiv')
out = 'data/released/%s_in_6PUW_context.pdb' % tag
cmd.save(out,'composite')
print('composite atoms:',cmd.count_atoms('composite'))
print('clash <2.0A FIV-vs-rest:',cmd.count_atoms('hiv within 2.0 of fivx'))
print('MG kept:',cmd.count_atoms('composite and resn MG'))
print('out:',out)
