"""Add bictegravir (KLQ, GAFF2/AM1-BCC via openmmforcefields) to a prepped
viral-DNA system and verify the full system parameterises."""
import sys, numpy as np
from openmm.app import *
import openmm.unit as u
from openff.toolkit.topology import Molecule
from openmmforcefields.generators import GAFFTemplateGenerator
src,out=sys.argv[1],sys.argv[2]
mol=Molecule.from_file('data/vdna/KLQ_bictegravir.sdf')
print('ligand net charge',mol.total_charge)
top=mol.to_topology().to_openmm()
for r in top.residues(): r.name='KLQ'
pos=mol.conformers[0].to_openmm()
pdb=PDBFile(src)
mod=Modeller(pdb.topology,pdb.positions)
mod.add(top,pos)
# crystal check
xl=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open('data/vdna/klq.pdb') if l.startswith('HETATM')])
pl=np.asarray(pos.value_in_unit(u.angstrom))
print('ligand centroid vs 6PUW KLQ centroid offset (A):',round(float(np.linalg.norm(pl[[a.atomic_number>1 for a in mol.atoms]].mean(0)-xl.mean(0))),3))
ff=ForceField('amber14/protein.ff14SB.xml','amber14/DNA.OL15.xml','amber14/tip3p.xml','implicit/obc2.xml')
gaff=GAFFTemplateGenerator(molecules=mol, forcefield='gaff-2.11', cache='data/vdna/gaff_klq_cache.json')
print('GAFF version',gaff.forcefield)
ff.registerTemplateGenerator(gaff.generator)
s=ff.createSystem(mod.topology,nonbondedMethod=CutoffNonPeriodic,nonbondedCutoff=1.2*u.nanometer,constraints=HBonds,hydrogenMass=2.0*u.amu,soluteDielectric=1.0,solventDielectric=78.5)
print('system ok',s.getNumParticles())
PDBFile.writeFile(mod.topology,mod.positions,open(out,'w'),keepIds=True)
print('wrote',out)
