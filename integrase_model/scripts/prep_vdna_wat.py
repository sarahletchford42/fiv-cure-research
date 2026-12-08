"""Add the 6PUW first-shell Mg2+ waters (crystal HOH within 3.0 A of either Mg)
to the prepped viral-DNA system, as explicit TIP3P solute waters."""
import sys, numpy as np
from pdbfixer import PDBFixer
from openmm.app import PDBFile, Modeller
src,out=sys.argv[1],sys.argv[2]
PUW='/workspace/molmodel/integrase/data/6PUW.pdb'
L=[l for l in open(PUW) if l.startswith(('ATOM','HETATM')) and l[16] in (' ','A')]
def x(l): return np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
mg=[x(l) for l in L if l[17:20].strip()=='MG' and l[21]=='A']
keep=[l for l in L if l[17:20].strip()=='HOH' and min(np.linalg.norm(x(l)-m) for m in mg)<=3.0]
print('first-shell waters kept:',[(l[21],l[22:26].strip(),round(float(min(np.linalg.norm(x(l)-m) for m in mg)),2)) for l in keep])
open('data/vdna/mg_shell_waters.pdb','w').write(''.join(l[:21]+'W'+l[22:] for l in keep)+'END\n')
fx=PDBFixer(filename='data/vdna/mg_shell_waters.pdb')
fx.findMissingResidues(); fx.missingResidues={}
fx.findMissingAtoms(); fx.addMissingAtoms(); fx.addMissingHydrogens(7.0)
PDBFile.writeFile(fx.topology,fx.positions,open('data/vdna/mg_shell_watersH.pdb','w'),keepIds=True)
p=PDBFile(src); w=PDBFile('data/vdna/mg_shell_watersH.pdb')
mod=Modeller(p.topology,p.positions); mod.add(w.topology,w.positions)
PDBFile.writeFile(mod.topology,mod.positions,open(out,'w'),keepIds=True)
print('wrote',out,mod.topology.getNumAtoms(),'atoms')
