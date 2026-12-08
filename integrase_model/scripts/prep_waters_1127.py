"""2026-11-27  Add the 6PUW first-shell Mg2+ waters (crystal HOH with any atom
within 3.0 A of either Mg2+) to a prepped system, as explicit TIP3P waters that
are part of the solute (OBC2 implicit solvent kept for the bulk).

Usage: python scripts/prep_waters_1127.py <in.pdb> <out.pdb>
Verification of which waters qualify is printed and written to
data/waters/first_shell_waters.json.  Everything here is a computational
PREDICTION / model-building step, not a measurement.
"""
import sys, json, numpy as np
from pdbfixer import PDBFixer
from openmm.app import PDBFile, Modeller

PUW='/workspace/molmodel/integrase/data/6PUW.pdb'
src,out=sys.argv[1],sys.argv[2]
L=[l for l in open(PUW) if l.startswith(('ATOM','HETATM')) and l[16] in (' ','A')]
def x(l): return np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
mgl=[l for l in L if l[17:20].strip()=='MG' and l[21]=='A']
mg=[x(l) for l in mgl]
print('Mg2+ from 6PUW chain A:',[(l[22:26].strip(),tuple(round(v,3) for v in x(l))) for l in mgl])
print('Mg-Mg =',round(float(np.linalg.norm(mg[0]-mg[1])),3),'A')
rec=[]
keep=[]
for l in L:
    if l[17:20].strip()!='HOH': continue
    d=[float(np.linalg.norm(x(l)-m)) for m in mg]
    if min(d)<=3.0:
        keep.append(l)
        rec.append({'chain':l[21],'resseq':l[22:26].strip(),'atom':l[12:16].strip(),
                    'd_Mg301':round(d[0],3),'d_Mg302':round(d[1],3),
                    'nearest_Mg':'301' if d[0]<d[1] else '302','d_min':round(min(d),3)})
print('first-shell waters kept (<=3.0 A of either Mg):')
for r in rec: print('  ',r)
json.dump({'source':PUW,'cutoff_A':3.0,'waters':rec,
           'MgMg_A':round(float(np.linalg.norm(mg[0]-mg[1])),3)},
          open('data/waters/first_shell_waters.json','w'),indent=1)
open('data/waters/mg_shell_waters.pdb','w').write(''.join(l[:21]+'W'+l[22:] for l in keep)+'END\n')
fx=PDBFixer(filename='data/waters/mg_shell_waters.pdb')
fx.findMissingResidues(); fx.missingResidues={}
fx.findMissingAtoms(); fx.addMissingAtoms(); fx.addMissingHydrogens(7.0)
PDBFile.writeFile(fx.topology,fx.positions,open('data/waters/mg_shell_watersH.pdb','w'),keepIds=True)
p=PDBFile(src); w=PDBFile('data/waters/mg_shell_watersH.pdb')
mod=Modeller(p.topology,p.positions); mod.add(w.topology,w.positions)
PDBFile.writeFile(mod.topology,mod.positions,open(out,'w'),keepIds=True)
print('wrote',out,mod.topology.getNumAtoms(),'atoms (input had',p.topology.getNumAtoms(),')')
