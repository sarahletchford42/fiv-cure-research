"""Positive/negative control for the release test: take the REAL HIV-1 intasome
CCD (6PUW chain A, resi 50-212) plus its own two Mg2+, renumber protein residues
+2 so the FIV numbering applies (FIV IN-local = HIV-1 6PUW resi + 2 in this
region, established 2026-11-25), and prep it exactly like the FIV models.
If the real crystal triad ALSO springs open under the identical protocol
(protein + 2 Mg, no viral DNA, no INSTI), the FIV result is not FIV-specific."""
from pdbfixer import PDBFixer
from openmm.app import PDBFile, Modeller
import io
lines=[]; mg=[]
for l in open('/workspace/molmodel/integrase/data/6PUW.pdb'):
    if l.startswith(('ATOM','HETATM')):
        if l[21]!='A': continue
        if l[16] not in (' ','A'): continue
        resn=l[17:20].strip()
        if resn=='MG':
            mg.append(l); continue
        if resn in ('HOH','KLQ'): continue
        try: ri=int(l[22:26])
        except ValueError: continue
        if not (50<=ri<=212): continue
        lines.append(l[:22]+f'{ri+2:4d}'+l[26:])
open('data/release/hiv_ccd_renum.pdb','w').write(''.join(lines)+'END\n')
open('data/release/hiv_mg.pdb','w').write(''.join(mg)+'END\n')
fx=PDBFixer(filename='data/release/hiv_ccd_renum.pdb')
fx.findMissingResidues(); fx.missingResidues={}
fx.findNonstandardResidues(); fx.replaceNonstandardResidues()
fx.removeHeterogens(False)
fx.findMissingAtoms(); fx.addMissingAtoms(); fx.addMissingHydrogens(7.0)
mod=Modeller(fx.topology,fx.positions)
mod.add(PDBFile('data/release/hiv_mg.pdb').topology, PDBFile('data/release/hiv_mg.pdb').positions)
PDBFile.writeFile(mod.topology,mod.positions,open('results/release/prep_hiv_mg.pdb','w'),keepIds=True)
print('prep_hiv_mg.pdb atoms',mod.topology.getNumAtoms())
