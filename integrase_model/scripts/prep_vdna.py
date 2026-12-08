"""2026-11-26 viral-DNA release test, system prep.

Builds OpenMM-ready systems containing:
  HIV-1 control : 6PUW chain A CCD (resi 50-212, renumbered +2 to FIV numbering)
                  + its own two Mg2+ + the viral DNA end (chains E/F nucleotides
                  within DNA_CUT A of either Mg, whole residues, contiguous).
  FIV test      : the OmegaFold FIV CCD model superposed onto 6PUW chain A, with
                  the SAME DNA end + two Mg2+ transplanted into the FIV frame.

5'-cut nucleotides lose P/OP1/OP2 (PDBFixer then caps them with HO5').
"""
import sys, os, numpy as np
from pdbfixer import PDBFixer
from openmm.app import PDBFile, Modeller, ForceField

ROOT='/workspace/molmodel/integrase_model'
PUW='/workspace/molmodel/integrase/data/6PUW.pdb'
DNA_CUT=float(os.environ.get('DNA_CUT','18.0'))
os.makedirs(f'{ROOT}/data/vdna',exist_ok=True)
os.makedirs(f'{ROOT}/results/vdna',exist_ok=True)

def xyz(l): return np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])

prot=[]; mg=[]; klq=[]; dna={}
for l in open(PUW):
    if not l.startswith(('ATOM','HETATM')): continue
    if l[16] not in (' ','A'): continue
    ch=l[21]; rn=l[17:20].strip()
    if ch=='A' and rn=='MG': mg.append(l); continue
    if ch=='A' and rn=='KLQ': klq.append(l); continue
    if ch=='A' and rn not in ('HOH','ZN'):
        try: ri=int(l[22:26])
        except ValueError: continue
        if 50<=ri<=212: prot.append(l[:22]+f'{ri+2:4d}'+l[26:])
        continue
    if ch in 'EF' and rn in ('DA','DC','DG','DT'):
        dna.setdefault((ch,int(l[22:26])),[]).append(l)
mgxyz=[xyz(l) for l in mg]
keep={}
for k,ls in dna.items():
    d=min(np.linalg.norm(xyz(l)-m) for l in ls for m in mgxyz)
    if d<=DNA_CUT: keep[k]=d
# make contiguous per chain
sel=[]
for ch in 'EF':
    rs=sorted(r for (c,r) in keep if c==ch)
    if not rs: continue
    lo,hi=rs[0],rs[-1]
    sel += [(ch,r) for r in range(lo,hi+1) if (ch,r) in dna]
    print(f'DNA chain {ch}: {lo}-{hi} ({hi-lo+1} nt)')
dlines=[]
seen=set()
for ch,r in sel:
    first = (r==min(x for c,x in sel if c==ch))
    for l in dna[(ch,r)]:
        nm=l[12:16].strip()
        if first and nm in ("P","OP1","OP2","OP3"): continue
        dlines.append(l)
open(f'{ROOT}/data/vdna/hiv_dna_end.pdb','w').write(''.join(dlines)+'END\n')
open(f'{ROOT}/data/vdna/hiv_mg.pdb','w').write(''.join(mg)+'END\n')
open(f'{ROOT}/data/vdna/klq.pdb','w').write(''.join(klq)+'END\n')
open(f'{ROOT}/data/vdna/hiv_prot_renum.pdb','w').write(''.join(prot)+'END\n')
print('DNA nt kept:',len(sel),'atoms',len(dlines))

def fix(path,out):
    fx=PDBFixer(filename=path)
    fx.findMissingResidues(); fx.missingResidues={}
    fx.findNonstandardResidues(); fx.replaceNonstandardResidues()
    fx.removeHeterogens(False)
    fx.findMissingAtoms(); fx.addMissingAtoms(); fx.addMissingHydrogens(7.0)
    PDBFile.writeFile(fx.topology,fx.positions,open(out,'w'),keepIds=True)
    return out

def assemble(protein_pdb, out, with_dna=True, tag=''):
    p=PDBFile(fix(protein_pdb, out.replace('.pdb','_protH.pdb')))
    mod=Modeller(p.topology,p.positions)
    if with_dna:
        d=PDBFile(fix(f'{ROOT}/data/vdna/hiv_dna_end.pdb', f'{ROOT}/data/vdna/dna_endH_{tag}.pdb'))
        mod.add(d.topology,d.positions)
    m=PDBFile(f'{ROOT}/data/vdna/hiv_mg.pdb')
    mod.add(m.topology,m.positions)
    PDBFile.writeFile(mod.topology,mod.positions,open(out,'w'),keepIds=True)
    print(out, mod.topology.getNumAtoms(),'atoms')
    return out

if __name__=='__main__':
    which=sys.argv[1] if len(sys.argv)>1 else 'hiv'
    if which=='hiv':
        assemble(f'{ROOT}/data/vdna/hiv_prot_renum.pdb', f'{ROOT}/results/vdna/prep_hiv_dna.pdb', True,'hiv')
        assemble(f'{ROOT}/data/vdna/hiv_prot_renum.pdb', f'{ROOT}/results/vdna/prep_hiv_nodna.pdb', False,'hiv')
    else:
        assemble(f'{ROOT}/data/vdna/fiv_prot_aligned.pdb', f'{ROOT}/results/vdna/prep_fiv_dna.pdb', True,'fiv')
