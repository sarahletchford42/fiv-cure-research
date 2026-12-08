"""Did the restraints hold? In-frame (no superposition) RMSDs for the vDNA runs."""
import json, glob, os, numpy as np
BB=['N','CA','C','O']; DNABB=['P','OP1','OP2',"O5'","C5'","C4'","C3'","O3'"]
def load(p):
    at={}
    for l in open(p):
        if not l.startswith(('ATOM','HETATM')): continue
        n=l[12:16].strip()
        if n.startswith('H') or l[76:78].strip()=='H': continue
        at[(l[21],l[22:26].strip(),n,l[17:20].strip())]=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
    return at
def rmsd(a,b,filt):
    k=[x for x in a if x in b and filt(x)]
    if not k: return None,0
    d=np.array([a[x]-b[x] for x in k]); return round(float(np.sqrt((d**2).sum()/len(k))),3),len(k)
DNAR={'DA','DC','DG','DT'}
out={}
for sd in sorted(glob.glob('results/vdna/*/quench.pdb')):
    tag=os.path.basename(os.path.dirname(sd))
    s=json.load(open(f'results/vdna/{tag}/summary.json'))
    ref=load(s['pdb_in']); q=load(sd)
    e={}
    e['protein_bb_rmsd'],e['n_pbb']=rmsd(q,ref,lambda x: x[3] not in DNAR and x[2] in BB)
    e['dna_bb_rmsd'],e['n_dbb']=rmsd(q,ref,lambda x: x[3] in DNAR and x[2] in DNABB)
    e['dna_all_rmsd'],_=rmsd(q,ref,lambda x: x[3] in DNAR)
    e['triad_sc_rmsd'],_=rmsd(q,ref,lambda x: x[3] in ('ASP','GLU') and x[1] in ('66','118','154') and x[2] in ('CB','CG','CD','OD1','OD2','OE1','OE2'))
    out[tag]=e
    print(tag,e)
json.dump(out,open('results/vdna/restraint_check.json','w'),indent=1)
