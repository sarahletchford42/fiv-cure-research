"""Reference triad/Mg geometry, same metric definitions as run_release.py, for:
   apo Nov24 model, restrained-holo model (today's start), HIV-1 6PUW crystal,
   PFV 3S3M crystal."""
import numpy as np, json, sys
CARB={'ASP':['OD1','OD2'],'GLU':['OE1','OE2']}
def chi_atoms(resn):
    return [('N','CA','CB','CG'),('CA','CB','CG','OD1')] if resn=='ASP' else \
           [('N','CA','CB','CG'),('CA','CB','CG','CD'),('CB','CG','CD','OE1')]
def dihedral(p0,p1,p2,p3):
    b0=p0-p1; b1=p2-p1; b2=p3-p2; b1=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
    return round(float(np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w)))),1)
def load(path,chain=None):
    at={}; mg=[]
    for l in open(path):
        if not l.startswith(('ATOM','HETATM')): continue
        ch=l[21]; resn=l[17:20].strip(); name=l[12:16].strip()
        if chain and ch!=chain: continue
        xyz=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
        if resn=='MG': mg.append(xyz); continue
        try: ri=int(l[22:26])
        except ValueError: continue
        if l[16] not in (' ','A'): continue   # altloc
        at[(ri,name)]=xyz
    return at,mg
def metrics(path,triad,chain=None,label=''):
    at,mg=load(path,chain)
    cx={}
    for r,resn in triad.items():
        cx[r]=[at[(r,n)] for n in CARB[resn] if (r,n) in at]
    keys=list(triad)
    out={'label':label,'file':path}
    nm={keys[0]:'A',keys[1]:'B',keys[2]:'C'}
    for i,j in [(0,1),(0,2),(1,2)]:
        a,b=keys[i],keys[j]
        out[f'd_{nm[a]}{nm[b]}_({a}-{b})']=round(float(min(np.linalg.norm(x-y) for x in cx[a] for y in cx[b])),3)
    for k,m in enumerate(mg[:2]):
        for r in keys:
            out[f'Mg{k+1}_{r}']=round(float(min(np.linalg.norm(m-x) for x in cx[r])),3)
    if len(mg)>=2: out['Mg1_Mg2']=round(float(np.linalg.norm(mg[0]-mg[1])),3)
    out['n_Mg_in_selection']=len(mg)
    for r,resn in triad.items():
        for j,q in enumerate(chi_atoms(resn)):
            if all((r,n) in at for n in q):
                out[f'chi{j+1}_{r}']=dihedral(*[at[(r,n)] for n in q])
    return out
FIV={66:'ASP',118:'ASP',154:'GLU'}
res=[]
res.append(metrics('results/release/prep_holo_mg.pdb',FIV,label='restrained HOLO (2026-11-25 start, +2 Mg from 6PUW)'))
res.append(metrics('results/release/prep_apo_mg.pdb',FIV,label='APO OmegaFold model (2026-11-24, +2 Mg transplanted)'))
res.append(metrics('/workspace/molmodel/integrase/data/6PUW.pdb',{64:'ASP',116:'ASP',152:'GLU'},chain='A',label='HIV-1 intasome crystal 6PUW chain A (D64/D116/E152)'))
res.append(metrics('/workspace/molmodel/integrase/data/3S3M.pdb',{128:'ASP',185:'ASP',221:'GLU'},chain='A',label='PFV intasome crystal 3S3M chain A (D128/D185/E221)'))
json.dump(res,open('results/release/reference_geometry.json','w'),indent=1)
print(json.dumps(res,indent=1))
