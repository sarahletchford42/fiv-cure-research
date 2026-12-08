"""Measure DDE catalytic triad inter-carboxylate distances in the two crystal surrogates."""
import numpy as np, json
def load(pdb):
    at={}
    for l in open(pdb):
        if l.startswith(('ATOM','HETATM')):
            key=(l[21],int(l[22:26]),l[17:20].strip(),l[12:16].strip())
            at[key]=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
    return at
def carbox(at,ch,resi):
    # carboxylate O atoms of Asp/Glu
    out=[(k,v) for k,v in at.items() if k[0]==ch and k[1]==resi and k[3] in ('OD1','OD2','OE1','OE2')]
    return out
def mindist(at,ch,a,b):
    A=carbox(at,ch,a); B=carbox(at,ch,b)
    if not A or not B: return None
    return round(min(np.linalg.norm(x-y) for _,x in A for _,y in B),2)
def cg(at,ch,resi):
    for n in ('CG','CD'):
        k=(ch,resi,None,None)
    cands=[v for k,v in at.items() if k[0]==ch and k[1]==resi and k[3] in ('CG','CD')]
    return cands[0] if cands else None
res={}
for tag,pdb,ch,triad in [('HIV1_6PUW','/workspace/molmodel/integrase/data/6PUW.pdb','A',(64,116,152)),
                         ('PFV_3S3M','/workspace/molmodel/integrase/data/3S3M.pdb','A',(128,185,221))]:
    at=load(pdb)
    names=[[k[2] for k in at if k[0]==ch and k[1]==r][:1] for r in triad]
    d={}
    d['residues']=[f'{n[0] if n else "?"}{r}' for n,r in zip(names,triad)]
    d['carboxylate_min_dists']={f'{triad[i]}-{triad[j]}':mindist(at,ch,triad[i],triad[j]) for i,j in [(0,1),(0,2),(1,2)]}
    cgs=[cg(at,ch,r) for r in triad]
    if all(c is not None for c in cgs):
        d['CG_CD_dists']={f'{triad[i]}-{triad[j]}':round(float(np.linalg.norm(cgs[i]-cgs[j])),2) for i,j in [(0,1),(0,2),(1,2)]}
    # Mg distances
    mg=[v for k,v in at.items() if k[2]=='MG' and k[0]==ch]
    if mg:
        d['Mg_to_triad_min']={f'{triad[i]}':round(float(min(np.linalg.norm(m-x) for m in mg for _,x in carbox(at,ch,triad[i]))),2) for i in range(3)}
    res[tag]=d
print(json.dumps(res,indent=2))
json.dump(res,open('results/crystal_triad_geometry.json','w'),indent=2)
