"""Triad carboxylate geometry + Mg coordination, before (apo 4PA1) vs after (holo refined),
vs the two holo crystal references. Also quantifies how far E154 moved."""
import numpy as np, json
def load(pdb):
    at={}
    for l in open(pdb):
        if l.startswith(('ATOM','HETATM')):
            key=(l[21],int(l[22:26]),l[17:20].strip(),l[12:16].strip())
            at[key]=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
    return at
def carbox(at,ch,resi):
    return [v for k,v in at.items() if k[0]==ch and k[1]==resi and k[3] in ('OD1','OD2','OE1','OE2')]
def mindist(at,ch,a,b):
    A=carbox(at,ch,a);B=carbox(at,ch,b)
    if not A or not B: return None
    return round(float(min(np.linalg.norm(x-y) for x in A for y in B)),2)
def cg(at,ch,resi):
    c=[v for k,v in at.items() if k[0]==ch and k[1]==resi and k[3] in ('CG','CD') ]
    # prefer CG for Asp, CD(central C) for Glu carboxylate
    return c
def cgcd_dist(at,ch,a,b):
    # use the carboxylate carbon: CG for Asp, CD for Glu
    def ccarb(r):
        for nm in ('CD','CG'):
            k=[v for k,v in at.items() if k[0]==ch and k[1]==r and k[3]==nm]
            # Glu carboxylate C is CD; Asp is CG. Pick CD if Glu else CG
        return None
    return None

def triad(at,ch,t):
    return {f'{t[0]}-{t[1]}':mindist(at,ch,t[0],t[1]),
            f'{t[0]}-{t[2]}':mindist(at,ch,t[0],t[2]),
            f'{t[1]}-{t[2]}':mindist(at,ch,t[1],t[2])}
def mg_coord(at,ch,t,mgfile=None):
    if mgfile:
        mg=[v for k,v in load(mgfile).items() if k[3]=='MG']
    else:
        mg=[v for k,v in at.items() if k[3]=='MG']
    d={}
    for r in t:
        O=carbox(at,ch,r)
        if O and mg:
            per=sorted(round(float(min(np.linalg.norm(m-o) for o in O)),2) for m in mg)
            d[str(r)]=per
    return d

MG='/workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb'
res={}
apo=load('data/4PA1_aligned6PUW.pdb')
holo=load('results/holo/4PA1_holo_refined.pdb')
res['apo_4PA1']={'carboxylate_min':triad(apo,'A',(66,118,154)),
                 'Mg_coord_transplanted':mg_coord(apo,'A',(66,118,154),MG)}
res['holo_refined_4PA1']={'carboxylate_min':triad(holo,'A',(66,118,154)),
                          'Mg_coord_transplanted':mg_coord(holo,'A',(66,118,154),MG)}
# crystal references
hiv=load('/workspace/molmodel/integrase/data/6PUW.pdb')
pfv=load('/workspace/molmodel/integrase/data/3S3M.pdb')
res['HIV1_6PUW']={'carboxylate_min':triad(hiv,'A',(64,116,152)),'Mg_coord':mg_coord(hiv,'A',(64,116,152))}
res['PFV_3S3M']={'carboxylate_min':triad(pfv,'A',(128,185,221)),'Mg_coord':mg_coord(pfv,'A',(128,185,221))}

# how far E154 moved (carboxylate O atoms & CD)
def atom(at,ch,r,nm):
    k=[v for k,v in at.items() if k[0]==ch and k[1]==r and k[3]==nm]
    return k[0] if k else None
e154={}
for nm in ('CA','CB','CG','CD','OE1','OE2'):
    a=atom(apo,'A',154,nm);h=atom(holo,'A',154,nm)
    if a is not None and h is not None:
        e154[nm]=round(float(np.linalg.norm(a-h)),2)
# carboxylate centroid displacement
ao=carbox(apo,'A',154);ho=carbox(holo,'A',154)
e154['carboxylate_centroid_shift']=round(float(np.linalg.norm(np.mean(ao,0)-np.mean(ho,0))),2)
res['E154_displacement_apo_to_holo_A']=e154
print(json.dumps(res,indent=2))
json.dump(res,open('results/holo/geom_xtal.json','w'),indent=2)
