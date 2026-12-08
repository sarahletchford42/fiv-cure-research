"""Triad geometry of the FIV IN CCD model (aligned into the 6PUW frame) + Mg transplant sanity + box center."""
import numpy as np, json
def load(pdb):
    at=[]
    for l in open(pdb):
        if l.startswith(('ATOM','HETATM')):
            at.append((l[21],int(l[22:26]),l[17:20].strip(),l[12:16].strip(),
                       np.array([float(l[30+8*i:38+8*i]) for i in range(3)])))
    return at
M=load('data/FIV_CCD_aligned6PUW.pdb')
H=load('/workspace/molmodel/integrase/data/6PUW.pdb')
def cbx(at,resi,ch='A'):
    return [(a[3],a[4]) for a in at if a[0]==ch and a[1]==resi and a[3] in ('OD1','OD2','OE1','OE2')]
def nm(at,resi,ch='A'):
    s={a[2] for a in at if a[0]==ch and a[1]==resi}
    return s
triad=[66,118,154]; htriad=[64,116,152]
out={'model_triad_residues':{r:sorted(nm(M,r)) for r in triad},
     'hiv_triad_residues':{r:sorted(nm(H,r)) for r in htriad}}
def mind(A,B): return round(float(min(np.linalg.norm(x-y) for _,x in A for _,y in B)),2)
out['model_carboxylate_min_dists']={f'D66-D118':mind(cbx(M,66),cbx(M,118)),
                                   f'D66-E154':mind(cbx(M,66),cbx(M,154)),
                                   f'D118-E154':mind(cbx(M,118),cbx(M,154))}
def cg(at,resi,ch='A'):
    return [a[4] for a in at if a[0]==ch and a[1]==resi and a[3] in ('CG','CD')][0]
out['model_CG_CD_dists']={'D66-D118':round(float(np.linalg.norm(cg(M,66)-cg(M,118))),2),
                          'D66-E154':round(float(np.linalg.norm(cg(M,66)-cg(M,154))),2),
                          'D118-E154':round(float(np.linalg.norm(cg(M,118)-cg(M,154))),2)}
# how close is each model triad carboxylate to its HIV-1 equivalent after superposition
out['model_vs_HIV_triad_carboxylate_offset']={f'{a}->{b}':mind(cbx(M,a),cbx(H,b)) for a,b in zip(triad,htriad)}
out['model_vs_HIV_triad_CA_offset']={f'{a}->{b}':round(float(np.linalg.norm(
    [x[4] for x in M if x[0]=='A' and x[1]==a and x[3]=='CA'][0]-
    [x[4] for x in H if x[0]=='A' and x[1]==b and x[3]=='CA'][0])),2) for a,b in zip(triad,htriad)}
# Mg transplanted from 6PUW: distance to model triad carboxylates
mg=[a[4] for a in load('data/MG_from_6PUW_chainA.pdb')]
out['transplanted_Mg_to_model_triad']={r:[round(float(min(np.linalg.norm(m-x) for _,x in cbx(M,r))),2) for m in mg] for r in triad}
out['transplanted_Mg_to_HIV_triad']={r:[round(float(min(np.linalg.norm(m-x) for _,x in cbx(H,r))),2) for m in mg] for r in htriad}
# box center = centroid of triad carboxylate O atoms
pts=np.array([x for r in triad for _,x in cbx(M,r)])
c=pts.mean(0)
out['box_center']=[round(float(v),3) for v in c]
with open('results/box_fiv_model.txt','w') as fh:
    fh.write(f'center_x = {c[0]:.3f}\ncenter_y = {c[1]:.3f}\ncenter_z = {c[2]:.3f}\nsize_x = 24\nsize_y = 24\nsize_z = 24\n')
# also the yesterday box center (6PUW frame) for reference distance
yc=np.array([144.29,159.49,178.28]); out['dist_to_yesterday_box_center']=round(float(np.linalg.norm(c-yc)),2)
print(json.dumps(out,indent=2))
json.dump(out,open('results/model_triad_geometry.json','w'),indent=2)
