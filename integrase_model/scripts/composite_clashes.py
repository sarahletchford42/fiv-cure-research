"""List atom pairs <2.0 A between the FIV model (segi FIV) and retained 6PUW atoms in the composite receptor."""
import numpy as np, json
def load(p):
    out=[]
    for l in open(p):
        if l.startswith(('ATOM','HETATM')):
            out.append((l[21],int(l[22:26]),l[17:20].strip(),l[12:16].strip(),l[72:76].strip(),
                        np.array([float(l[30+8*i:38+8*i]) for i in range(3)])))
    return out
A=load('data/FIV_CCD_in_6PUW_context.pdb')
fiv=[a for a in A if a[4]=='FIV']; oth=[a for a in A if a[4]!='FIV']
F=np.array([a[5] for a in fiv]); O=np.array([a[5] for a in oth])
d=np.linalg.norm(F[:,None,:]-O[None,:,:],axis=2); i,j=np.where(d<2.0)
c=np.array([143.450,164.248,178.273]); rows=[]
for a,b in zip(i,j):
    rows.append(dict(fiv_resi=fiv[a][1],fiv_atom=fiv[a][3],other=f'{oth[b][0]}/{oth[b][2]}{oth[b][1]}',
                     other_atom=oth[b][3],dist=round(float(d[a,b]),2),
                     fiv_atom_dist_from_box_center=round(float(np.linalg.norm(F[a]-c)),1)))
json.dump(dict(n_pairs=len(rows),pairs=rows),open('results/composite_clashes.json','w'),indent=2)
print('clash pairs <2.0 A:',len(rows))
print('min dist from box center among clashing FIV atoms:',min(r['fiv_atom_dist_from_box_center'] for r in rows))
