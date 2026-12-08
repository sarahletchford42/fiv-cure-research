"""Mg2+ chelation + pocket contacts of top poses in the FIV CCD model receptors."""
import numpy as np, json, os
def poses(f):
    mods=[];cur=[]
    for l in open(f):
        if l.startswith('MODEL'): cur=[]
        elif l.startswith('ENDMDL'): mods.append(np.array(cur))
        elif l.startswith(('ATOM','HETATM')) and l[77:79].strip()!='HD':
            cur.append([float(l[30+8*i:38+8*i]) for i in range(3)])
    return mods
def rec(p):
    out=[]
    for l in open(p):
        if l.startswith(('ATOM','HETATM')):
            out.append((f'{l[21]}/{l[17:20].strip()}{int(l[22:26])}', l[12:16].strip(),
                        np.array([float(l[30+8*i:38+8*i]) for i in range(3)])))
    return out
sets={'FIV_model_isolatedCCD':('data/FIV_CCD_plus2Mg.pdb','results/dock_e32/{}_out.pdbqt'),
      'FIV_model_composite':('data/FIV_CCD_in_6PUW_context.pdb','results/dock_composite_e32/{}_out.pdbqt')}
summary={}
for tag,(r,patt) in sets.items():
    ra=rec(r)
    mg=[(n,x) for n,an,x in ra if an=='MG']
    for drug in ['dolutegravir','bictegravir','raltegravir','cabotegravir']:
        p=poses(patt.format(drug))[0]
        mgd=sorted(round(float(min(np.linalg.norm(p-x,axis=1))),2) for n,x in mg)
        near=sorted({n for n,an,x in ra if min(np.linalg.norm(p-x,axis=1))<4.5})
        summary[f'{tag}:{drug}']={'Mg_min_dists':mgd,
            'Mg_both_chelated_<2.6A': all(d<2.6 for d in mgd) if mgd else None,
            'contacts_<4.5A':near}
print(json.dumps(summary,indent=2)[:4000])
json.dump(summary,open('results/pose_contacts_model.json','w'),indent=2)
