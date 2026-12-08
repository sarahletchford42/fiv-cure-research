"""Mg2+ chelation + pocket contacts of top poses in the HOLO composite receptor.
Same method as pose_analysis.py (Nov 24)."""
import numpy as np, json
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
ra=rec('data/holo/FIV_CCD_holo_in_6PUW_context.pdb')
mg=[(n,x) for n,an,x in ra if an=='MG']
summary={}
for drug in ['dolutegravir','bictegravir','raltegravir','cabotegravir']:
    allp=poses('results/holo/dock_composite_e32/{}_out.pdbqt'.format(drug))
    p=allp[0]
    mgd=sorted(round(float(min(np.linalg.norm(p-x,axis=1))),2) for n,x in mg)
    near=sorted({n for n,an,x in ra if min(np.linalg.norm(p-x,axis=1))<4.5})
    # scan all poses for any that chelate both <2.6
    chel=[]
    for i,pp in enumerate(allp):
        dd=sorted(float(min(np.linalg.norm(pp-x,axis=1))) for n,x in mg)
        if all(d<2.6 for d in dd):
            chel.append({'pose':i+1,'mg':[round(x,2) for x in dd]})
    summary[f'FIV_holo_composite:{drug}']={'top_pose_Mg_min_dists':mgd,
        'top_pose_both_chelated_<2.6A': all(d<2.6 for d in mgd) if mgd else None,
        'poses_with_both_Mg_<2.6A':chel,
        'contacts_<4.5A':near}
print(json.dumps(summary,indent=2)[:3500])
json.dump(summary,open('results/holo/pose_contacts_holo.json','w'),indent=2)
