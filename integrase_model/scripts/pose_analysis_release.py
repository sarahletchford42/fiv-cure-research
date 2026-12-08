"""Mg2+ chelation + pocket contacts of top poses in the RELEASED composite receptor.
Same method as pose_analysis_holo.py (2026-11-25 holo step)."""
import numpy as np, json, sys
tag=sys.argv[1]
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
ra=rec(f'data/release/FIV_CCD_{tag}_in_6PUW_context.pdb')
mg=[(n,x) for n,an,x in ra if an=='MG']
summary={'receptor':f'data/release/FIV_CCD_{tag}_in_6PUW_context.pdb','n_Mg':len(mg)}
for drug in ['dolutegravir','bictegravir','raltegravir','cabotegravir']:
    allp=poses(f'results/release/dock_{tag}_e32/{drug}_out.pdbqt')
    p=allp[0]
    mgd=sorted(round(float(min(np.linalg.norm(p-x,axis=1))),2) for n,x in mg)
    near=sorted({n for n,an,x in ra if min(np.linalg.norm(p-x,axis=1))<4.5})
    chel=[]
    for i,pp in enumerate(allp):
        dd=sorted(float(min(np.linalg.norm(pp-x,axis=1))) for n,x in mg)
        if all(d<2.6 for d in dd): chel.append({'pose':i+1,'mg':[round(x,2) for x in dd]})
    summary[drug]={'top_pose_Mg_min_dists':mgd,
                   'top_pose_both_chelated_<2.6A':all(d<2.6 for d in mgd) if mgd else None,
                   'poses_with_both_Mg_<2.6A':chel,'contacts_<4.5A':near}
json.dump(summary,open(f'results/release/pose_contacts_{tag}.json','w'),indent=1)
print(json.dumps({k:(v if not isinstance(v,dict) else {kk:v[kk] for kk in list(v)[:3]}) for k,v in summary.items()},indent=1))
