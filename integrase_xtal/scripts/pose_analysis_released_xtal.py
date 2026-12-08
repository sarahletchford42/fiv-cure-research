"""2026-12-04: Mg2+ chelation + contacts of top poses in the RELEASED composite receptors."""
import numpy as np, json, sys
def poses(f):
    mods=[];cur=[]
    for l in open(f):
        if l.startswith('MODEL'): cur=[]
        elif l.startswith('ENDMDL'): mods.append(np.array(cur))
        elif l.startswith(('ATOM','HETATM')) and l[77:79].strip()!='HD':
            cur.append([float(l[30+8*i:38+8*i]) for i in range(3)])
    if cur and (not mods): mods.append(np.array(cur))
    return mods
def rec(p):
    out=[]
    for l in open(p):
        if l.startswith(('ATOM','HETATM')):
            out.append((f'{l[21]}/{l[17:20].strip()}{int(l[22:26])}', l[12:16].strip(),
                        np.array([float(l[30+8*i:38+8*i]) for i in range(3)])))
    return out
def scores(log):
    for l in open(log):
        p=l.split()
        if len(p)==4 and p[0]=='1':
            return float(p[1])
    return None
out={}
for tag in ['xholo_mglight_s1','xholo_mglight_s2']:
    ra=rec('data/released/%s_in_6PUW_context.pdb'%tag)
    mg=[(n,x) for n,an,x in ra if an=='MG']
    mgmg=round(float(np.linalg.norm(mg[0][1]-mg[1][1])),2)
    out[tag]={'Mg_Mg':mgmg,'drugs':{}}
    for drug in ['dolutegravir','bictegravir','cabotegravir','raltegravir']:
        allp=poses('results/released/%s/POSE_%s.pdbqt'%(tag,drug))
        p=allp[0]
        mgd=sorted(round(float(min(np.linalg.norm(p-x,axis=1))),2) for n,x in mg)
        near=sorted({n for n,an,x in ra if min(np.linalg.norm(p-x,axis=1))<4.5})
        chel=[]
        for i,pp in enumerate(allp):
            dd=sorted(float(min(np.linalg.norm(pp-x,axis=1))) for n,x in mg)
            if all(d<2.6 for d in dd): chel.append({'pose':i+1,'mg':[round(x,2) for x in dd]})
        out[tag]['drugs'][drug]={'vina':scores('results/released/%s/%s.log'%(tag,drug)),
            'top_pose_Mg_min_dists':mgd,
            'top_pose_both_chelated':all(d<2.6 for d in mgd),
            'n_poses':len(allp),'poses_with_both_Mg_<2.6A':chel,
            'contacts':near}
print(json.dumps({t:{'Mg_Mg':v['Mg_Mg'],'drugs':{d:{k:vv for k,vv in dv.items() if k!='contacts'} for d,dv in v['drugs'].items()}} for t,v in out.items()},indent=1))
json.dump(out,open('results/released/pose_contacts_released.json','w'),indent=1)
