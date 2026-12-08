"""Renumber OmegaFold FIV IN models to FIV IN-local numbering, compute pLDDT stats,
and write renumbered PDBs. FIV IN-local = UniProt P16088 pol position - 843."""
import numpy as np, json, sys, os
B='/workspace/molmodel/integrase_model/'
def renumber(src,dst,offset):
    out=[]
    pl={}
    for l in open(src):
        if l.startswith('ATOM'):
            n=int(l[22:26])+offset
            l=l[:22]+f'{n:4d}'+l[26:]
            pl.setdefault(n,float(l[60:66]))
            out.append(l)
    out.append('END\n')
    open(dst,'w').writelines(out)
    return pl
jobs=[('results/omegafold/FIV_IN_CCD_P16088_899_1049.pdb','data/FIV_IN_CCD_omegafold_renum.pdb',56,'CCD'),
      ('results/omegafold/FIV_IN_P16088_844_1124.pdb','data/FIV_IN_full_omegafold_renum.pdb',1,'fullIN')]
stats={}
for src,dst,off,tag in jobs:
    if not os.path.exists(B+src): print('MISSING',src); continue
    pl=renumber(B+src,B+dst,off)
    v=np.array(list(pl.values()))
    s=dict(n_res=len(pl), first=min(pl), last=max(pl),
           mean_pLDDT=round(float(v.mean()),2), median_pLDDT=round(float(np.median(v)),2),
           min_pLDDT=round(float(v.min()),2), max_pLDDT=round(float(v.max()),2),
           frac_gt70=round(float((v>70).mean()),3), frac_gt90=round(float((v>90).mean()),3))
    # regions in IN-local numbering (HIV-1 IN domain convention mapped via alignment offset +2)
    regions={'NTD_HHCC_1_55':(1,55),'CCD_56_206':(56,206),'CTD_207_281':(207,281)}
    s['regions']={k:(round(float(np.mean([pl[i] for i in range(a,b+1) if i in pl])),2)
                     if any(i in pl for i in range(a,b+1)) else None) for k,(a,b) in regions.items()}
    act=[66,67,68,69,94,95,118,119,120,121,145,147,148,154,155,157,161]
    s['active_site_pLDDT']={i:round(pl[i],1) for i in act if i in pl}
    av=[pl[i] for i in act if i in pl]
    s['active_site_mean_pLDDT']=round(float(np.mean(av)),2) if av else None
    s['per_residue']={int(k):round(v2,2) for k,v2 in pl.items()}
    stats[tag]=s
    print(tag, {k:v2 for k,v2 in s.items() if k not in ('per_residue','active_site_pLDDT')})
json.dump(stats,open(B+'results/plddt_stats.json','w'),indent=2)
