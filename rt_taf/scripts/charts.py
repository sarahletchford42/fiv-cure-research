import re,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
scores={}
for rec in ['fiv','hiv']:
    for l in ['TFV_DP','dATP','AZT_TP']:
        t=open(f'logs/vina_{rec}_{l}.log').read()
        v=[float(x) for x in re.findall(r'^\s+\d+\s+(-?\d+\.\d+)',t,re.M)]
        scores[(rec,l)]=v
json.dump({f'{k[0]}_{k[1]}':v for k,v in scores.items()},open('out/vina_scores.json','w'),indent=1)
ligs=['TFV_DP','dATP','AZT_TP']; labels=['Tenofovir-DP\n(active form of TAF)','dATP\n(natural substrate)','AZT-TP\n(zidovudine active form)']
fig,ax=plt.subplots(1,2,figsize=(12,5))
x=np.arange(3); w=0.35
for i,(rec,name,c) in enumerate([('fiv','FIV RT (PDB 5OVN, apo)','#2a7fbf'),('hiv','HIV-1 RT (PDB 1T05, ternary)','#bf5a2a')]):
    best=[scores[(rec,l)][0] for l in ligs]
    ax[0].bar(x+(i-0.5)*w,best,w,label=name,color=c)
    for xi,b in zip(x+(i-0.5)*w,best): ax[0].text(xi,b-0.25,f'{b:.2f}',ha='center',va='top',color='w',fontsize=9)
ax[0].set_xticks(x); ax[0].set_xticklabels(labels,fontsize=9)
ax[0].set_ylabel('AutoDock Vina score (kcal/mol, lower = better fit)')
ax[0].set_title('ROUGH DOCKING PREDICTION ONLY — not proof of activity\nVina 1.2.7, exhaustiveness 32, seed 42, 24 A box at dNTP site')
ax[0].legend(fontsize=8); ax[0].invert_yaxis(); ax[0].grid(axis='y',alpha=.3)
m=json.load(open('out/active_site_map.json'))
names=[f"{r['hiv_aa']}{r['hiv_num']}(HIV)\n{r['fiv_aa']}{r['fiv_num']-2}(FIV)" for r in m]
cols=['#2e8b57' if r['identical'] else '#c0392b' for r in m]
ax[1].bar(range(len(m)),[1]*len(m),color=cols)
ax[1].set_xticks(range(len(m))); ax[1].set_xticklabels(names,rotation=90,fontsize=7)
ax[1].set_yticks([]); ax[1].set_title('Key RT residues: HIV-1 vs FIV\ngreen = identical, red = different\n(FIV numbers in PDB 5OVN numbering)')
for i,r in enumerate(m): ax[1].text(i,0.5,r['role'].split('(')[0][:22],rotation=90,ha='center',va='center',fontsize=6,color='w')
plt.tight_layout(); plt.savefig('fiv_rt_taf_docking_conservation.png',dpi=180)
print('ok',{f'{k[0]}_{k[1]}':v[0] for k,v in scores.items()})
