
import json,glob,os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

runs=sorted(glob.glob('results/release/x*/summary.json'))
agg={e['tag']+'_'+e['state']:e for e in json.load(open('results/release/aggregate_xtal.json'))}
HOLO=4.356; APO=11.72
HIVLO,HIVHI=6.18,6.46   # Nov-25 HIV-1 crystal control, identical protocol

fig,ax=plt.subplots(1,2,figsize=(13,5.2))
colors={'xholo_mgfree_s1':'#1f77b4','xholo_mgfree_s2':'#2ca02c','xholo_mgfree_s3':'#17becf',
        'xholo_mglight_s1':'#d62728','xholo_mglight_s2':'#e377c2','xholo_mgnone_s1':'#9467bd',
        'xapo_mgfree_s1':'#7f7f7f','xapo_mglight_s2':'#bcbd22'}
a=ax[0]
a.axhspan(HIVLO,HIVHI,color='orange',alpha=.18,zorder=0)
a.axhline(HOLO,ls='--',c='k',lw=1); a.axhline(APO,ls=':',c='k',lw=1)
a.text(101,HOLO,' holo-refined start 4.36',va='center',fontsize=8)
a.text(101,APO,' apo crystal 11.72',va='center',fontsize=8)
a.text(101,(HIVLO+HIVHI)/2,' HIV-1 crystal\n control band',va='center',fontsize=8,color='#b35c00')
tags=[]
for s in runs:
    d=json.load(open(s)); tag=d['tag']; tags.append(tag)
    t=[0]+[r['time_ps'] for r in d['traj_metrics']]
    y=[d['metrics_after_min']['d_118_154']]+[r['d_118_154'] for r in d['traj_metrics']]
    a.plot(t,y,lw=1.4,color=colors.get(tag,'gray'),
           ls='--' if d['start']=='apo' else '-',label=tag.replace('xholo_','holo ').replace('xapo_','apo ').replace('_',' '))
a.set_xlabel('MD time (ps, 300 K, backbone restrained, triad free)')
a.set_ylabel('D118 - E154 carboxylate O-O distance (A)')
a.set_title('FIV integrase CCD on the REAL 4PA1 crystal backbone:\ndoes the holo two-metal triad survive restraint release?',fontsize=10)
a.legend(fontsize=7,loc='upper left'); a.set_xlim(0,100); a.set_ylim(2,15)

b=ax[1]
qt=[t for t in tags]
x=range(len(qt)); w=0.38
vh=[agg[t+'_quench']['triad_sc_rmsd_vs_holo'] for t in qt]
va=[agg[t+'_quench']['triad_sc_rmsd_vs_apo'] for t in qt]
b.bar([i-w/2 for i in x],vh,w,label='vs holo-refined start',color='#2ca02c')
b.bar([i+w/2 for i in x],va,w,label='vs apo crystal',color='#8c564b')
b.set_xticks(list(x)); b.set_xticklabels([t.replace('xholo_','holo ').replace('xapo_','apo ').replace('_',' ') for t in qt],rotation=30,ha='right',fontsize=8)
b.set_ylabel('triad side-chain RMSD after quench (A)')
b.set_title('Where did the released triad end up?\n(lower bar = the state it resembles)',fontsize=10)
b.legend(fontsize=8)
plt.tight_layout()
out='/workspace/molmodel/renders/20261203_4PA1_release_test_triad.png'
plt.savefig(out,dpi=150); print(out)

