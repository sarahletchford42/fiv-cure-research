"""Chart for the 2026-11-25 restraint-release test. COMPUTATIONAL PREDICTION."""
import json, glob, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

runs={}
for s in sorted(glob.glob('results/release/*/summary.json')):
    d=json.load(open(s)); runs[d['tag']]=d
ref=json.load(open('results/release/reference_geometry.json'))
HOLO=ref[0]['d_BC_(118-154)']; APO=ref[1]['d_BC_(118-154)']; XTAL=ref[2]['d_BC_(116-152)']
agg={ (e['tag'],e['state']):e for e in json.load(open('results/release/aggregate.json')) }

COL={'holo_mgfree':'#1f4e79','holo_mglight':'#4a90c2','holo_mgnone':'#7f7f7f',
     'apo_mgfree':'#c0392b','hivxtal_mgfree':'#2e8b57'}
def fam(t): return t.rsplit('_s',1)[0]
LAB={'holo_mgfree':'FIV holo, released, Mg free','holo_mglight':'FIV holo, released, light Mg restraint',
     'holo_mgnone':'FIV holo, released, NO Mg (control)','apo_mgfree':'FIV apo start (control)',
     'hivxtal_mgfree':'HIV-1 6PUW crystal CCD (control)'}

fig=plt.figure(figsize=(16.5,13.5))
gs=fig.add_gridspec(3,3,hspace=0.42,wspace=0.3,height_ratios=[1,1,1.15])

ax=fig.add_subplot(gs[0,0:2])
seen=set()
for tag,d in runs.items():
    t=[r['time_ps'] for r in d['traj_metrics']]; y=[r['d_118_154'] for r in d['traj_metrics']]
    f=fam(tag)
    ax.plot([0]+t,[d['metrics_after_min']['d_118_154']]+y,color=COL[f],alpha=.85,lw=1.4,
            label=LAB[f] if f not in seen else None)
    seen.add(f)
ax.axhline(HOLO,color='black',ls='--',lw=1.2,label=f'restrained holo start / 6PUW crystal ({HOLO:.2f} A)')
ax.axhline(APO,color='#c0392b',ls=':',lw=1.4,label=f'apo OmegaFold model ({APO:.2f} A)')
ax.set_xlabel('time (ps), 300 K Langevin, ff14SB/OBC2'); ax.set_ylabel('D118-E154 carboxylate min distance (A)')
ax.set_title('RESTRAINT RELEASE: does the FIV triad hold the holo geometry on its own?  (PREDICTION)',fontsize=10)
ax.legend(fontsize=7.2,ncol=2); ax.grid(alpha=.25)

ax2=fig.add_subplot(gs[0,2])
tags=sorted(runs); x=np.arange(len(tags)); w=0.38
q=[agg[(t,'quench')]['d_118_154'] for t in tags]
m=[runs[t]['metrics_after_min']['d_118_154'] for t in tags]
ax2.barh(x-w/2,m,w,color='#bbbbbb',label='after minimisation (0 ps)')
ax2.barh(x+w/2,q,w,color=[COL[fam(t)] for t in tags],label='after 20 ps MD + quench')
ax2.axvline(HOLO,color='black',ls='--',lw=1.2); ax2.axvline(APO,color='#c0392b',ls=':',lw=1.4)
ax2.set_yticks(x); ax2.set_yticklabels(tags,fontsize=7); ax2.invert_yaxis()
ax2.set_xlabel('D118-E154 (A)'); ax2.set_title('Final state per run\n(dashed = holo target, dotted = apo)',fontsize=9)
ax2.legend(fontsize=7); ax2.grid(axis='x',alpha=.25)

ax3=fig.add_subplot(gs[1,0])
seen=set()
for tag,d in runs.items():
    if 'Mg1_Mg2' not in d['metrics_quench']: continue
    t=[r['time_ps'] for r in d['traj_metrics']]; y=[r.get('Mg1_Mg2') for r in d['traj_metrics']]
    f=fam(tag)
    ax3.plot(t,y,color=COL[f],alpha=.85,lw=1.3,label=LAB[f] if f not in seen else None); seen.add(f)
ax3.axhline(3.741,color='black',ls='--',lw=1.2,label='crystal Mg-Mg 3.74 A (6PUW and 3S3M)')
ax3.set_xlabel('time (ps)'); ax3.set_ylabel('Mg-Mg distance (A)')
ax3.set_title('Do the two metals stay 3.7 A apart?',fontsize=9); ax3.legend(fontsize=6.5); ax3.grid(alpha=.25)

ax4=fig.add_subplot(gs[1,1])
tags2=[t for t in tags if 'Mg1_minO' in runs[t]['metrics_quench']]
x=np.arange(len(tags2)); w=0.38
ax4.bar(x-w/2,[runs[t]['metrics_quench']['Mg1_minO'] for t in tags2],w,label='Mg1 nearest carboxylate O',color='#1f4e79')
ax4.bar(x+w/2,[runs[t]['metrics_quench']['Mg2_minO'] for t in tags2],w,label='Mg2 nearest carboxylate O',color='#8fb8e0')
ax4.axhspan(2.0,2.2,color='green',alpha=.12,label='crystal-like 2.0-2.2 A')
ax4.set_xticks(x); ax4.set_xticklabels(tags2,rotation=40,ha='right',fontsize=6.5)
ax4.set_ylabel('Mg-O (A)'); ax4.set_title('Metals stay bound to carboxylates\n(but to fewer of them)',fontsize=9)
ax4.legend(fontsize=6.5); ax4.grid(axis='y',alpha=.25)

# (5) docking into the released receptor vs apo / holo
ax6=fig.add_subplot(gs[1,2])
try:
    pc=json.load(open('results/release/pose_contacts_holo_mgfree_s2.json'))
    dg={'dolutegravir':'DTG','bictegravir':'BIC','raltegravir':'RAL','cabotegravir':'CAB'}
    names=list(dg); x=np.arange(4); w=0.27
    apo=[-9.74,-10.13,-8.89,-9.74]; holo=[-10.06,-11.14,-10.61,-10.53]
    rel=[]
    for d in names:
        for l in open(f'results/release/dock_holo_mgfree_s2_e32/{d}.log'):
            t=l.split()
            if len(t)==4 and t[0]=='1':
                rel.append(float(t[1])); break
    ax6.bar(x-w,apo,w,label='apo model (11-24)',color='#c0392b')
    ax6.bar(x,holo,w,label='restrained holo (11-25 am)',color='#1f4e79')
    ax6.bar(x+w,rel,w,label='RELEASED (holo_mgfree_s2)',color='#e08214')
    for i,d in enumerate(names):
        ok=pc[d]['top_pose_both_chelated_<2.6A']
        ax6.text(x[i]+w,rel[i]-0.25,'2 Mg' if ok else 'no',ha='center',fontsize=7,color='green' if ok else 'red')
    ax6.set_xticks(x); ax6.set_xticklabels([dg[d] for d in names])
    ax6.set_ylabel('Vina top pose (kcal/mol)'); ax6.invert_yaxis()
    ax6.set_title('Re-docking after release (same box,\nexhaustiveness 32, seed 42). Vina has no metal term',fontsize=8.5)
    ax6.legend(fontsize=6.3); ax6.grid(axis='y',alpha=.25)
except Exception as ex:
    ax6.axis('off'); ax6.text(0,.5,'docking panel unavailable: %s'%ex,fontsize=7)

ax5=fig.add_subplot(gs[2,0:3]); ax5.axis('off')
hol=[agg[(t,'quench')] for t in tags if fam(t)=='holo_mgfree']
hiv=[agg[(t,'quench')] for t in tags if fam(t)=='hivxtal_mgfree']
def rng(rows,k): 
    v=[r[k] for r in rows if k in r]; return f"{min(v):.2f}-{max(v):.2f}" if v else "n/a"
txt=[
 'RESTRAINT-RELEASE TEST  2026-11-25  --  COMPUTATIONAL PREDICTION, NOT A MEASUREMENT',
 '',
 'METHOD: AMBER ff14SB + OBC2 implicit solvent (OpenMM 8.6.1, CPU). Protein backbone',
 '  restrained 10 kcal/mol/A2 EXCEPT the grafted 140s loop (143-148, free). ALL side',
 '  chains free, including the D66/D118/E154 carboxylates. 2 Mg2+ free / lightly',
 '  restrained (1 kcal/mol/A2) / absent. Minimise -> 20 ps Langevin 300 K (4 fs, HMR)',
 '  -> quench minimise. Seeds 1/2/3 for both velocities and the integrator.',
 '',
 f"RESULT: the holo triad does NOT hold. D118-E154 {HOLO:.2f} A (restrained holo)",
 f"  -> {rng(hol,'d_118_154')} A after release (Mg free, 3 seeds), i.e. at or past the",
 f"  apo value ({APO:.2f} A). Same with light Mg restraints and without Mg. Reproducible.",
 '',
 f"CONTROL that makes this interpretable: the REAL HIV-1 crystal CCD (6PUW chain A +",
 f"  its own 2 Mg), run identically, also opens ({rng(hiv,'d_118_154')} A). So the",
 '  collapse is NOT FIV-specific - it is what happens to any intasome active site when',
 '  the viral DNA end and the inhibitor are absent. The holo geometry is held by the',
 '  full nucleoprotein complex, not by the protein alone.',
 '',
 'RE-DOCKING into the released pocket (representative run holo_mgfree_s2): all four',
 '  INSTIs lose 0.7-1.7 kcal/mol vs the restrained holo pocket (DTG -9.31, BIC -9.70,',
 '  RAL -8.94, CAB -9.55 kcal/mol) and only dolutegravir still chelates BOTH metals in',
 '  its top pose (2.22 / 2.26 A). BIC, RAL and CAB keep one chelating pose among 9.',
 '',
 'HONEST CAVEATS',
 '  * 20 ps x 10 runs is short; this shows a fast local relaxation, not free energies.',
 '    A first attempt at 80 ps was stopped for wall-clock time; its trajectories were',
 '    identical to these (same seeds) out to 16 ps and showed the same opening.',
 '  * No viral DNA, no INSTI, no explicit water, implicit-solvent GB with standard',
 '    12-6 Mg parameters - metal sites are the known weak point of these force fields.',
 '  * Backbone was restrained, so only side-chain/loop relaxation was tested.',
 '  * Still no experimental FIV integrase structure exists; everything here is a model.',
 '  * Nothing here is efficacy data. Never give a cat a human antiretroviral without a vet.',
]
ax5.text(0,1,'\n'.join(txt),va='top',family='monospace',fontsize=9.2)
fig.suptitle('FIV integrase CCD: releasing the HIV-template restraints (2026-11-25) - COMPUTATIONAL PREDICTION',fontsize=13,y=.98)
out='/workspace/molmodel/renders/20261125_FIV_IN_CCD_release_test_triad_drift.png'
fig.savefig(out,dpi=155,bbox_inches='tight'); print('saved',out)
