"""2026-11-26 viral-DNA release test chart. COMPUTATIONAL PREDICTION, not a measurement.
Usage: python scripts/make_chart_vdna.py <out.png>"""
import json, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

out=sys.argv[1]
agg=json.load(open('results/vdna/aggregate.json'))
traj=json.load(open('results/vdna/traj_all.json'))
G=agg['groups']; XTAL=4.356; APO=6.627
GATE_MEAN=agg['gate']['mean_last10ps_max']; GATE_Q=agg['gate']['quench_max']
COL={'hivdna':'#1f4e79','hivbic':'#2e8b57','fivdna':'#c0392b','fivbic':'#b8860b'}
LAB={'hivdna':'HIV-1 6PUW CCD + viral DNA + 2 Mg (no inhibitor)',
     'hivbic':'HIV-1 6PUW CCD + viral DNA + 2 Mg + bictegravir',
     'fivdna':'FIV CCD model + viral DNA + 2 Mg (no inhibitor)',
     'fivbic':'FIV CCD model + viral DNA + 2 Mg + bictegravir'}
def col(g): return COL.get(g,'#555555')
def lab(g): return LAB.get(g,g)

fig=plt.figure(figsize=(16.5,12.5))
gs=fig.add_gridspec(3,3,hspace=0.45,wspace=0.32,height_ratios=[1,1,1.25])

# 1. D118-E154 vs time
ax=fig.add_subplot(gs[0,0:2]); seen=set()
for g,v in G.items():
    for e in v['runs']:
        rows=traj[e['tag']]
        t=[0]+[r['time_ps'] for r in rows]; y=[e['d118_154_after_min']]+[r['d_118_154'] for r in rows]
        ax.plot(t,y,color=col(g),lw=1.4,alpha=.85,label=lab(g) if g not in seen else None); seen.add(g)
        if e.get('quench_d_118_154') is not None:
            ax.plot([t[-1]+1.2],[e['quench_d_118_154']],marker='D',ms=5,color=col(g))
ax.axhline(XTAL,color='k',ls='--',lw=1.2,label=f'6PUW crystal start ({XTAL:.2f} A)')
ax.axhspan(0,GATE_MEAN,color='#c7e9c0',alpha=.45,zorder=0)
ax.axhline(GATE_MEAN,color='#2e8b57',ls='-',lw=1.0,label=f'GATE: mean of last 10 ps <= {GATE_MEAN} A')
ax.axhline(APO,color='#c0392b',ls=':',lw=1.3,label=f'apo FIV OmegaFold model ({APO:.2f} A)')
ax.set_xlabel('time (ps)  -  300 K Langevin, 4 fs + HMR, ff14SB / DNA.OL15 / OBC2, CPU')
ax.set_ylabel('D118-E154 carboxylate min distance (A)')
ax.set_title('Restraint release WITH the viral DNA end present: does the real HIV-1 site now stay closed?  (PREDICTION)',fontsize=10)
ax.legend(fontsize=7.4,ncol=2,loc='upper left'); ax.grid(alpha=.25)
ax.text(0.99,0.02,'diamonds = quenched (re-minimised) end state',transform=ax.transAxes,
        ha='right',va='bottom',fontsize=7,color='#444444')

# 2. per-run bars: after-min / mean last 10 ps / quench
ax2=fig.add_subplot(gs[0,2])
tags=[e['tag'] for g in G for e in G[g]['runs']]
gof={e['tag']:g for g in G for e in G[g]['runs']}
rec={e['tag']:e for g in G for e in G[g]['runs']}
x=np.arange(len(tags)); w=0.27
ax2.barh(x+w,[rec[t]['d118_154_after_min'] for t in tags],w,color='#bbbbbb',label='after minimisation')
ax2.barh(x,[rec[t]['d118_154_md_mean_last10ps'] or 0 for t in tags],w,
         color=[col(gof[t]) for t in tags],label='mean, last 10 ps')
ax2.barh(x-w,[rec[t].get('quench_d_118_154') or 0 for t in tags],w,color='#333333',label='quenched')
ax2.axvline(XTAL,color='k',ls='--',lw=1.1); ax2.axvline(GATE_MEAN,color='#2e8b57',lw=1.0)
ax2.set_yticks(x); ax2.set_yticklabels(tags,fontsize=8); ax2.invert_yaxis()
ax2.set_xlabel('D118-E154 (A)'); ax2.set_title('per run (dashed = crystal, green = gate)',fontsize=9)
ax2.legend(fontsize=7); ax2.grid(alpha=.2,axis='x')

# 3. Mg-Mg
ax3=fig.add_subplot(gs[1,0])
for g,v in G.items():
    for e in v['runs']:
        rows=traj[e['tag']]
        ax3.plot([r['time_ps'] for r in rows],[r.get('Mg1_Mg2',np.nan) for r in rows],color=col(g),lw=1.2,alpha=.8)
ax3.axhline(3.741,color='k',ls='--',lw=1.1)
ax3.set_xlabel('time (ps)'); ax3.set_ylabel('Mg-Mg (A)'); ax3.set_title('two-metal spacing (crystal 3.74 A)',fontsize=9); ax3.grid(alpha=.25)

# 4. Mg-carboxylate coordination
ax4=fig.add_subplot(gs[1,1])
for g,v in G.items():
    for e in v['runs']:
        rows=traj[e['tag']]
        for k,ls in (('Mg1_minO','-'),('Mg2_minO','--')):
            ax4.plot([r['time_ps'] for r in rows],[r.get(k,np.nan) for r in rows],color=col(g),ls=ls,lw=1.0,alpha=.75)
ax4.axhline(2.05,color='k',ls=':',lw=1.1)
ax4.set_xlabel('time (ps)'); ax4.set_ylabel('Mg - nearest triad carboxylate O (A)')
ax4.set_title('metals stay bound? (solid Mg1, dashed Mg2; crystal 2.05 A)',fontsize=9); ax4.grid(alpha=.25)

# 5. inhibitor contact / E154 chi2
ax5=fig.add_subplot(gs[1,2])
has_lig=any(any(r.get('Mg1_lig') for r in traj[e['tag']]) for g in G for e in G[g]['runs'])
if has_lig:
    for g,v in G.items():
        for e in v['runs']:
            rows=traj[e['tag']]
            if not rows or 'Mg1_lig' not in rows[0]: continue
            for k,ls in (('Mg1_lig','-'),('Mg2_lig','--')):
                ax5.plot([r['time_ps'] for r in rows],[r.get(k,np.nan) for r in rows],color=col(g),ls=ls,lw=1.1,alpha=.8)
    ax5.axhline(2.1,color='k',ls=':',lw=1.0)
    ax5.set_ylabel('Mg - nearest bictegravir atom (A)')
    ax5.set_title('does the INSTI stay chelated to both metals?',fontsize=9)
else:
    for g,v in G.items():
        for e in v['runs']:
            rows=traj[e['tag']]
            ax5.plot([r['time_ps'] for r in rows],[r.get('chi2_154',np.nan) for r in rows],color=col(g),lw=1.1,alpha=.8)
    ax5.set_ylabel('E154 chi2 (deg)'); ax5.set_title('E154 rotamer',fontsize=9)
ax5.set_xlabel('time (ps)'); ax5.grid(alpha=.25)

# 6. verdict / method panel
ax6=fig.add_subplot(gs[2,:]); ax6.axis('off')
lines=['GATE APPLIED (pre-registered, from the 2026-11-25 next-step note: "check first that the REAL HIV-1 system now stays closed (4.3-4.4 A)"):',
       f'   every seed must satisfy  mean d(D118-E154) over last 10 ps <= {GATE_MEAN} A   AND   quenched <= {GATE_Q} A   AND   Mg-Mg in 3.3-4.1 A   AND   both Mg-O <= 2.3 A','']
for g,v in G.items():
    lines.append(f'  {g:8s} {lab(g)}:  VERDICT {v["verdict"]}')
    for e in v['runs']:
        lines.append(f"      {e['tag']}  min {e['d118_154_after_min']:.2f} -> mean(last 10 ps) "
                     f"{(e['d118_154_md_mean_last10ps'] if e['d118_154_md_mean_last10ps'] is not None else float('nan')):.2f}"
                     f"  max {e['d118_154_md_max']:.2f}  quench {e.get('quench_d_118_154',float('nan')):.2f}"
                     f"  Mg-Mg {e.get('quench_Mg1_Mg2',float('nan')):.2f}")
    for r in v['gate_failures'][:4]: lines.append('      gate failure: '+r)
lines += ['',
 'System: 6PUW chain A (HIV-1 intasome CCD, resi 50-212 renumbered +2 to FIV numbering, so the triad is 66/118/154 = HIV-1 D64/D116/E152)',
 '        + the viral DNA end (chains E/F, nucleotides within 18 A of either Mg, whole residues, 5\'-phosphate trimmed and capped by PDBFixer) + both crystal Mg2+.',
 'Protocol: protein backbone N,CA,C,O and DNA backbone (P,OP1,OP2,O5\',C5\',C4\',C3\',O3\') restrained k = 10 kcal/mol/A^2 (resi 143-148 free);',
 '        ALL side chains free incl. the D66/D118/E154 carboxylates; Mg2+ and ligand free. Minimise -> 20 ps Langevin 300 K (4 fs + HMR) -> quench minimise. 3 seeds.',
 'CAVEATS: implicit solvent (OBC2) with no explicit first-shell waters and 12-6 Mg2+ parameters, which under-represent octahedral metal coordination;',
 '        single protomer only (the intasome is a tetramer/dodecamer, and the partner subunit plus the target DNA are absent); 20 ps is short;',
 '        the DNA 3\'-OH reported here is the highest-numbered nucleotide of each chain, which in this truncation sits 7-23 A from the metals.',
 '        EVERYTHING ON THIS FIGURE IS A COMPUTATIONAL PREDICTION, NOT A MEASUREMENT.']
ax6.text(0,1,'\n'.join(lines),va='top',ha='left',fontsize=8.0,family='monospace')
fig.suptitle('FIV integrase cure project - 2026-11-26: restraint-release test WITH the viral DNA end (HIV-1 positive control first)',fontsize=12.5,y=0.985)
fig.savefig(out,dpi=150,bbox_inches='tight')
print('wrote',out)
