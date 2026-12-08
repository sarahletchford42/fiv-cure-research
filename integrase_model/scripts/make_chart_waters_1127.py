"""2026-11-27 chart: does adding the 6PUW first-shell Mg2+ waters rescue the
HIV-1 positive control?  Compares yesterday's no-water runs (results/vdna) with
today's with-water runs (results/waters) against the same pre-registered gate.
COMPUTATIONAL PREDICTION, not a measurement.
Usage: python scripts/make_chart_waters_1127.py <out.png>"""
import json, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

out=sys.argv[1]
aggN=json.load(open('results/vdna/aggregate.json'))     # yesterday, no waters
trajN=json.load(open('results/vdna/traj_all.json'))
aggW=json.load(open('results/waters/aggregate.json'))   # today, with waters
trajW=json.load(open('results/waters/traj_all.json'))
XTAL=4.356; APO=6.627
GATE_MEAN=aggW['gate']['mean_last10ps_max']; GATE_Q=aggW['gate']['quench_max']
MGMG=aggW['gate']['MgMg_range']

# only the 3-seed groups
GN={g:v for g,v in aggN['groups'].items() if g in ('hivdna','hivbic')}
GW={g:v for g,v in aggW['groups'].items() if len(v['runs'])>=3}
COL={'hivdna':'#9aa7b1','hivbic':'#a9c7b5','hivwat':'#1f4e79','hivwatbic':'#2e8b57',
     'fivwat':'#c0392b','fivwatbic':'#b8860b'}
LAB={'hivdna':'NO WATERS (2026-11-26): HIV-1 CCD + vDNA + 2 Mg',
     'hivbic':'NO WATERS (2026-11-26): + bictegravir',
     'hivwat':'WITH 3 first-shell waters (today): HIV-1 CCD + vDNA + 2 Mg',
     'hivwatbic':'WITH 3 first-shell waters (today): + bictegravir',
     'fivwat':'WITH waters (today): FIV CCD model + vDNA + 2 Mg',
     'fivwatbic':'WITH waters (today): FIV model + bictegravir'}
def col(g): return COL.get(g,'#555555')
def lab(g): return LAB.get(g,g)
ALL=[(g,v,trajN,'--') for g,v in GN.items()]+[(g,v,trajW,'-') for g,v in GW.items()]

fig=plt.figure(figsize=(16.5,13.0))
gs=fig.add_gridspec(3,3,hspace=0.45,wspace=0.32,height_ratios=[1,1,1.35])

ax=fig.add_subplot(gs[0,0:2]); seen=set()
for g,v,TR,ls in ALL:
    for e in v['runs']:
        rows=TR[e['tag']]
        t=[0]+[r['time_ps'] for r in rows]; y=[e['d118_154_after_min']]+[r['d_118_154'] for r in rows]
        ax.plot(t,y,color=col(g),ls=ls,lw=1.5,alpha=.85,label=lab(g) if g not in seen else None); seen.add(g)
        if e.get('quench_d_118_154') is not None:
            ax.plot([t[-1]+1.2],[e['quench_d_118_154']],marker='D',ms=5,color=col(g))
ax.axhline(XTAL,color='k',ls='--',lw=1.2,label=f'6PUW crystal start ({XTAL:.2f} A)')
ax.axhspan(0,GATE_MEAN,color='#c7e9c0',alpha=.45,zorder=0)
ax.axhline(GATE_MEAN,color='#2e8b57',lw=1.0,label=f'GATE band: mean of last 10 ps <= {GATE_MEAN} A')
ax.axhline(APO,color='#c0392b',ls=':',lw=1.3,label=f'apo FIV OmegaFold model ({APO:.2f} A)')
ax.set_xlabel('time (ps)  -  300 K Langevin, 4 fs + HMR, ff14SB / DNA.OL15 / OBC2 + explicit TIP3P first-shell waters, CPU')
ax.set_ylabel('D118-E154 carboxylate min distance (A)')
ax.set_title('Do the three 6PUW first-shell Mg2+ waters keep the real HIV-1 site closed?  (PREDICTION)',fontsize=10)
ax.legend(fontsize=7.2,ncol=2,loc='upper left'); ax.grid(alpha=.25)
ax.text(0.99,0.02,'dashed = yesterday (no waters), solid = today (with waters); diamonds = quenched',
        transform=ax.transAxes,ha='right',va='bottom',fontsize=7,color='#444444')

ax2=fig.add_subplot(gs[0,2])
tags=[];gof={};rec={}
for g,v,TR,ls in ALL:
    for e in v['runs']: tags.append(e['tag']); gof[e['tag']]=g; rec[e['tag']]=e
x=np.arange(len(tags)); w=0.27
ax2.barh(x+w,[rec[t]['d118_154_after_min'] for t in tags],w,color='#cccccc',label='after minimisation')
ax2.barh(x,[rec[t]['d118_154_md_mean_last10ps'] or 0 for t in tags],w,
         color=[col(gof[t]) for t in tags],label='mean, last 10 ps')
ax2.barh(x-w,[rec[t].get('quench_d_118_154') or 0 for t in tags],w,color='#333333',label='quenched')
ax2.axvline(XTAL,color='k',ls='--',lw=1.1); ax2.axvline(GATE_MEAN,color='#2e8b57',lw=1.0)
ax2.set_yticks(x); ax2.set_yticklabels([('%s %s'%(t,'(wat)' if gof[t].startswith(('hivwat','fiv')) else '(no wat)')) for t in tags],fontsize=7)
ax2.invert_yaxis(); ax2.set_xlabel('D118-E154 (A)')
ax2.set_title('per run (dashed = crystal, green = gate)',fontsize=9)
ax2.legend(fontsize=7); ax2.grid(alpha=.2,axis='x')

ax3=fig.add_subplot(gs[1,0])
for g,v,TR,ls in ALL:
    for e in v['runs']:
        rows=TR[e['tag']]
        ax3.plot([r['time_ps'] for r in rows],[r.get('Mg1_Mg2',np.nan) for r in rows],color=col(g),ls=ls,lw=1.2,alpha=.8)
ax3.axhspan(MGMG[0],MGMG[1],color='#c7e9c0',alpha=.45,zorder=0)
ax3.axhline(3.741,color='k',ls='--',lw=1.1)
ax3.set_xlabel('time (ps)'); ax3.set_ylabel('Mg-Mg (A)')
ax3.set_title('two-metal spacing (crystal 3.74 A; green = gate band)',fontsize=9); ax3.grid(alpha=.25)

ax4=fig.add_subplot(gs[1,1])
for g,v,TR,ls in ALL:
    for e in v['runs']:
        rows=TR[e['tag']]
        for k,l2 in (('Mg1_minO','-'),('Mg2_minO',':')):
            ax4.plot([r['time_ps'] for r in rows],[r.get(k,np.nan) for r in rows],color=col(g),ls=l2,lw=1.0,alpha=.75)
ax4.axhline(2.05,color='k',ls=':',lw=1.1)
ax4.set_xlabel('time (ps)'); ax4.set_ylabel('Mg - nearest triad carboxylate O (A)')
ax4.set_title('metals stay bound? (solid Mg1, dotted Mg2; crystal 2.05 A)',fontsize=9); ax4.grid(alpha=.25)

# Mg-O coordination number (only today's runs carry it) + Mg-water distances
ax5=fig.add_subplot(gs[1,2])
for g,v in GW.items():
    for e in v['runs']:
        rows=trajW[e['tag']]
        for k,l2 in (('Mg1_nO_2.6','-'),('Mg2_nO_2.6',':')):
            ax5.plot([r['time_ps'] for r in rows],[r.get(k,np.nan) for r in rows],color=col(g),ls=l2,lw=1.2,alpha=.8)
ax5.axhline(6,color='k',ls='--',lw=1.0)
ax5.set_ylim(0,7); ax5.set_xlabel('time (ps)')
ax5.set_ylabel('# O atoms within 2.6 A of Mg')
ax5.set_title('Mg-O coordination number, today only\n(6 = octahedral; crystal shells are completed by\nwaters that are mostly absent from this model)',fontsize=8.5)
ax5.grid(alpha=.25)

ax6=fig.add_subplot(gs[2,:]); ax6.axis('off')
lines=['GATE (pre-registered 2026-11-26, unchanged today): every seed must satisfy  mean d(D118-E154) over last 10 ps <= '
       f'{GATE_MEAN} A  AND  quenched <= {GATE_Q} A  AND  quenched Mg-Mg in {MGMG[0]}-{MGMG[1]} A  AND  both Mg keeping a triad carboxylate O within 2.3 A.','']
for g,v,TR,ls in ALL:
    lines.append(f'  {g:10s} {lab(g)}:  VERDICT {v["verdict"]}')
    for e in v['runs']:
        lines.append(f"      {e['tag']:14s} min {e['d118_154_after_min']:.2f} -> mean(last 10 ps) {e['d118_154_md_mean_last10ps']:.2f}"
                     f"  max {e['d118_154_md_max']:.2f}  quench {e.get('quench_d_118_154',float('nan')):.2f}"
                     f"  Mg-Mg {e.get('quench_Mg1_Mg2',float('nan')):.2f}"
                     + (f"  nO(Mg1/Mg2) {e.get('quench_Mg1_nO_2.6')}/{e.get('quench_Mg2_nO_2.6')}" if e.get('quench_Mg1_nO_2.6') is not None else ''))
lines += ['',
 'TODAY\'S CHANGE, and only this: the three 6PUW crystal waters with an oxygen within 3.0 A of either Mg2+ were retained and modelled as explicit TIP3P -',
 '   HOH A403 (1.917 A from Mg 301), HOH A409 (2.141 A from Mg 301), HOH F101 (2.043 A from Mg 302) - verified today from /workspace/molmodel/integrase/data/6PUW.pdb.',
 '   They are part of the SOLUTE; OBC2 implicit solvent is kept for the bulk (no periodic box, no PME). Chosen so that every other setting - force field, restraints,',
 '   integrator, seeds 1/2/3, 20 ps, quench - is bit-for-bit the same as 2026-11-26, making this a clean one-variable comparison.',
 'CAVEATS: the crystal resolves only 3 first-shell waters at 2.9 A resolution, so even WITH them each Mg is far from a complete octahedron; 12-6 Mg2+ parameters',
 '   cannot reproduce octahedral directionality; single protomer (no partner subunit, no target DNA); 20 ps is short; OBC2 does not screen the metal site like bulk water.',
 '   EVERY NUMBER HERE IS A COMPUTATIONAL PREDICTION FROM A SIMULATION, NOT A MEASUREMENT. There is still no experimental FIV integrase structure.']
ax6.text(0,1,'\n'.join(lines),va='top',ha='left',fontsize=7.8,family='monospace')
fig.suptitle('FIV integrase cure project - 2026-11-27: HIV-1 positive control re-run WITH the 6PUW first-shell Mg2+ waters',fontsize=12.5,y=0.985)
fig.savefig(out,dpi=150,bbox_inches='tight')
print('wrote',out)
