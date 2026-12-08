import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

drugs=['dolutegravir','raltegravir','cabotegravir','bictegravir']
# top-pose Vina affinities (kcal/mol), exhaustiveness 32, seed 42, 24 A box
scores={'PFV intasome 3S3M\n(validated template)':[-11.40,-10.55,-10.73,-11.41],
        'HIV-1 intasome 6PUW\n(reference)':        [-10.93,-10.35, -9.78,-10.37],
        'FIV IN model\n(crude threading)':         [-10.83,-10.11,-10.68,-10.62]}
mg=json.load(open('/workspace/molmodel/integrase/results/pose_contacts.json'))
keymap={'PFV intasome 3S3M\n(validated template)':'PFV_3S3M',
        'HIV-1 intasome 6PUW\n(reference)':'HIV1_6PUW',
        'FIV IN model\n(crude threading)':'FIV_model'}
aln=json.load(open('/workspace/molmodel/integrase/results/IN_alignment_summary.json'))

fig=plt.figure(figsize=(15.5,11.5))
gs=fig.add_gridspec(2,1,height_ratios=[1.15,1],hspace=0.72)

# ---- panel A: docking scores ----
ax=fig.add_subplot(gs[0])
w=0.26; xs=np.arange(len(drugs))
cols=['#2f6f9f','#8a8a8a','#3c8c54']
for i,(lab,vals) in enumerate(scores.items()):
    pos=xs+(i-1)*w
    bars=ax.bar(pos,vals,w,label=lab,color=cols[i],edgecolor='k',linewidth=.6)
    for j,(b,v) in enumerate(zip(bars,vals)):
        d=mg[f'{keymap[lab]}|{drugs[j]}']['mg_min_dists']
        ok=max(d)<=2.6
        ax.text(b.get_x()+b.get_width()/2,v-0.12,f'{v:.2f}',ha='center',va='bottom',
                fontsize=9,color='#111111',fontweight='bold')
        ax.text(b.get_x()+b.get_width()/2,-0.35,'✓' if ok else '✗',ha='center',fontsize=14,
                color='#1a7a34' if ok else '#c21b1b',fontweight='bold')
ax.set_xticks(xs); ax.set_xticklabels([d.capitalize() for d in drugs],fontsize=11)
ax.set_ylabel('AutoDock Vina top-pose affinity (kcal/mol)\nmore negative = better predicted binding',fontsize=10)
ax.set_title('A.  Integrase strand-transfer inhibitors docked into retroviral intasomes — '
             'ROUGH PREDICTION, NOT PROOF\nVina 1.2.7, rigid receptor + 2 Mg$^{2+}$, exhaustiveness 32, seed 42, 24 Å box',
             fontsize=12,fontweight='bold',loc='left')
ax.set_ylim(0.6,-12.6); ax.grid(axis='y',ls=':',alpha=.5); ax.set_axisbelow(True)
h,l=ax.get_legend_handles_labels()
h+=[Patch(fc='#1a7a34'),Patch(fc='#c21b1b')]
l+=['✓ pose chelates BOTH Mg²⁺ (<2.6 Å) — plausible','✗ chelation LOST — score unreliable']
ax.legend(h,l,fontsize=8.5,loc='upper center',bbox_to_anchor=(0.5,-0.19),ncol=3,frameon=True)
ax.text(0.02,0.42,'REDOCK VALIDATION\n'
        '• dolutegravir into PFV intasome 3S3M  →  1.33 Å RMSD to the crystal pose  (PASS, <2 Å)\n'
        '• bictegravir into its OWN crystal site in HIV-1 6PUW  →  3.09 Å RMSD  (FAIL)\n'
        '  Rigid docking has no explicit metal-coordination term, so Mg²⁺-dependent INSTIs\n'
        '  are intrinsically hard to score. Treat ✗ bars as unreliable.',
        transform=ax.transAxes,fontsize=9.4,color='#772200',va='top',ha='left',
        bbox=dict(fc='#fff0e6',ec='#cc6600',alpha=.95))

# ---- panel B: conservation ----
ax2=fig.add_subplot(gs[1])
kp=aln['key_positions']
labs=[f"{r['hiv_aa']}{r['hiv_pos']}" for r in kp]
vals=[1 if r['status']=='IDENTICAL' else (0.55 if r['status']=='similar' else 0.12) for r in kp]
c=['#1a7a34' if v==1 else ('#d4a017' if v>0.5 else '#c21b1b') for v in vals]
b=ax2.bar(range(len(kp)),vals,color=c,edgecolor='k',linewidth=.5)
for i,r in enumerate(kp):
    ax2.text(i,vals[i]+0.04,r['fiv_aa'],ha='center',fontsize=9,fontweight='bold')
    if 'catalytic' in r['note']:
        ax2.text(i,-0.13,'DDE',ha='center',fontsize=8,color='#1a3f7a',fontweight='bold')
ax2.set_xticks(range(len(kp))); ax2.set_xticklabels(labs,rotation=90,fontsize=9)
ax2.set_yticks([0.12,0.55,1.0]); ax2.set_yticklabels(['different','similar','identical'],fontsize=9)
ax2.set_ylim(-0.2,1.62)
ax2.set_xlabel('HIV-1 integrase position (letters above bars = the residue FIV has instead)',fontsize=10)
ax2.set_title(f"B.  FIV vs HIV-1 integrase at the catalytic triad and INSTI-contact / resistance positions\n"
              f"Whole-IN pairwise identity {aln['pct_identity']}% ({aln['identities']}/{aln['aligned_cols']} aligned columns), "
              f"BLOSUM62-similar {aln['pct_similar']}%  •  FIV Petaluma UniProt P16088 (844–1124) vs HIV-1 HXB2 P04585 (1148–1435)",
              fontsize=12,fontweight='bold',loc='left')
ax2.grid(axis='y',ls=':',alpha=.5); ax2.set_axisbelow(True)
ax2.text(0.30,0.995,'All three catalytic DDE residues (D64/D116/E152 → FIV D66/D118/E154) are identical.\n'
         'The one drug-contact difference is Y143→Gly (3.4 Å from the drug) — raltegravir stacks on Y143; dolutegravir does not depend on it.',
         transform=ax2.transAxes,fontsize=8.8,va='top',ha='left',bbox=dict(fc='#fff6e0',ec='#aa8800',alpha=.95))
fig.suptitle('FIV cure project — Day 2026-11-23: is the INTEGRASE route a better bet for cats than reverse transcriptase?',
             fontsize=13.5,fontweight='bold',y=0.985)
fig.savefig('/workspace/molmodel/renders/20261123_FIV_integrase_INSTI_docking_and_conservation.png',dpi=165,bbox_inches='tight')
print('chart saved')
