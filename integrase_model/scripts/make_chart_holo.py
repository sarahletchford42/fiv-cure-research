import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
g=json.load(open('results/holo/geometry_summary.json'))
fig=plt.figure(figsize=(16,10))
gs=fig.add_gridspec(2,3,height_ratios=[1,1],hspace=0.34,wspace=0.32)
drugs=['DTG','BIC','CAB','RAL']

# (1) triad carboxylate distances apo vs holo vs crystals
ax=fig.add_subplot(gs[0,0])
lab=['D66-D118','D66-E154','D118-E154']; x=np.arange(3); w=0.2
t=g['triad_carboxylate_min_dist_A']
for i,(k,c) in enumerate([('apo_Nov24_model','#c0392b'),('HOLO_today_refined','#1f4e79'),
                          ('HIV1_6PUW_crystal_D64_D116_E152','#2e8b57'),('PFV_3S3M_crystal_D128_D185_E221','#888888')]):
    ax.bar(x+(i-1.5)*w,t[k],w,label=k.replace('_',' ')[:22],color=c)
ax.set_xticks(x); ax.set_xticklabels(lab,fontsize=8); ax.set_ylabel('carboxylate-carboxylate min dist (A)')
ax.set_title('DDE triad geometry: APO -> HOLO\n(holo O restrained to 6PUW template)',fontsize=9)
ax.legend(fontsize=6.3); ax.grid(axis='y',alpha=.25)

# (2) Mg closest-approach per drug apo vs holo
ax2=fig.add_subplot(gs[0,1])
ch=g['Mg_chelation_top_pose']; x=np.arange(4); w=0.35
apo_near=[max(ch[d]['apo_Nov24']) for d in drugs]; holo_near=[max(ch[d]['HOLO']) for d in drugs]
apo_min=[min(ch[d]['apo_Nov24']) for d in drugs]; holo_min=[min(ch[d]['HOLO']) for d in drugs]
ax2.bar(x-w/2,apo_near,w,label='apo Nov24 (farther Mg)',color='#e8a0a0')
ax2.bar(x-w/2,apo_min,w,label='apo Nov24 (nearer Mg)',color='#c0392b')
ax2.bar(x+w/2,holo_near,w,label='HOLO (farther Mg)',color='#8fb8e0')
ax2.bar(x+w/2,holo_min,w,label='HOLO (nearer Mg)',color='#1f4e79')
ax2.axhline(2.6,color='green',ls='--',lw=1.2,label='2.6 A chelation cutoff')
ax2.set_xticks(x); ax2.set_xticklabels(drugs); ax2.set_ylabel('top-pose Mg closest-approach (A)')
ax2.set_title('Two-metal chelation restored\n(both Mg under 2.6 A in HOLO for all four)',fontsize=9)
ax2.legend(fontsize=6.3); ax2.grid(axis='y',alpha=.25)

# (3) docking scores apo vs holo + crystal refs
ax3=fig.add_subplot(gs[0,2])
dk=g['docking_vina_top_pose_kcalmol']; x=np.arange(4); w=0.22
apo=[dk[d]['apo_Nov24_e32'] for d in drugs]; holo=[dk[d]['HOLO_e32'] for d in drugs]
pfv=[-11.40,-11.41,-10.73,-10.55]; hiv=[-10.93,-10.37,-9.78,-10.35]
ax3.bar(x-1.5*w,pfv,w,label='PFV 3S3M xtal',color='#444')
ax3.bar(x-0.5*w,hiv,w,label='HIV-1 6PUW xtal',color='#999')
ax3.bar(x+0.5*w,apo,w,label='FIV apo (Nov24)',color='#c0392b')
ax3.bar(x+1.5*w,holo,w,label='FIV HOLO (today)',color='#1f4e79')
ax3.set_xticks(x); ax3.set_xticklabels(drugs); ax3.set_ylabel('Vina top-pose (kcal/mol)')
ax3.set_title('Docking scores (e32, seed 42, same 24 A box)\nVina has NO metal term',fontsize=9)
ax3.legend(fontsize=6.3); ax3.invert_yaxis(); ax3.grid(axis='y',alpha=.25)

# (4) Mg coordination of triad (holo vs apo vs crystal)
ax4=fig.add_subplot(gs[1,0])
mg=g['Mg_carboxylate_coordination_A_per_ion']; res=['D66','D118','E154']; x=np.arange(3); w=0.25
ax4.bar(x-w,[min(mg[r]['apo_Nov24']) for r in res],w,label='apo Nov24 (nearest Mg)',color='#c0392b')
ax4.bar(x,[min(mg[r]['HOLO_today']) for r in res],w,label='HOLO (nearest Mg)',color='#1f4e79')
ax4.bar(x+w,[min(mg[r]['HIV_6PUW']) for r in res],w,label='HIV 6PUW (nearest Mg)',color='#2e8b57')
ax4.axhline(1.8,color='red',ls=':',lw=1,label='1.8 A (too short below)')
ax4.axhspan(2.0,2.2,color='green',alpha=.12,label='physical 2.0-2.2 A')
ax4.set_xticks(x); ax4.set_xticklabels(res); ax4.set_ylabel('Mg-carboxylate O min dist (A)')
ax4.set_title('Mg2+ coordination: apo short contacts (1.37/1.74 A)\nfixed in HOLO (all >=2.05 A)',fontsize=9)
ax4.legend(fontsize=6.3); ax4.grid(axis='y',alpha=.25)

# (5+6) caveat text panel
ax5=fig.add_subplot(gs[1,1:]); ax5.axis('off')
pc=g['positive_control_DTG_into_3S3M']
txt=[
 'WHAT CHANGED (2026-11-25 HOLO refinement)  --  COMPUTATIONAL PREDICTION, NOT PROOF',
 '',
 'METHOD: FIV IN CCD OmegaFold model (Nov24) superposed on 6PUW chain A.',
 '  Triad D66/D118/E154 side chains + 140s loop (143-148) backbone restrained to the',
 '  6PUW HOLO template (PyMOL sculpting; ideal-geometry reference captured before',
 '  distortion; carboxylate O + loop CA pinned, rest relaxed). 2 Mg2+ from 6PUW.',
 '',
 'RESULT (the key question -- does holo restore two-metal chelation?): YES, all four.',
 '  Top-pose Mg closest-approach: DTG 2.46/2.54  BIC 2.35/2.43  RAL 2.2/2.56  CAB 2.4/2.46',
 '  (apo Nov24 was 4-6 A for all four; nothing chelated).',
 '  Triad D118-E154 6.63 A (apo) -> 4.36 A (holo = crystal).  No Mg-O contact < 1.8 A.',
 '  Fold preserved: refined vs 6PUW CCD 0.91 A; global backbone moved only 0.51 A.',
 f"  POSITIVE CONTROL: DTG re-docked into real PFV 3S3M crystal = {pc['score']} kcal/mol,",
 f"    RMSD-to-crystal {pc['rmsd_to_crystal_obrms_A']} A (obrms), Mg {pc['Mg_closest_approach_A']} A -> protocol PASSES.",
 '',
 'HONEST CAVEATS',
 '  * The holo metal site is RESTRAINED TO the 6PUW template (carboxylate O and both Mg',
 '    copied from 6PUW). Restored chelation shows the pocket is now geometrically',
 '    COMPETENT for INSTI binding; it is NOT an independent prediction of FIV metal geometry.',
 '  * Vina has no metal-coordination term. HOLO scores are bunched -10.1..-11.1 kcal/mol,',
 '    inside Vina ~1.5 kcal/mol error -> fit to say "binds in a chelation-competent pose",',
 '    NOT to finely rank affinities. The apo "raltegravir-last" signal DISAPPEARED in holo,',
 '    so it was likely a broken-metal-site artifact; do not over-read either days ranking.',
 '  * Still a single-chain prediction, no MD, no experimental FIV IN structure exists.',
 '  * Nothing here is efficacy data. Never give a cat a human antiretroviral without a vet.',
]
ax5.text(0,1,'\n'.join(txt),va='top',family='monospace',fontsize=8.5)
fig.suptitle('FIV integrase CCD: APO -> HOLO refinement + INSTI re-docking  (2026-11-25, COMPUTATIONAL PREDICTION)',fontsize=13,y=0.98)
fig.savefig('/workspace/molmodel/renders/20261125_FIV_IN_CCD_holo_triad_Mg_docking.png',dpi=155,bbox_inches='tight')
print('saved figure')
