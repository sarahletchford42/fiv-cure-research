import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

geom=json.load(open('results/holo/geom_xtal.json'))
pose=json.load(open('results/holo/pose_contacts_holo_xtal.json'))

fig=plt.figure(figsize=(16,6.2),dpi=100)
gs=fig.add_gridspec(1,3,width_ratios=[1.05,0.9,1.25],wspace=0.32)

# --- Panel A: triad carboxylate spacing ---
axA=fig.add_subplot(gs[0,0])
pairs=['D66-D118','D66-E154','D118-E154']
apo=[geom['apo_4PA1']['carboxylate_min'][k] for k in ['66-118','66-154','118-154']]
holo=[geom['holo_refined_4PA1']['carboxylate_min'][k] for k in ['66-118','66-154','118-154']]
ref6=[geom['HIV1_6PUW']['carboxylate_min'][k] for k in ['64-116','64-152','116-152']]
ref3=[geom['PFV_3S3M']['carboxylate_min'][k] for k in ['128-185','128-221','185-221']]
x=np.arange(3); w=0.2
axA.bar(x-1.5*w,apo,w,label='apo crystal 4PA1 (before)',color='#d95f5f')
axA.bar(x-0.5*w,holo,w,label='holo-refined 4PA1 (after)',color='#4a7fb5')
axA.bar(x+0.5*w,ref6,w,label='HIV-1 6PUW (holo ref)',color='#5aa469')
axA.bar(x+1.5*w,ref3,w,label='PFV 3S3M (holo ref)',color='#9c7fb5')
axA.set_xticks(x); axA.set_xticklabels(pairs)
axA.set_ylabel('carboxylate min distance (Å)')
axA.set_title('DDE triad spacing\nbefore vs after refinement vs holo ref',fontsize=11)
axA.legend(fontsize=7.5,loc='upper left')
for i,v in enumerate(apo): axA.text(i-1.5*w,v+0.1,f'{v:.1f}',ha='center',fontsize=6.5)
for i,v in enumerate(holo): axA.text(i-0.5*w,v+0.1,f'{v:.1f}',ha='center',fontsize=6.5)
axA.set_ylim(0,13.5)

# --- Panel B: Mg2+ coordination (min Mg-O per triad residue) ---
axB=fig.add_subplot(gs[0,1])
res=['D66','D118','E154']
def mgmin(d,keys): return [d[k][0] for k in keys]
apoMg=mgmin(geom['apo_4PA1']['Mg_coord_transplanted'],['66','118','154'])
holoMg=mgmin(geom['holo_refined_4PA1']['Mg_coord_transplanted'],['66','118','154'])
ref6Mg=mgmin(geom['HIV1_6PUW']['Mg_coord'],['64','116','152'])
x=np.arange(3); w=0.26
axB.bar(x-w,apoMg,w,label='apo crystal (before)',color='#d95f5f')
axB.bar(x,holoMg,w,label='holo-refined (after)',color='#4a7fb5')
axB.bar(x+w,ref6Mg,w,label='6PUW (holo ref)',color='#5aa469')
axB.axhline(2.1,ls='--',c='grey',lw=1); axB.text(2.4,2.18,'~2.1 Å ideal',fontsize=7,color='grey')
axB.axhline(1.8,ls=':',c='red',lw=1); axB.text(2.4,1.5,'<1.8 Å unphysical',fontsize=7,color='red')
axB.set_xticks(x); axB.set_xticklabels(res)
axB.set_ylabel('nearest Mg²⁺–carboxylate O (Å)')
axB.set_title('Two-metal coordination\n(2 Mg²⁺ transplanted from 6PUW)',fontsize=11)
axB.legend(fontsize=7.5)
for i,v in enumerate(apoMg): axB.text(i-w,v+0.1,f'{v:.1f}',ha='center',fontsize=6.5)
for i,v in enumerate(holoMg): axB.text(i,v+0.1,f'{v:.2f}',ha='center',fontsize=6.5)
axB.set_ylim(0,8.5)

# --- Panel C: INSTI Vina scores across 3 receptors ---
axC=fig.add_subplot(gs[0,2])
drugs=['dolutegravir','bictegravir','cabotegravir','raltegravir']
lab=['DTG','BIC','CAB','RAL']
model_holo={'dolutegravir':-10.06,'bictegravir':-11.14,'cabotegravir':-10.53,'raltegravir':-10.61}  # Nov25
apo_xtal={'dolutegravir':-9.38,'bictegravir':-8.51,'cabotegravir':-8.87,'raltegravir':-9.70}        # Nov30
today=json.load(open('results/holo/scores_today.json'))
x=np.arange(4); w=0.26
mh=[model_holo[d] for d in drugs]; ax_=[apo_xtal[d] for d in drugs]; td=[today[d] for d in drugs]
chel=[pose[d]['top_pose_both_chelated_<2.6A'] for d in drugs]
axC.bar(x-w,mh,w,label='OmegaFold-model holo (Nov 25)',color='#b5985a')
axC.bar(x,ax_,w,label='apo crystal 4PA1 (Nov 30)',color='#d95f5f')
b3=axC.bar(x+w,td,w,label='refined holo crystal (today)',color='#4a7fb5')
axC.set_xticks(x); axC.set_xticklabels(lab)
axC.set_ylabel('Vina top-pose score (kcal/mol)')
axC.set_title('INSTI docking across three receptors\n★ = today top pose chelates both Mg²⁺ (<2.6 Å)',fontsize=11)
axC.legend(fontsize=7.5,loc='lower right')
axC.invert_yaxis()
for i,v in enumerate(td):
    axC.text(i+w,v-0.12,f'{v:.1f}',ha='center',fontsize=7)
    if chel[i]: axC.text(i+w,v+0.35,'★',ha='center',fontsize=13,color='goldenrod')
for i,v in enumerate(ax_): axC.text(i,v-0.12,f'{v:.1f}',ha='center',fontsize=6.5)

fig.suptitle('FIV integrase holo refinement on the REAL 4PA1 crystal backbone (2026-12-01) — Vina has no metal term; scores are rank hints only',fontsize=11,y=0.99)
fig.text(0.5,0.005,'Computational prediction, not proof, not veterinary advice. Holo carboxylate-O geometry was restrained to the 6PUW template (equals 6PUW by construction).',ha='center',fontsize=7.5,color='#555')
fig.savefig('/workspace/molmodel/renders/20261201_4PA1_holo_refinement_triad_Mg_and_docking.png',bbox_inches='tight',dpi=100)
print('chart saved')
