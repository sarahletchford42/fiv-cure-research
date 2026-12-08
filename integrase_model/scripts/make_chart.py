import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B='/workspace/molmodel/integrase_model/'
st=json.load(open(B+'results/plddt_stats.json'))
pl=st['CCD']['per_residue']; res=np.array(sorted(int(k) for k in pl)); val=np.array([pl[str(r)] if str(r) in pl else pl[r] for r in res],dtype=float)
fig=plt.figure(figsize=(15,9.5))
gs=fig.add_gridspec(2,2,height_ratios=[1,1.1],hspace=0.33,wspace=0.22)
# --- pLDDT profile ---
ax=fig.add_subplot(gs[0,:])
ax.plot(res,val,color='#1f4e79',lw=1.6)
ax.fill_between(res,val,70,where=val>=70,color='#4a90d9',alpha=.3)
ax.axhline(70,color='orange',ls='--',lw=1,label='pLDDT 70 (confident)')
ax.axhline(90,color='green',ls=':',lw=1,label='pLDDT 90 (very high)')
for r,lab in [(66,'D66'),(118,'D118'),(154,'E154')]:
    ax.axvline(r,color='crimson',lw=1,alpha=.7); ax.text(r,101,lab,ha='center',color='crimson',fontsize=9)
ax.set_xlabel('FIV integrase residue (IN-local numbering; pol = +843)')
ax.set_ylabel('pLDDT (B-factor col.)')
ax.set_ylim(40,108); ax.legend(loc='lower right',fontsize=8)
ax.set_title(f"PREDICTION: per-residue confidence, FIV Petaluma IN CCD (UniProt P16088 pol 899-1049)\n"
             f"OmegaFold model-1, 4 cycles, CPU. mean pLDDT {st['CCD']['mean_pLDDT']}, median {st['CCD']['median_pLDDT']}, "
             f"active-site mean {st['CCD']['active_site_mean_pLDDT']}",fontsize=10)
# --- docking comparison ---
ax2=fig.add_subplot(gs[1,0])
drugs=['dolutegravir','bictegravir','raltegravir','cabotegravir']
series={
 'PFV 3S3M (crystal)':[-11.40,-11.41,-10.55,-10.73],
 'HIV-1 6PUW (crystal)':[-10.93,-10.37,-10.35,-9.78],
 'FIV crude swap (Nov23)':[-10.83,-10.62,-10.11,-10.68],
 'FIV OmegaFold+DNA ctx (Nov24)':[-9.742,-10.13,-8.89,-9.74],
 'FIV OmegaFold CCD alone (Nov24)':[-7.415,-7.185,-7.437,-7.40],
}
x=np.arange(len(drugs)); w=0.16
cols=['#444444','#777777','#e07b39','#1f4e79','#8fb8e0']
for i,(k,v) in enumerate(series.items()):
    ax2.bar(x+(i-2)*w,v,w,label=k,color=cols[i])
ax2.set_xticks(x); ax2.set_xticklabels([d[:3].upper() for d in drugs])
ax2.set_ylabel('Vina top-pose score (kcal/mol)')
ax2.set_title('PREDICTION: AutoDock Vina 1.2.7, exhaustiveness 32, seed 42, 24 A box\n(more negative = better predicted; Vina has NO Mg coordination term)',fontsize=9)
ax2.legend(fontsize=7.5,loc='lower left'); ax2.invert_yaxis(); ax2.grid(axis='y',alpha=.25)
# --- superposition / triad panel ---
ax3=fig.add_subplot(gs[1,1]); ax3.axis('off')
tri=json.load(open(B+'results/model_triad_geometry.json'))
cry=json.load(open(B+'results/crystal_triad_geometry.json'))
txt=[
 'FOLD VALIDATION (PyMOL 3.1)',
 '  FIV CCD model -> HIV-1 6PUW chain A CCD (50-212):',
 '     super  RMSD 0.97 A / 799 atoms (init 1.55 A / 928)',
 '     cealign RMSD 1.54 A / 144 residues',
 '  FIV CCD model -> PFV 3S3M chain A CCD (115-275):',
 '     super  RMSD 1.23 A / 665 atoms (init 2.46 A / 816)',
 '     cealign RMSD 2.45 A / 144 residues',
 '',
 'DDE TRIAD, carboxylate-carboxylate min distance (A)',
 '                        D1-D2   D1-E    D2-E',
 f"  FIV model (D66/D118/E154)  {tri['model_carboxylate_min_dists']['D66-D118']:>5}  {tri['model_carboxylate_min_dists']['D66-E154']:>5}  {tri['model_carboxylate_min_dists']['D118-E154']:>5}",
 f"  HIV-1 6PUW (D64/D116/E152) {cry['HIV1_6PUW']['carboxylate_min_dists']['64-116']:>5}  {cry['HIV1_6PUW']['carboxylate_min_dists']['64-152']:>5}  {cry['HIV1_6PUW']['carboxylate_min_dists']['116-152']:>5}",
 f"  PFV 3S3M (D128/D185/E221)  {cry['PFV_3S3M']['carboxylate_min_dists']['128-185']:>5}  {cry['PFV_3S3M']['carboxylate_min_dists']['128-221']:>5}  {cry['PFV_3S3M']['carboxylate_min_dists']['185-221']:>5}",
 '',
 'Triad CA offset model vs HIV-1 equivalent after superposition:',
 f"  D66->D64 {tri['model_vs_HIV_triad_CA_offset']['66->64']} A, D118->D116 {tri['model_vs_HIV_triad_CA_offset']['118->116']} A, E154->E152 {tri['model_vs_HIV_triad_CA_offset']['154->152']} A",
 '',
 'HONEST CAVEATS',
 '  * ESMFold public API (api.esmatlas.com) returns 504 for every',
 '    uncached sequence -> fallback was OmegaFold v1 run locally (CPU).',
 '  * Model is an APO single chain: no Mg, no viral DNA, no partner',
 '    protomer. Mg2+ were transplanted from 6PUW after superposition.',
 '  * NO top pose chelates both Mg2+ in the new model (4-6 A), unlike',
 '    the crude Nov-23 swap. Apo 140s-loop conformation is the suspect.',
 '  * Vina scores are rank hints, not affinities. Not proof. Not',
 '    veterinary advice.',
]
ax3.text(0,1,'\n'.join(txt),va='top',family='monospace',fontsize=8.6)
fig.suptitle('FIV integrase CCD: real-sequence structure prediction + INSTI re-docking  (2026-11-24, COMPUTATIONAL PREDICTION)',fontsize=12,y=0.985)
fig.savefig('/workspace/molmodel/renders/20261124_FIV_IN_CCD_model_pLDDT_and_docking.png',dpi=160,bbox_inches='tight')
print('saved chart')
