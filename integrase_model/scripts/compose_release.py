"""Compose the three release-test panels into one labelled figure."""
import json, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.image as mpimg
info=json.load(open('results/release/panels.json'))
agg={(e['tag'],e['state']):e for e in json.load(open('results/release/aggregate.json'))}
ref=json.load(open('results/release/reference_geometry.json'))
tag=[k for k in agg if k[1]=='quench' and k[0]=='holo_mgfree_s2'][0][0]
sub={'apo':f"D118-E154 = {ref[1]['d_BC_(118-154)']:.2f} A   (Mg-O 1.74 / 1.37 A)",
     'holo':f"D118-E154 = {ref[0]['d_BC_(118-154)']:.2f} A   (Mg-O 2.05 / 2.05 A)",
     'rel':f"D118-E154 = {agg[(tag,'quench')]['d_118_154']:.2f} A   (Mg-O {agg[(tag,'quench')]['Mg1_minO']:.2f} / {agg[(tag,'quench')]['Mg2_minO']:.2f} A)"}
fig,axes=plt.subplots(1,3,figsize=(17,6.4))
for ax,k in zip(axes,['apo','holo','rel']):
    ax.imshow(mpimg.imread(info[k]['panel'])); ax.axis('off')
    ax.set_title(info[k]['title']+'\n'+sub[k],fontsize=11)
fig.suptitle('FIV integrase catalytic triad + 2 Mg2+: the holo geometry does NOT survive release of the HIV-template restraints\n'
             'COMPUTATIONAL PREDICTION (ff14SB/OBC2, 20 ps, 300 K) - not a measurement. Black dashes: D118-E154 carboxylates. Green dashes: Mg-carboxylate contacts under 2.7 A.',
             fontsize=11.5,y=1.04)
out='/workspace/molmodel/renders/20261125_FIV_IN_CCD_apo_vs_holo_vs_released_triad.png'
fig.savefig(out,dpi=150,bbox_inches='tight'); print('saved',out)
