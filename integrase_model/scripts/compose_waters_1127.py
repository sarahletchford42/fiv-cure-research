"""Compose the 2026-11-27 with-water release panels into one labelled figure."""
import json, matplotlib
import os
matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.image as mpimg
info=json.load(open('results/waters/panels.json'))
agg=json.load(open('results/waters/aggregate.json'))
ks=[k for k in ('xtal','rel','relb') if k in info]
fig,axes=plt.subplots(1,len(ks),figsize=(5.8*len(ks),6.6))
if len(ks)==1: axes=[axes]
for ax,k in zip(axes,ks):
    ax.imshow(mpimg.imread(info[k]['panel'])); ax.axis('off')
    mm=info[k]['Mg_Mg']
    ax.set_title(info[k]['title']+f"\nD118-E154 = {info[k]['d118_154']:.2f} A"
                 +(f"   Mg-Mg = {mm:.2f} A" if mm else ''),fontsize=11)
v=agg['groups'].get('hivwat',{}).get('verdict','?')
vb=agg['groups'].get('hivwatbic',{}).get('verdict','?')
fig.suptitle('HIV-1 POSITIVE CONTROL WITH THE THREE 6PUW FIRST-SHELL Mg2+ WATERS - 2026-11-27\n'
             f'Gate verdict: no-inhibitor control {v}, +bictegravir control {vb}.\n'
             'Teal spheres = the retained crystal waters (HOH A403 1.92 A, A409 2.14 A from Mg 301; F101 2.04 A from Mg 302), TIP3P, free to move.\n'
             'COMPUTATIONAL PREDICTION (ff14SB / DNA.OL15 / OBC2 + explicit first-shell TIP3P, 20 ps, 300 K) - not a measurement. '
             'Black dashes: D118-E154. Dark green: Mg-Mg. Pale green: Mg-carboxylate <2.7 A. Teal: Mg-water <3.2 A. Yellow: Mg-bictegravir <2.8 A.',
             fontsize=10.5,y=1.09)
out=os.environ.get('OUTPNG','/workspace/molmodel/renders/20261127_HIV1_firstshell_waters_control.png')
fig.savefig(out,dpi=150,bbox_inches='tight'); print('saved',out)
