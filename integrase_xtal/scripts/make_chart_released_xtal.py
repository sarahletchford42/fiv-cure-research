
import json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
d=json.load(open('results/released/pose_contacts_released.json'))
drugs=['bictegravir','dolutegravir','cabotegravir','raltegravir']
short=['BIC','DTG','CAB','RAL']
templated={'dolutegravir':-10.01,'bictegravir':-10.00,'cabotegravir':-9.73,'raltegravir':-9.10}
apo={'dolutegravir':-9.38,'bictegravir':-8.51,'cabotegravir':-8.87,'raltegravir':-9.70}
s1=[d['xholo_mglight_s1']['drugs'][k]['vina'] for k in drugs]
s2=[d['xholo_mglight_s2']['drugs'][k]['vina'] for k in drugs]
tm=[templated[k] for k in drugs]; ap=[apo[k] for k in drugs]
x=np.arange(len(drugs)); w=0.2
fig,ax=plt.subplots(1,2,figsize=(13.5,5.4))
a=ax[0]
a.bar(x-1.5*w,ap,w,label='apo crystal (Nov 30)',color='#9e9e9e')
a.bar(x-0.5*w,tm,w,label='templated holo (Dec 1)',color='#1f77b4')
a.bar(x+0.5*w,s1,w,label='released, replica 1 (today)',color='#d62728')
a.bar(x+1.5*w,s2,w,label='released, replica 2 (today)',color='#e377c2')
for xs,ys in ((x-1.5*w,ap),(x-0.5*w,tm),(x+0.5*w,s1),(x+1.5*w,s2)):
    for xi,yi in zip(xs,ys): a.text(xi,yi-0.12,'%.2f'%yi,ha='center',va='top',fontsize=7,rotation=90,color='white')
a.set_xticks(x); a.set_xticklabels(short); a.set_ylim(-11,0)
a.set_ylabel('AutoDock Vina score (kcal/mol, lower = better)')
a.set_title('INSTIs docked into the RELEASED FIV integrase pocket\n(4PA1 crystal, restraints off, in 6PUW intasome context)',fontsize=10)
a.legend(fontsize=8,loc='lower right')
a.axhline(0,color='k',lw=.8)
b=ax[1]
for i,(tag,col,mk) in enumerate([('xholo_mglight_s1','#d62728','o'),('xholo_mglight_s2','#e377c2','s')]):
    far=[max(d[tag]['drugs'][k]['top_pose_Mg_min_dists']) for k in drugs]
    near=[min(d[tag]['drugs'][k]['top_pose_Mg_min_dists']) for k in drugs]
    b.plot(x+(i-0.5)*0.12,near,mk,color=col,ms=8,label='replica %d, nearer Mg'%(i+1))
    b.plot(x+(i-0.5)*0.12,far,mk,mfc='none',color=col,ms=10,label='replica %d, farther Mg'%(i+1))
b.axhline(2.6,ls='--',c='k',lw=1)
b.text(3.45,2.63,'two-metal chelation cutoff 2.6 A',ha='right',fontsize=8)
b.set_xticks(x); b.set_xticklabels(short); b.set_ylabel('top-pose distance to each Mg2+ (A)')
b.set_ylim(1.8,5.0)
b.set_title('Does the top pose still bridge BOTH magnesiums?\n(filled = nearer metal, open = farther metal)',fontsize=10)
b.legend(fontsize=8,loc='upper left')
plt.tight_layout()
out='/workspace/molmodel/renders/20261204_4PA1_released_INSTI_docking.png'
plt.savefig(out,dpi=150); print(out)
