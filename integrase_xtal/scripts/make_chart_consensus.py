
import json, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
base="/workspace/molmodel/integrase_xtal/results/consensus"
S=json.load(open(base+"/scores.json"))
RECS=["apo_xtal","templated_holo","released_s1","released_s2"]
RL=["apo crystal\n(4PA1)","templated\nholo","released\ns1","released\ns2"]
LIGS=["bictegravir","cabotegravir","dolutegravir","raltegravir"]
COL=dict(zip(LIGS,["#1f77b4","#2ca02c","#d62728","#9467bd"]))
SEEDS=["11","42","2718"]
def m(r,l,sf): return st.mean(S[f"{r}|{l}|{sf}|{s}"] for s in SEEDS)
def e(r,l,sf): return st.pstdev([S[f"{r}|{l}|{sf}|{s}"] for s in SEEDS])
fig,axes=plt.subplots(1,3,figsize=(16,5.6))
for ax,sf in zip(axes[:2],["vina","vinardo"]):
    x=np.arange(len(RECS)); w=0.2
    for i,l in enumerate(LIGS):
        v=[m(r,l,sf) for r in RECS]; er=[e(r,l,sf) for r in RECS]
        ax.bar(x+(i-1.5)*w,v,w,yerr=er,capsize=2,color=COL[l],label=l)
        for xi,vi in zip(x+(i-1.5)*w,v): ax.text(xi,vi-0.06,f"{vi:.2f}",ha="center",va="top",fontsize=6.5,rotation=90,color="white")
    ax.set_xticks(x); ax.set_xticklabels(RL,fontsize=9)
    ax.set_ylabel("top-pose score (kcal/mol)")
    ax.set_title(f"{sf} scoring - 3 seeds, exh 16, same 24 A box")
    ax.invert_yaxis(); ax.legend(fontsize=7,loc="lower right"); ax.grid(axis="y",alpha=.25)
ax=axes[2]
for l in LIGS:
    ranks=[]
    labs=[]
    for r in RECS:
        for sf in ["vina","vinardo"]:
            order=sorted(LIGS,key=lambda q:m(r,q,sf))
            ranks.append(order.index(l)+1); labs.append(f"{r.split('_')[0][:3]}/{sf[:4]}")
    ax.plot(range(len(ranks)),ranks,"o-",color=COL[l],label=l,lw=1.6,ms=5)
ax.set_xticks(range(8)); ax.set_xticklabels(labs,rotation=60,fontsize=7)
ax.set_yticks([1,2,3,4]); ax.invert_yaxis(); ax.set_ylabel("rank (1 = best score)")
ax.set_title("the ranking flips with every receptor/function\n(seed noise sd ~0.02 kcal/mol)")
ax.grid(alpha=.25); ax.legend(fontsize=7)
fig.suptitle("FIV integrase CCD: 4 INSTIs x 4 receptor states x 2 scoring functions x 3 seeds (96 docks) - SIMULATION, not efficacy data",fontsize=11)
fig.tight_layout()
fig.savefig("/workspace/molmodel/renders/20261207_FIV_IN_consensus_crossdock.png",dpi=160)
print("ok")
