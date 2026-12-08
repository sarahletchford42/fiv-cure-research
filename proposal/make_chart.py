
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

fig = plt.figure(figsize=(15,8.5), dpi=150)
fig.suptitle("Proposed in-vitro INSTI dose-response in FIV-infected feline cells  (hypothetical study design, 48,600 USD / 12 months)", fontsize=13, fontweight="bold")

ax = fig.add_subplot(2,2,1)
items = ["Personnel\n(0.4 FTE tech)","SPF cat PBMC +\ncell culture","Compounds &\nreference stds","p24/p25 ELISA +\nRT activity kits","qPCR (2-LTR,\ntotal provirus)","Cytotoxicity\n(MTT/PI)","Publication &\ndata deposit"]
vals = [24000, 6500, 3200, 6400, 4800, 1700, 2000]
cols = plt.cm.viridis(np.linspace(0.15,0.85,len(items)))
ax.barh(range(len(items)), vals, color=cols)
ax.set_yticks(range(len(items))); ax.set_yticklabels(items, fontsize=8)
ax.invert_yaxis(); ax.set_xlabel("USD")
ax.set_title("A. Budget, sized to EveryCat's 50,000 USD cap", fontsize=10, loc="left")
for i,v in enumerate(vals):
    ax.text(v+300, i, format(v, ",d") + " USD", va="center", fontsize=8)
ax.set_xlim(0,32000); ax.grid(axis="x", alpha=.3)

ax = fig.add_subplot(2,2,2)
drugs = ["dolutegravir","bictegravir","cabotegravir","raltegravir","L-870,810 (ref)","AZT (ref NRTI)"]
concs = ["0","0.1 nM","1 nM","10 nM","100 nM","1 uM","10 uM"]
ax.imshow(np.ones((len(drugs), len(concs))), cmap="Blues", vmin=0, vmax=3)
ax.set_xticks(range(len(concs))); ax.set_xticklabels(concs, fontsize=8, rotation=45)
ax.set_yticks(range(len(drugs))); ax.set_yticklabels(drugs, fontsize=8)
for i in range(len(drugs)):
    for j in range(len(concs)):
        ax.text(j,i,"n=3",ha="center",va="center",fontsize=6,color="#20406a")
ax.set_title("B. 6 drugs x 7 concentrations x triplicate, in 2 cell systems\n(MBM feline T cells + primary SPF-cat PBMC) = 252 wells/system", fontsize=10, loc="left")

ax = fig.add_subplot(2,2,3)
ax.set_xlim(-1,16); ax.set_ylim(0,5); ax.axis("off")
ax.set_title("C. Per-experiment timeline (days post-infection)", fontsize=10, loc="left")
events = [(0,"Infect FIV-Pet /\nclade B field isolate\n+ drug added",1),(0.6,"12-24 h: qPCR\ntotal provirus\n& 2-LTR circles",0),(3,"d3 supernatant\np25 ELISA",1),(7,"d7 p25 ELISA -> EC50\nMTT/PI -> CC50, SI",0),(14,"d14 repeat in\nPBMC arm",1)]
ax.plot([0,14],[2.5,2.5],color="#444",lw=2)
for x,label,up in events:
    ax.plot([x],[2.5],"o",color="#1f77b4")
    ax.annotate(label, (x,2.5), xytext=(x, 2.8 if up else 2.2), fontsize=7.5, ha="left", va="bottom" if up else "top")

ax = fig.add_subplot(2,2,4); ax.axis("off")
ax.set_title("D. What the result decides", fontsize=10, loc="left")
txt = ("Primary endpoint: EC50 of each INSTI against FIV in feline cells.\n"
       "Secondary: CC50, selectivity index, 2-LTR circle accumulation\n"
       "(integration block, as Savarino 2007 showed for L-870,810).\n\n"
       "Decision rule (pre-registered):\n"
       "  EC50 < 50 nM and SI > 1000  -> candidate for a cat PK/safety study\n"
       "  EC50 50-500 nM              -> keep as combination partner only\n"
       "  EC50 > 500 nM or SI < 100   -> drop\n\n"
       "Why it matters: the docking arc (Nov 23 - Dec 7) could not rank these\n"
       "four drugs - 96 runs showed the winner changes with the receptor\n"
       "snapshot. Only a cell-based EC50 settles it. No EC50 is published for\n"
       "dolutegravir, bictegravir or cabotegravir against FIV.\n\n"
       "HYPOTHETICAL PROPOSAL - no wet-lab work has been performed.\n"
       "No cat should receive a human antiretroviral except on a vet's call.")
ax.text(0.0,0.95,txt,fontsize=8.6,va="top")

plt.tight_layout(rect=[0,0,1,0.95])
plt.savefig("/workspace/molmodel/renders/20261208_FIV_INSTI_invitro_proposal.png", bbox_inches="tight")
print("saved")
