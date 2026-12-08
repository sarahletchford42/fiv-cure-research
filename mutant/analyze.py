
import re, json, os
os.chdir("/workspace/molmodel/mutant")
variants=["WT","I37V","V59I","I37V_V59I","6s98S"]
ligs=["indinavir","saquinavir","darunavir","lopinavir","TL3"]
S={}
for v in variants:
    for l in ligs:
        txt=open(f"dock_{v}_{l}.log").read()
        m=re.search(r"^\s*1\s+(-?\d+\.\d+)", txt, re.M)
        S[(v,l)]=float(m.group(1))
print("ligand    " + "".join(f"{v:>12}" for v in variants))
for l in ligs:
    print(f"{l:<10}" + "".join(f"{S[(v,l)]:>12.2f}" for v in variants))
print("\nDeltas vs WT (negative = better in mutant)")
for l in ligs:
    print(f"{l:<10}" + "".join(f"{S[(v,l)]-S[('WT',l)]:>12.2f}" for v in variants))
json.dump({f"{v}|{l}":S[(v,l)] for v in variants for l in ligs}, open("scores.json","w"), indent=1)

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
x=np.arange(len(ligs)); w=0.16
fig,ax=plt.subplots(figsize=(10,5.5))
cols=["#555555","#1f77b4","#2ca02c","#ff7f0e","#d62728"]
for i,v in enumerate(variants):
    ax.bar(x+(i-2)*w, [S[(v,l)] for l in ligs], w, label=v.replace("_","+").replace("6s98S","6s-98S (6 mut)"), color=cols[i])
ax.set_xticks(x); ax.set_xticklabels([l if l!="TL3" else "TL-3 (ref)" for l in ligs])
ax.set_ylabel("AutoDock Vina affinity (kcal/mol)")
ax.set_title("FIV protease 1B11: wild type vs HIV-like active-site mutants\nSIMULATION - Vina docking, exhaustiveness 16, seed 42")
ax.invert_yaxis(); ax.legend(fontsize=8); ax.grid(axis="y", alpha=.3)
fig.tight_layout(); fig.savefig("fiv_mutant_vina_comparison.png", dpi=150)
print("chart written")
