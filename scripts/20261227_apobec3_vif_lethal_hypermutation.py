#!/usr/bin/env python3
"""FIV Dec-27: feline APOBEC3 lethal-hypermutation model (Vif-antagonist lever).
Real target counts from FIV Petaluma NC_001482.1 ORFs; editing densities are an
illustrative Poisson toy model (NOT a measurement). See notes md for provenance.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# --- Real FIV Petaluma NC_001482.1 ORF target counts (computed from the genome) ---
orf_names = ["gag","pol","vif","orfA","env"]
trp       = np.array([ 6, 23, 12,  4, 28])      # TGG codons
lethal_any= np.array([12, 46, 24,  8, 56])      # single G->A edits creating a stop (2 per Trp)
lethal_ga = np.array([ 2, 12,  4,  1, 13])      # subset in feline-A3 preferred plus-strand GA context
L_GA  = int(lethal_ga.sum())   # 32
L_ANY = int(lethal_any.sum())  # 146
TRP   = int(trp.sum())         # 73

fig, (axA, axB) = plt.subplots(1, 2, figsize=(14.5, 6.2))

# ---------------- Panel A: lethal-hypermutation dose-response ----------------
q = np.linspace(0, 0.30, 400)   # per-target G->A edit probability per new genome
f_ga  = np.exp(-q * L_GA)       # GA-context Trp->stop targets only (conservative)
f_any = np.exp(-q * L_ANY)      # all Trp->stop targets (heavy, context-relaxed editing)
axA.plot(q*100, f_ga*100,  color="#c0392b", lw=2.6, label=f"GA-context Trp$\\to$stop only (L={L_GA})")
axA.plot(q*100, f_any*100, color="#2471a3", lw=2.6, label=f"all Trp$\\to$stop targets (L={L_ANY})")
for frac, lab in [(0.10,"90%"),(0.01,"99%"),(0.001,"99.9%")]:
    qneed = -np.log(frac)/L_GA
    if qneed <= q.max():
        axA.plot([qneed*100]*2,[0,frac*100],ls=":",color="#7f8c8d",lw=1)
        axA.annotate(f"{lab} kill @ q={qneed*100:.1f}%", (qneed*100, frac*100),
                     xytext=(qneed*100+1.2, frac*100+6), fontsize=8, color="#555")
axA.axhline(1, color="#aaa", lw=0.7, ls="--")
axA.set_xlabel("Restored feline A3 editing density q  (% of target G's edited per new genome)")
axA.set_ylabel("Replication-competent provirus fraction  $f_{inf}=e^{-qL}$  (%)")
axA.set_title("A. Feline A3Z3/A3Z2Z3 lethal hypermutation of FIV\n(Poisson toy model; real target counts)", fontsize=11)
axA.set_ylim(0.05, 120); axA.set_yscale("log"); axA.set_xlim(0,30)
axA.legend(loc="upper right", fontsize=9); axA.grid(alpha=0.25, which="both")

# ---------------- Panel B: lethal G->A targets per ORF (real) ----------------
x = np.arange(len(orf_names))
axB.bar(x, lethal_any, width=0.62, color="#aed6f1", edgecolor="#2471a3", label="all Trp$\\to$stop single G$\\to$A sites")
axB.bar(x, lethal_ga,  width=0.62, color="#e74c3c", edgecolor="#922b21", label="in feline-A3 GA context")
for xi, (a,ga) in enumerate(zip(lethal_any, lethal_ga)):
    axB.text(xi, a+0.8, str(a), ha="center", fontsize=9, color="#2471a3")
    axB.text(xi, ga/2 if ga>2 else ga+0.3, str(ga), ha="center", va="center" if ga>2 else "bottom", fontsize=8, color="white" if ga>2 else "#922b21", fontweight="bold")
axB.set_xticks(x); axB.set_xticklabels(orf_names)
axB.set_ylabel("Single G$\\to$A edits that create a premature stop")
axB.set_title(f"B. Where one edit is lethal (FIV Petaluma NC_001482.1)\n{TRP} Trp codons - {L_ANY} stop-generating G$\\to$A sites, {L_GA} in GA context", fontsize=11)
axB.legend(loc="upper left", fontsize=9); axB.grid(axis="y", alpha=0.25)

fig.suptitle("Switching on the cat's own restriction factor: a Vif-antagonist / lethal-hypermutation lever against FIV", fontsize=12.5, y=0.99)
fig.text(0.5, 0.005, "In-silico PREDICTION, not a measurement or clinical advice. Editing densities q are an illustrative Poisson model; target counts are real FIV Petaluma ORF counts. Two-lock caveat: FIV counteracts feline A3 with BOTH Vif and protease (Yoshikawa 2017), so a Vif-only antagonist may be insufficient.", ha="center", fontsize=7.3, color="#666", wrap=True)
fig.tight_layout(rect=[0,0.025,1,0.965])
out="renders/20261227_apobec3_vif_lethal_hypermutation.png"
fig.savefig(out, dpi=135)
print("WROTE", out)
