#!/usr/bin/env python3
"""
2026-12-24: EveryCat Health Foundation Pilot Protocol Design
- Aim 1: 6-allele x 14-peptide recombinant FLA-I refolding & Tm validation matrix
  (testing C1-C6 conserved FIV-Fca cocktail + E67 B-pocket P2-probe hypothesis)
- Aim 2: Exact binomial power curves for client-owned FIV+ cat PBMC IFN-gamma ELISpot
- Budget: EveryCat 2027 Spring RFP-compliant itemized budget (<=$50,000, $0 indirects)
"""

import json
import math
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap

OUT_FIG = Path("/workspace/fiv-cure-research/renders/20261224_everycat_validation_protocol.png")
OUT_JSON = Path("/workspace/fiv-cure-research/data/20261224_everycat_protocol_stats.json")

# ---------------------------------------------------------------------------
# 1. Exact binomial power calculation (one-sided alpha = 0.05 vs p0 = 0.10)
# ---------------------------------------------------------------------------
def binom_pmf(k: int, n: int, p: float) -> float:
    return math.comb(n, k) * (p ** k) * ((1.0 - p) ** (n - k))

def binom_sf(k_min: int, n: int, p: float) -> float:
    return sum(binom_pmf(k, n, p) for k in range(k_min, n + 1))

def exact_binom_power(n: int, p0: float, p1: float, alpha: float = 0.05):
    k_crit = n + 1
    for k in range(0, n + 1):
        if binom_sf(k, n, p0) <= alpha:
            k_crit = k
            break
    type1 = binom_sf(k_crit, n, p0) if k_crit <= n else 0.0
    power = binom_sf(k_crit, n, p1) if k_crit <= n else 0.0
    return k_crit, type1, power

ns = list(range(10, 37))
p0 = 0.10
p1_levels = [0.30, 0.35, 0.40, 0.50]
power_curves = {p1: [exact_binom_power(n, p0, p1)[2] for n in ns] for p1 in p1_levels}

n_design = 24
design_summary = {}
for p1 in p1_levels:
    kc, t1, pw = exact_binom_power(n_design, p0, p1)
    design_summary[f"p1_{int(p1*100)}pct"] = {
        "n": n_design,
        "k_crit": kc,
        "exact_alpha": round(t1, 4),
        "power": round(pw, 4),
    }

carrier_prob_at_least_8 = {
    f"freq_{int(q*100)}pct": round(binom_sf(8, n_design, q), 4)
    for q in [0.40, 0.50, 0.60]
}

# ---------------------------------------------------------------------------
# 2. Itemized EveryCat 2027 Spring RFP-compliant budget (<= $50,000)
# ---------------------------------------------------------------------------
budget_items = [
    ("Aim 1: Recombinant FLA-I (6 alleles + fB2m)\n& 14 synthetic peptides (>95% HPLC)", 11850),
    ("Aim 1: Refolding, SEC & CD/DSF Tm\nconsumables (84 reactions)", 4600),
    ("Aim 2: Mabtech Cat IFN-γ ELISpot Flex\n(6 × 4-plate kits @ $690 + plates)", 6420),
    ("Aim 2: PBMC isolation, blood draws &\nclient-cat clinic stipends (n = 32)", 4800),
    ("Aim 2: FLA-E/H/K amplicon NGS\ngenotyping (32 cats, barcoded)", 5280),
    ("Research Technician salary & fringe\n(0.25 FTE × 12 mo)", 13500),
    ("Open-access publication fee\n(EveryCat cap ≤ $2,000)", 2000),
]
budget_total = sum(v for _, v in budget_items)
assert budget_total <= 50000, f"Budget {budget_total} exceeds EveryCat $50,000 cap!"

# ---------------------------------------------------------------------------
# 3. Aim 1 6-allele x 14-peptide assay matrix
# ---------------------------------------------------------------------------
alleles = [
    "FLA-E*01801 (5XMF)\nD77/D116 | V67 | W167",
    "FLA-E*00301 (7XQU)\nD77/D116 | E45/Y67 | S167",
    "FLA-K*00701 (7XQS)\nN77/V116 | A67 | W167",
    "FLA-K*003:05 (YHA50180)\nD77/D116 | E67* | W167",
    "FLA-H*001:01 (UYL89724)\nN77/D116 | A67 | S167 | D155/I156",
    "FLA-H*003:01 (UYL89731)\nN77/D116 | E67* | S167 | D155/I156",
]

peptides = [
    "C1: FAPARMQCR\n(Gag MHR)",
    "C2: ALGKLAAIK\n(Gag CTD)",
    "C3: FIDWVPGHK\n(Pol RNH)",
    "C4: PARMQCRAW\n(Gag MHR)",
    "C5: FTIPLDPDY\n(Pol RT)",
    "C6: GSTGVFSSW\n(Pol dUTP)",
    "P2a: FRPARMQCR\n(C1 A2R)",
    "P2b: FKPARMQCR\n(C1 A2K)",
    "P2c: ARGKLAAIK\n(C2 L2R)",
    "P2d: ANGKLAAIK\n(C2 L2N)",
    "Pos1: RMANVSTGR\n(5XMF)",
    "Pos2: FLEQIDAYK\n(7XQU)",
    "Pos3: RSFIEDLLF\n(7XQS)",
    "Neg: DMANVSTGR\n(P1D gate)",
]

M = np.array([
    [ 2, 2, 2, 0, 0, 0,  3,  3,  3,  3,  1,  0,  0,  0],
    [ 2, 2, 2, 0, 0, 0,  3,  3,  3,  3,  0,  1,  0,  0],
    [ 0, 0, 0, 2, 2, 2,  0,  0,  0,  0,  0,  0,  1,  0],
    [ 4, 4, 4, 0, 0, 0,  3,  3,  3,  3,  4,  0,  0,  0],
    [ 4, 4, 4, 0, 0, 0,  3,  3,  3,  3,  4,  4,  0,  0],
    [ 4, 4, 4, 0, 0, 0,  3,  3,  3,  3,  4,  4,  0,  0],
])

# ---------------------------------------------------------------------------
# 4. Plot clean figure (no math parsing for $, generous spacing)
# ---------------------------------------------------------------------------
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "text.parse_math": False,
})

fig = plt.figure(figsize=(16.5, 9.2), dpi=180)
gs = fig.add_gridspec(
    2, 2,
    width_ratios=[1.35, 1.0],
    height_ratios=[1.0, 1.08],
    left=0.14, right=0.97, top=0.89, bottom=0.24,
    wspace=0.52, hspace=0.38,
)

axA = fig.add_subplot(gs[:, 0])
cmap = ListedColormap(["#e9ecef", "#1b365d", "#1b9e77", "#e69f00", "#7570b3"])
axA.imshow(M, cmap=cmap, aspect="auto", vmin=0, vmax=4)

labels_map = {0: "·", 1: "CTRL+", 2: "BIND?", 3: "E67?", 4: "X-TEST"}
text_colors = {0: "#adb5bd", 1: "white", 2: "white", 3: "#222222", 4: "white"}
for r in range(M.shape[0]):
    for c in range(M.shape[1]):
        val = int(M[r, c])
        axA.text(c, r, labels_map[val], ha="center", va="center",
                 fontsize=7.0, fontweight="bold" if val > 0 else "normal",
                 color=text_colors[val])

axA.set_xticks(range(len(peptides)))
axA.set_xticklabels(peptides, rotation=45, ha="right", fontsize=7.6)
axA.set_yticks(range(len(alleles)))
axA.set_yticklabels(alleles, fontsize=7.8)

axA.set_xticks(np.arange(-0.5, len(peptides), 1), minor=True)
axA.set_yticks(np.arange(-0.5, len(alleles), 1), minor=True)
axA.grid(which="minor", color="white", linestyle="-", linewidth=1.6)
axA.tick_params(which="minor", bottom=False, left=False)

axA.axvline(5.5, color="#222222", linestyle="--", linewidth=1.2)
axA.axvline(9.5, color="#222222", linestyle="--", linewidth=1.2)
axA.axhline(2.5, color="#222222", linestyle="-", linewidth=1.5)

axA.text(2.5, -0.62, "6-Peptide FIV-Fca Cocktail", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#1b9e77")
axA.text(7.5, -0.62, "E67 B-Pocket Probes", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#b87600")
axA.text(11.5, -0.62, "Controls", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#1b365d")

axA.set_title("A. Aim 1 Biochemical Matrix: 6 FLA-I Alleles × 14 Peptides (84 Refolding + Tm Assays)", pad=26, loc="left")

legend_patches = [
    mpatches.Patch(color="#1b9e77", label="Predicted cocktail binder (ΔTm ≥ +5°C)"),
    mpatches.Patch(color="#7570b3", label="Uncrystallized FLA-H / E67 cross-binding test"),
    mpatches.Patch(color="#e69f00", label="E67 P2-basic/polar vs aliphatic falsification"),
    mpatches.Patch(color="#1b365d", label="Solved crystal positive control (5XMF/7XQU/7XQS)"),
    mpatches.Patch(color="#e9ecef", label="Expected non-binder / P1D negative control"),
]
axA.legend(handles=legend_patches, loc="upper center", bbox_to_anchor=(0.48, -0.185),
           ncol=2, frameon=False, fontsize=7.6)

# --- Panel B (top right): Exact Binomial Power ---
axB1 = fig.add_subplot(gs[0, 1])
colors_p = {0.30: "#6c757d", 0.35: "#d95f02", 0.40: "#1b9e77", 0.50: "#1b365d"}
for p1 in p1_levels:
    axB1.plot(ns, [100 * v for v in power_curves[p1]], marker="o", markersize=3.2,
              linewidth=1.8, color=colors_p[p1], label=f"True breadth = {int(p1*100)}%")

axB1.axhline(80, color="#666666", linestyle="--", linewidth=1.0, alpha=0.8)
axB1.axhline(90, color="#222222", linestyle=":", linewidth=1.0, alpha=0.8)
axB1.axvline(n_design, color="#c0392b", linestyle="-.", linewidth=1.3)
pw35 = design_summary["p1_35pct"]["power"] * 100
pw40 = design_summary["p1_40pct"]["power"] * 100
axB1.annotate(
    f"Design: n = {n_design} FIV+ cats\n"
    f"(+ 8 FIV- controls; k ≥ {design_summary['p1_35pct']['k_crit']})\n"
    f"Power = {pw35:.1f}% @ 35% | {pw40:.1f}% @ 40%",
    xy=(n_design, pw35), xytext=(10.8, 30),
    fontsize=7.4, bbox=dict(boxstyle="round,pad=0.35", fc="#fff8f6", ec="#c0392b", lw=0.9),
    arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.1),
)
axB1.set_xlim(10, 36)
axB1.set_ylim(15, 103)
axB1.set_xlabel("Naturally FIV+ Client-Owned Cats Enrolled (n)")
axB1.set_ylabel("Statistical Power (%)")
axB1.set_title("B. Aim 2 ELISpot Power (One-Sided α = 0.05 vs 10% Null)", loc="left")
axB1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.9, fontsize=7.4)
axB1.grid(alpha=0.25)

# --- Panel C (bottom right): EveryCat $50K Budget ---
axB2 = fig.add_subplot(gs[1, 1])
b_labels = [x[0] for x in budget_items][::-1]
b_vals = [x[1] for x in budget_items][::-1]
b_colors = ["#495057", "#1b365d", "#7570b3", "#1b9e77", "#1b9e77", "#e69f00", "#e69f00"]
y_pos = np.arange(len(b_labels))
bars = axB2.barh(y_pos, [v / 1000.0 for v in b_vals], color=b_colors, height=0.68, edgecolor="white")
for bar, val in zip(bars, b_vals):
    axB2.text(bar.get_width() + 0.35, bar.get_y() + bar.get_height() / 2,
              "$" + f"{val:,}", va="center", ha="left", fontsize=7.8, fontweight="bold")

axB2.set_yticks(y_pos)
axB2.set_yticklabels(b_labels, fontsize=7.4)
axB2.set_xlim(0, 17.5)
axB2.set_xlabel("Direct Cost ($ thousands USD; EveryCat allows $0 indirects)")
axB2.set_title("C. 12-Month EveryCat Budget: $" + f"{budget_total:,} / $50,000 Cap", loc="left")
axB2.grid(axis="x", alpha=0.25)

fig.suptitle(
    "Hypothetical 12-Month EveryCat Pilot Protocol: Biochemical & Ex-Vivo Validation of Conserved FIV-Fca CTL Epitopes",
    fontsize=12.2, fontweight="bold", y=0.965,
)
fig.text(
    0.5, 0.008,
    "Protocol design & power simulation (not yet funded or executed). Compliant with EveryCat 2027 Spring RFP ($50K cap, $0 indirects/PI salary). Non-invasive blood draws only; never give cats unapproved drugs.",
    ha="center", fontsize=7.6, style="italic", color="#555555",
)

OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT_FIG, dpi=180)
plt.close(fig)

stats_out = {
    "aim1_alleles": 6,
    "aim1_peptides": 14,
    "aim1_total_reactions": 84,
    "aim2_n_fiv_pos": n_design,
    "aim2_n_fiv_neg": 8,
    "aim2_total_cats": n_design + 8,
    "aim2_power_at_n24": design_summary,
    "aim2_e67_carrier_prob_ge8": carrier_prob_at_least_8,
    "budget_items": [{"item": k.replace("\n", " "), "usd": v} for k, v in budget_items],
    "budget_total_usd": budget_total,
    "everycat_cap_usd": 50000,
    "everycat_headroom_usd": 50000 - budget_total,
}
OUT_JSON.write_text(json.dumps(stats_out, indent=2))
print("Saved clean figure & stats JSON. Budget total: $" + f"{budget_total:,}")
