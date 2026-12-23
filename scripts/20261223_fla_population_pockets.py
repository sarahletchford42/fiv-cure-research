#!/usr/bin/env python3
"""
Population-level domestic cat classical MHC-I (FLA-E, FLA-H, FLA-K) pocket audit.
Reads all 291 aligned GenBank Felis catus classical MHC-I protein records
(115 unique alpha1-alpha2 alleles: 59 FLA-E, 28 FLA-H, 28 FLA-K) plus the three
experimental crystal structures (5XMF, 7XQU, 7XQS), compares A-, B-, D-, and
F-pocket residue distributions, and renders a 2-panel summary atlas.
"""
import json
from collections import Counter
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data" / "felis_catus_fla_i_genbank_20261223.json"
OUT_PNG = REPO / "renders" / "20261223_fla_population_pocket_atlas.png"

records = json.loads(DATA.read_text())

LOCI = ["FLA-E", "FLA-H", "FLA-K"]
uniq_by_locus = {}
for loc in LOCI:
    seen = {}
    for r in records:
        if r["locus"] != loc:
            continue
        seq = r["alpha12"]
        if seq not in seen:
            seen[seq] = r
    uniq_by_locus[loc] = list(seen.values())

all_uniq = [r for loc in LOCI for r in uniq_by_locus[loc]]
print(f"Total records: {len(records)} | Unique alpha1-alpha2: {len(all_uniq)} "
      f"(E={len(uniq_by_locus['FLA-E'])}, H={len(uniq_by_locus['FLA-H'])}, K={len(uniq_by_locus['FLA-K'])})")

def classify_f(seq):
    r77, r116 = seq[76], seq[115]
    a77 = r77 in ("D", "E")
    a116 = r116 in ("D", "E")
    if a77 and a116:
        return "Di-acidic (D77/D116, D77/E116)"
    if (not a77) and a116:
        return "Mono-acidic floor (N/S77 + D/E116)"
    if a77 and (not a116):
        return "Mixed wall-acidic (D77 + V/L116)"
    return "Hydrophobic/neutral (N/S77 + V/L/M116)"

def classify_b(seq):
    r45, r67 = seq[44], seq[66]
    if r45 == "E":
        return "Acidic E45 (e.g. 7XQU)"
    if r67 == "E":
        return "Acidic E67 (uncrystallized)"
    return "Neutral B-pocket (e.g. 5XMF, 7XQS)"

def classify_a167(seq):
    r167 = seq[166]
    if r167 == "W":
        return "Closed W167 gate"
    return "Open S167 / G167"

def classify_d(seq):
    pair = f"{seq[154]}{seq[155]}"
    if pair == "DI":
        return "D155/I156 (FLA-H signature)"
    if pair == "QE":
        return "Q155/E156"
    if pair == "RW":
        return "R155/W156"
    return "Other D-pocket"

# Print exact tables
for name, fn in [("F-pocket (77/116)", classify_f), ("B-pocket (45/67)", classify_b),
                 ("A-pocket (167)", classify_a167), ("D-pocket (155/156)", classify_d)]:
    print(f"\n--- {name} ---")
    for loc in LOCI + ["ALL"]:
        sub = all_uniq if loc == "ALL" else uniq_by_locus[loc]
        c = Counter(fn(r["alpha12"]) for r in sub)
        parts = [f"{k}: {v}/{len(sub)} ({100*v/len(sub):.1f}%)" for k, v in c.most_common()]
        print(f"  {loc:5s}: " + " | ".join(parts))

# Check basic residue at 116 (R/K)
basic116 = sum(1 for r in all_uniq if r["alpha12"][115] in ("R", "K", "H"))
print(f"\nBasic residue at position 116 across all 115 alleles: {basic116}/115")

# --- Plotting ---
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.2), gridspec_kw={"width_ratios": [1.15, 1.0]})
fig.patch.set_facecolor("#ffffff")

# Panel A: F-pocket supertypes (100% stacked horizontal bars)
f_cats = [
    "Di-acidic (D77/D116, D77/E116)",
    "Mono-acidic floor (N/S77 + D/E116)",
    "Mixed wall-acidic (D77 + V/L116)",
    "Hydrophobic/neutral (N/S77 + V/L/M116)",
]
f_colors = ["#b91c1c", "#f97316", "#eab308", "#0f766e"]
groups = ["FLA-E\n(n=59)", "FLA-H\n(n=28)", "FLA-K\n(n=28)", "All 3 loci\n(n=115)"]
group_lists = [uniq_by_locus["FLA-E"], uniq_by_locus["FLA-H"], uniq_by_locus["FLA-K"], all_uniq]

y = np.arange(len(groups))[::-1]
left = np.zeros(len(groups))

for cat, col in zip(f_cats, f_colors):
    vals = np.array([100.0 * sum(1 for r in lst if classify_f(r["alpha12"]) == cat) / len(lst) for lst in group_lists])
    counts = [sum(1 for r in lst if classify_f(r["alpha12"]) == cat) for lst in group_lists]
    bars = ax1.barh(y, vals, left=left, height=0.46, color=col, edgecolor="white", linewidth=1.2, label=cat)
    for yi, v, l, cnt in zip(y, vals, left, counts):
        if v >= 9.5:
            txt_col = "white" if col in ("#b91c1c", "#0f766e", "#f97316") else "#1e293b"
            ax1.text(l + v / 2, yi, f"{v:.0f}%\n({cnt})", ha="center", va="center",
                     fontsize=9, fontweight="bold", color=txt_col)
    left += vals

ax1.set_yticks(y)
ax1.set_yticklabels(groups, fontsize=10.5, fontweight="bold", color="#0f172a")
ax1.set_xlim(0, 100)
ax1.set_xlabel("Share of unique GenBank α1–α2 alleles (%)", fontsize=10, color="#1e293b")
ax1.set_title("A. F-pocket (77/116) supertypes are trans-locus\n80.9% acidic floor (D/E116), 0% basic floor", fontsize=11.5, fontweight="bold", color="#0f172a", pad=12)
ax1.spines["top"].set_visible(False)
ax1.spines["right"].set_visible(False)
ax1.grid(axis="x", linestyle="--", alpha=0.35)
ax1.set_axisbelow(True)

# Annotate crystal structures on Panel A
ax1.annotate("5XMF & 7XQU (D77/D116)", xy=(29, 3.24), xytext=(29, 3.56),
             ha="center", va="center", fontsize=8.2, fontweight="bold", color="#7f1d1d",
             bbox=dict(boxstyle="round,pad=0.22", fc="#fef2f2", ec="#b91c1c", lw=0.8),
             arrowprops=dict(arrowstyle="->", color="#7f1d1d", lw=1.0))
ax1.annotate("7XQS/T (K*00701): minority FLA-K (N77/V116)", xy=(91, 1.24), xytext=(68, 1.53),
             ha="center", va="center", fontsize=8.0, fontweight="bold", color="#115e59",
             bbox=dict(boxstyle="round,pad=0.22", fc="#f0fdfa", ec="#0f766e", lw=0.8),
             arrowprops=dict(arrowstyle="->", color="#115e59", lw=1.0))
ax1.set_ylim(-0.55, 3.92)
ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=8.5)

# Panel B: Key pocket features distinguishing FLA-E, FLA-H, FLA-K (% of unique alleles)
metrics = [
    "Acidic F-floor\n(D116 or E116)",
    "Hydrophobic F\n(N/S77 + V/L/M116)",
    "Acidic B-pocket\nE67 (no crystal)",
    "Acidic B-pocket\nE45 (7XQU type)",
    "Open A-pocket\nS167 / G167",
    "D155/I156 D-pocket\n(FLA-H motif)",
]

def pct(lst, pred):
    return 100.0 * sum(1 for r in lst if pred(r["alpha12"])) / len(lst)

preds = [
    lambda s: s[115] in ("D", "E"),
    lambda s: s[76] not in ("D", "E") and s[115] not in ("D", "E"),
    lambda s: s[66] == "E",
    lambda s: s[44] == "E",
    lambda s: s[166] != "W",
    lambda s: s[154] == "D" and s[155] == "I",
]

y2 = np.arange(len(metrics))[::-1]
h = 0.25
loc_colors = {"FLA-E": "#2563eb", "FLA-H": "#9333ea", "FLA-K": "#059669"}
offsets = {"FLA-E": h, "FLA-H": 0.0, "FLA-K": -h}

for loc in LOCI:
    vals = [pct(uniq_by_locus[loc], p) for p in preds]
    bars = ax2.barh(y2 + offsets[loc], vals, height=h * 0.92, color=loc_colors[loc], label=f"{loc} (n={len(uniq_by_locus[loc])})")
    for yi, v in zip(y2 + offsets[loc], vals):
        if v >= 3.0:
            ax2.text(v + 1.2, yi, f"{v:.0f}%", va="center", ha="left", fontsize=8, color="#1e293b", fontweight="bold")

ax2.set_yticks(y2)
ax2.set_yticklabels(metrics, fontsize=9.5, fontweight="bold", color="#0f172a")
ax2.set_xlim(0, 108)
ax2.set_xlabel("Share of unique alleles per locus (%)", fontsize=10, color="#1e293b")
ax2.set_title("B. Hidden B-, A-, and D-pocket divergence\nFLA-H = D155/I156 + open S167; 57% of FLA-K has E67", fontsize=11.5, fontweight="bold", color="#0f172a", pad=12)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.grid(axis="x", linestyle="--", alpha=0.35)
ax2.set_axisbelow(True)
ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=9)

fig.suptitle("Domestic Cat Classical MHC-I (FLA-E, FLA-H, FLA-K) Pocket Atlas Across 115 Unique GenBank Alleles",
             fontsize=13, fontweight="bold", color="#0f172a", y=0.99)
fig.text(0.5, 0.005,
         "Sequence-structure audit of 291 aligned Felis catus GenBank protein records (115 unique α1–α2 domains; 0 basic-116 alleles). Prediction, not binding measurement.",
         ha="center", fontsize=8.5, color="#475569", style="italic")

plt.tight_layout(rect=[0, 0.04, 1, 0.94])
OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(OUT_PNG, dpi=180)
print(f"Saved {OUT_PNG}")
