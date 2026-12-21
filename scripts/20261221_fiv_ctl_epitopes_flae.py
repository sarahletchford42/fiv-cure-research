"""
2026-12-21: Map Yamamoto et al. (Viruses 2019, PMID 30717485) conserved FIV p24/RT
MAP vaccine epitopes and proteome-wide FIV Gag/Pol 9-mers onto:
  1. Verified domestic cat FIV-Fca GenBank sequences (77 Gag, 60 Pol; wild-felid FIV excluded)
  2. Experimental domestic cat MHC-I FLA-E*01801 binding motif from PDB 5XMF
     (Liang et al., J Virol 2018, PMID 29263258): P1 != D, P2 in {M,T,A,V,I,L,S}, P9 in {R,K}.

Produces: renders/20261221_fiv_ctl_epitope_conservation.png
"""
import re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path("/workspace/fiv-cure-research")
GAG_FASTA = ROOT / "data/fiv_fca_gag_77.fasta"
POL_FASTA = ROOT / "data/fiv_fca_pol_60.fasta"
OUT_PNG = ROOT / "renders/20261221_fiv_ctl_epitope_conservation.png"

FLA_RE = re.compile(r"^[^D][MTAVILS].{6}[RK]$")

def load_fasta(path):
    recs = []
    hdr, chunks = None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if hdr:
                recs.append((hdr, "".join(chunks).upper()))
            hdr, chunks = line[1:], []
        elif line.strip():
            chunks.append(line.strip())
    if hdr:
        recs.append((hdr, "".join(chunks).upper()))
    return recs

def best_window(seq, query):
    L = len(query)
    best_mm, best_sub = L + 1, ""
    for i in range(len(seq) - L + 1):
        sub = seq[i:i+L]
        mm = sum(a != b for a, b in zip(sub, query))
        if mm < best_mm:
            best_mm, best_sub = mm, sub
            if mm == 0:
                break
    return best_mm, best_sub

gag = load_fasta(GAG_FASTA)
pol = load_fasta(POL_FASTA)
print(f"Loaded FIV-Fca: Gag={len(gag)} ({len({s for _, s in gag})} unique), Pol={len(pol)} ({len({s for _, s in pol})} unique)")

# Panel A targets
panel_a_items = [
    ("RMA9 (5XMF xtal)\nGag p15 40–48", "Gag", "RMANVSTGR", "RMANVSTGR"),
    ("MAP4 (Fp9-3)\nGag p24 249–263", "Gag", "FAPARMQCRAWYLEA", "FAPARMQCR"),
    ("MAP3 (Fp14-3/4)\nGag p24 306–321", "Gag", "AEVKLYLKQSLSIANA", None),
    ("T305+MAP3 (+1 aa)\nGag p24 305–313", "Gag", "TAEVKLYLK", "TAEVKLYLK"),
    ("MAP2-nat (FRT3)\nPol RT 92–110", "Pol", "KKKSGKWRMLIDFRVLNKL", "LIDFRVLNK"),
    ("MAP2v (M9L vac)\nPol RT 92–110", "Pol", "KKKSGKWRLLIDFRVLNKL", "LIDFRVLNK"),
    ("MAP5 (FRT7-1/2)\nPol RT 168–187", "Pol", "GRRYVWCSLPQGWVLSPLIY", None),
]

a_rows = []
for label, prot, seq, m9 in panel_a_items:
    pool = gag if prot == "Gag" else pol
    n = len(pool)
    exact = sum(best_window(s, seq)[0] == 0 for _, s in pool)
    mm1 = sum(best_window(s, seq)[0] <= 1 for _, s in pool)
    if m9:
        idx = seq.find(m9)
        mot_n = 0
        for _, s in pool:
            _, sub = best_window(s, seq)
            sub9 = sub[idx:idx+9] if idx >= 0 else best_window(s, m9)[1]
            if FLA_RE.match(sub9):
                mot_n += 1
        mot_pct = 100.0 * mot_n / n
    else:
        mot_pct = 0.0
    a_rows.append((label, 100.0 * exact / n, 100.0 * mm1 / n, mot_pct, m9 or "no FLA-E*01801 9-mer"))
    print(f"Panel A | {label.replace(chr(10), ' ')}: exact={100*exact/n:.1f}%, <=1mm={100*mm1/n:.1f}%, FLA-E motif={mot_pct:.1f}%")

# Panel B: Top pan-FIV conserved FLA-E*01801 9-mers across Gag & Pol vs RMA9
panel_b_candidates = [
    ("YTAFTLPRK", "Pol RT 154–162", "Pol", "novel"),
    ("FIDWVPGHK", "Pol RNaseH 559–567", "Pol", "novel"),
    ("FAPARMQCR", "Gag p24 249–257 (in MAP4)", "Gag", "map"),
    ("VSIFMEKAR", "Gag p24 154–162", "Gag", "novel"),
    ("ALGKLAAIK", "Gag p24 263–271 (adj. MAP4)", "Gag", "flank"),
    ("AAIKAKSPR", "Gag p24 268–276 (adj. MAP4)", "Gag", "flank"),
    ("TAEVKLYLK", "Gag p24 305–313 (T305+MAP3)", "Gag", "flank"),
    ("NTPVFAIKK", "Pol RT 85–93 (adj. MAP2)", "Pol", "flank"),
    ("FAIKKKSGK", "Pol RT 89–97 (ovlp. MAP2)", "Pol", "flank"),
    ("LIDFRVLNK", "Pol RT 101–109 (in MAP2v)", "Pol", "map"),
    ("RMANVSTGR", "Gag p15 40–48 (5XMF xtal)", "Gag", "xtal"),
]

b_rows = []
for pep, loc, prot, cat in panel_b_candidates:
    pool = gag if prot == "Gag" else pol
    n = len(pool)
    exact = sum(pep in s for _, s in pool)
    mot = sum(FLA_RE.match(best_window(s, pep)[1]) is not None and best_window(s, pep)[0] <= 2 for _, s in pool)
    b_rows.append((f"{pep}  ({loc})", 100.0 * exact / n, 100.0 * mot / n, cat))
    print(f"Panel B | {pep} ({loc}): exact={exact}/{n} ({100*exact/n:.1f}%), motif={mot}/{n} ({100*mot/n:.1f}%)")

# Plot two-panel figure
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.8, 7.0), gridspec_kw={"width_ratios": [1.05, 1.15]})
fig.patch.set_facecolor("white")

# Panel A
y_a = np.arange(len(a_rows))[::-1]
h = 0.26
ex_a = [r[1] for r in a_rows]
m1_a = [r[2] for r in a_rows]
fl_a = [r[3] for r in a_rows]

ax1.barh(y_a + h, ex_a, height=h, color="#1f6f8b", label="Exact sequence match")
ax1.barh(y_a, m1_a, height=h, color="#99c2d4", label="≤1 mismatch (conservative)")
ax1.barh(y_a - h, fl_a, height=h, color="#d95f02", label="FLA-E*01801 motif preserved")

for yi, (lbl, ex, m1, fl, note) in zip(y_a, a_rows):
    ax1.text(ex + 1.2, yi + h, f"{ex:.0f}%", va="center", fontsize=8.5, color="#134659", fontweight="bold")
    if fl > 0:
        ax1.text(fl + 1.2, yi - h, f"{fl:.0f}% ({note})", va="center", fontsize=7.8, color="#9e4300")
    else:
        ax1.text(1.5, yi - h, "0% (no FLA-E*01801 9-mer)", va="center", fontsize=7.5, color="#777777", style="italic")

ax1.set_yticks(y_a)
ax1.set_yticklabels([r[0] for r in a_rows], fontsize=8.8)
ax1.set_xlim(0, 145)
ax1.set_xticks([0, 25, 50, 75, 100])
ax1.set_xlabel("% of verified domestic cat FIV-Fca isolates (Gag n=77, Pol n=60)", fontsize=9.5)
ax1.set_title("A. Yamamoto MAP Vaccine & 5XMF Peptide Conservation", fontsize=11, fontweight="bold", loc="left", pad=10)
ax1.axvline(100, color="#cccccc", linestyle="--", linewidth=0.8)
ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=3, frameon=False, fontsize=8.3)

# Panel B
y_b = np.arange(len(b_rows))[::-1]
cat_colors = {
    "map": "#d95f02",
    "flank": "#2b8cbe",
    "novel": "#2ca25f",
    "xtal": "#8856a7",
}
for yi, (lbl, ex, mot, cat) in zip(y_b, b_rows):
    ax2.barh(yi, mot, height=0.58, color="#e8eef2", edgecolor="#c5d3dc", linewidth=0.7)
    ax2.barh(yi, ex, height=0.58, color=cat_colors[cat], alpha=0.92)
    ax2.text(ex + 1.3, yi, f"{ex:.1f}%", va="center", fontsize=8.5, color="#222222", fontweight="bold")

ax2.set_yticks(y_b)
ax2.set_yticklabels([r[0] for r in b_rows], fontsize=8.6)
ax2.set_xlim(0, 118)
ax2.set_xticks([0, 25, 50, 75, 100])
ax2.set_xlabel("Exact match % (colored bar) vs. FLA-E*01801 motif % (light gray)", fontsize=9.5)
ax2.set_title("B. Top Pan-FIV FLA-E*01801 Motif 9-mers in Gag & Pol", fontsize=11, fontweight="bold", loc="left", pad=10)
ax2.axvline(100, color="#cccccc", linestyle="--", linewidth=0.8)

from matplotlib.patches import Patch
legend_b = [
    Patch(facecolor=cat_colors["map"], label="Inside Yamamoto MAP"),
    Patch(facecolor=cat_colors["flank"], label="Immediately flanking/overlapping MAP"),
    Patch(facecolor=cat_colors["novel"], label="Other pan-FIV Gag/Pol candidate"),
    Patch(facecolor=cat_colors["xtal"], label="5XMF crystal peptide (RMA9)"),
]
ax2.legend(handles=legend_b, loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, frameon=False, fontsize=8.2)

fig.suptitle(
    "Domestic Cat MHC-I (FLA-E*01801) Motif & Conservation Audit of FIV T-Cell Vaccine Epitopes",
    fontsize=13, fontweight="bold", y=0.98
)
fig.text(
    0.5, 0.01,
    "Computational sequence & motif analysis (not an in-vitro MHC binding measurement). FLA-E*01801 motif [^D][MTAVILS]......[RK] from Liang et al. (J Virol 2018, PDB 5XMF);\n"
    "MAP peptides from Sahay & Yamamoto et al. (Viruses 2019, PMID 30717485). Verified domestic cat GenBank FIV-Fca isolates (Gag n=77, Pol n=60; wild-felid FIV excluded).",
    ha="center", fontsize=8.0, color="#555555"
)
plt.tight_layout(rect=[0, 0.08, 1, 0.93])
plt.savefig(OUT_PNG, dpi=220)
print("SAVED:", OUT_PNG)
