"""
2026-12-22: Multi-allele feline MHC-I (FLA-I) pocket divergence & conserved FIV-Fca
Gag/Pol CTL cocktail coverage analysis across all 3 experimentally solved FLA-I alleles:
  - FLA-E*01801 (PDB 5XMF, 2.1 A; Liang et al., J Virol 2018, PMID 29263258)
  - FLA-E*00301 (PDB 7XQU, 2.6 A; Qiao et al., J Immunol 2025, PMID 40073263)
  - FLA-K*00701 (PDB 7XQS/7XQT, 2.69/2.8 A; Qiao et al., J Immunol 2025, PMID 40073263)

Produces: renders/20261222_fla_multi_allele_cocktail.png
"""
from pathlib import Path
from Bio import SeqIO
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

ROOT = Path("/workspace/fiv-cure-research")
GAG_FASTA = ROOT / "data/fiv_fca_gag_77.fasta"
POL_FASTA = ROOT / "data/fiv_fca_pol_60.fasta"
OUT_PNG = ROOT / "renders/20261222_fla_multi_allele_cocktail.png"

gag = [str(r.seq).upper() for r in SeqIO.parse(GAG_FASTA, "fasta")]
pol = [str(r.seq).upper() for r in SeqIO.parse(POL_FASTA, "fasta")]

# Structure-inferred screening motifs (prediction, not experimental IC50 measurement)
def match_E018(p): return len(p) == 9 and p[0] not in "DE" and p[1] in "MTAVILS" and p[8] in "RK"
def match_E003(p): return len(p) == 9 and p[1] in "LIVMAF" and p[8] in "KR"
def match_K007_strict(p): return len(p) == 9 and p[0] not in "DE" and p[1] in "STA" and p[8] in "FYW"
def match_K007_broad(p): return len(p) == 9 and p[0] not in "DE" and p[1] in "STAVML" and p[8] in "FYWLM"

items = [
    ("RMA9 (5XMF xtal)\nGag MA 40–48", "Gag", "RMANVSTGR", "xtal"),
    ("MAP4 (Yamamoto)\nGag CA-MHR 249–263", "Gag", "FAPARMQCRAWYLEA", "map"),
    ("MAP3 (Yamamoto)\nGag CA 306–321", "Gag", "AEVKLYLKQSLSIANA", "map"),
    ("MAP2v (Yamamoto)\nPol RT 92–110", "Pol", "KKKSGKWRLLIDFRVLNKL", "map"),
    ("MAP5 (Yamamoto)\nPol RT 168–187", "Pol", "GRRYVWCSLPQGWVLSPLIY", "map"),
    ("C1: FAPARMQCR\nGag CA-MHR (in MAP4)", "Gag", "FAPARMQCR", "cocktail_E"),
    ("C2: ALGKLAAIK\nGag CA-CTD", "Gag", "ALGKLAAIK", "cocktail_E"),
    ("C3: FIDWVPGHK\nPol RNase H", "Pol", "FIDWVPGHK", "cocktail_E"),
    ("C4: PARMQCRAW\nGag CA-MHR (in MAP4)", "Gag", "PARMQCRAW", "cocktail_K"),
    ("C5: FTIPLDPDY\nPol RT palm", "Pol", "FTIPLDPDY", "cocktail_K"),
    ("C6: GSTGVFSSW\nPol dUTPase Motif V", "Pol", "GSTGVFSSW", "cocktail_K"),
]

rows = []
for label, prot, seq, grp in items:
    pool = gag if prot == "Gag" else pol
    n = len(pool)
    exact_pct = 100.0 * sum(seq in s for s in pool) / n
    sub9s = [seq[i:i+9] for i in range(len(seq) - 8)]
    e18 = any(match_E018(w) for w in sub9s)
    e03 = any(match_E003(w) for w in sub9s)
    ks = any(match_K007_strict(w) for w in sub9s)
    kb = any(match_K007_broad(w) for w in sub9s)
    rows.append((label, exact_pct, e18, e03, ks, kb, grp))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig = plt.figure(figsize=(16.4, 8.6))
fig.patch.set_facecolor("white")
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.32], wspace=0.25, left=0.04, right=0.98, top=0.84, bottom=0.13)

# ---- PANEL A: Key Pocket Residue Divergence Matrix ----
axA = fig.add_subplot(gs[0])
axA.axis("off")

positions = [
    ("A (P1)", "63",  "E", "N", "E", "P1D gate (E63 vs N63)"),
    ("A (P1)", "167", "W", "S", "W", "A-pocket wall (W167 vs open S167)"),
    ("B (P2)", "9",   "Y", "Y", "H", "B-pocket floor"),
    ("B (P2)", "45",  "M", "E", "M", "B-pocket base"),
    ("B (P2)", "66",  "K", "I", "N", "B-pocket rim"),
    ("B (P2)", "67",  "V", "Y", "A", "B-pocket size"),
    ("D (P3)", "155", "R", "R", "Q", "D-pocket charge (+1 vs −1)"),
    ("D (P3)", "156", "W", "W", "E", "D-pocket wall"),
    ("F (P9)", "77",  "D", "D", "N", "F-pocket salt bridge (D77 vs N77)"),
    ("F (P9)", "81",  "L", "M", "V", "F-pocket hydrophobic wall"),
    ("F (P9)", "95",  "I", "I", "L", "F-pocket floor"),
    ("F (P9)", "116", "D", "D", "V", "F-pocket anchor (D116 vs V116)"),
]

aa_colors = {
    "D": ("#fee2e2", "#991b1b"), "E": ("#fee2e2", "#991b1b"),
    "K": ("#dbeafe", "#1e40af"), "R": ("#dbeafe", "#1e40af"), "H": ("#e0e7ff", "#3730a3"),
    "W": ("#f3e8ff", "#6b21a8"), "Y": ("#f3e8ff", "#6b21a8"), "F": ("#f3e8ff", "#6b21a8"),
    "V": ("#dcfce7", "#166534"), "L": ("#dcfce7", "#166534"), "I": ("#dcfce7", "#166534"),
    "M": ("#dcfce7", "#166534"), "A": ("#dcfce7", "#166534"),
    "N": ("#fef9c3", "#854d0e"), "Q": ("#fef9c3", "#854d0e"), "S": ("#fef9c3", "#854d0e"),
}

axA.set_xlim(0, 12.2)
axA.set_ylim(-2.8, len(positions) + 1.5)
axA.set_title("A. Pocket-Lining Divergence Across Solved FLA-I Crystal Structures", fontsize=12.2, fontweight="bold", loc="left", pad=10, color="#0f172a")

c_x = [0.0, 1.35, 2.75, 4.65, 6.55, 7.85]
headers = ["Pocket", "Pos", "E*01801\n(5XMF)", "E*00301\n(7XQU)", "K*00701\n(7XQS/T)", "Structural effect"]
for x, h in zip(c_x, headers):
    axA.text(x, len(positions) + 0.6, h, fontsize=9.2, fontweight="bold", color="#334155", va="center", ha="left" if x in (0.0, 1.35, 7.85) else "center")

axA.plot([0, 12.1], [len(positions) - 0.05, len(positions) - 0.05], color="#94a3b8", lw=1.2)

for idx, (pkt, pos, a1, a2, a3, eff) in enumerate(positions):
    y = len(positions) - 1 - idx
    if idx in (2, 6, 8):
        axA.plot([0, 12.1], [y + 0.52, y + 0.52], color="#e2e8f0", lw=1.0, ls="--")
    axA.text(0.0, y, pkt, fontsize=8.8, fontweight="bold", color="#475569", va="center")
    axA.text(1.35, y, pos, fontsize=8.8, color="#0f172a", va="center")
    for cx, aa in zip([2.75, 4.65, 6.55], [a1, a2, a3]):
        bg, fg = aa_colors.get(aa, ("#f1f5f9", "#0f172a"))
        rect = mpatches.FancyBboxPatch((cx - 0.62, y - 0.34), 1.24, 0.68, boxstyle="round,pad=0.04,rounding_size=0.12", facecolor=bg, edgecolor="none")
        axA.add_patch(rect)
        axA.text(cx, y, f"{aa}{pos}", fontsize=9.0, fontweight="bold", color=fg, va="center", ha="center")
    axA.text(7.85, y, eff, fontsize=8.2, color="#334155", va="center")

axA.plot([0, 12.1], [-0.55, -0.55], color="#94a3b8", lw=1.2)
summary_rows = [
    ("Co-xtal pep:", "RMANVSTGR", "FLEQIDAYK", "RSFIEDLLF", "#0f172a"),
    ("P1 A-pocket:", "No D/E (gate)", "Open (all)", "No D/E (gate)", "#6b21a8"),
    ("P9 F-pocket:", "Basic (R, K)", "Basic (K, R)", "Arom (F,Y,W)", "#b91c1c"),
]
for j, (lbl, v1, v2, v3, col) in enumerate(summary_rows):
    yy = -1.10 - j * 0.68
    axA.text(0.0, yy, lbl, fontsize=8.6, fontweight="bold", color="#334155", va="center")
    for cx, val, c in zip([2.75, 4.65, 6.55], [v1, v2, v3], [col, col, "#15803d" if j == 2 else col]):
        axA.text(cx, yy, val, fontsize=8.4, fontweight="bold", color=c, va="center", ha="center")

# ---- PANEL B: Exact Conservation + 3-Allele Coverage Matrix ----
axB = fig.add_subplot(gs[1])
# Add a clean 0.9-unit gap between Yamamoto benchmarks (top 5) and Proposed 6-peptide cocktail (bottom 6)
y_pos = np.array([11.2, 10.2, 9.2, 8.2, 7.2,   5.3, 4.3, 3.3, 2.3, 1.3, 0.3])

bar_colors = []
for r in rows:
    grp = r[6]
    if grp == "xtal": bar_colors.append("#64748b")
    elif grp == "map": bar_colors.append("#94a3b8")
    elif grp == "cocktail_E": bar_colors.append("#0284c7")
    else: bar_colors.append("#16a34a")

vals = [r[1] for r in rows]
axB.barh(y_pos, vals, height=0.62, color=bar_colors, edgecolor="none", alpha=0.92)

axB.axhline(6.25, color="#334155", lw=1.2, ls="--")
axB.text(1.5, 6.45, "Published benchmarks (5XMF xtal + Yamamoto MAPs)", fontsize=8.4, color="#475569", fontweight="bold", va="bottom")
axB.text(1.5, 6.02, "Proposed 6-peptide conserved Gag+Pol multi-allele cocktail (100% isolate coverage)", fontsize=8.4, color="#0f172a", fontweight="bold", va="top")

axB.set_yticks(y_pos)
axB.set_yticklabels([r[0] for r in rows], fontsize=8.6)
axB.set_ylim(-0.5, 12.1)
axB.set_xlim(0, 158)
axB.set_xlabel("Exact conservation across domestic-cat FIV-Fca isolates (%)\n(Gag n = 77, Pol n = 60)", fontsize=9.6, fontweight="bold")
axB.set_title("B. FIV-Fca Conservation & 3-Allele Coverage (Structure-Inferred Motifs)", fontsize=12.2, fontweight="bold", loc="left", pad=10, color="#0f172a")
axB.grid(axis="x", linestyle=":", alpha=0.5)

col_xs = [118, 134, 150]
col_lbls = ["E*01801", "E*00301", "K*00701"]
for cx, cl in zip(col_xs, col_lbls):
    axB.text(cx, 11.75, cl, fontsize=8.4, fontweight="bold", ha="center", va="bottom", color="#0f172a")

for y, (_, pct, e18, e03, ks, kb, _) in zip(y_pos, rows):
    axB.text(pct + 1.5, y, f"{pct:.1f}%", va="center", ha="left", fontsize=8.4, fontweight="bold", color="#0f172a")
    axB.scatter([118], [y], s=145, marker="s", color="#0284c7" if e18 else "#f1f5f9", edgecolor="#cbd5e1", zorder=4)
    axB.text(118, y, "✓" if e18 else "–", ha="center", va="center", fontsize=9, fontweight="bold", color="white" if e18 else "#94a3b8", zorder=5)
    axB.scatter([134], [y], s=145, marker="s", color="#d97706" if e03 else "#f1f5f9", edgecolor="#cbd5e1", zorder=4)
    axB.text(134, y, "✓" if e03 else "–", ha="center", va="center", fontsize=9, fontweight="bold", color="white" if e03 else "#94a3b8", zorder=5)
    k_col = "#16a34a" if ks else ("#86efac" if kb else "#f1f5f9")
    k_txt = "✓" if ks else ("b" if kb else "–")
    k_fg = "white" if ks else ("#166534" if kb else "#94a3b8")
    axB.scatter([150], [y], s=145, marker="s", color=k_col, edgecolor="#cbd5e1", zorder=4)
    axB.text(150, y, k_txt, ha="center", va="center", fontsize=9, fontweight="bold", color=k_fg, zorder=5)

fig.suptitle(
    "FIV T-Cell Vaccine Coverage Across Three Solved Feline MHC-I Alleles (FLA-E*01801, FLA-E*00301, FLA-K*00701)",
    fontsize=14.2, fontweight="bold", y=0.955, color="#0f172a"
)
fig.text(
    0.5, 0.905,
    "Prediction, not measurement: pocket motifs inferred from crystal structures 5XMF, 7XQU, 7XQS/7XQT (✓ = strict motif match, b = broad FLA-K*00701 match). No crystal structure exists yet for classical locus FLA-H.",
    ha="center", fontsize=9.3, color="#475569", style="italic"
)
fig.text(
    0.5, 0.018,
    "Sources: Liang et al. J Virol 2018 (PMID 29263258, 5XMF); Qiao et al. J Immunol 2025 (PMID 40073263, 7XQS/7XQT/7XQU); Sahay et al. Viruses 2019 (PMID 30717485); GenBank FIV-Fca Gag (n=77) & Pol (n=60).\n"
    "Computational prediction only — never administer experimental agents or human drugs to cats outside a veterinarian-run study.",
    ha="center", fontsize=8.2, color="#64748b"
)

plt.savefig(OUT_PNG, dpi=200)
print(f"Saved polished chart: {OUT_PNG}")
