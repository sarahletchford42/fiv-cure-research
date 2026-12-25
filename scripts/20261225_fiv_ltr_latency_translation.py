#!/usr/bin/env python3
"""
2026-12-25 Daily FIV step: HIV-to-FIV latency reversal & block-and-lock translation audit.

Compares the transcriptional architecture of 7 domestic-cat FIV 5' LTRs (subtypes A, B, C,
UK, China; data/fiv_ltr_isolates.fasta) against the HIV-1 HXB2 5' LTR (K03455.1;
data/hiv1_hxb2_ltr.fasta), and maps 8 HIV-1 latency-modifying drug classes (block-and-lock
and shock-and-kill) onto FIV target conservation, feline lab/in-vivo evidence, and feline
veterinary pharmacology.

In-silico sequence annotation & literature synthesis only (not a binding measurement or
clinical recommendation; never give experimental or human drugs to cats outside a
veterinarian-run study).
"""
import json
import os
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
FIV_FASTA = os.path.join(REPO, "data", "fiv_ltr_isolates.fasta")
HIV_FASTA = os.path.join(REPO, "data", "hiv1_hxb2_ltr.fasta")
OUT_JSON = os.path.join(REPO, "data", "20261225_fiv_ltr_latency_audit.json")
OUT_PNG = os.path.join(REPO, "renders", "20261225_fiv_ltr_latency_translation.png")


def read_fasta(path):
    recs = []
    h, s = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if h is not None:
                    recs.append((h, "".join(s)))
                h, s = line[1:], []
            else:
                s.append(line.upper())
    if h is not None:
        recs.append((h, "".join(s)))
    return recs


fiv_recs = read_fasta(FIV_FASTA)
hiv_h, hiv_ltr = read_fasta(HIV_FASTA)[0]

MOTIFS = {
    "AP-1": r"TGA[GC]TCA",
    "AP-4": r"CAGCTG",
    "C/EBP_consensus": r"T[TG][ACGT]{2}G[ACGT]AA[TG]",
    "ATF/CREB": r"TGACGT",
    "NF-kB_canonical": r"GGG[AG][ACGT]{2}[CT]{2}CC",
    "Sp1_GCbox": r"GGGCGG",
    "TATA": r"TATA[AT]A",
    "PolyA": r"AATAAA",
}

fiv_results = []
motif_counts = {k: 0 for k in MOTIFS}
atf_tata_spacings = []

for h, seq in fiv_recs:
    acc = h.split()[0]
    label = " ".join(h.split()[1:])
    ltr = seq[:360]
    row = {"accession": acc, "label": label, "hits": {}}
    for mname, pat in MOTIFS.items():
        hits = [{"start": m.start() + 1, "end": m.end(), "seq": m.group(0)} for m in re.finditer(pat, ltr)]
        row["hits"][mname] = hits
        if hits:
            motif_counts[mname] += 1
    if row["hits"]["ATF/CREB"] and row["hits"]["TATA"]:
        spacing = row["hits"]["TATA"][0]["start"] - row["hits"]["ATF/CREB"][0]["start"]
        row["atf_to_tata_bp"] = spacing
        atf_tata_spacings.append(spacing)
    fiv_results.append(row)

hiv_hits = {}
for mname, pat in MOTIFS.items():
    hiv_hits[mname] = [{"start": m.start() + 1, "end": m.end(), "seq": m.group(0)} for m in re.finditer(pat, hiv_ltr)]

hiv_summary = {
    "accession": "K03455.1",
    "ltr_len_bp": len(hiv_ltr),
    "U3_bp": [1, 454],
    "R_bp": [455, 550],
    "U5_bp": [551, 634],
    "NF_kB_canonical": hiv_hits["NF-kB_canonical"],
    "Sp1_3x_region": [378, 408],
    "TATA_CATATAAG": [426, 433],
    "TAR_stem_loop_bp": [455, 513],
    "PolyA": hiv_hits["PolyA"],
}

STRATEGIES = [
    {
        "name": "dCA (Tat/TAR inhibitor)",
        "mode": "Block-and-Lock",
        "target_score": 0, "target_txt": "Absent (no Tat/TAR)",
        "fiv_score": 0,    "fiv_txt": "None (target missing)",
        "vet_score": 0,    "vet_txt": "No feline PK",
        "verdict": "Does not translate",
        "verdict_score": 0,
    },
    {
        "name": "ZL0580 (BRD4 modulator)",
        "mode": "Block-and-Lock",
        "target_score": 1, "target_txt": "Partial (no Tat arm)",
        "fiv_score": 0,    "fiv_txt": "Untested in FIV",
        "vet_score": 0,    "vet_txt": "No feline PK",
        "verdict": "Low priority",
        "verdict_score": 1,
    },
    {
        "name": "LEDGINs (LEDGF/p75–IN)",
        "mode": "Block-and-Lock",
        "target_score": 2, "target_txt": "Conserved (de novo only)",
        "fiv_score": 1,    "fiv_txt": "Target validated; untested",
        "vet_score": 0,    "vet_txt": "No feline PK",
        "verdict": "Acute / ART-start only",
        "verdict_score": 1,
    },
    {
        "name": "JAK 1/2i (baricitinib)",
        "mode": "Block-and-Lock",
        "target_score": 2, "target_txt": "Host cytokine / STAT",
        "fiv_score": 0,    "fiv_txt": "Untested in FIV",
        "vet_score": 1,    "vet_txt": "Class exp. (oclacitinib)",
        "verdict": "Plausible (needs ex-vivo)",
        "verdict_score": 2,
    },
    {
        "name": "mTORi (sirolimus / Felycin)",
        "mode": "Block-and-Lock",
        "target_score": 2, "target_txt": "Tat-indep. host mTOR",
        "fiv_score": 0,    "fiv_txt": "Untested in FIV",
        "vet_score": 3,    "vet_txt": "FDA cond. appr. (2025)",
        "verdict": "Top B&L ex-vivo test",
        "verdict_score": 3,
    },
    {
        "name": "HDACi (SAHA / vorinostat)",
        "mode": "Shock-and-Kill",
        "target_score": 3, "target_txt": "Deacetylated H3 / Pol II",
        "fiv_score": 3,    "fiv_txt": "Ex-vivo + in-vivo cats",
        "vet_score": 2,    "vet_txt": "Cat PO PK (250 mg/m2)",
        "verdict": "Needs cART + CTL kill",
        "verdict_score": 2,
    },
    {
        "name": "PKC agonist (prostratin)",
        "mode": "Shock-and-Kill",
        "target_score": 2, "target_txt": "Host PKC / AP-1",
        "fiv_score": 1,    "fiv_txt": "Dual (+/- IL-2) in MYA-1",
        "vet_score": 0,    "vet_txt": "No feline PK / tox risk",
        "verdict": "Mixed / low priority",
        "verdict_score": 1,
    },
    {
        "name": "DNMTi (5-aza-dC)",
        "mode": "Shock-and-Kill",
        "target_score": 0, "target_txt": "No LTR hypermethylation",
        "fiv_score": 0,    "fiv_txt": "Refuted (Murphy 2012)",
        "vet_score": 0,    "vet_txt": "Not indicated",
        "verdict": "Does not translate",
        "verdict_score": 0,
    },
]

audit = {
    "date": "2026-12-25",
    "n_fiv_isolates": len(fiv_recs),
    "fiv_motif_conservation": {k: f"{v}/{len(fiv_recs)}" for k, v in motif_counts.items()},
    "fiv_atf_to_tata_spacings_bp": atf_tata_spacings,
    "hiv1_hxb2": hiv_summary,
    "fiv_isolates": fiv_results,
    "translation_matrix": STRATEGIES,
}

with open(OUT_JSON, "w") as f:
    json.dump(audit, f, indent=2)

# ======================== FIGURE ========================
fig = plt.figure(figsize=(15.0, 9.6), dpi=200, facecolor="#FAFBFD")

fig.suptitle(
    "HIV-1 vs FIV-Fca LTR Architecture & Latency-Modifying Cure Translation Audit",
    fontsize=15.5, fontweight="bold", color="#1A2433", y=0.968
)
fig.text(
    0.5, 0.933,
    "Sequence audit across 7 domestic-cat FIV isolates (subtypes A/B/C/UK/China) vs HIV-1 HXB2 (K03455.1)  |  In-silico & literature synthesis (not clinical advice)",
    ha="center", fontsize=9.8, color="#4A5568"
)

# ---------- PANEL A: LTR Architecture (wider left margin for clean alignment) ----------
ax1 = fig.add_axes([0.11, 0.54, 0.86, 0.34])
ax1.set_facecolor("#FAFBFD")
ax1.set_xlim(-5, 650)
ax1.set_ylim(-0.15, 2.35)
ax1.axis("off")
ax1.set_title("A. Scaled 5' LTR Regulatory Anatomy: Why Tat/TAR Block-and-Lock (dCA) Cannot Translate to FIV",
              loc="left", fontsize=12, fontweight="bold", color="#1A2433", pad=6)

def draw_region(ax, x0, x1, y, h, color, label, text_color="white"):
    rect = mpatches.Rectangle(
        (x0, y), x1 - x0, h,
        facecolor=color, edgecolor="#334155", linewidth=1.0
    )
    ax.add_patch(rect)
    ax.text((x0 + x1) / 2, y + h / 2, label, ha="center", va="center",
            fontsize=8.6, fontweight="bold", color=text_color)

# HIV-1 HXB2 track
y_hiv = 1.50
h_bar = 0.28
ax1.text(-12, y_hiv + h_bar / 2, "HIV-1 HXB2\n(634 bp)", ha="right", va="center",
         fontsize=9.5, fontweight="bold", color="#1A2433")
draw_region(ax1, 1, 454, y_hiv, h_bar, "#CBD5E1", "U3  (1–454)", "#1E293B")
draw_region(ax1, 455, 550, y_hiv, h_bar, "#3B82F6", "R (455–550)", "white")
draw_region(ax1, 551, 634, y_hiv, h_bar, "#94A3B8", "U5", "#1E293B")

hiv_annots = [
    (350, 373, "#DC2626", "2× NF-κB\n(350, 364)", 0.28, "up", -25),
    (378, 408, "#D97706", "3× Sp1 (378–408)", -0.22, "down", -25),
    (426, 433, "#7C3AED", "TATA", 0.28, "up", 0),
    (455, 513, "#B91C1C", "TAR stem-loop (59 nt)\nTat + P-TEFb axis  [dCA target]", 0.28, "up", 55),
    (527, 532, "#0F766E", "AATAAA (527)", -0.22, "down", 15),
]
for x0, x1, col, txt, dy, d, dx in hiv_annots:
    ax1.add_patch(mpatches.Rectangle((x0, y_hiv), max(x1 - x0, 5), h_bar, facecolor=col, edgecolor="none", alpha=0.90))
    xm = (x0 + x1) / 2
    if d == "up":
        ax1.annotate(txt, xy=(xm, y_hiv + h_bar), xytext=(xm + dx, y_hiv + h_bar + dy),
                     ha="center", va="bottom", fontsize=8.1, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="-", color=col, lw=1.0))
    else:
        ax1.annotate(txt, xy=(xm, y_hiv), xytext=(xm + dx, y_hiv + dy),
                     ha="center", va="top", fontsize=7.9, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="-", color=col, lw=1.0))

# FIV-Fca Petaluma track
y_fiv = 0.38
ax1.text(-12, y_fiv + h_bar / 2, "FIV-Fca\nPetaluma\n(355 bp)", ha="right", va="center",
         fontsize=9.5, fontweight="bold", color="#1A2433")
draw_region(ax1, 1, 216, y_fiv, h_bar, "#CBD5E1", "U3  (1–216)", "#1E293B")
draw_region(ax1, 217, 290, y_fiv, h_bar, "#2563EB", "R (217–290)", "white")
draw_region(ax1, 291, 355, y_fiv, h_bar, "#94A3B8", "U5", "#1E293B")

fiv_annots = [
    (21, 29,   "#D97706", "C/EBP (7/7)\nbp 21", 0.28, "up", 0),
    (93, 99,   "#059669", "AP-1 (7/7)\nbp 93", 0.28, "up", -10),
    (115, 120, "#0284C7", "AP-4 (7/7)\nbp 115", -0.26, "down", -25),
    (159, 164, "#7C3AED", "ATF/CREB (7/7)\nOrfA-dep., 28 bp to TATA", -0.26, "down", 38),
    (187, 193, "#6D28D9", "TATA (7/7)\nbp 187", 0.28, "up", 25),
    (269, 274, "#0F766E", "AATAAA (7/7)\nbp 269", -0.26, "down", 35),
]
for x0, x1, col, txt, dy, d, dx in fiv_annots:
    ax1.add_patch(mpatches.Rectangle((x0, y_fiv), max(x1 - x0, 5), h_bar, facecolor=col, edgecolor="none", alpha=0.92))
    xm = (x0 + x1) / 2
    if d == "up":
        ax1.annotate(txt, xy=(xm, y_fiv + h_bar), xytext=(xm + dx, y_fiv + h_bar + dy),
                     ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="-", color=col, lw=1.0))
    else:
        ax1.annotate(txt, xy=(xm, y_fiv), xytext=(xm + dx, y_fiv + dy),
                     ha="center", va="top", fontsize=7.9, fontweight="bold", color=col,
                     arrowprops=dict(arrowstyle="-", color=col, lw=1.0))

# Callout box cleanly placed to the right of FIV track, below HIV-1 annotations
callout = (
    "ABSENT in 7/7 FIV-Fca LTRs:\n"
    "• Canonical NF-κB (0/7 vs 2× in HIV-1)\n"
    "• Canonical Sp1 GC-boxes (0/7 vs 3×)\n"
    "• TAR RNA stem-loop & Tat/P-TEFb axis\n"
    "  → FIV OrfA (77–79 aa) acts via U3/ATF\n"
    "    & Golgi-retains CD134 (no Tat basic domain)"
)
ax1.text(388, 0.48, callout, fontsize=8.3, color="#7F1D1D", va="center", ha="left",
         bbox=dict(boxstyle="round,pad=0.55", facecolor="#FEF2F2", edgecolor="#DC2626", lw=1.1))

# ---------- PANEL B: Translation Matrix (left=0.25 so all row labels have ample room) ----------
ax2 = fig.add_axes([0.25, 0.09, 0.72, 0.37])
ax2.set_facecolor("#FAFBFD")
ax2.set_title("B. HIV-to-FIV Latency-Modifying Cure Translation Matrix (Block-and-Lock vs Shock-and-Kill)",
              loc="left", fontsize=12, fontweight="bold", color="#1A2433", pad=28)

cols = ["FIV Target\nConserved?", "FIV In-Vitro /\nIn-Vivo Evidence", "Feline Vet\nPharmacology", "Translational\nVerdict"]
n_rows = len(STRATEGIES)
n_cols = len(cols)

score_colors = {0: "#FEE2E2", 1: "#FEF3C7", 2: "#DBEAFE", 3: "#D1FAE5"}
text_colors  = {0: "#991B1B", 1: "#92400E", 2: "#1E40AF", 3: "#065F46"}

ax2.set_xlim(0, n_cols)
ax2.set_ylim(0, n_rows)
ax2.invert_yaxis()

for i, st in enumerate(STRATEGIES):
    vals = [
        (st["target_score"], st["target_txt"]),
        (st["fiv_score"], st["fiv_txt"]),
        (st["vet_score"], st["vet_txt"]),
        (st["verdict_score"], st["verdict"]),
    ]
    for j, (sc, txt) in enumerate(vals):
        ax2.add_patch(mpatches.Rectangle((j + 0.03, i + 0.06), 0.94, 0.86,
                                         facecolor=score_colors[sc], edgecolor="#CBD5E1", lw=0.8))
        ax2.text(j + 0.5, i + 0.49, txt, ha="center", va="center",
                 fontsize=8.5, fontweight="bold" if j == 3 else "normal", color=text_colors[sc])

ax2.axhline(5.0, color="#1E293B", lw=1.8, linestyle="--")

ax2.set_yticks([i + 0.49 for i in range(n_rows)])
row_labels = [f"[{'B&L' if s['mode']=='Block-and-Lock' else 'S&K'}]  {s['name']}" for s in STRATEGIES]
ax2.set_yticklabels(row_labels, fontsize=9.1, fontweight="bold", color="#1A2433")

ax2.set_xticks([j + 0.5 for j in range(n_cols)])
ax2.set_xticklabels(cols, fontsize=9.3, fontweight="bold", color="#1A2433")
ax2.xaxis.tick_top()
ax2.tick_params(length=0)
for sp in ax2.spines.values():
    sp.set_visible(False)

leg_items = [
    mpatches.Patch(facecolor=score_colors[3], edgecolor="#065F46", label="Strong / FDA-reviewed feline data or in-vivo cat PoC"),
    mpatches.Patch(facecolor=score_colors[2], edgecolor="#1E40AF", label="Conserved / plausible (needs ex-vivo or paired cART+CTL)"),
    mpatches.Patch(facecolor=score_colors[1], edgecolor="#92400E", label="Partial / mixed / acute-phase only"),
    mpatches.Patch(facecolor=score_colors[0], edgecolor="#991B1B", label="Absent / refuted / no feline data"),
]
ax2.legend(handles=leg_items, loc="upper center", bbox_to_anchor=(0.45, -0.04),
           ncol=2, frameon=False, fontsize=8.5)

plt.savefig(OUT_PNG, dpi=200)
print("Regenerated JSON & PNG cleanly.")
print("FIV motif conservation:", audit["fiv_motif_conservation"])
