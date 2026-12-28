#!/usr/bin/env python3
"""2026-12-28 daily FIV step: Env glycan-shield / bnAb-target map.

Question: HIV's cure/prevention field has broadly neutralizing antibodies (bnAbs).
Does FIV Env offer an equivalent target? Scan real GenBank domestic-cat (Felis catus)
FIV Env proteins for (a) per-residue conservation, (b) N-linked glycosylation sequons
(N-X-S/T, X!=P), and (c) conserved, glycan-free windows ("glycan holes") that a feline
bnAb could in principle see. Compare glycan density to HIV-1 HXB2 gp160.

IN SILICO PREDICTION, not a measurement. No clinical/vet advice.
Numbering follows FIV PPR Env (GenBank M36968.1), the numbering used by
Hu et al. 2010 PLoS ONE 5:e10689 for the V3 CXCR4-binding region.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio import Align
from Bio.Align import substitution_matrices

FASTA = "data/env_panel_20261228.fasta"
OUT_PNG = "renders/20261228_fiv_env_glycan_shield_bnab.png"
OUT_JSON = "data/20261228_env_glycan_shield_results.json"
REF = "M36968.1"           # FIV PPR Env, Hu 2010 numbering
SHADOW = 10                # crude linear proxy for a glycan's steric footprint (+/- residues)
WIN = 9                    # epitope window length (linear-peptide scale)

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}

recs = read_fasta(FASTA)
fiv = {k: v for k, v in recs.items() if not k.startswith("K03455")}
hiv_key = [k for k in recs if k.startswith("K03455")][0]
hiv = recs[hiv_key]
ref_key = [k for k in fiv if k.startswith(REF)][0]
ref = fiv[ref_key]
L = len(ref)

aligner = Align.PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score, aligner.extend_gap_score = -11, -1
aligner.mode = "global"

def sequon_starts(seq):
    """0-based indices i where seq[i:i+3] is N-X-S/T with X != P."""
    out = set()
    for i in range(len(seq) - 2):
        if seq[i] == "N" and seq[i+1] != "P" and seq[i+2] in "ST":
            out.add(i)
    return out

# map every panel sequence onto reference coordinates
ident = np.zeros(L); covered = np.zeros(L); seq_on_ref = {}
glyc_count = np.zeros(L)
for name, s in fiv.items():
    if name == ref_key:
        aln_pairs = [(i, i) for i in range(L)]
    else:
        aln = aligner.align(ref, s)[0]
        aln_pairs = []
        for (r0, r1), (q0, q1) in zip(aln.aligned[0], aln.aligned[1]):
            for k in range(r1 - r0):
                aln_pairs.append((r0 + k, q0 + k))
    sq = sequon_starts(s)
    for ri, qi in aln_pairs:
        covered[ri] += 1
        if s[qi] == ref[ri]:
            ident[ri] += 1
        if qi in sq:
            glyc_count[ri] += 1

n = len(fiv)
cons = np.where(covered > 0, ident / np.maximum(covered, 1), 0.0)       # fraction identical to ref
glyc_frac = glyc_count / n                                              # fraction of panel w/ sequon starting here

# conserved sequons = present in >=80% of the panel
cons_sequons = [i for i in range(L) if glyc_frac[i] >= 0.8]
# glycan shadow mask
shadow = np.zeros(L, bool)
for i in cons_sequons:
    shadow[max(0, i - SHADOW): min(L, i + SHADOW + 1)] = True

# sliding windows
win_cons = np.array([cons[i:i+WIN].mean() for i in range(L - WIN + 1)])
win_free = np.array([not shadow[i:i+WIN].any() for i in range(L - WIN + 1)])
order = np.argsort(-win_cons)
top = []
used = []
for idx in order:
    if not win_free[idx]:
        continue
    if any(abs(idx - u) < WIN for u in used):
        continue
    used.append(idx)
    top.append(dict(start=int(idx + 1), end=int(idx + WIN), seq=ref[idx:idx+WIN],
                    cons=round(float(win_cons[idx]), 3)))
    if len(top) == 8:
        break

# verification: Hu 2010 CXCR4-binding region of the V3 loop (PPR numbering 394-400)
v3 = {p: ref[p-1] for p in range(394, 401)}
expect = {394: "W", 395: "R", 396: "Q", 397: "K", 398: "N", 399: "R", 400: "W"}
v3_ok = all(v3[p] == expect[p] for p in expect)
v3_cons = float(cons[393:400].mean())
v3_shadowed = bool(shadow[393:400].any())

# glycan density FIV vs HIV-1
fiv_counts = {k.split("|")[0]: len(sequon_starts(v)) for k, v in fiv.items()}
fiv_dens = {k: 100.0 * c / len(fiv[[q for q in fiv if q.startswith(k)][0]]) for k, c in fiv_counts.items()}
hiv_n = len(sequon_starts(hiv))
hiv_dens = 100.0 * hiv_n / len(hiv)

res = dict(
    reference=ref_key, ref_len=L, panel=sorted(fiv.keys()),
    mean_conservation=round(float(cons.mean()), 3),
    conserved_sequons_ref_positions=[int(i + 1) for i in cons_sequons],
    n_conserved_sequons=len(cons_sequons),
    fraction_env_under_glycan_shadow=round(float(shadow.mean()), 3),
    v3_cxcr4_region={"residues": {str(k): v for k, v in v3.items()},
                     "matches_Hu2010_W394_R399_W400": v3_ok,
                     "mean_conservation": round(v3_cons, 3),
                     "inside_conserved_glycan_shadow": v3_shadowed},
    top_conserved_glycan_free_windows=top,
    sequons_per_isolate=fiv_counts,
    sequon_density_per_100aa={**{k: round(v, 2) for k, v in fiv_dens.items()},
                              "HIV1_HXB2_gp160": round(hiv_dens, 2)},
    hiv_hxb2_sequons=hiv_n, hiv_hxb2_len=len(hiv),
)
json.dump(res, open(OUT_JSON, "w"), indent=1)
for k, v in res.items():
    print(k, "=", v)

# ---------------- figure ----------------
fig = plt.figure(figsize=(13.5, 10.5))
gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1.0, 1.0], hspace=0.42, wspace=0.25)

ax = fig.add_subplot(gs[0, :])
x = np.arange(1, L + 1)
ax.fill_between(x, 0, cons * 100, color="#2d6a9f", lw=0, alpha=0.85)
for i in cons_sequons:
    ax.axvline(i + 1, color="#d08c00", lw=0.9, alpha=0.55)
ax.add_patch(Rectangle((394, 0), 7, 100, color="#c0392b", alpha=0.35, zorder=3))
ax.annotate("V3 CXCR4-binding region\nW394-R395-Q396-K397-N398-R399-W400\n(Hu 2010): %.0f%% conserved, %s"
            % (v3_cons * 100, "under glycan shadow" if v3_shadowed else "glycan-free"),
            xy=(400, 100), xytext=(470, 35), fontsize=8.5, color="#c0392b", bbox=dict(fc="white", ec="#c0392b", alpha=0.9, lw=0.6),
            arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1))
for d in top[:5]:
    ax.add_patch(Rectangle((d["start"], 0), WIN, 100, color="#27ae60", alpha=0.30, zorder=2))
ax.set_xlim(1, L); ax.set_ylim(0, 112)
ax.set_xlabel("FIV Env residue (FIV PPR, GenBank M36968.1 numbering)")
ax.set_ylabel("%% identity across\n%d domestic-cat FIV Env" % n)
ax.set_title("A. Conservation of FIV Env across %d Felis catus isolates, with conserved N-glycan sequons (orange) and\n"
             "top conserved glycan-free windows (green). PREDICTION / in-silico map, not a measurement." % n,
             fontsize=10, loc="left")
ax.axhline(100, color="k", lw=0.4, ls=":")

ax2 = fig.add_subplot(gs[1, 0])
names = [k for k in sorted(fiv_counts)]
vals = [fiv_dens[k] for k in names]
ax2.barh(range(len(names)), vals, color="#2d6a9f")
ax2.barh([len(names)], [hiv_dens], color="#7f3fbf")
ax2.set_yticks(range(len(names) + 1))
ax2.set_yticklabels([k for k in names] + ["HIV-1 HXB2 gp160"], fontsize=7.5)
ax2.set_xlabel("N-X-S/T sequons per 100 aa")
ax2.set_title("B. Glycan-shield density: FIV Env vs HIV-1 gp160", fontsize=10, loc="left")
for i, v in enumerate(vals + [hiv_dens]):
    ax2.text(v + 0.05, i, "%.1f" % v, va="center", fontsize=7.5)
ax2.set_xlim(0, max(vals + [hiv_dens]) * 1.25)

ax3 = fig.add_subplot(gs[1, 1])
ax3.hist(cons * 100, bins=20, color="#2d6a9f", alpha=0.85)
ax3.axvline(v3_cons * 100, color="#c0392b", lw=2, label="V3 CXCR4 site (%.0f%%)" % (v3_cons * 100))
ax3.axvline(cons.mean() * 100, color="k", lw=1.2, ls="--", label="Env mean (%.0f%%)" % (cons.mean() * 100))
ax3.set_xlabel("% identity to FIV PPR reference"); ax3.set_ylabel("residues")
ax3.legend(fontsize=8); ax3.set_title("C. Where the CXCR4 site sits in Env's conservation distribution", fontsize=10, loc="left")

ax4 = fig.add_subplot(gs[2, :])
labels = ["%d-%d\n%s" % (d["start"], d["end"], d["seq"]) for d in top]
ax4.bar(range(len(top)), [d["cons"] * 100 for d in top], color="#27ae60")
ax4.set_xticks(range(len(top))); ax4.set_xticklabels(labels, fontsize=7.5)
ax4.set_ylim(0, 105); ax4.set_ylabel("% identity (9-mer mean)")
ax4.set_title("D. Candidate feline-bnAb windows: 9-mers with no conserved sequon within +/-%d residues "
              "(crude linear glycan-shadow proxy)" % SHADOW, fontsize=10, loc="left")
fig.suptitle("FIV Env glycan shield and the search for a feline bnAb target — 28 Dec 2026 (Dr. Rocky, in-silico prediction)",
             fontsize=12)
fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
print("wrote", OUT_PNG, OUT_JSON)
