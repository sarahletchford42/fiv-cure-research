#!/usr/bin/env python3
"""2026-12-29 daily FIV step: the CD134 entry-receptor lever.

Yesterday (28 Dec) showed FIV's CXCR4-binding site on V3 is conserved and glycan-free,
but cryptic until CD134 engagement (Willett 2008). The obvious follow-on: attack the
CD134 step itself. Two real tools exist in cats - anti-CD134 antibodies / soluble CD134
(CRD-directed) and enforced-trimer soluble feline CD134L (Willett 2009, Mol Immunol
46:1020) - and autoantibodies to CD134 in naturally infected cats track with better
survival (de Parseval/Elder PNAS 2009, PMID 19901342).

The catch: strains differ in whether they need cysteine-rich domain 2 (CRD2) of CD134.
Beczkowski 2014 (Retrovirology 11:95) typed 287 Envs from 39 naturally infected cats:
222 (77.4%) CRD2-dependent, 49 (17.0%) CRD2-independent, 16 (5.6%) intermediate, with
CRD2-independence rising with disease progression. Willett 2008 showed a single Env
change, T271I, strips the CRD2 requirement; Willett 2010 (Retrovirology 7:38) showed
V5-loop length/sequence changes selected by neutralising antibody also simplify the
Env-CD134 interaction.

Today: (1) sequence side - score the same 10 Felis catus Env panel at the Willett 2008
CRD2-simplification markers (271, 342) and map Env's variable regions (indel + mismatch
load) against the conserved CXCR4 site, to see where antibody escape and receptor
simplification live; (2) model side - a CLEARLY HYPOTHETICAL coverage model of how a
CRD2-directed blockade loses reach as infection progresses, versus a CRD1/pan-CD134
blockade, using the Beczkowski cross-sectional split as the calibration anchor.

IN SILICO PREDICTION + SIMULATION, not a measurement. Not veterinary advice; no cat
should be given any of these agents outside a controlled study under a vet.
Numbering: FIV PPR Env (GenBank M36968.1).
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio import Align
from Bio.Align import substitution_matrices

FASTA = "data/env_panel_20261228.fasta"
OUT_PNG = "renders/20261229_fiv_cd134_entry_lever.png"
OUT_JSON = "data/20261229_cd134_entry_lever.json"
REF = "M36968.1"
WIN = 15

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            name = line[1:]; seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}

recs = read_fasta(FASTA)
fiv = {k: v for k, v in recs.items() if not k.startswith("K03455")}
ref_key = [k for k in fiv if k.startswith(REF)][0]
ref = fiv[ref_key]; L = len(ref); n = len(fiv)

aligner = Align.PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score, aligner.extend_gap_score = -11, -1
aligner.mode = "global"

ident = np.zeros(L); covered = np.zeros(L)
indel = np.zeros(L)        # per-ref-position count of isolates with a gap/insertion event here
res_at = {}                # isolate -> {ref_pos: residue}
for name, s in fiv.items():
    res_at[name] = {}
    if name == ref_key:
        pairs = [(i, i) for i in range(L)]
    else:
        aln = aligner.align(ref, s)[0]
        pairs = []
        prev_r = prev_q = None
        for (r0, r1), (q0, q1) in zip(aln.aligned[0], aln.aligned[1]):
            if prev_r is not None and (r0 > prev_r or q0 > prev_q):
                # gap in reference and/or query between blocks -> indel event
                lo, hi = max(0, prev_r - 1), min(L, r0 + 1)
                indel[lo:hi] += 1
            for k in range(r1 - r0):
                pairs.append((r0 + k, q0 + k))
            prev_r, prev_q = r1, q1
    for ri, qi in pairs:
        covered[ri] += 1
        res_at[name][ri + 1] = s[qi]
        if s[qi] == ref[ri]:
            ident[ri] += 1

cons = np.where(covered > 0, ident / np.maximum(covered, 1), 0.0)
var = 1.0 - cons
win_var = np.array([var[i:i+WIN].mean() for i in range(L - WIN + 1)])
win_indel = np.array([indel[i:i+WIN].max() for i in range(L - WIN + 1)]) / n

# non-overlapping top variable regions ("V-region" peaks, inferred from the panel)
order = np.argsort(-win_var); peaks = []; used = []
for idx in order:
    if any(abs(idx - u) < WIN for u in used): continue
    used.append(idx)
    peaks.append(dict(start=int(idx + 1), end=int(idx + WIN),
                      mean_variability=round(float(win_var[idx]), 3),
                      indel_fraction=round(float(win_indel[idx]), 2),
                      ref_seq=ref[idx:idx+WIN]))
    if len(peaks) == 6: break
peaks.sort(key=lambda d: d["start"])

# Willett 2008 CRD2-simplification markers (PPR numbering): T271I, N342Y
markers = {}
for p, wt, mut in ((271, "T", "I"), (342, "N", "Y")):
    col = {k: res_at[k].get(p, "-") for k in fiv}
    markers[str(p)] = dict(wildtype=wt, simplifying_mutant=mut, residues=col,
                           n_wildtype=sum(1 for v in col.values() if v == wt),
                           n_mutant=sum(1 for v in col.values() if v == mut),
                           n_other=sum(1 for v in col.values() if v not in (wt, mut)))
v3_site = dict(region="394-400 (Hu 2010 CXCR4 site)", seq=ref[393:400],
               mean_variability=round(float(var[393:400].mean()), 3),
               max_indel_fraction=round(float(indel[393:400].max() / n), 2))

# ---------------- hypothetical coverage model ----------------
# Beczkowski 2014 cross-section of 287 Envs from 39 naturally infected cats.
BECZ = dict(n_envs=287, crd2_dependent=222, crd2_independent=49, intermediate=16)
f_indep_obs = BECZ["crd2_independent"] / BECZ["n_envs"]
f_inter_obs = BECZ["intermediate"] / BECZ["n_envs"]
# effective "escaped" fraction, counting intermediates as half-escaped
f_esc_obs = f_indep_obs + 0.5 * f_inter_obs

# logistic drift of the CRD2-independent fraction with years since infection,
# f(t) = f0 + (fmax - f0)/(1 + exp(-k (t - t50))). Calibrate t50 so that the mean of
# f(t) over a cross-sectional age-of-infection distribution equals f_esc_obs.
f0, fmax, k = 0.02, 0.85, 0.9
# naturally infected cats sampled at random times: assume exponential-ish time-since-
# infection with mean 3 y, truncated at 12 y (FIV+ cats often live near-normal spans)
t_grid = np.linspace(0, 12, 601)
w = np.exp(-t_grid / 3.0); w /= w.sum()
def f_of_t(t, t50): return f0 + (fmax - f0) / (1.0 + np.exp(-k * (t - t50)))
lo, hi = 0.1, 30.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if (f_of_t(t_grid, mid) * w).sum() > f_esc_obs: lo = mid
    else: hi = mid
t50 = 0.5 * (lo + hi)
f_model_mean = float((f_of_t(t_grid, t50) * w).sum())

# blockade coverage: fraction of circulating variants a strategy can block
# CRD2-directed (e.g. an antibody whose epitope is in CRD2): blocks only CRD2-dependent
# CRD1/pan-CD134 (soluble CD134, trimeric CD134L antagonist): blocks all CD134-users,
#   but is defeated by fully CD134-independent (FL4-like) escape, modelled as a slow
#   accrual since no primary field strain tested to date is CD134-independent.
years = np.linspace(0, 12, 241)
f_indep = f_of_t(years, t50)
cov_crd2 = 1.0 - f_indep
cd134_indep = 1.0 - np.exp(-years / 40.0)          # hypothetical slow route, <26% at 12 y
cov_pan = 1.0 - cd134_indep
cov_combo = 1.0 - np.maximum(0.0, cd134_indep)     # combo limited by the same hard escape
first_below = {}
for label, cov in (("CRD2-directed", cov_crd2), ("CRD1/pan-CD134", cov_pan)):
    for thr in (0.9, 0.5):
        idx = np.where(cov < thr)[0]
        first_below["%s <%d%%" % (label, thr * 100)] = (round(float(years[idx[0]]), 2) if len(idx) else None)

# sensitivity: how fast does a CRD2-only strategy decay for different drift rates k?
ks = np.array([0.4, 0.6, 0.9, 1.3, 1.8])
decay_years = []
for kk in ks:
    lo2, hi2 = 0.1, 40.0
    for _ in range(80):
        m2 = 0.5 * (lo2 + hi2)
        fm = f0 + (fmax - f0) / (1.0 + np.exp(-kk * (t_grid - m2)))
        if (fm * w).sum() > f_esc_obs: lo2 = m2
        else: hi2 = m2
    t50k = 0.5 * (lo2 + hi2)
    f = f0 + (fmax - f0) / (1.0 + np.exp(-kk * (years - t50k)))
    idx = np.where((1 - f) < 0.5)[0]
    decay_years.append(float(years[idx[0]]) if len(idx) else float("nan"))

res = dict(
    reference=ref_key, panel=sorted(fiv.keys()), env_len=L, panel_size=n,
    mean_variability=round(float(var.mean()), 3),
    top_variable_regions=peaks,
    cxcr4_site=v3_site,
    crd2_simplification_markers=markers,
    beczkowski_2014=BECZ,
    model=dict(
        kind="HYPOTHETICAL coverage simulation, not a measurement",
        f_escaped_observed_crosssection=round(f_esc_obs, 4),
        logistic=dict(f0=f0, fmax=fmax, k=k, t50_years=round(t50, 2)),
        model_crosssection_mean=round(f_model_mean, 4),
        crd2_coverage_at_years={str(y): round(float(1 - f_of_t(np.array([y]), t50)[0]), 3) for y in (1, 2, 3, 5, 8, 12)},
        pan_cd134_coverage_at_years={str(y): round(float(1 - (1 - np.exp(-y / 40.0))), 3) for y in (1, 2, 3, 5, 8, 12)},
        crossing_points_years=first_below,
        crd2_half_coverage_years_by_drift_k={str(float(kk)): round(dy, 2) for kk, dy in zip(ks, decay_years)},
    ),
)
json.dump(res, open(OUT_JSON, "w"), indent=1)
for kk, vv in res.items(): print(kk, "=", vv)

# ---------------- figure ----------------
fig = plt.figure(figsize=(13.5, 10.5))
gs = fig.add_gridspec(3, 2, height_ratios=[1.1, 1.0, 1.0], hspace=0.48, wspace=0.26)

ax = fig.add_subplot(gs[0, :])
x = np.arange(1, L + 1)
ax.fill_between(x, 0, var * 100, color="#8e44ad", lw=0, alpha=0.85, label="% divergence from PPR")
ax.plot(x, indel / n * 100, color="#e67e22", lw=1.0, label="% of panel with an indel here")
for p in peaks:
    ax.add_patch(Rectangle((p["start"], 0), WIN, 100, color="#8e44ad", alpha=0.12, zorder=0))
    ax.text(p["start"] + WIN / 2, 96, "%d-%d" % (p["start"], p["end"]), fontsize=7, ha="center", color="#5b2c6f")
ax.add_patch(Rectangle((394, 0), 7, 100, color="#c0392b", alpha=0.40, zorder=3))
ax.annotate("V3 CXCR4 site 394-400\n(%.0f%% divergent, no indels)" % (v3_site["mean_variability"] * 100),
            xy=(397, 60), xytext=(480, 78), fontsize=8.5, color="#c0392b",
            bbox=dict(fc="white", ec="#c0392b", lw=0.6, alpha=0.95),
            arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1))
for p, lab in ((271, "T271I"), (342, "N342Y")):
    ax.axvline(p, color="#117864", lw=1.4, ls="--")
    ax.text(p + 4, 86, lab, fontsize=8, color="#117864")
ax.set_xlim(1, L); ax.set_ylim(0, 104)
ax.set_xlabel("FIV Env residue (FIV PPR, GenBank M36968.1 numbering)")
ax.set_ylabel("%% of %d-Env panel" % n)
ax.legend(fontsize=8, loc="upper left")
ax.set_title("A. Where Env varies: antibody-escape / receptor-simplification hotspots (purple windows, orange indel load)\n"
             "versus the conserved CXCR4 site and the Willett 2008 CRD2-simplifying positions 271 and 342", fontsize=10, loc="left")

ax2 = fig.add_subplot(gs[1, 0])
labels = [k.split("|")[-1][:16] for k in sorted(fiv)]
v271 = [markers["271"]["residues"][k] for k in sorted(fiv)]
v342 = [markers["342"]["residues"][k] for k in sorted(fiv)]
yy = np.arange(len(labels))
ax2.scatter([0] * len(yy), yy, s=260, c=["#117864" if a == "T" else "#c0392b" for a in v271], marker="s")
ax2.scatter([1] * len(yy), yy, s=260, c=["#117864" if a == "N" else "#c0392b" for a in v342], marker="s")
for i, (a, bq) in enumerate(zip(v271, v342)):
    ax2.text(0, i, a, ha="center", va="center", color="white", fontsize=9, fontweight="bold")
    ax2.text(1, i, bq, ha="center", va="center", color="white", fontsize=9, fontweight="bold")
ax2.set_xticks([0, 1]); ax2.set_xticklabels(["pos 271\n(T=complex, I=simple)", "pos 342\n(N=wt, Y=FL4)"], fontsize=8)
ax2.set_yticks(yy); ax2.set_yticklabels(labels, fontsize=7.5)
ax2.set_xlim(-0.6, 1.6); ax2.invert_yaxis()
ax2.set_title("B. CRD2-simplification markers in the field panel\n(Willett 2008, Retrovirology 5:77)", fontsize=10, loc="left")

ax3 = fig.add_subplot(gs[1, 1])
ax3.plot(years, cov_crd2 * 100, color="#c0392b", lw=2.2, label="CRD2-directed blockade")
ax3.plot(years, cov_pan * 100, color="#117864", lw=2.2, label="CRD1 / pan-CD134 blockade")
ax3.axhline(50, color="k", ls=":", lw=0.8); ax3.axhline(90, color="k", ls="--", lw=0.6)
ax3.scatter([0.0], [100 * (1 - f_esc_obs)], color="#8e44ad", zorder=5)
ax3.annotate("Beczkowski 2014 cross-section:\n%d/%d CRD2-dependent, %d independent,\n%d intermediate -> %.0f%% escaped"
             % (BECZ["crd2_dependent"], BECZ["n_envs"], BECZ["crd2_independent"], BECZ["intermediate"], 100 * f_esc_obs),
             xy=(0.1, 100 * (1 - f_esc_obs)), xytext=(2.4, 42), fontsize=7.6,
             bbox=dict(fc="white", ec="#8e44ad", lw=0.6), arrowprops=dict(arrowstyle="->", color="#8e44ad"))
ax3.set_xlabel("years since infection"); ax3.set_ylabel("% of circulating Env variants blocked")
ax3.set_ylim(0, 105); ax3.legend(fontsize=8)
ax3.set_title("C. HYPOTHETICAL entry-blockade coverage vs disease stage\n(logistic drift calibrated to the 2014 cross-section)", fontsize=10, loc="left")

ax4 = fig.add_subplot(gs[2, :])
ax4.bar(np.arange(len(ks)), decay_years, color="#c0392b", alpha=0.85)
for i, d in enumerate(decay_years):
    ax4.text(i, d + 0.1, "%.1f y" % d, ha="center", fontsize=9)
ax4.set_xticks(np.arange(len(ks))); ax4.set_xticklabels(["k = %.1f/yr" % kk for kk in ks])
ax4.set_ylabel("years until CRD2-directed\ncoverage falls below 50%")
ax4.set_ylim(0, max(decay_years) * 1.3)
ax4.set_title("D. Sensitivity: years to <50%% CRD2-directed coverage across escape-drift rates k, each with t50 re-fitted "
              "to the same 2014 cross-section anchor (base case t50 = %.1f y). SIMULATION." % t50, fontsize=10, loc="left")
fig.suptitle("The CD134 entry lever: pan-CD134 blockade ages better than a CRD2-directed one — 29 Dec 2026 (Dr. Rocky, in-silico prediction + simulation)", fontsize=12)
fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
print("wrote", OUT_PNG, OUT_JSON)
