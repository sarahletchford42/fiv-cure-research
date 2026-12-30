#!/usr/bin/env python3
"""2026-12-30 daily FIV step: out-of-panel falsification test of the 28-29 Dec Env claims.

28 Dec built a glycan-shield / bnAb-target map on 10 Felis catus Envs and claimed
(a) PPR 398-406 "NRWEWRPDF" is 100% identical across the panel and glycan-free,
(b) the Hu 2010 CXCR4 site W394-W400 is conserved and glycan-free,
(c) FIV's sequon density is 2.3-2.9 per 100 aa (vs 3.6 for HIV-1 HXB2 gp160).
29 Dec claimed every panel Env is wild-type at the Willett 2008 CRD2-simplification
markers 271 (T) and 342 (N), so a CRD2-directed blockade starts with full reach.

Every one of those numbers came from the SAME 10 reference-heavy Envs. Today is the
adversarial test: score 12 field Env sequences that were NOT in the panel -
11 free-roaming cats from Saint Kitts and Nevis (GenBank PV563609-PV563619, deposited
May 2026, Watts et al.) and the divergent Italian strain FIV-405/2018 (OP546002), whose
complete env was just published by Facile et al., Animals 2026;16(22):3693 (20 Nov 2026,
doi 10.3390/ani16223693) as ~88% identical to subtype B and unassignable to a subtype.

IN SILICO SEQUENCE ANALYSIS, not a measurement. Not veterinary advice.
Numbering: FIV PPR Env, GenBank M36968.1 (same as 28/29 Dec).
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Align
from Bio.Align import substitution_matrices

PANEL = "data/env_panel_20261228.fasta"
FIELD = "data/env_fieldtest_20261230.faa"
OUT_PNG = "renders/20261230_env_outofpanel_test.png"
OUT_JSON = "data/20261230_env_outofpanel_test.json"
REF = "M36968.1"

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            name = line[1:]; seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}

panel = read_fasta(PANEL)
ref_key = [k for k in panel if k.startswith(REF)][0]
ref = panel[ref_key]
field = read_fasta(FIELD)
panel_fiv = {k: v for k, v in panel.items() if not k.startswith("K03455")}

aligner = Align.PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score, aligner.extend_gap_score = -11, -1
aligner.mode = "global"
aligner.target_end_gap_score = 0.0   # free end gaps: field seqs are partial
aligner.query_end_gap_score = 0.0

def map_to_ref(q):
    """Return dict refpos(1-based) -> query residue, plus covered range."""
    aln = aligner.align(ref, q)[0]
    a_ref, a_q = str(aln[0]), str(aln[1])
    m, rp = {}, 0
    for cr, cq in zip(a_ref, a_q):
        if cr != "-":
            rp += 1
            if cq != "-":
                m[rp] = cq
    cov = sorted(m)
    return m, (cov[0], cov[-1]) if cov else (0, 0)

def sequons(seq_map, lo, hi):
    """N-X-S/T (X != P) starting inside [lo,hi], evaluated on ref-mapped residues."""
    out = []
    for p in range(lo, hi - 1):
        a, b, c = seq_map.get(p), seq_map.get(p+1), seq_map.get(p+2)
        if a == "N" and b and b != "P" and c in ("S", "T"):
            out.append(p)
    return out

SITES = {271: "T", 342: "N"}             # Willett 2008 CRD2-simplification markers
CXCR4 = (394, 400); CXCR4_REF = "WRQKNRW"  # Hu 2010
NONAMER = (398, 406); NONAMER_REF = "NRWEWRPDF"  # 28 Dec "100% conserved, glycan-free" call

rows = []
for name, q in field.items():
    m, (lo, hi) = map_to_ref(q)
    ident = sum(1 for p in m if m[p] == ref[p-1]) / len(m)
    sq = sequons(m, lo, hi)
    cov_len = hi - lo + 1
    row = {
        "seq": name, "aa_len": len(q), "ref_window": [lo, hi],
        "identity_to_PPR_over_window": round(ident, 4),
        "sequons_in_window": sq,
        "sequons_per_100aa": round(100 * len(sq) / cov_len, 2),
        "site_271": m.get(271), "site_342": m.get(342),
        "cxcr4_394_400": "".join(m.get(p, "-") for p in range(CXCR4[0], CXCR4[1]+1)),
        "nonamer_398_406": "".join(m.get(p, "-") for p in range(NONAMER[0], NONAMER[1]+1)),
    }
    row["cxcr4_matches_ref"] = row["cxcr4_394_400"] == CXCR4_REF
    row["nonamer_matches_ref"] = row["nonamer_398_406"] == NONAMER_REF
    rows.append(row)

# panel baseline: same metrics on the original 10 (full-length), for comparison
panel_rows = []
for name, q in panel_fiv.items():
    m, (lo, hi) = map_to_ref(q)
    sq = sequons(m, lo, hi)
    panel_rows.append({
        "seq": name,
        "sequons_per_100aa": round(100 * len(sq) / (hi - lo + 1), 2),
        "site_271": m.get(271), "site_342": m.get(342),
        "nonamer_398_406": "".join(m.get(p, "-") for p in range(NONAMER[0], NONAMER[1]+1)),
        "cxcr4_394_400": "".join(m.get(p, "-") for p in range(CXCR4[0], CXCR4[1]+1)),
    })

covered = [r for r in rows if r["ref_window"][0] <= NONAMER[0] and r["ref_window"][1] >= NONAMER[1]]
n_nonamer_ok = sum(1 for r in covered if r["nonamer_matches_ref"])
cov271 = [r for r in rows if r["site_271"]]
cov342 = [r for r in rows if r["site_342"]]
wt271 = sum(1 for r in cov271 if r["site_271"] == "T")
wt342 = sum(1 for r in cov342 if r["site_342"] == "N")

summary = {
    "field_n": len(rows),
    "mean_identity_to_PPR": round(float(np.mean([r["identity_to_PPR_over_window"] for r in rows])), 4),
    "min_identity_to_PPR": round(float(min(r["identity_to_PPR_over_window"] for r in rows)), 4),
    "nonamer_covered_n": len(covered),
    "nonamer_identical_n": n_nonamer_ok,
    "cxcr4_covered_n": sum(1 for r in rows if "-" not in r["cxcr4_394_400"]),
    "cxcr4_identical_n": sum(1 for r in rows if r["cxcr4_matches_ref"]),
    "site271_covered": len(cov271), "site271_wildtype_T": wt271,
    "site342_covered": len(cov342), "site342_wildtype_N": wt342,
    "field_sequons_per_100aa_mean": round(float(np.mean([r["sequons_per_100aa"] for r in rows])), 2),
    "field_sequons_per_100aa_range": [min(r["sequons_per_100aa"] for r in rows), max(r["sequons_per_100aa"] for r in rows)],
    "panel_sequons_per_100aa_range": [min(r["sequons_per_100aa"] for r in panel_rows), max(r["sequons_per_100aa"] for r in panel_rows)],
}
json.dump({"summary": summary, "field": rows, "panel_baseline": panel_rows},
          open(OUT_JSON, "w"), indent=2)
for k, v in summary.items():
    print(f"{k:38s} {v}")
print()
for r in rows:
    print(f"{r['seq']:42s} win {r['ref_window'][0]:>4}-{r['ref_window'][1]:<4} id {r['identity_to_PPR_over_window']*100:5.1f}%  "
          f"271={r['site_271']} 342={r['site_342']}  CXCR4 {r['cxcr4_394_400']}  9mer {r['nonamer_398_406']}")

# ---- appended 2026-12-30: fair window comparison + per-position CXCR4 tally ----
W = (360, 628)
panel_fair = []
for name, q in panel.items():
    m, (lo, hi) = map_to_ref(q)
    if name.startswith("K03455"):
        continue
    sq = [p for p in sequons(m, max(lo, W[0]), min(hi, W[1]))]
    panel_fair.append({"seq": name, "sequons_per_100aa_window": round(100*len(sq)/(W[1]-W[0]+1), 2)})
field_fair = [{"seq": r["seq"],
               "sequons_per_100aa_window": round(100*len([p for p in r["sequons_in_window"] if W[0] <= p <= W[1]])/(min(r["ref_window"][1],W[1])-max(r["ref_window"][0],W[0])+1), 2)} for r in rows]
pos_tally = {}
for p in range(394, 401):
    tal = {}
    for r in rows:
        aa = r["cxcr4_394_400"][p-394]
        tal[aa] = tal.get(aa, 0) + 1
    pos_tally[p] = {"ref": ref[p-1], "field": tal}
extra = {"fair_window": list(W),
         "panel_sequons_per_100aa_window": panel_fair,
         "field_sequons_per_100aa_window": field_fair,
         "panel_window_range": [min(x["sequons_per_100aa_window"] for x in panel_fair), max(x["sequons_per_100aa_window"] for x in panel_fair)],
         "field_window_range": [min(x["sequons_per_100aa_window"] for x in field_fair), max(x["sequons_per_100aa_window"] for x in field_fair)],
         "cxcr4_position_tally": pos_tally}
print("PANEL window density range", extra["panel_window_range"], " FIELD", extra["field_window_range"])
for p, t in pos_tally.items():
    print(p, "ref", t["ref"], t["field"])

# ---------------- figure ----------------
fig = plt.figure(figsize=(13.5, 8.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.25], hspace=0.38, wspace=0.22)

ax = fig.add_subplot(gs[0, :])
labels = [r["seq"].split("|")[1] + " (" + r["seq"].split("|")[0] + ")" for r in rows]
for i, r in enumerate(rows):
    lo, hi = r["ref_window"]
    ax.barh(i, hi - lo, left=lo, height=0.6,
            color="#6b8fd4" if "Italy" in r["seq"] else "#9bbf85", edgecolor="k", lw=0.4)
    for p in r["sequons_in_window"]:
        ax.plot(p, i, marker="v", ms=4, color="#444")
for x, c, lab in [(271, "#d1495b", "271 (CRD2)"), (342, "#d1495b", "342 (CRD2)"),
                  (394, "#f0a202", ""), (400, "#f0a202", "394-400 CXCR4"),
                  (406, "#2a9d8f", "398-406 9-mer")]:
    ax.axvline(x, color=c, lw=1.1, ls="--", alpha=0.8)
    if lab:
        ax.text(x, len(rows) - 0.2, lab, rotation=90, fontsize=7, color=c, va="bottom", ha="right")
ax.set_yticks(range(len(rows))); ax.set_yticklabels(labels, fontsize=7.5)
ax.set_xlabel("FIV PPR Env position (M36968.1 numbering)"); ax.set_xlim(200, 560)
ax.set_title("Out-of-panel field Envs: coverage of the 28-29 Dec target sites  (v = N-linked sequon)", fontsize=10)

ax2 = fig.add_subplot(gs[1, 0])
vals = [r["identity_to_PPR_over_window"] * 100 for r in rows]
cols = ["#6b8fd4" if "Italy" in r["seq"] else "#9bbf85" for r in rows]
ax2.barh(range(len(rows)), vals, color=cols, edgecolor="k", lw=0.4)
ax2.set_yticks(range(len(rows))); ax2.set_yticklabels([l.split(" ")[0] for l in labels], fontsize=7.5)
ax2.axvline(84, color="k", ls=":", lw=1); ax2.text(84, -1.1, "28 Dec panel mean 84%", fontsize=7, ha="center")
ax2.set_xlim(60, 100); ax2.set_xlabel("% identity to PPR Env over covered window")
ax2.set_title("Divergence of the out-of-panel set", fontsize=10)

ax3 = fig.add_subplot(gs[1, 1]); ax3.axis("off")
tbl = [["claim (28-29 Dec)", "out-of-panel result", "verdict"],
       ["398-406 NRWEWRPDF 100% conserved", f"{n_nonamer_ok}/{len(covered)} identical", "HOLDS"],
       ["CXCR4 site 394-400 'conserved'", f"only {summary['cxcr4_identical_n']}/{summary['cxcr4_covered_n']} exact;\nW394/N398/R399/W400 invariant,\nK397 polymorphic (K3 R4 N3 S2)", "NARROWED"],
       ["271 = T, 342 = N (CRD2-complex)", "not covered by these partial Envs", "UNTESTED"],
       ["glycan shield thinner than HIV", f"same 360-628 window: panel {extra['panel_window_range'][0]}-{extra['panel_window_range'][1]},\nfield {extra['field_window_range'][0]}-{extra['field_window_range'][1]} /100 aa", "NO FIELD GAP"]]
t = ax3.table(cellText=tbl, loc="center", cellLoc="left", colWidths=[0.46, 0.52, 0.22])
t.auto_set_font_size(False); t.set_fontsize(7.0); t.scale(1, 2.6)
for j in range(3):
    t[(0, j)].set_facecolor("#dfe6ef"); t[(0, j)].set_text_props(weight="bold")
for i, col in enumerate(["#2a9d8f", "#f0a202", "#888888", "#2a9d8f"], start=1):
    t[(i, 2)].set_text_props(color=col, weight="bold")
ax3.set_title("Held or broke?", fontsize=10)

fig.suptitle("30 Dec 2026 - adversarial out-of-panel test of the FIV Env target map\n"
             "12 field Envs (11 St Kitts & Nevis, PV563609-619; divergent Italian FIV-405/2018, OP546002) - IN SILICO, not a measurement",
             fontsize=11)
fig.savefig(OUT_PNG, dpi=160, bbox_inches="tight")
print("\nwrote", OUT_PNG, OUT_JSON)


d = json.load(open(OUT_JSON)); d["fair_window_comparison"] = extra
json.dump(d, open(OUT_JSON, "w"), indent=2)
