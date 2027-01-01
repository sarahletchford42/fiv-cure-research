#!/usr/bin/env python
"""2027-01-01 - Second independent cleavable cut site in the FIV LTR.

Dec 31 established that, across 23 distinct GenBank LTR guide-island haplotypes, only three of
six published excision guides keep BOTH protospacer (<=1 mm) and PAM: saKKH-239, saKKH-244
(SaCas9-KKH, overlapping) and SpCas9 gRNA-LTR2. 239 and 244 overlap, so the whole excision arm
still leans on one island. An EBT-101-style cassette needs TWO independent cuts for redundancy
against escape. Today: scan the conserved LTR region of all 23 haplotypes for SaCas9-KKH guides
that are conserved in protospacer AND PAM across 23/23 haplotypes and whose cut lies >=30 bp from
the 239/244 footprint, so the two cuts are genuinely independent.

Prediction / in-silico only. No cells, no cats, no off-target screen. Not veterinary advice.
"""
import collections, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FASTA = os.path.join(HERE, "data", "2026-12-31_fiv_ltr_panel.fasta")
OUT   = os.path.join(HERE, "renders", "20270101_ltr_second_cut_site.png")

COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]

def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name: recs.append((name, "".join(buf)))
            name, buf = line[1:], []
        else: buf.append(line.upper())
    if name: recs.append((name, "".join(buf)))
    return recs

def pam_kkh(pam):  # SaCas9-KKH NNNRRT
    return len(pam) >= 6 and pam[3] in "AG" and pam[4] in "AG" and pam[5] == "T"

def best(hay, needle):
    bm, bp = 10**9, -1
    for i in range(len(hay) - len(needle) + 1):
        m = 0
        for a, b in zip(hay[i:i+len(needle)], needle):
            if a != b:
                m += 1
                if m >= bm: break
        if m < bm: bm, bp = m, i
    return bm, bp

recs = read_fasta(FASTA)
ref = next(s for n, s in recs if n.startswith("NC_001482"))
LTRREF = ref[:360]
REFWIN = ref[110:290]   # the conserved guide-island window (same as Dec 31)

def windows(seq):
    hits = []
    for k in range(0, len(LTRREF) - 14, 7):
        seed = LTRREF[k:k+14]; i = seq.find(seed)
        while i >= 0 and len(hits) < 50:
            hits.append(max(0, i - k)); i = seq.find(seed, i + 1)
    return [seq[max(0, u-80): u+460] for u in sorted({(h // 100) * 100 for h in hits})]

# ---- build one conserved-region search window per record, keep distinct haplotypes ----
rows, haps, excluded = [], collections.OrderedDict(), []
for name, seq in recs:
    acc = name.split()[0]
    wins = windows(seq)
    if not wins: continue
    isl, bmm, islwin = "", 10**9, ""
    for w in wins:
        m, p = best(w, REFWIN[:60])
        cand = w[p:p+len(REFWIN)]
        if m < bmm and len(cand) == len(REFWIN):
            bmm, isl, islwin = m, cand, w
    if not isl:
        excluded.append(acc); continue
    rows.append((acc, islwin))
    haps.setdefault(isl, []).append((acc, islwin))

reps = [v[0] for v in haps.values()]          # (acc, window) one per distinct haplotype
N = len(reps)
print("records with full guide island: %d    distinct haplotypes: %d    excluded: %s"
      % (len(rows), N, ", ".join(excluded) or "none"))

# reference conserved window = the island window from NC_001482
refwin = next(w for a, w in reps if a.startswith("NC_001482"))

# footprint of the established lead pair (239/244) on the reference window
LEAD = {"saKKH-239": "GAGTTCTCCCTTGAGGCTCCC", "saKKH-244": "CTCCCTTGAGGCTCCCACAGA"}
lead_span = []
for gname, sp in LEAD.items():
    for probe, strand in ((sp, "+"), (rc(sp), "-")):
        m, p = best(refwin, probe)
        if m <= 1:
            lead_span.append((p, p+len(sp), gname, strand)); break
lead_lo = min(s for s, e, g, st in lead_span); lead_hi = max(e for s, e, g, st in lead_span)
print("239/244 footprint on reference window: %d-%d" % (lead_lo, lead_hi))
# SaCas9 blunt cut is 3 bp 5' of the PAM; approximate each spacer's cut as its PAM-proximal end.

# ---- enumerate every candidate SaCas9-KKH 21-mer with a valid PAM on the reference window ----
SPLEN = 21
cands = []
L = len(refwin)
for i in range(0, L - SPLEN - 6):
    # + strand: spacer refwin[i:i+21], PAM refwin[i+21:i+27]
    sp = refwin[i:i+SPLEN]; pam = refwin[i+SPLEN:i+SPLEN+6]
    if "N" not in sp and pam_kkh(pam):
        cut = i + SPLEN            # PAM-proximal (blunt cut ~3 nt into protospacer, use end as anchor)
        cands.append((sp, "+", i, i+SPLEN, cut, pam))
for i in range(6, L - SPLEN):
    # - strand: protospacer is rc(refwin[i:i+21]); PAM (on - strand) is rc(refwin[i-6:i]); footprint i..i+21 on + coords
    sp = rc(refwin[i:i+SPLEN]); pam = rc(refwin[i-6:i])
    if "N" not in sp and pam_kkh(pam):
        cut = i                    # PAM-proximal end on + coords
        cands.append((sp, "-", i, i+SPLEN, cut, pam))

# dedup identical spacers
seen = set(); uniq = []
for c in cands:
    if c[0] in seen: continue
    seen.add(c[0]); uniq.append(c)
print("candidate SaCas9-KKH spacers (valid PAM on reference): %d" % len(uniq))

def cleavable_across(sp):
    ok = 0
    for acc, w in reps:
        bb = (10**9, False)
        m, p = best(w, sp)
        if m < bb[0]:
            pam = w[p+len(sp):p+len(sp)+6]; bb = (m, pam_kkh(pam))
        m, p = best(w, rc(sp))
        if m < bb[0]:
            pam = rc(w[max(0,p-6):p]); bb = (m, pam_kkh(pam))
        if bb[0] <= 1 and bb[1]: ok += 1
    return ok

# ---- score every candidate; keep the fully conserved ones ----
scored = []
for sp, strand, s0, e0, cut, pam in uniq:
    ok = cleavable_across(sp)
    # distance of this cut from the nearest edge of the 239/244 footprint
    if cut < lead_lo: sep = lead_lo - cut
    elif cut > lead_hi: sep = cut - lead_hi
    else: sep = 0
    scored.append((sp, strand, s0, e0, cut, pam, ok, sep))

full = [c for c in scored if c[6] == N]
print("\nfully cleavable (protospacer <=1 mm AND PAM, %d/%d):" % (N, N))
for sp, strand, s0, e0, cut, pam, ok, sep in sorted(full, key=lambda c: -c[7]):
    tag = "INDEPENDENT (>=30 bp)" if sep >= 30 else ("overlaps/adjacent 239-244" if sep > 0 else "inside 239-244 footprint")
    gc = 100.0*sum(ch in "GC" for ch in sp)/len(sp)
    polyt = "TTTT" in sp
    print("  %-21s %s  win%3d-%-3d cut@%-3d  sep=%-3d  PAM=%s  GC=%4.1f%%  polyT=%s  %s"
          % (sp, strand, s0, e0, cut, sep, pam, gc, polyt, tag))

indep = [c for c in full if c[7] >= 30 and "TTTT" not in c[0]]
print("\nINDEPENDENT second-site candidates (23/23 cleavable, >=30 bp from 239/244, no polyT terminator): %d" % len(indep))
for sp, strand, s0, e0, cut, pam, ok, sep in sorted(indep, key=lambda c: -c[7]):
    gc = 100.0*sum(ch in "GC" for ch in sp)/len(sp)
    print("  %-21s %s  cut@%d  sep=%d bp  PAM=%s  GC=%.1f%%" % (sp, strand, cut, sep, pam, gc))

# ---- figure: conservation landscape along the window ----
fig, ax = plt.subplots(figsize=(10, 4.4))
xs = [c[4] for c in scored]; ys = [100.0*c[6]/N for c in scored]
cols = []
for c in scored:
    if c[6] == N and c[7] >= 30 and "TTTT" not in c[0]: cols.append("#27ae60")
    elif c[6] == N: cols.append("#c0392b")
    else: cols.append("#b0b0b0")
ax.scatter(xs, ys, c=cols, s=18, alpha=0.85, edgecolors="none")
ax.axvspan(lead_lo, lead_hi, color="#c0392b", alpha=0.12)
ax.text((lead_lo+lead_hi)/2, 104, "239/244 island", ha="center", fontsize=8, color="#c0392b")
ax.set_xlabel("cut position within the conserved LTR window (bp)")
ax.set_ylabel("% of 23 haplotypes cleavable\n(protospacer <=1 mm + PAM)")
ax.set_ylim(0, 112); ax.grid(axis="y", alpha=0.3)
ax.set_title("FIV LTR: every candidate SaCas9-KKH guide scored for a second independent cut site\n(green = 23/23 cleavable and >=30 bp from the 239/244 footprint)", fontsize=10)
fig.text(0.01, 0.01, "In-silico prediction, not a measurement. No off-target screen, no cells, no cats. Not veterinary advice.", fontsize=6.5, color="#555")
fig.tight_layout(); fig.savefig(OUT, dpi=160)
print("\nwrote", OUT)
