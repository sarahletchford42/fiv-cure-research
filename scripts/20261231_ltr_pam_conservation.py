#!/usr/bin/env python
"""2026-12-31 - PAM conservation audit of the FIV LTR 'invariant guide island'.

Dec 11-13 found a conserved dual-LTR CRISPR excision island in the FIV LTR and scored
guides by PROTOSPACER identity only. A Cas9 cut also needs the PAM, which sits outside
the protospacer. This script re-tests the six published guides on a wider LTR panel
(GenBank, fetched 2026-12-31) and scores protospacer AND PAM.

Prediction / in-silico only. No cells, no cats, no off-target screen. Not veterinary advice.
"""
import collections, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FASTA = os.path.join(HERE, "data", "2026-12-31_fiv_ltr_panel.fasta")
OUT   = os.path.join(HERE, "renders", "20261231_ltr_pam_conservation.png")

GUIDES = [  # name, spacer, enzyme, PAM rule
    ("gRNA-LTR1", "AACCGCAAAACCACATCCTA",  "SpCas9",     "NGG"),
    ("gRNA-LTR2", "TGTATCTGTGGGAGCCTCAA",  "SpCas9",     "NGG"),
    ("saKKH-233", "GGGAGCCTCAAGGGAGAACTC", "SaCas9-KKH", "NNNRRT"),
    ("saKKH-239", "GAGTTCTCCCTTGAGGCTCCC", "SaCas9-KKH", "NNNRRT"),
    ("saKKH-244", "CTCCCTTGAGGCTCCCACAGA", "SaCas9-KKH", "NNNRRT"),
    ("saKKH-248", "CTTGAGGCTCCCACAGATACA", "SaCas9-KKH", "NNNRRT"),
]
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

def pam_ok(pam, rule):
    if rule == "NGG":    return len(pam) >= 3 and pam[1] == "G" and pam[2] == "G"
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
LTRREF = ref[:360]           # Petaluma 5' LTR
REFWIN = ref[110:290]        # the guide island window

def windows(seq):
    hits = []
    for k in range(0, len(LTRREF) - 14, 7):
        seed, i = LTRREF[k:k+14], seq.find(LTRREF[k:k+14])
        while i >= 0 and len(hits) < 50:
            hits.append(max(0, i - k)); i = seq.find(seed, i + 1)
    return [seq[max(0, u-80): u+460] for u in sorted({(h // 100) * 100 for h in hits})]

rows, haps, excluded = [], collections.defaultdict(list), []
for name, seq in recs:
    acc = name.split()[0]
    wins = windows(seq)
    if not wins:
        continue
    # require the full guide island to be present, else the "best match" is spurious
    isl = ""
    bmm = 10**9
    for w in wins:
        m, p = best(w, REFWIN[:60])
        if m < bmm and len(w[p:p+len(REFWIN)]) == len(REFWIN):
            bmm, isl = m, w[p:p+len(REFWIN)]
    if not isl:
        excluded.append(acc); continue
    res = {}
    for gname, spacer, enz, rule in GUIDES:
        bb = (10**9, "", False)
        for w in wins:
            m, p = best(w, spacer)
            if m < bb[0]:
                pam = w[p+len(spacer): p+len(spacer)+6]
                bb = (m, pam, pam_ok(pam, rule))
            m, p = best(w, rc(spacer))
            if m < bb[0]:
                pam = rc(w[max(0, p-6):p])
                bb = (m, pam, pam_ok(pam, rule))
        res[gname] = bb
    rows.append((acc, res))
    haps[isl].append(acc)

reps = {accs[0] for accs in haps.values()}
print("panel records with the full guide island: %d   distinct island haplotypes: %d" % (len(rows), len(haps)))
print("excluded (LTR truncated in the record): %s" % ", ".join(excluded))
print()
print("%-11s %-11s %-22s %-22s %s" % ("guide", "enzyme", "protospacer <=1 mm", "PAM intact", "cleavable (<=1 mm + PAM)"))
summary = []
for gname, spacer, enz, rule in GUIDES:
    sub = [res for acc, res in rows if acc in reps]
    n = len(sub)
    proto = sum(1 for r in sub if r[gname][0] <= 1)
    pam   = sum(1 for r in sub if r[gname][2])
    cleav = sum(1 for r in sub if r[gname][0] <= 1 and r[gname][2])
    summary.append((gname, enz, proto / n, cleav / n))
    print("%-11s %-11s %-22s %-22s %s" % (gname, enz, "%d/%d" % (proto, n), "%d/%d" % (pam, n), "%d/%d" % (cleav, n)))
print()
for gname, spacer, enz, rule in GUIDES:
    tally = collections.Counter(res[gname][1] for acc, res in rows)
    print("%-11s PAM alleles (all %d records): %s" % (gname, len(rows), "  ".join("%s x%d" % (p, c) for p, c in tally.most_common())))

fig, ax = plt.subplots(figsize=(9.2, 4.6))
x = range(len(summary))
ax.bar([i - 0.19 for i in x], [100 * s[2] for s in summary], 0.38, label="protospacer conserved (<=1 mismatch)", color="#8fbcd4")
ax.bar([i + 0.19 for i in x], [100 * s[3] for s in summary], 0.38, label="actually cleavable (protospacer + PAM)", color="#c0392b")
ax.set_xticks(list(x)); ax.set_xticklabels(["%s\n%s" % (s[0], s[1]) for s in summary], fontsize=8)
ax.set_ylabel("% of distinct FIV LTR haplotypes"); ax.set_ylim(0, 105)
ax.set_title("FIV LTR excision guides: the protospacer is conserved, the PAM is not\n(%d distinct LTR guide-island haplotypes, GenBank, fetched 31 Dec 2026)" % len(haps), fontsize=10)
for i, s in enumerate(summary):
    ax.text(i + 0.19, 100 * s[3] + 2, "%.0f%%" % (100 * s[3]), ha="center", fontsize=8)
ax.legend(fontsize=8, loc="center right"); ax.grid(axis="y", alpha=0.3)
fig.text(0.01, 0.01, "In-silico prediction, not a measurement. No off-target screen, no cells, no cats. Not veterinary advice.", fontsize=6.5, color="#555")
fig.tight_layout(); fig.savefig(OUT, dpi=160)
print("\nwrote", OUT)
