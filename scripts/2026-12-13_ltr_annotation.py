#!/usr/bin/env python3
"""
2026-12-13 Daily FIV step: what IS the conserved island the CRISPR guides hit?

Dec 11 found a fully conserved SpCas9 dual-LTR guide at FIV LTR bp ~246; Dec 12 showed
wild-type SaCas9 (NNGRRT) cannot reach it but SaCas9-KKH (NNNRRT) can. Open question from
Dec 12: *why* is that ~20 bp invariant? This maps the regulatory anatomy of the 355 bp
Petaluma 5' LTR (M25381.1) onto the guide coordinates and the per-window conservation
profile across the same seven isolates.

In-silico annotation only: motif matches + a published TSS anchor, no cells, no animals,
no Felis catus genome-wide off-target screen. A prediction, not a measurement, and never
a treatment recommendation - therapy for a real cat is a veterinarian's call.
"""
import os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
FASTA = os.path.join(REPO, "data", "fiv_ltr_isolates.fasta")
OUT = os.path.join(REPO, "renders", "20261213_FIV_LTR_annotation_vs_guides.png")

def read_fasta(p):
    recs=[]; h=None; s=[]
    for line in open(p):
        line=line.rstrip()
        if line.startswith(">"):
            if h is not None: recs.append((h,"".join(s)))
            h=line[1:]; s=[]
        else: s.append(line.upper())
    if h is not None: recs.append((h,"".join(s)))
    return recs

COMP=str.maketrans("ACGTN","TGCAN")
def rc(x): return x.translate(COMP)[::-1]

recs=read_fasta(FASTA)
by_id={h.split()[0]:s for h,s in recs}
ref=by_id["M25381.1"]; LTR=ref[:355]
regions=[(h.split()[0]," ".join(h.split()[1:]), s[:430]) for h,s in recs]

# --- anchor the transcription start site (R region, genomic nt 1) ---
# Greatorex et al., RNA 2008 (PMC2590967) number FIV Petaluma genomic RNA nt 1 at the start
# of GAGTCTCTTTGTTGAGGAC (their T7 primer "1").
TSS = LTR.find("GAGTCTCTTTGTTGAGGAC") + 1      # 1-based LTR coordinate of genomic nt 1
assert TSS > 0

def find_all(pat):
    return [m.start()+1 for m in re.finditer("(?=%s)" % pat, LTR)]

elements = []
for pat, name, note in [
    ("TGACTCA", "AP-1",       "Miyazawa 1993: dispensable in feline T cells"),
    ("TGACGT",  "ATF/CRE",    "Sparger lab 2001: deletion cripples replication"),
    ("CAGCTG",  "AP-4 E-box", "inside the 72 bp enhancer block"),
    ("TATATAA", "TATA box",   "core promoter, ~25 bp upstream of +1"),
    ("AATAAA",  "polyA signal","3'-end processing signal in R"),
]:
    for p in find_all(pat):
        elements.append((name, p, p+len(pat)-1, note))

# --- conservation: 21-nt window, worst mismatch across the 7 isolates ---
def min_ham(q, region):
    best=len(q)
    for i in range(0, len(region)-len(q)+1):
        h=0
        for k in range(len(q)):
            if region[i+k]!=q[k]:
                h+=1
                if h>=best: break
        if h<best: best=h
    return best

W=21
xs=[]; ys=[]
for p in range(0, len(LTR)-W+1):
    q=LTR[p:p+W]
    worst=0
    for iid,_,reg in regions:
        if iid=="M25381.1": continue
        worst=max(worst, min(min_ham(q,reg), min_ham(q,rc(reg))))
    xs.append(p+1); ys.append(worst)

guides = [
    ("gRNA-LTR2 (SpCas9, Dec 11)", 247, 266, "-"),   # 20 nt protospacer, 1-based
    ("saKKH-248 (SaCas9-KKH, Dec 12)", 249, 269, "+"),# 21 nt protospacer, 1-based
]
# SaCas9 blunt cut 3 bp 5' of the PAM; SpCas9 blunt cut 3 bp 5' of its NGG
cuts = [("SpCas9 cut", 250), ("KKH cut", 266)]

print("Petaluma 5' LTR: %d bp (GenBank M25381.1, repeat_region 1..355)" % len(LTR))
print("Transcription start (+1 of genomic RNA) at LTR bp %d -> U3 = 1..%d, R starts %d" % (TSS, TSS-1, TSS))
for name,a,b,note in sorted(elements, key=lambda e:e[1]):
    print("  %-12s %3d-%-3d  %-28s %s" % (name, a, b, LTR[a-1:b], note))
print()
for name,a,b,strand in guides:
    win=[y for x,y in zip(xs,ys) if a <= x <= b-W+1] or [0]
    print("%-32s LTR %d-%d (%s)  region=%s  worst-window mismatch=%d" % (
        name, a, b, strand, "R" if a>=TSS else "U3", max(win)))
pa=[e for e in elements if e[0]=="polyA signal"][0]
print("polyA signal AATAAA at %d-%d; saKKH-248 PAM (ATAAAT) = LTR %d-%d -> overlap %d bp" % (
    pa[1], pa[2], 270, 275, len(set(range(pa[1],pa[2]+1)) & set(range(270,276)))))
# conservation by region
def worst_in(a,b):
    v=[y for x,y in zip(xs,ys) if a<=x<=b]
    return max(v) if v else None
print("worst 21-nt window mismatch  U3 (1..%d): %d | R-proximal (%d..290): %d" % (
    TSS-1, worst_in(1,TSS-1-W), TSS, worst_in(TSS,290-W)))

# ---------------- figure ----------------
fig, (axm, axc) = plt.subplots(2,1, figsize=(13,7.2), height_ratios=[1.15,1], sharex=True)

axm.add_patch(plt.Rectangle((1,0.45), TSS-1, 0.22, color="#9fb6cf"))
axm.text((TSS-1)/2, 0.56, "U3  (enhancer / promoter)", ha="center", va="center", fontsize=10)
axm.add_patch(plt.Rectangle((TSS,0.45), 290-TSS, 0.22, color="#efc26b"))
axm.text((TSS+290)/2, 0.56, "R (approx.)", ha="center", va="center", fontsize=9)
axm.add_patch(plt.Rectangle((290,0.45), 355-290, 0.22, color="#b8d8b8"))
axm.text((290+355)/2, 0.56, "U5", ha="center", va="center", fontsize=9)
axm.annotate("+1 TSS\n(bp %d)" % TSS, xy=(TSS,0.67), xytext=(TSS-18,0.93),
             arrowprops=dict(arrowstyle="->", lw=1.2), fontsize=9, ha="center")
for name,a,b,note in elements:
    axm.add_patch(plt.Rectangle((a,0.45),max(b-a,2),0.22, color="#c0392b", alpha=0.85))
    axm.text((a+b)/2, 0.38, name, rotation=40, ha="right", va="top", fontsize=8.5, color="#7b241c")
for i,(name,a,b,strand) in enumerate(guides):
    y=0.78+0.11*i
    axm.plot([a,b],[y,y], lw=6, color="#1f6f8b", solid_capstyle="butt")
    axm.text(b+4, y, name, va="center", fontsize=9, color="#1f6f8b")
for name,c in cuts:
    axm.plot([c,c],[0.40,0.70], lw=1.3, ls="--", color="#1f6f8b")
axm.set_ylim(0,1.05); axm.set_yticks([])
axm.set_title("FIV Petaluma 5' LTR (M25381.1, 355 bp): regulatory anatomy vs. the conserved CRISPR target", fontsize=12)

axc.step(xs, ys, where="mid", color="#2c3e50", lw=1.2)
axc.fill_between(xs, ys, step="mid", color="#2c3e50", alpha=0.15)
for name,a,b,strand in guides:
    axc.axvspan(a,b, color="#1f6f8b", alpha=0.18)
axc.axvspan(227,270, color="#27ae60", alpha=0.10)
axc.text(248, max(ys)*0.92, "invariant island", ha="center", fontsize=9, color="#1e8449")
axc.set_xlabel("position in 5' LTR (bp, 1-based)")
axc.set_ylabel("worst mismatch across\n7 isolates (21-nt window)")
axc.set_xlim(1,375); axc.grid(alpha=0.25)
fig.text(0.01,0.01,"In-silico annotation (motif search + published TSS anchor). Prediction, not measurement. Not veterinary advice.", fontsize=7.5, color="#555")
fig.tight_layout()
fig.savefig(OUT, dpi=160)
print("\nwrote", OUT)
