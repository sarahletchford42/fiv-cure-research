#!/usr/bin/env python3
"""
2026-12-11 Daily FIV step: single-cut / dual-guide CRISPR-Cas9 excision guides in the FIV LTR.

In-silico design only. Scans the 5' LTR of FIV Petaluma (M25381) for SpCas9 (NGG PAM)
20-nt protospacers that (a) occur exactly twice in the Petaluma genome -- i.e. once in each
of the identical 5' and 3' LTRs, so a single cut drops the whole integrated provirus out --
and (b) are conserved across 7 domestic-cat FIV isolates spanning subtypes A/B/C.
This mirrors Excision BioTherapeutics' EBT-101 strategy for HIV-1 (two gRNAs, three cut sites
in LTR+gag, AAV-delivered SaCas9; NCT05144386).

NOT validated: no genome-wide Felis catus off-target screen, no cell/animal work. A prediction,
not a measurement. Never a treatment recommendation; dosing/therapy decisions are a vet's.
"""
import re, sys, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
FASTA = os.path.join(REPO, "data", "fiv_ltr_isolates.fasta")

def read_fasta(p):
    recs = []
    with open(p) as f:
        h=None; s=[]
        for line in f:
            line=line.rstrip()
            if line.startswith(">"):
                if h is not None: recs.append((h, "".join(s)))
                h=line[1:]; s=[]
            else: s.append(line.upper())
        if h is not None: recs.append((h, "".join(s)))
    return recs

COMP = str.maketrans("ACGTN","TGCAN")
def rc(x): return x.translate(COMP)[::-1]

recs = read_fasta(FASTA)
by_id = {h.split()[0]: s for h,s in recs}
ref_id = "M25381.1"
ref = by_id[ref_id]
LTR_LEN = 355                      # Petaluma 5' LTR ~355 bp (recurs at genome 3' end)
LTR = ref[:LTR_LEN]
isolates = [(h.split()[0], " ".join(h.split()[1:]), s) for h,s in recs]
regions = [(i, name, s[:430]) for i,name,s in isolates]   # homologous 5' window per isolate

def min_ham(proto, region):
    best = len(proto)
    for i in range(0, len(region)-len(proto)+1):
        h=0
        for k in range(len(proto)):
            if region[i+k]!=proto[k]:
                h+=1
                if h>=best: break
        if h<best: best=h
    return best

def occ(hay, needle):
    n=i=0
    while True:
        j=hay.find(needle,i)
        if j<0: break
        n+=1; i=j+1
    return n

cands=[]  # dict per candidate
cons_profile=[None]*LTR_LEN   # best (min) achievable conservation at each start pos (for chart)
for p in range(0, LTR_LEN-23+1):
    for strand in ("+","-"):
        if strand=="+":
            proto=LTR[p:p+20]; pam=LTR[p+20:p+23]
            if not (pam[1:]=="GG"): continue
        else:
            pam=LTR[p:p+3]
            if pam[:2]!="CC": continue
            frag=LTR[p+3:p+23]
            if len(frag)!=20: continue
            proto=rc(frag)
        if "N" in proto or "TTTT" in proto: continue
        mm=[]
        for iid,name,reg in regions:
            if iid==ref_id: mm.append(0)
            elif strand=="+": mm.append(min_ham(proto,reg))
            else: mm.append(min(min_ham(proto,reg), min_ham(proto,rc(reg))))
        maxmm=max(mm)
        gc=sum(c in "GC" for c in proto)/20.0
        g_occ=occ(ref,proto)+occ(ref,rc(proto))
        c={"pos":p,"strand":strand,"proto":proto,"pam":pam,"gc":gc,"maxmm":maxmm,"mm":mm,"occ":g_occ}
        cands.append(c)
        if cons_profile[p] is None or maxmm<cons_profile[p]: cons_profile[p]=maxmm

# selection: both-LTR (occ==2), GC 0.3-0.8, then by conservation then GC centrality
dual=[c for c in cands if c["occ"]==2 and 0.3<=c["gc"]<=0.8]
dual.sort(key=lambda c:(c["maxmm"], abs(0.55-c["gc"]), c["pos"]))

# pick two NON-overlapping top guides for a multiplex construct
chosen=[]
for c in dual:
    if all(abs(c["pos"]-x["pos"])>=23 for x in chosen):
        chosen.append(c)
    if len(chosen)==2: break
chosen.sort(key=lambda c:c["pos"])

iso_names=[name.split()[0] for _,name,_ in regions]
print("FIV isolates scanned:", ", ".join(f"{iid}" for iid,_,_ in regions))
print(f"\nTop dual-LTR conserved candidate guides (occur exactly twice in genome = both LTR copies):")
hdr=f"{'pos':>4} {'str':>3} {'protospacer(5-3)':<22} {'PAM':<4} {'GC':>5} {'maxMM':>5}  per-isolate_MM"
print(hdr)
for c in dual[:10]:
    print(f"{c['pos']:>4} {c['strand']:>3} {c['proto']:<22} {c['pam']:<4} {c['gc']*100:>4.0f}% {c['maxmm']:>5}  {c['mm']}")

print("\nSelected multiplex pair (two non-overlapping cuts per LTR, EBT-101-style):")
for i,c in enumerate(chosen,1):
    print(f"  gRNA-LTR{i}: pos {c['pos']} ({c['strand']}) 5'-{c['proto']}-3' PAM {c['pam']} | GC {c['gc']*100:.0f}% | max mismatch across 7 isolates = {c['maxmm']}")

# ---------- figure ----------
fig=plt.figure(figsize=(11,7.2))
gs=fig.add_gridspec(2,1,height_ratios=[2.0,1.0],hspace=0.42)

ax=fig.add_subplot(gs[0])
xs=list(range(LTR_LEN))
ys=[(cons_profile[i] if cons_profile[i] is not None else 6) for i in range(LTR_LEN)]
ax.plot(xs,ys,color="#4477aa",lw=1.1)
ax.fill_between(xs,ys,6,color="#4477aa",alpha=0.08)
ax.set_ylim(6,-0.4); ax.set_xlim(0,LTR_LEN)
ax.set_ylabel("best guide mismatch\nvs 7 isolates (lower = more conserved)")
ax.set_xlabel("position in FIV 5' LTR (Petaluma M25381, bp)")
ax.set_title("FIV LTR conserved SpCas9 excision-guide landscape (in-silico design, prediction only)")
for c in chosen:
    ax.axvspan(c["pos"],c["pos"]+23,color="#cc6677",alpha=0.25)
    ax.annotate(f"gRNA pos{c['pos']}\nmaxMM {c['maxmm']}",(c["pos"]+11,0.2),ha="center",va="top",fontsize=8,color="#aa3355")
ax.grid(True,alpha=0.2)

# schematic of single-guide dual-LTR excision
ax2=fig.add_subplot(gs[1]); ax2.axis("off")
ax2.set_xlim(0,10); ax2.set_ylim(0,2)
def ltrbox(x,label):
    ax2.add_patch(Rectangle((x,0.7),1.1,0.6,facecolor="#ddaa33",edgecolor="k"))
    ax2.text(x+0.55,1.0,"LTR",ha="center",va="center",fontsize=8)
    ax2.text(x+0.55,1.5,label,ha="center",fontsize=7,color="#555")
ltrbox(0.4,"5' LTR"); ltrbox(8.5,"3' LTR")
ax2.add_patch(Rectangle((1.5,0.78),7.0,0.44,facecolor="#aaccee",edgecolor="k"))
ax2.text(5.0,1.0,"integrated FIV provirus  (gag-pol-env + accessory)",ha="center",va="center",fontsize=8)
for x in (0.95,9.05):
    ax2.annotate("",xy=(x,0.55),xytext=(x,0.0),arrowprops=dict(arrowstyle="-|>",color="#cc3333",lw=1.6))
    ax2.text(x,-0.05,"Cas9 cut",ha="center",va="top",fontsize=7,color="#cc3333")
ax2.annotate("",xy=(6.6,1.75),xytext=(2.4,1.75),arrowprops=dict(arrowstyle="<->",color="#333"))
ax2.text(4.5,1.9,"one conserved LTR guide cuts BOTH copies - provirus excised",ha="center",fontsize=8)
fig.text(0.5,0.015,"Simulation / design only. No genome-wide off-target screen, no cells, no animals. Not a treatment recommendation - consult a veterinarian.",ha="center",fontsize=7,color="#777")
out=os.path.join(REPO,"renders","20261211_FIV_LTR_crispr_guides.png")
fig.savefig(out,dpi=140,bbox_inches="tight")
print("\nwrote", out)
