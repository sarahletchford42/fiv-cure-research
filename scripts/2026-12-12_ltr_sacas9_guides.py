#!/usr/bin/env python3
"""
2026-12-12 Daily FIV step: re-scan the FIV LTR for SaCas9 (NNGRRT PAM) excision guides.

Follow-up to 2026-12-11, which found SpCas9 (NGG) dual-LTR guides. EBT-101, the HIV-1
excision therapy, uses the smaller SaCas9 because it fits in a single AAV with its gRNAs.
SaCas9 needs a 21-nt protospacer followed by an NNGRRT PAM (R = A/G), a much stricter
requirement, so the question is whether the fully conserved pos-246 SpCas9 site survives.

In-silico design only. No Felis catus genome-wide off-target screen, no cells, no animals.
A prediction, not a measurement, and never a treatment recommendation: therapy decisions
for a real cat are a veterinarian's call.
"""
import os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
FASTA = os.path.join(REPO, "data", "fiv_ltr_isolates.fasta")
OUT = os.path.join(REPO, "renders", "20261212_FIV_LTR_sacas9_guides.png")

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
ref_id="M25381.1"; ref=by_id[ref_id]
LTR_LEN=355; LTR=ref[:LTR_LEN]
regions=[(h.split()[0], " ".join(h.split()[1:]), s[:430]) for h,s in recs]
SPACER=21

def min_ham(proto, region):
    best=len(proto)
    for i in range(0,len(region)-len(proto)+1):
        h=0
        for k in range(len(proto)):
            if region[i+k]!=proto[k]:
                h+=1
                if h>=best: break
        if h<best: best=h
    return best

def occ(hay,n):
    c=i=0
    while True:
        j=hay.find(n,i)
        if j<0: break
        c+=1; i=j+1
    return c

def is_sa_pam(p):  # NNGRRT
    return len(p)==6 and p[2]=="G" and p[3] in "AG" and p[4] in "AG" and p[5]=="T"

cands=[]
for p in range(0, LTR_LEN-(SPACER+6)+1):
    for strand in ("+","-"):
        if strand=="+":
            proto=LTR[p:p+SPACER]; pam=LTR[p+SPACER:p+SPACER+6]
        else:
            pam=rc(LTR[p:p+6]); proto=rc(LTR[p+6:p+6+SPACER])
        if len(pam)!=6 or len(proto)!=SPACER: continue
        if not is_sa_pam(pam): continue
        if "N" in proto or "TTTT" in proto: continue
        gc=sum(c in "GC" for c in proto)/float(SPACER)
        mm=[]
        for iid,name,reg in regions:
            mm.append(0 if iid==ref_id else min(min_ham(proto,reg), min_ham(proto,rc(reg))))
        g_occ=occ(ref,proto)+occ(ref,rc(proto))
        cands.append(dict(pos=p,strand=strand,proto=proto,pam=pam,gc=gc,mm=mm,maxmm=max(mm),occ=g_occ))

print("Isolates scanned:", ", ".join(i for i,_,_ in regions))
print("SaCas9 NNGRRT protospacers found in the 355 bp 5' LTR: %d (both strands)" % len(cands))
dual=[c for c in cands if c["occ"]==2 and 0.3<=c["gc"]<=0.8]
print("  of which dual-LTR only (occur exactly twice in genome) and GC 30-80%%: %d" % len(dual))
dual.sort(key=lambda c:(c["maxmm"], abs(0.55-c["gc"]), c["pos"]))
print()
print("%4s %3s %-24s %-7s %5s %5s  per-isolate_MM" % ("pos","str","protospacer(5-3)","PAM","GC","maxMM"))
for c in dual[:12]:
    print("%4d %3s %-24s %-7s %4.0f%% %5d  %s" % (c["pos"],c["strand"],c["proto"],c["pam"],c["gc"]*100,c["maxmm"],c["mm"]))

# Did the Dec 11 fully-conserved SpCas9 site at pos 246 survive the stricter PAM?
SP246 = "TGTATCTGTGGGAGCCTCAA"   # Dec 11 gRNA-LTR2 (- strand, pos 246)
SP123 = "AACCGCAAAACCACATCCTA"   # Dec 11 gRNA-LTR1 (+ strand, pos 123)
def near(c, pos, win=25): return abs(c["pos"]-pos)<=win
print()
for label,pos,sp in (("gRNA-LTR2 (pos 246)",246,SP246),("gRNA-LTR1 (pos 123)",123,SP123)):
    hits=[c for c in dual if near(c,pos)]
    print("SaCas9 guides within +/-25 bp of Dec-11 %s: %d" % (label,len(hits)))
    for c in hits:
        print("   pos %d (%s) %s PAM %s maxMM %d" % (c["pos"],c["strand"],c["proto"],c["pam"],c["maxmm"]))

chosen=[]
for c in dual:
    if all(abs(c["pos"]-x["pos"])>=SPACER+6 for x in chosen):
        chosen.append(c)
    if len(chosen)==2: break
chosen.sort(key=lambda c:c["pos"])
print()
print("Selected SaCas9 multiplex pair (AAV-packagable, EBT-101-style):")
for i,c in enumerate(chosen,1):
    print("  saLTR%d: pos %d (%s) 5'-%s-3' PAM %s | GC %.0f%% | max mismatch across %d isolates = %d" %
          (i,c["pos"],c["strand"],c["proto"],c["pam"],c["gc"]*100,len(regions),c["maxmm"]))

# ---------------- SaCas9-KKH variant (relaxed NNNRRT PAM) ----------------
def is_kkh_pam(p):  # NNNRRT
    return len(p)==6 and p[3] in "AG" and p[4] in "AG" and p[5]=="T"

kkh=[]
for p in range(0, LTR_LEN-(SPACER+6)+1):
    for strand in ("+","-"):
        if strand=="+":
            proto=LTR[p:p+SPACER]; pam=LTR[p+SPACER:p+SPACER+6]
        else:
            pam=rc(LTR[p:p+6]); proto=rc(LTR[p+6:p+6+SPACER])
        if len(pam)!=6 or len(proto)!=SPACER: continue
        if not is_kkh_pam(pam) or is_sa_pam(pam): continue
        if "N" in proto or "TTTT" in proto: continue
        gc=sum(c in "GC" for c in proto)/float(SPACER)
        mm=[0 if iid==ref_id else min(min_ham(proto,reg),min_ham(proto,rc(reg))) for iid,name,reg in regions]
        g_occ=occ(ref,proto)+occ(ref,rc(proto))
        if g_occ==2 and 0.3<=gc<=0.8:
            kkh.append(dict(pos=p,strand=strand,proto=proto,pam=pam,gc=gc,mm=mm,maxmm=max(mm),occ=g_occ))
kkh.sort(key=lambda c:(c["maxmm"], abs(0.55-c["gc"]), c["pos"]))
print()
print("SaCas9-KKH (NNNRRT, extra PAM sites beyond NNGRRT) dual-LTR candidates: %d" % len(kkh))
for c in kkh[:8]:
    print("%4d %3s %-24s %-7s %4.0f%% maxMM %d  %s" % (c["pos"],c["strand"],c["proto"],c["pam"],c["gc"]*100,c["maxmm"],c["mm"]))
best_all = sorted(dual+kkh, key=lambda c:(c["maxmm"], abs(0.55-c["gc"])))
print()
print("Best dual-LTR SaCas9-family guide overall: pos %d (%s) %s PAM %s maxMM %d" %
      (best_all[0]["pos"],best_all[0]["strand"],best_all[0]["proto"],best_all[0]["pam"],best_all[0]["maxmm"]))
print("SpCas9 benchmark (Dec 11): pos 246 maxMM 0.  SaCas9 NNGRRT best maxMM %d." % dual[0]["maxmm"])

# ---------------- figure ----------------
fig=plt.figure(figsize=(11,7.0))
gs=fig.add_gridspec(2,1,height_ratios=[2.0,1.0],hspace=0.45)
ax=fig.add_subplot(gs[0])
for c in kkh:
    ax.vlines(c["pos"], 0, 6-c["maxmm"], color="#2e7d32" if c["maxmm"]==0 else "#88bb88", lw=2.4, alpha=0.55, linestyles="dotted")
for c in cands:
    col="#cccccc" if c["occ"]!=2 else "#4477aa"
    ax.vlines(c["pos"], 0, 6-c["maxmm"], color=col, lw=2.4, alpha=0.9)
ax.axvline(246, color="#cc5500", ls="--", lw=1.2)
ax.axvline(123, color="#cc5500", ls=":", lw=1.2)
ax.text(246, 6.35, "Dec-11 SpCas9 gRNA-LTR2\n(pos 246, 0 mismatches)", color="#cc5500", fontsize=8, ha="center")
ax.text(123, 6.35, "Dec-11 gRNA-LTR1\n(pos 123)", color="#cc5500", fontsize=8, ha="center")
for c in chosen:
    ax.annotate("saLTR pos %d\nPAM %s, maxMM %d" % (c["pos"],c["pam"],c["maxmm"]),
                xy=(c["pos"], 6-c["maxmm"]), xytext=(c["pos"], 7.6), fontsize=8, ha="center",
                arrowprops=dict(arrowstyle="->", color="#2e7d32"))
ax.set_xlim(-18,LTR_LEN+10); ax.set_ylim(0,9.6)
ax.set_xlabel("position in FIV Petaluma (M25381) 5' LTR, bp")
ax.set_ylabel("conservation score\n(6 - max mismatch across 7 isolates)")
ax.set_title("SaCas9 PAM space in the FIV LTR: wild-type NNGRRT vs KKH NNNRRT — in-silico design, not a measurement", fontsize=11)
ax.plot([],[],color="#2e7d32",lw=3,ls=":",label="SaCas9-KKH (NNNRRT) dual-LTR site, identical in all 7 isolates")
ax.plot([],[],color="#4477aa",lw=3,label="wild-type SaCas9 (NNGRRT) dual-LTR site (all have 2+ mismatches)")
ax.plot([],[],color="#cccccc",lw=3,label="NNGRRT site rejected (not exactly 2 in-genome copies / GC filter)")
ax.legend(fontsize=8, loc="lower left")

ax2=fig.add_subplot(gs[1]); ax2.axis("off")
ax2.set_xlim(0,10); ax2.set_ylim(0,3)
ax2.add_patch(plt.Rectangle((0.5,1.1),1.4,0.8,fc="#f0c419",ec="k"))
ax2.add_patch(plt.Rectangle((1.9,1.1),5.2,0.8,fc="#dddddd",ec="k"))
ax2.add_patch(plt.Rectangle((7.1,1.1),1.4,0.8,fc="#f0c419",ec="k"))
ax2.text(1.2,1.5,"5' LTR",ha="center",va="center",fontsize=9)
ax2.text(4.5,1.5,"gag  pol  env  (integrated FIV provirus)",ha="center",va="center",fontsize=9)
ax2.text(7.8,1.5,"3' LTR",ha="center",va="center",fontsize=9)
for x in (1.2,7.8):
    ax2.annotate("", xy=(x,1.05), xytext=(x,0.45), arrowprops=dict(arrowstyle="->", color="#2e7d32", lw=2))
ax2.text(4.5,0.35,"one SaCas9 guide = a cut in BOTH identical LTRs -> whole provirus drops out\n(AAV-packagable enzyme; the EBT-101 architecture)",
         ha="center",fontsize=8.5,color="#2e7d32")
ax2.text(4.5,2.6,"Design only. No Felis catus off-target screen, no cell or animal data.",ha="center",fontsize=8.5,color="#777777")
fig.savefig(OUT, dpi=150, bbox_inches="tight")
print("\nwrote", OUT)

