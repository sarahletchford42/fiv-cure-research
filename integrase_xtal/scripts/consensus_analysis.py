
import json, itertools, statistics as st
base="/workspace/molmodel/integrase_xtal/results/consensus"
S=json.load(open(base+"/scores.json"))
RECS=["apo_xtal","templated_holo","released_s1","released_s2"]
LIGS=["bictegravir","cabotegravir","dolutegravir","raltegravir"]
SEEDS=[11,42,2718]
def mean(r,l,sf): return st.mean(S[f"{r}|{l}|{sf}|{s}"] for s in SEEDS)
def sd(r,l,sf): return st.pstdev([S[f"{r}|{l}|{sf}|{s}"] for s in SEEDS])
def kendall(a,b):
    n=len(a); c=d=0
    for i,j in itertools.combinations(range(n),2):
        s=(a[i]-a[j])*(b[i]-b[j])
        c+= s>0; d+= s<0
    return (c-d)/(c+d)
out=[]
for sf in ["vina","vinardo"]:
    out.append(f"\n=== {sf.upper()} top-pose score (mean of 3 seeds, kcal/mol; seed SD in parens) ===")
    out.append("drug           "+"".join(f"{r:>18}" for r in RECS))
    for l in LIGS:
        out.append(f"{l:<15}"+"".join(f"{mean(r,l,sf):>12.2f}({sd(r,l,sf):.2f})" for r in RECS))
    # rank order per receptor
    out.append("rank order:")
    for r in RECS:
        order=sorted(LIGS,key=lambda l: mean(r,l,sf))
        out.append(f"  {r:<16}"+" > ".join(x[:3].upper() for x in order))
    # variance decomposition
    vals={(r,l):mean(r,l,sf) for r in RECS for l in LIGS}
    gm=st.mean(vals.values())
    rec_eff={r: st.mean([vals[(r,l)] for l in LIGS])-gm for r in RECS}
    lig_eff={l: st.mean([vals[(r,l)] for r in RECS])-gm for l in LIGS}
    ss_rec=len(LIGS)*sum(v*v for v in rec_eff.values())
    ss_lig=len(RECS)*sum(v*v for v in lig_eff.values())
    ss_res=sum((vals[(r,l)]-gm-rec_eff[r]-lig_eff[l])**2 for r in RECS for l in LIGS)
    tot=ss_rec+ss_lig+ss_res
    out.append(f"variance of the 16 means: receptor {100*ss_rec/tot:.0f}%  drug {100*ss_lig/tot:.0f}%  interaction {100*ss_res/tot:.0f}%")
    out.append(f"  receptor spread {max(rec_eff.values())-min(rec_eff.values()):.2f} kcal/mol, drug spread {max(lig_eff.values())-min(lig_eff.values()):.2f}")
    out.append(f"  mean seed-to-seed SD {st.mean([sd(r,l,sf) for r in RECS for l in LIGS]):.3f}")
    out.append("pairwise Kendall tau of drug ranking between receptors:")
    for r1,r2 in itertools.combinations(RECS,2):
        t=kendall([mean(r1,l,sf) for l in LIGS],[mean(r2,l,sf) for l in LIGS])
        out.append(f"  {r1:<16} vs {r2:<16} tau = {t:+.2f}")
# cross-scoring-function agreement, same receptor
out.append("\n=== vina vs vinardo, same receptor (tau over 4 drugs) ===")
for r in RECS:
    t=kendall([mean(r,l,"vina") for l in LIGS],[mean(r,l,"vinardo") for l in LIGS])
    out.append(f"  {r:<16} tau = {t:+.2f}")
# consensus: mean rank across 8 receptor x scoring combos
out.append("\n=== consensus: mean rank across 4 receptors x 2 scoring functions (1=best) ===")
ranks={l:[] for l in LIGS}
for r in RECS:
    for sf in ["vina","vinardo"]:
        order=sorted(LIGS,key=lambda l: mean(r,l,sf))
        for i,l in enumerate(order): ranks[l].append(i+1)
for l in sorted(LIGS,key=lambda l: st.mean(ranks[l])):
    out.append(f"  {l:<15} mean rank {st.mean(ranks[l]):.2f}  (ranks {ranks[l]})")
txt="\n".join(out)
open(base+"/ANALYSIS.txt","w").write(txt)
print(txt)
