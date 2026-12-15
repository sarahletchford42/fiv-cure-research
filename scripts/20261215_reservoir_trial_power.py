#!/usr/bin/env python3
"""
2026-12-15  Powering a feline reservoir-decay trial (ILLUSTRATIVE / TEACHING MODEL).

Yesterday's audit (2026-12-14) showed every chronic-phase cat antiretroviral study
is too SHORT to see the reservoir decay the Dec-10 model predicts: an 18-week window
on a ~5-yr time constant can show at most a few-percent drop even under perfect drugs,
so Kim et al. 2023's null (PMID 37112803) is an underpowered window, not a failed drug.

Today's concrete task (yesterday's stated "Tomorrow"): design the trial that COULD
measure epsilon in cats. Monte-Carlo power analysis over trial duration, cohort size,
sampling cadence and ddPCR precision to find what it takes to detect a real proviral
decay SLOPE at 80% power.

Model (teaching illustration, HIV-borrowed kinetics; feline d_L has never been measured):
  True proviral load decays log-linearly after therapy reaches full suppression:
      L(t) = L0 * exp(-d_L * t),     d_L = ln2 / t_half
  Each ddPCR measurement is lognormal around the truth with coefficient of variation CV
  (biological cat-to-cat + assay + sampling). We regress log10(copies) on time per trial,
  pool the per-cat slopes, and ask whether the mean slope is significantly < 0
  (one-sided t-test, alpha=0.05). POWER = fraction of simulated trials that reject.

Anchors (opened sources):
  L0 setpoint ~1.3e3 copies/1e6 cells      (Dec-10 note, geomean of Kim ddPCR peaks /10)
  t_half 44 mo (1/d_L ~ 5.3 yr)            HIV latent-reservoir half-life, Crooks 2015 / Siliciano 2003
  ddPCR intra-assay CV ~15-25%            typical for low-copy proviral ddPCR
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

rng = np.random.default_rng(20261215)

L0 = 1.3e3                 # copies / 1e6 cells (Dec-10 setpoint)
T_HALF_MO = 44.0           # HIV latent half-life, months
d_L = np.log(2)/T_HALF_MO  # per month
N_SIM = 3000
ALPHA = 0.05

def power(duration_mo, n_cats, cv, n_samples, dL=d_L):
    """Monte-Carlo power to detect a negative log-linear proviral slope."""
    times = np.linspace(0.0, duration_mo, n_samples)
    sigma = np.sqrt(np.log(1.0 + cv**2))          # lognormal sigma for given CV
    true_log = np.log10(L0*np.exp(-dL*times))     # true log10 trajectory
    rej = 0
    # precompute regression denominator
    tbar = times.mean(); sxx = ((times-tbar)**2).sum()
    for _ in range(N_SIM):
        slopes = np.empty(n_cats)
        for c in range(n_cats):
            noise = rng.normal(0.0, sigma, n_samples)/np.log(10)  # ln->log10
            y = true_log + noise
            slopes[c] = ((times-tbar)*(y-y.mean())).sum()/sxx
        # one-sided t-test: mean slope < 0 ?
        t = slopes.mean()/(slopes.std(ddof=1)/np.sqrt(n_cats))
        p = stats.t.cdf(t, df=n_cats-1)           # P(T < t); reject if slope<0
        if p < ALPHA:
            rej += 1
    return rej/N_SIM

# ---- 1) duration x cohort heatmap at realistic CV=0.20, monthly sampling ----
durs = np.array([3,6,9,12,18,24,36,48,60])        # months
cohorts = np.array([4,6,8,10,12,16])
CV = 0.20
Hmap = np.zeros((len(cohorts), len(durs)))
for i,n in enumerate(cohorts):
    for j,D in enumerate(durs):
        ns = max(2, int(round(D)) ) + 1            # ~monthly samples incl. baseline
        Hmap[i,j] = power(D, n, CV, ns)

# ---- 2) minimum duration for 80% power vs CV, at n=8 monthly ----
cvs = [0.10,0.15,0.20,0.25,0.30]
fine_dur = np.arange(3,73,3)
min_dur = {}
for cv in cvs:
    md = None
    for D in fine_dur:
        if power(D, 8, cv, int(D)+1) >= 0.80:
            md = D; break
    min_dur[cv] = md

# ---- headline numbers ----
p_kim = power(4.5, 6, 0.20, 5)       # Kim-like: ~18 wk (4.5 mo), n=6, ~5 samples
print("Kim-like window (4.5 mo, n=6, CV0.20) power = %.2f" % p_kim)
for cv in cvs:
    print("min duration for 80%% power, n=8, CV%.2f = %s mo" % (cv, min_dur[cv]))

# ---- figure ----
fig,(axL,axR)=plt.subplots(1,2,figsize=(13,5.2))

im=axL.imshow(Hmap,origin="lower",aspect="auto",cmap="viridis",vmin=0,vmax=1,
    extent=[-0.5,len(durs)-0.5,-0.5,len(cohorts)-0.5])
axL.set_xticks(range(len(durs))); axL.set_xticklabels(durs)
axL.set_yticks(range(len(cohorts))); axL.set_yticklabels(cohorts)
axL.set_xlabel("trial duration on full suppression (months)")
axL.set_ylabel("cats in cohort")
axL.set_title("Power to detect a real proviral decay slope\n(t_half=44 mo, ddPCR CV=20%, ~monthly ddPCR)")
for i in range(len(cohorts)):
    for j in range(len(durs)):
        axL.text(j,i,"%.0f"%(Hmap[i,j]*100),ha="center",va="center",
                 color="white" if Hmap[i,j]<0.6 else "black",fontsize=8)
cb=fig.colorbar(im,ax=axL,fraction=0.046); cb.set_label("power (%)")
# mark Kim's 18-wk window
axL.scatter([list(durs).index(18)],[list(cohorts).index(6)],marker="x",s=120,c="red")
axL.text(list(durs).index(18),list(cohorts).index(6)+0.35,"Kim 2023 window",color="red",ha="center",fontsize=8)

for cv in cvs:
    ys=[power(D,8,cv,int(D)+1) for D in fine_dur]
    axR.plot(fine_dur,np.array(ys)*100,marker="o",ms=3,label="CV %d%%"%(cv*100))
axR.axhline(80,ls="--",c="grey"); axR.text(4,82,"80% power",color="grey",fontsize=8)
axR.set_xlabel("trial duration (months), n=8 cats, ~monthly ddPCR")
axR.set_ylabel("power (%)"); axR.set_ylim(0,100)
axR.set_title("Minimum duration vs ddPCR precision")
axR.legend(fontsize=8); axR.grid(alpha=0.3)

fig.suptitle("ILLUSTRATIVE power analysis - prediction, not measurement. Feline reservoir half-life has never been measured.",
             fontsize=9,y=1.00)
fig.tight_layout()
fig.savefig("renders/20261215_reservoir_trial_power.png",dpi=130,bbox_inches="tight")
print("saved renders/20261215_reservoir_trial_power.png")
