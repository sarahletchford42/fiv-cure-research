
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

# ---------------------------------------------------------------
# Dec-17 SIMULATION (teaching / prediction, NOT a measurement).
# How good must in-vivo LTR CRISPR excision be -- per-cell editing
# AND delivery reach -- to clear the FIV latent reservoir in a cat?
# Builds on: Dec-11/12/13 conserved dual-LTR excision guides
# (EBT-101 analog) + Dec-09/10/15 reservoir model anchored to
# Kim 2023 ddPCR (PMID 37112803) & Murphy 2012 latency (PMID 22754653).
# All feline rates are order-of-magnitude or HIV-borrowed; labelled.
# ---------------------------------------------------------------

# Reservoir size (order-of-magnitude teaching estimate) -----------
prev = 1.3e4 / 1e6          # Dec-10 anchor: proviral copies per CD4 cell
cd4_total = 1.0e10          # est. total CD4+ T cells in a ~4 kg cat
                            # (human ~2e11 scaled ~17x by mass)
N0 = prev * cd4_total       # initial latent reservoir (infected cells)
logs0 = np.log10(N0)
print(f"N0 reservoir ~ {N0:.2e} cells  ({logs0:.1f} logs to clear to <1)")

t_half = 44.0               # latent half-life, months (Siliciano 2003, HIV-borrowed)
decay_per_month = np.exp(-np.log(2) * 1.0 / t_half)

def doses_to_clear(f, eps, interval_months, max_months=15*12):
    """Rounds (and months) for reservoir to drop below 1 cell.
    f = fraction of reservoir cells reached per dose (delivery/biodistribution)
    eps = per-reached-cell excision probability (editing efficiency)
    Natural latent decay runs between doses. Sanctuary=0 here."""
    N = N0; t = 0.0; rounds = 0
    survive = 1.0 - f*eps
    if survive >= 1.0:
        return np.nan, np.nan
    while N >= 1.0 and t < max_months:
        N *= survive                       # excision dose
        rounds += 1
        N *= decay_per_month**interval_months  # natural decay until next dose
        t += interval_months
        if N < 1.0:
            return rounds, t
    return np.nan, np.nan

# ---- Panel A: years-to-clearance over (delivery f, editing eps) ----
fs  = np.linspace(0.05, 0.99, 48)     # delivery reach
eps = np.linspace(0.20, 0.999, 48)    # editing efficiency
interval = 3.0                         # quarterly dosing
Y = np.full((len(fs), len(eps)), np.nan)
for i,f in enumerate(fs):
    for j,e in enumerate(eps):
        r,m = doses_to_clear(f,e,interval)
        if not np.isnan(m):
            Y[i,j] = m/12.0
# cap display at 15 yr (cat lifespan); cells still nan = never within 15 yr
Yc = np.where(np.isnan(Y), np.nan, np.minimum(Y,15))

# ---- Panel B: sanctuary floor ----
# fraction s of reservoir in delivery-inaccessible sanctuary sites
# -> residual = s*N0 can never be excised, sets a hard floor.
s_vals = np.logspace(-10, -1, 200)
residual = s_vals * N0
s_crit = 1.0/N0   # sanctuary fraction leaving exactly 1 residual cell

fig, ax = plt.subplots(1,2, figsize=(14,5.6))

im = ax[0].imshow(Yc, origin="lower", aspect="auto",
                  extent=[eps[0]*100, eps[-1]*100, fs[0]*100, fs[-1]*100],
                  cmap="viridis_r")
cb = fig.colorbar(im, ax=ax[0]); cb.set_label("Years of quarterly dosing to clear (<1 copy)")
ax[0].set_xlabel("Per-cell excision efficiency  eps (%)")
ax[0].set_ylabel("Delivery reach per dose  f (% of reservoir)")
ax[0].set_title("A. Time to clear FIV reservoir (sanctuary=0)\nquarterly in-vivo CRISPR excision, t_half(latent)=44 mo")
# contour of the 15-yr (cat-lifespan) frontier
from numpy import isnan
reach15 = np.where(isnan(Y), 1, (Y<=15).astype(int))
ax[0].contour(eps*100, fs*100, reach15, levels=[0.5], colors="white", linewidths=2)
ax[0].text(30,12,"NEVER within a\ncat's lifetime",color="white",fontsize=9,fontweight="bold")

ax[1].loglog(s_vals, np.maximum(residual,1e-2), lw=2.5, color="#b5179e")
ax[1].axhline(1, color="gray", ls="--")
ax[1].axvline(s_crit, color="gray", ls=":")
ax[1].text(s_crit*1.3, 1e4, f"sanctuary = 1/N0\n~{s_crit:.0e}", fontsize=9)
ax[1].text(2e-10, 1.5, "1 residual cell", fontsize=9, color="gray")
ax[1].fill_between(s_vals, 1, np.maximum(residual,1e-2),
                   where=residual>1, color="#f72585", alpha=0.12)
ax[1].set_xlabel("Fraction of reservoir in delivery-inaccessible sanctuary sites  s")
ax[1].set_ylabel("Residual un-excisable reservoir (cells)")
ax[1].set_title("B. The delivery wall\nany sanctuary > ~1e-8 of reservoir leaves a residual that\nno editing efficiency can reach")
ax[1].grid(True, which="both", alpha=0.25)

fig.suptitle("FIV cure SIMULATION (prediction, not a measurement): editing efficiency is cheap, delivery is the wall",
             fontsize=12, fontweight="bold")
fig.tight_layout(rect=[0,0,1,0.96])
out="renders/20261217_crispr_excision_delivery_wall.png"
fig.savefig(out, dpi=130)
print("saved", out)

# ---- print some concrete numbers for the write-up ----
for (f,e,lab) in [(0.90,0.90,"optimistic: 90% reach x 90% edit"),
                  (0.50,0.90,"mid: 50% reach x 90% edit"),
                  (0.30,0.95,"AAV-like: 30% reach x 95% edit"),
                  (0.10,0.99,"poor reach: 10% x 99% edit"),
                  (0.95,0.70,"broad reach, modest edit: 95% x 70%")]:
    r,m = doses_to_clear(f,e,3.0)
    print(f"{lab:38s} -> {'%d quarterly doses / %.1f yr'%(r,m/12) if not np.isnan(m) else 'NEVER within 15 yr'}")
print(f"effective per-dose clearance needed for 8 doses(~2yr): 1-10^(-{logs0:.1f}/8) = {1-10**(-logs0/8):.3f}")
print(f"sanctuary s leaving >=1 cell: s > {s_crit:.1e}  (i.e. even 1 reservoir cell in ~1.3e8 hidden => not sterilizing)")

