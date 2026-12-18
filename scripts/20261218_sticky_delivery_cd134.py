import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------
# Dec-18 SIMULATION (teaching / prediction, NOT a measurement).
# Stress-testing Dec-17 Caveat #2: correlated ("sticky") delivery.
# What happens when the same reservoir fraction tends to be reached
# (or missed) on repeated quarterly CRISPR-excision doses, instead
# of re-randomising freshly each dose?
#
# Biological motivation:
# - Anatomical stickiness: tissue reservoirs (lymph nodes, spleen,
#   gut, B-cell follicles) persist when blood is quiet
#   (Eckstrand et al. PLoS One 2017, PMID 28384338; J Gen Virol 2017,
#   PMID 28749325).
# - Receptor-state stickiness (CD134 / NanoClaws): CD134 (OX40) is an
#   activation-upregulated FIV receptor on CD4+ T cells (Shimojima
#   2004, PMID 14976315; de Parseval 2004, PMID 15326292; Reggeti
#   2008, PMID 18089752), whereas latent FIV sits in resting CD4+
#   cells (Murphy 2012, PMID 22314004).
#
# All feline rates are order-of-magnitude or HIV-borrowed; labelled.
# ---------------------------------------------------------------

prev = 1.3e4 / 1e6          # Dec-10 anchor: proviral copies per CD4 cell
cd4_total = 1.0e10          # teaching est.: total CD4+ T cells in ~4 kg cat
N0 = prev * cd4_total       # ~1.3e8 latent cells (~8.1 logs to clear to <1)
t_half = 44.0               # latent half-life, months (Siliciano 2003, HIV-borrowed)
interval = 3.0              # quarterly dosing (months)
decay_step = np.exp(-np.log(2) * interval / t_half)


def simulate_sticky(f, eps, rho, interval_months=3.0, max_years=15.0):
    """Two-compartment Markov mixing model for sticky delivery.
    f   : equilibrium accessible fraction per dose (0 < f <= 1)
    eps : per-reached-cell excision probability
    rho : stickiness / correlation between consecutive doses in [0, 1]
          rho = 0 -> fresh re-randomisation each dose (Dec-17 baseline)
          rho = 1 -> permanently fixed inaccessible fraction (1 - f)
    Returns (rounds_to_clear, years_to_clear, residual_at_5yr, residual_at_15yr).
    """
    A = f * N0          # accessible at dose 1
    U = (1.0 - f) * N0  # unreached at dose 1
    d = np.exp(-np.log(2) * interval_months / t_half)
    max_rounds = int(round(max_years * 12.0 / interval_months))
    r_5yr = int(round(5.0 * 12.0 / interval_months))

    cleared_round = np.nan
    cleared_years = np.nan
    res_5yr = np.nan

    for k in range(1, max_rounds + 1):
        # 1. Excision acts only on accessible compartment
        A_post = (1.0 - eps) * A
        U_post = U
        # 2. Natural latent decay over interval
        A_post *= d
        U_post *= d
        tot = A_post + U_post
        if k == r_5yr:
            res_5yr = tot
        if tot < 1.0 and np.isnan(cleared_round):
            cleared_round = k
            cleared_years = k * interval_months / 12.0
        # 3. Trafficking / CD134-state mixing toward equilibrium (f, 1-f)
        A = rho * A_post + (1.0 - rho) * f * tot
        U = rho * U_post + (1.0 - rho) * (1.0 - f) * tot

    return cleared_round, cleared_years, res_5yr, (A + U)


# ---- Panel A: Years to clear across (delivery f, stickiness rho) at fixed eps=0.90 ----
eps_fixed = 0.90
fs = np.linspace(0.10, 0.995, 70)
rhos = np.linspace(0.0, 0.98, 70)
Y = np.full((len(rhos), len(fs)), np.nan)

for i, rho in enumerate(rhos):
    for j, f in enumerate(fs):
        _, yr, _, _ = simulate_sticky(f, eps_fixed, rho)
        Y[i, j] = yr

# ---- Panel B: Required reach f (at eps=0.90) vs stickiness rho for 5-yr, 10-yr, 15-yr clearance ----
rho_curve = np.linspace(0.0, 0.98, 120)
def min_f_for_horizon(horizon_yr, rho, eps=0.90):
    lo, hi = 0.01, 0.999999999
    _, yr_hi, _, _ = simulate_sticky(hi, eps, rho, max_years=horizon_yr)
    if np.isnan(yr_hi):
        return np.nan
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        _, yr, _, _ = simulate_sticky(mid, eps, rho, max_years=horizon_yr)
        if not np.isnan(yr):
            hi = mid
        else:
            lo = mid
    return hi

f_req_5 = [min_f_for_horizon(5.0, r, eps_fixed) * 100 for r in rho_curve]
f_req_10 = [min_f_for_horizon(10.0, r, eps_fixed) * 100 for r in rho_curve]
f_req_15 = [min_f_for_horizon(15.0, r, eps_fixed) * 100 for r in rho_curve]

# ---- Figure ----
fig, ax = plt.subplots(1, 2, figsize=(14.2, 5.8))

# Panel A
im = ax[0].imshow(
    Y,
    origin="lower",
    aspect="auto",
    extent=[fs[0]*100, fs[-1]*100, rhos[0]*100, rhos[-1]*100],
    cmap="viridis_r",
    vmin=1.0,
    vmax=15.0,
)
cb = fig.colorbar(im, ax=ax[0])
cb.set_label("Years of quarterly dosing to clear (<1 copy)")
ax[0].set_xlabel("Per-dose accessible fraction  f (% of reservoir)")
ax[0].set_ylabel("Dose-to-dose stickiness  rho (% staying in same state)")
ax[0].set_title("A. How sticky delivery hardens the wall\n(quarterly CRISPR excision, fixed editing eps = 90%, t_half = 44 mo)")

# 15-yr frontier contour
reach15 = np.where(np.isnan(Y), 0, 1)
ax[0].contour(fs*100, rhos*100, reach15, levels=[0.5], colors="white", linewidths=2.2)
ax[0].text(16, 78, "NEVER within a\ncat's 15-yr lifespan", color="#222222", fontsize=9.5,
           fontweight="bold", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none", alpha=0.82))
ax[0].axhline(0, color="white", ls=":", lw=1.2)
ax[0].text(31, 3.5, "Dec-17 baseline (rho = 0%, fresh re-randomisation)", color="white", fontsize=8.5, fontweight="bold")

# Panel B
ax[1].plot(rho_curve * 100, f_req_5, lw=2.5, color="#b5179e", label="Clear in <= 5 yr (20 quarterly doses)")
ax[1].plot(rho_curve * 100, f_req_10, lw=2.5, color="#3a0ca3", label="Clear in <= 10 yr (40 quarterly doses)")
ax[1].plot(rho_curve * 100, f_req_15, lw=2.5, color="#0077b6", ls="--", label="Clear in <= 15 yr (cat-lifespan limit)")
ax[1].axhline(30, color="gray", ls=":", lw=1.2)
ax[1].text(55, 31.8, "Untargeted AAV-like reach (~30%)", fontsize=8.5, color="#555555")
ax[1].axvline(82, color="#d00000", ls=":", lw=1.3)
ax[1].text(83.2, 52, "Mixing wall (~82%):\neven f=99% fails\nin 15 yr", fontsize=8.2, color="#a00000", fontweight="bold")
ax[1].set_xlabel("Dose-to-dose stickiness  rho (%)")
ax[1].set_ylabel("Required per-dose reach  f (%) at eps = 90%")
ax[1].set_title("B. How much reach (f) CD134 targeting must buy\nto clear the reservoir as delivery becomes sticky")
ax[1].set_xlim(0, 98)
ax[1].set_ylim(0, 102)
ax[1].grid(True, alpha=0.25)
ax[1].legend(loc="lower right", frameon=True, fontsize=8.8)

fig.suptitle(
    "FIV cure SIMULATION (prediction, not a measurement): sticky delivery & the CD134 targeting paradox",
    fontsize=12, fontweight="bold"
)
fig.tight_layout(rect=[0, 0, 1, 0.95])
out = "renders/20261218_sticky_delivery_cd134.png"
fig.savefig(out, dpi=140)
print("saved", out)

# ---- Print exact benchmark table for the write-up ----
print("\n=== Benchmark: Years to clear (<1 copy) at eps=90%, quarterly dosing ===")
print(f"{'Reach f':>8s} | {'rho=0% (Dec-17)':>16s} | {'rho=50%':>12s} | {'rho=80%':>12s} | {'rho=90%':>12s} | {'rho=95%':>12s}")
for f in [0.30, 0.50, 0.70, 0.90, 0.95]:
    row = [f"{int(f*100):>6d}% "]
    for rho in [0.0, 0.50, 0.80, 0.90, 0.95]:
        r, yr, res5, res15 = simulate_sticky(f, 0.90, rho)
        if np.isnan(yr):
            row.append(f"NEVER ({res15:.1e})")
        else:
            row.append(f"{yr:4.1f} yr ({int(r)}d)")
    print(" | ".join(f"{c:>15s}" for c in row))

print("\n=== Minimum reach f (%) needed at eps=90% ===")
for rho in [0.0, 0.50, 0.70, 0.80, 0.90, 0.95]:
    f5 = min_f_for_horizon(5.0, rho, 0.90) * 100
    f10 = min_f_for_horizon(10.0, rho, 0.90) * 100
    f15 = min_f_for_horizon(15.0, rho, 0.90) * 100
    print(f"rho={int(rho*100):2d}% -> 5-yr: f >= {f5:5.1f}% | 10-yr: f >= {f10:5.1f}% | 15-yr: f >= {f15:5.1f}%")

print("\n=== Purely sticky limit (rho=100%, zero mixing) ===")
for f in [0.50, 0.90, 0.99]:
    _, yr, res5, res15 = simulate_sticky(f, 0.90, 1.0)
    print(f"f={int(f*100):2d}%, rho=100% -> 5-yr residual: {res5:.2e} cells | 15-yr residual: {res15:.2e} cells")
