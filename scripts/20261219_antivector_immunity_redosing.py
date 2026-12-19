import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------
# Dec-19 SIMULATION (teaching / prediction, NOT a measurement).
# Stress-testing Dec-18 Caveat #3: anti-vector & anti-Cas9 immunity
# across repeated CRISPR-excision doses.
#
# Grounded in opened primary literature:
# - Domestic cats carry variable pre-existing AAV antibodies (Li et al.
#   PLoS One 2019, PMID 30897117; Adachi et al. Sci Rep 2020,
#   PMID 32572045) and systemic AAV redosing is blocked by induced
#   neutralizing antibodies (Kenjo et al. Nat Commun 2021, PMID 34880218;
#   Li et al. Mol Pharm 2026, PMID 41674289).
# - PEGylated LNPs lose repeat-dose efficacy via anti-PEG antibodies;
#   PEG-alternative PAM-lipids rescue repeat dosing (300% vs PEG-LNP)
#   and improve lymphoid delivery (Fiedler et al. ACS Nano 2026,
#   PMID 42975285).
# - Engineered VLPs (eVLPs) deliver transient Cas9 RNP with swappable
#   surface glycoproteins (Banskota et al. Cell 2022, PMID 35021064;
#   Raguram et al. Cell 2022, PMID 35798006).
# - Adaptive immunity to Cas9 itself exists in humans (Charlesworth
#   et al. Nat Med 2019, PMID 30692695) and is induced as Cas9-specific
#   CD8+/CD4+ T cells even by IV LNP-mRNA in mice (Porenta et al.
#   CRISPR J 2026, PMID 42299032).
#
# All feline rates and decay factors are teaching parameters, NOT
# feline measurements. No cat should receive any experimental agent
# outside a veterinarian-run study.
# ---------------------------------------------------------------

prev = 1.3e4 / 1e6          # Dec-10 anchor: proviral copies per CD4 cell
cd4_total = 1.0e10          # teaching est.: total CD4+ T cells in ~4 kg cat
N0 = prev * cd4_total       # ~1.3e8 latent cells (~8.114 logs to clear to <1)
LOGS_TO_CLEAR = np.log10(N0)
t_half = 44.0               # latent half-life, months (Siliciano 2003, HIV-borrowed)
interval = 3.0              # quarterly dosing (months)
decay_step = np.exp(-np.log(2) * interval / t_half)
eps_fixed = 0.90            # strong per-reached-cell excision efficiency


def simulate_decaying_reach(f0, gamma, eps=eps_fixed, max_rounds=60, rho=0.0):
    """Simulate quarterly CRISPR excision when effective reach decays as
    f_k = f0 * gamma^(k-1) due to anti-vector / anti-Cas9 immunity.
    Optionally includes Dec-18 stickiness rho in [0, 1].
    Returns (logs_total_by_round, logs_excision_only_by_round, cleared_round).
    """
    A = f0 * N0
    U = (1.0 - f0) * N0
    N_exc = N0  # excision-only tracker (no natural decay, rho=0)
    logs_tot = []
    logs_exc = []
    cleared_round = np.nan

    for k in range(1, max_rounds + 1):
        fk = f0 * (gamma ** (k - 1))
        if rho == 0.0:
            tot_pre = A + U
            A = fk * tot_pre
            U = (1.0 - fk) * tot_pre
        else:
            # Effective accessible fraction shrinks with immunity while
            # sticky cells remain biased toward the unreached pool
            tot_pre = A + U
            if k > 1:
                A = rho * A * (gamma) + (1.0 - rho) * fk * tot_pre
                A = min(A, tot_pre)
                U = tot_pre - A

        # 1. Excision on accessible pool
        A_post = (1.0 - eps) * A
        U_post = U
        N_exc = N_exc * (1.0 - eps * fk)

        # 2. Natural latent decay over 3-month interval
        A_post *= decay_step
        U_post *= decay_step
        tot = A_post + U_post

        logs_tot.append(np.log10(N0 / max(tot, 1e-12)))
        logs_exc.append(np.log10(N0 / max(N_exc, 1e-12)))
        if tot < 1.0 and np.isnan(cleared_round):
            cleared_round = k

        A, U = A_post, U_post

    return np.array(logs_tot), np.array(logs_exc), cleared_round


def simulate_orthogonal_switch(f0, n_switches=3, eps=eps_fixed, gamma_cas9=1.0,
                               rho=0.0, total_rounds=12):
    """Front-loaded orthogonal vector switching (e.g., LNP -> eVLP-1 -> eVLP-2)
    for n_switches quarterly doses, followed by natural decay only.
    gamma_cas9 <= 1 allows optional shared anti-Cas9 attenuation across switches.
    """
    A = f0 * N0
    U = (1.0 - f0) * N0
    logs_tot = []
    for k in range(1, total_rounds + 1):
        tot_pre = A + U
        if k <= n_switches:
            fk = f0 * (gamma_cas9 ** (k - 1))
            if k > 1:
                if rho == 0.0:
                    A = fk * tot_pre
                    U = (1.0 - fk) * tot_pre
                else:
                    A = rho * A * gamma_cas9 + (1.0 - rho) * fk * tot_pre
                    A = min(A, tot_pre)
                    U = tot_pre - A
            A_post = (1.0 - eps) * A
            U_post = U
        else:
            A_post, U_post = A, U

        A_post *= decay_step
        U_post *= decay_step
        tot = A_post + U_post
        logs_tot.append(np.log10(N0 / max(tot, 1e-12)))
        A, U = A_post, U_post
    return np.array(logs_tot)


# ---- Panel A: Total 15-yr log10 reduction across (f0, gamma) ----
f0s = np.linspace(0.10, 0.99, 75)
gammas = np.linspace(0.0, 1.0, 75)
L15 = np.zeros((len(gammas), len(f0s)))
cleared_mask = np.zeros_like(L15, dtype=bool)

for i, g in enumerate(gammas):
    for j, f0 in enumerate(f0s):
        lt, _, cr = simulate_decaying_reach(f0, g, eps=eps_fixed, max_rounds=60, rho=0.0)
        L15[i, j] = min(lt[-1], 10.0)
        cleared_mask[i, j] = not np.isnan(cr)

# Print exact summary tables for write-up verification
print(f"N0 = {N0:.2e} latent cells; logs to clear (<1 copy) = {LOGS_TO_CLEAR:.2f}")
nat_15yr = 60 * (-np.log10(decay_step))
print(f"Natural 44-mo decay alone over 15 yr = {nat_15yr:.2f} logs\n")

print("=== Single-vector repeat dosing at f0 = 90%, eps = 90%, rho = 0% ===")
regimes = [
    ("AAV-like (gamma=0.05)", 0.05),
    ("Single-VLP (gamma=0.25)", 0.25),
    ("PEG-LNP w/ ABC (gamma=0.60)", 0.60),
    ("PAM-LNP low-imm (gamma=0.85)", 0.85),
    ("Ideal no-immunity (gamma=1.00)", 1.00),
]
for label, g in regimes:
    lt, le, cr = simulate_decaying_reach(0.90, g, eps=eps_fixed, max_rounds=60, rho=0.0)
    # asymptotic excision ceiling
    ks = np.arange(0, 500)
    fks = 0.90 * (g ** ks)
    exc_inf = -np.sum(np.log10(1.0 - eps_fixed * fks)) if g < 1.0 else np.inf
    res_15yr = N0 / (10 ** lt[-1])
    cr_str = f"dose {int(cr)} ({cr*0.25:.1f} yr)" if not np.isnan(cr) else "NEVER"
    print(f"  {label:32s} | d1={lt[0]:.2f} | d3={lt[2]:.2f} | d12={lt[11]:.2f} | 15yr={lt[-1]:.2f} logs (exc_inf={exc_inf:.2f}) | clear={cr_str} | rem15={res_15yr:.2e}")

print("\n=== Minimum gamma needed to clear (<1 copy) within 15 yr (rho=0, eps=90%) ===")
for f0_test in [0.30, 0.50, 0.70, 0.90, 0.95, 0.99]:
    g_grid = np.linspace(0.0, 1.0, 2001)
    g_min = np.nan
    for g in g_grid:
        _, _, cr = simulate_decaying_reach(f0_test, g, eps=eps_fixed, max_rounds=60, rho=0.0)
        if not np.isnan(cr):
            g_min = g
            break
    print(f"  f0 = {f0_test*100:4.0f}% -> min gamma = {g_min*100:5.1f}% (max loss/dose = {(1-g_min)*100:4.1f}%)")

print("\n=== Front-loaded 1-to-3 orthogonal vector doses (f0 = 90%, eps = 90%) ===")
for name, rho_v, g_cas9 in [
    ("3-dose switch (rho=0%, no Cas9 loss)", 0.0, 1.0),
    ("3-dose switch (rho=0%, Cas9 gamma=0.75)", 0.0, 0.75),
    ("3-dose switch (rho=50% CD134 sticky)", 0.50, 1.0),
]:
    lt = simulate_orthogonal_switch(0.90, n_switches=3, eps=eps_fixed, gamma_cas9=g_cas9, rho=rho_v, total_rounds=12)
    print(f"  {name:42s} | d1={lt[0]:.2f} | d2={lt[1]:.2f} | d3={lt[2]:.2f} logs | rem after d3={N0/(10**lt[2]):.2e}")

# Reach needed for 3 orthogonal doses (rho=0) to sterilize (<1 copy) alone
p_needed = 1.0 - 10 ** (-LOGS_TO_CLEAR / 3.0)
print(f"\nPer-dose effective kill (eps*f0) needed for 3 doses alone to clear 8.11 logs: {p_needed*100:.2f}%")

# ---- Build two-panel figure ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=180)
fig.patch.set_facecolor("white")

# Panel A: Heatmap of 15-yr log10 reduction
im = ax1.imshow(
    L15,
    origin="lower",
    aspect="auto",
    extent=[f0s[0] * 100, f0s[-1] * 100, gammas[0] * 100, gammas[-1] * 100],
    cmap="viridis",
    vmin=1.0,
    vmax=8.5,
)
cbar = fig.colorbar(im, ax=ax1, pad=0.02)
cbar.set_label("Total 15-yr log₁₀ reservoir reduction\n(excision + 44-mo natural decay)", fontsize=9.5)

# Clearance frontier (8.11 logs = <1 copy in 15 yr)
F_grid, G_grid = np.meshgrid(f0s * 100, gammas * 100)
cs = ax1.contour(F_grid, G_grid, L15, levels=[LOGS_TO_CLEAR], colors="white", linewidths=2.2, linestyles="--")
ax1.text(72, 95.5, "Clears <1 copy (≤15 yr)", color="#111111", fontsize=8.5, fontweight="bold", ha="center", va="center")

# Reference regime lines
regime_lines = [
    (5, "AAV (~5%)", "#ff9999"),
    (25, "Single-VLP (~25%)", "#ffcc80"),
    (60, "PEG-LNP (~60%)", "#ffe082"),
    (85, "PAM-LNP (~85%)", "#b9f6ca"),
]
for yv, lbl, col in regime_lines:
    ax1.axhline(yv, color=col, linestyle=":", linewidth=1.2, alpha=0.95)
    ax1.text(12.5, yv + 1.8, lbl, color=col, fontsize=8.2, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.15", facecolor="black", alpha=0.45, edgecolor="none"))

ax1.set_xlabel("Initial dose-1 delivery reach f₀ (% of reservoir)", fontsize=10)
ax1.set_ylabel("Per-dose immune retention γ (% of prior reach kept)", fontsize=10)
ax1.set_title("A. Anti-vector immunity sets a hard excision ceiling\n(quarterly dosing, ε = 90%, ρ = 0%, 15-yr horizon)", fontsize=10.5, fontweight="bold")
ax1.set_xlim(10, 99)
ax1.set_ylim(0, 100)

# Panel B: Cumulative log10 reduction vs dose number at f0=90%, eps=90%
doses = np.arange(1, 13)
curves = [
    ("Ideal no-immunity (γ = 100%)", 1.00, "#1b5e20", "-", 2.2),
    ("Low-immuno PAM-LNP (γ = 85%)", 0.85, "#2e7d32", "--", 2.0),
    ("PEG-LNP w/ ABC (γ = 60%)", 0.60, "#ef6c00", "-", 2.0),
    ("Single-envelope VLP (γ = 25%)", 0.25, "#c62828", "-", 2.0),
    ("Systemic AAV (γ = 5%)", 0.05, "#6a1b9a", ":", 2.0),
]
for lbl, g, col, ls, lw in curves:
    lt, _, _ = simulate_decaying_reach(0.90, g, eps=eps_fixed, max_rounds=12, rho=0.0)
    ax2.plot(doses, lt, label=lbl, color=col, linestyle=ls, linewidth=lw)

# 3-dose orthogonal switches
lt_sw0 = simulate_orthogonal_switch(0.90, n_switches=3, eps=eps_fixed, gamma_cas9=1.0, rho=0.0, total_rounds=12)
lt_sw50 = simulate_orthogonal_switch(0.90, n_switches=3, eps=eps_fixed, gamma_cas9=1.0, rho=0.50, total_rounds=12)
ax2.plot(doses[:3], lt_sw0[:3], color="#0277bd", linestyle="-", linewidth=2.6, marker="D", markersize=6.5,
         label="3-dose orthogonal switch (LNP→VLP1→VLP2, ρ=0%)")
ax2.plot(doses[2:], lt_sw0[2:], color="#0277bd", linestyle=":", linewidth=1.4, alpha=0.8)
ax2.plot(doses[:3], lt_sw50[:3], color="#00838f", linestyle="--", linewidth=2.0, marker="s", markersize=5.5,
         label="3-dose switch + CD134 stickiness (ρ=50%)")
ax2.plot(doses[2:], lt_sw50[2:], color="#00838f", linestyle=":", linewidth=1.2, alpha=0.7)

# Reference bands/lines
ax2.axhline(LOGS_TO_CLEAR, color="#212121", linestyle="--", linewidth=1.4)
ax2.text(1.15, LOGS_TO_CLEAR + 0.16, "Sterilizing clearance (~8.1 logs, <1 copy)", fontsize=8.4, fontweight="bold", color="#212121")
ax2.axhspan(2.0, 3.0, color="#e3f2fd", alpha=0.55, zorder=0)
ax2.text(11.75, 2.62, "2–3 log debulking band\n(not sterilizing alone)", fontsize=7.9, color="#1565c0", ha="right", va="center")

ax2.set_xlabel("Quarterly dose number (3-month intervals)", fontsize=10)
ax2.set_ylabel("Cumulative log₁₀ reservoir reduction", fontsize=10)
ax2.set_title("B. Single-vector decay vs. 3-dose modality switching\n(strong initial reach f₀ = 90%, ε = 90%)", fontsize=10.5, fontweight="bold")
ax2.set_xticks(doses)
ax2.set_xlim(1, 12)
ax2.set_ylim(0, 9.1)
ax2.grid(alpha=0.25)
ax2.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92, bbox_to_anchor=(0.0, 0.90))

fig.suptitle(
    "Anti-vector immunity & repeat-dose decay in FIV CRISPR excision (illustrative prediction, NOT a measurement)",
    fontsize=12, fontweight="bold", y=0.99
)
fig.text(
    0.5, 0.008,
    "Teaching model anchored to N₀≈1.3×10⁸ latent cells & HIV-borrowed 44-mo half-life; γ values are illustrative modality regimes, not feline measurements. Not veterinary advice.",
    ha="center", fontsize=8.2, color="#555555"
)
plt.tight_layout(rect=[0, 0.03, 1, 0.95])
out_path = "/workspace/fiv-cure-research/renders/20261219_antivector_immunity_redosing.png"
plt.savefig(out_path, dpi=180)
print(f"\nSaved figure to {out_path}")
