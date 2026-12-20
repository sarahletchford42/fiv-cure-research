import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

# ------------------------------------------------------------------
# Dec-20 SIMULATION (illustrative mechanistic model, NOT fitted to
# feline clinical data).
#
# Adapts the Conway & Perelson (PNAS 2015, PMID 25870266) post-
# treatment control (PTC) bistability ODE model to ask:
#   If front-loaded CRISPR excision (Dec-19 orthogonal 3-dose
#   LNP -> eVLP schedule) debulks the FIV latent reservoir by
#   ~1.5-2.2 logs rather than sterilizing all ~8.1 logs, when can
#   adaptive CD8+ T-cell immunity hold a cat in durable ART-free
#   remission (post-intervention control, PIC)?
#
# Grounded in opened primary literature (2015-2026):
# - Conway & Perelson, PNAS 2015 (PMID 25870266): CTL proliferation
#   at low antigen load vs. exhaustion at high antigen load creates
#   a bistable window where shrinking L0 tips rebound into PTC.
# - RIO trial: Lee et al., Lancet HIV 2026 (PMID 42202839) &
#   Fumagalli et al., Nat Med 2026 (PMID 42744897).
# - Peluso et al., Nature 2026 (PMID 41326736): Gag conserved-element
#   DNA/MVA vaccine + bNAbs + TLR9 agonist -> 7/10 PIC driven by
#   rapid CD8+ T-cell expansion.
# - Kiani et al., Nature 2026 (PMID 41326735): pre-intervention CD8+
#   T-cell stemness / low exhaustion precedes PIC.
# - Feline translation: Beczkowski et al., J Gen Virol 2015
#   (PMID 25395594, only 13% cross-neutralizing Abs); Yamamoto et al.,
#   Viruses 2018 & 2019 (PMID 29789450, 30717485, conserved p24/RT
#   T-cell epitopes); Nag/Fogle, Viruses 2018 (PMID 29710792, Treg-
#   induced Foxp3 epigenetic repression of feline CD8+ T cells).
#
# Teaching / hypothesis model only. Never administer human or
# experimental drugs to cats outside a veterinarian-run study.
# ------------------------------------------------------------------

# Viral & target-cell dynamics (Conway & Perelson 2015 QSS V = (p/c)*I, cells/mL, day^-1)
LAM_T = 1.0e4             # CD4+ production (cells/mL/d) -> T0 = 1e6 cells/mL
D_T   = 0.01              # CD4+ death rate (d^-1)
P_OVER_C = 2000.0 / 23.0  # virion quasi-steady-state ratio V / I (~87 copies/cell)
BETA  = 2.6e-8            # infectivity (mL/copy/d) -> R0 = beta*(p/c)*T0/delta = 2.26
ALPHA_L = 1.0e-6          # fraction of new infections entering latency
A_REACT = 1.0e-3          # latent reactivation rate (d^-1)
NET_L_DECAY = 5.2e-4      # net latent decay (half-life ~44 mo, HIV-borrowed)
DELTA = 1.0               # cytopathic death of productively infected cells (d^-1)

# CD8+ CTL effector dynamics (Conway & Perelson 2015 proliferation vs. exhaustion)
LAM_E = 1.0               # precursor influx (cells/mL/d)
MU_E  = 0.2               # baseline effector death (d^-1) -> E0 = 5.0 cells/mL
B_E   = 1.0               # max antigen-driven proliferation (d^-1)
K_B   = 0.1               # half-saturation for proliferation (cells/mL, V ~ 9 copies/mL)
D_E   = 2.0               # max antigen-driven exhaustion / Treg suppression (d^-1)
K_D   = 5.0               # half-saturation for exhaustion (cells/mL, V ~ 435 copies/mL)

# Baseline un-debulked chronic reservoir (Dec-10 anchor: 1.3e4 proviral copies / 1e6 CD4+ cells)
L0_BASE = 1.3e4


def integrate_grid(L0_grid, m_grid, b_e=B_E, days=240.0, dt=0.01):
    """Vectorized RK4 for QSS Conway-Perelson (T, I, L, E) with small dt for zero stiffness noise."""
    n_steps = int(days / dt)
    T = np.full_like(L0_grid, LAM_T / D_T, dtype=np.float64)
    L = L0_grid.astype(np.float64).copy()
    I = np.zeros_like(L)
    E = np.full_like(L, LAM_E / MU_E, dtype=np.float64)
    peak_I = np.zeros_like(L)

    beta_eff = BETA * P_OVER_C

    def deriv(T_, I_, L_, E_):
        inf = beta_eff * I_ * T_
        dT = LAM_T - D_T * T_ - inf
        dI = (1.0 - ALPHA_L) * inf + A_REACT * L_ - DELTA * I_ - m_grid * E_ * I_
        dL = ALPHA_L * inf - NET_L_DECAY * L_
        dE = LAM_E + (b_e * I_ / (K_B + I_)) * E_ - (D_E * I_ / (K_D + I_)) * E_ - MU_E * E_
        return dT, dI, dL, dE

    for _ in range(n_steps):
        k1 = deriv(T, I, L, E)
        k2 = deriv(T + 0.5*dt*k1[0], I + 0.5*dt*k1[1], L + 0.5*dt*k1[2], E + 0.5*dt*k1[3])
        k3 = deriv(T + 0.5*dt*k2[0], I + 0.5*dt*k2[1], L + 0.5*dt*k2[2], E + 0.5*dt*k2[3])
        k4 = deriv(T + dt*k3[0], I + dt*k3[1], L + dt*k3[2], E + dt*k3[3])

        T = np.maximum(0.0, T + (dt/6.0)*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]))
        I = np.maximum(0.0, I + (dt/6.0)*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1]))
        L = np.maximum(0.0, L + (dt/6.0)*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2]))
        E = np.maximum(0.0, E + (dt/6.0)*(k1[3] + 2*k2[3] + 2*k3[3] + k4[3]))
        peak_I = np.maximum(peak_I, I)

    return P_OVER_C * I, P_OVER_C * peak_I, E


def integrate_traj(L0, m_ctl, b_e=B_E, days=365.0, dt=0.01):
    n_steps = int(days / dt)
    T = LAM_T / D_T
    L = float(L0)
    I = 0.0
    E = LAM_E / MU_E
    beta_eff = BETA * P_OVER_C

    # Subsample output every 0.25 days for compact plotting
    stride = int(round(0.25 / dt))
    n_out = n_steps // stride + 1
    t_arr = np.empty(n_out)
    V_arr = np.empty(n_out)
    E_arr = np.empty(n_out)
    t_arr[0] = 0.0
    V_arr[0] = 0.0
    E_arr[0] = E

    def deriv(T_, I_, L_, E_):
        inf = beta_eff * I_ * T_
        dT = LAM_T - D_T * T_ - inf
        dI = (1.0 - ALPHA_L) * inf + A_REACT * L_ - DELTA * I_ - m_ctl * E_ * I_
        dL = ALPHA_L * inf - NET_L_DECAY * L_
        dE = LAM_E + (b_e * I_ / (K_B + I_)) * E_ - (D_E * I_ / (K_D + I_)) * E_ - MU_E * E_
        return dT, dI, dL, dE

    out_i = 1
    for k in range(1, n_steps + 1):
        k1 = deriv(T, I, L, E)
        k2 = deriv(T + 0.5*dt*k1[0], I + 0.5*dt*k1[1], L + 0.5*dt*k1[2], E + 0.5*dt*k1[3])
        k3 = deriv(T + 0.5*dt*k2[0], I + 0.5*dt*k2[1], L + 0.5*dt*k2[2], E + 0.5*dt*k2[3])
        k4 = deriv(T + dt*k3[0], I + dt*k3[1], L + dt*k3[2], E + dt*k3[3])

        T = max(0.0, T + (dt/6.0)*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]))
        I = max(0.0, I + (dt/6.0)*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1]))
        L = max(0.0, L + (dt/6.0)*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2]))
        E = max(0.0, E + (dt/6.0)*(k1[3] + 2*k2[3] + 2*k3[3] + k4[3]))
        if k % stride == 0 and out_i < n_out:
            t_arr[out_i] = k * dt
            V_arr[out_i] = P_OVER_C * I
            E_arr[out_i] = E
            out_i += 1

    return t_arr, V_arr, E_arr


# Sweep m_ctl from 0.01 to 0.45 (covering Always Rebound, Bistable PTC, and Elite Control)
m_vals = np.linspace(0.01, 0.45, 110)
debulk_vals = np.linspace(0.0, 3.0, 76)
M_grid, D_grid = np.meshgrid(m_vals, debulk_vals)
L0_grid = L0_BASE * (10.0 ** (-D_grid))

V_end, V_peak, _ = integrate_grid(L0_grid, M_grid, b_e=B_E, days=240.0, dt=0.01)
is_ptc = (V_peak < 1000.0) & (V_end < 1000.0)

# Therapeutic vaccine CD8+ stemness/proliferation boost (Peluso 2026 / Kiani 2026 analog: 1.4x b_E)
V_end_vax, V_peak_vax, _ = integrate_grid(L0_grid, M_grid, b_e=1.40, days=240.0, dt=0.01)
is_ptc_vax = (V_peak_vax < 1000.0) & (V_end_vax < 1000.0)

col_reb = [m for j, m in enumerate(m_vals) if np.all(~is_ptc[:, j])]
col_bi  = [m for j, m in enumerate(m_vals) if np.any(is_ptc[:, j]) and np.any(~is_ptc[:, j])]
col_ec  = [m for j, m in enumerate(m_vals) if np.all(is_ptc[:, j])]

m_reb_max = max(col_reb) if col_reb else 0.0
m_bi_min  = min(col_bi) if col_bi else 0.0
m_bi_max  = max(col_bi) if col_bi else 0.0
m_ec_min  = min(col_ec) if col_ec else 0.0

print(f"R0 (no CTL) = {BETA * P_OVER_C * (LAM_T/D_T) / DELTA:.2f}")
print(f"Always-rebound (within 3-log debulk): m_ctl <= {m_reb_max:.4f}")
print(f"Bistable PTC zone:                    m_ctl in [{m_bi_min:.4f}, {m_bi_max:.4f}]")
print(f"Elite-controller (0-log PTC):         m_ctl >= {m_ec_min:.4f}")

def get_separatrix(ptc_mask):
    xs, ys = [], []
    for j, m in enumerate(m_vals):
        idx = np.where(ptc_mask[:, j])[0]
        if 0 < len(idx) < len(debulk_vals):
            xs.append(m)
            ys.append(debulk_vals[idx[0]])
    return np.array(xs), np.array(ys)

sep_x, sep_y = get_separatrix(is_ptc)
sep_vx, sep_vy = get_separatrix(is_ptc_vax)

# Representative bistable host requiring ~1.50 log debulk without vaccine
idx_rep = int(np.argmin(np.abs(sep_y - 1.50)))
m_rep = float(sep_x[idx_rep])
j_rep = int(np.argmin(np.abs(m_vals - m_rep)))
idx_v = np.where(is_ptc_vax[:, j_rep])[0]
d_vax_req = float(debulk_vals[idx_v[0]]) if len(idx_v) else np.nan
print(f"\nRepresentative bistable host: m_ctl = {m_rep:.4f}")
print(f"  Min debulk for PTC (baseline CD8+):     {sep_y[idx_rep]:.2f} log10")
print(f"  Min debulk for PTC (1.4x vaccine b_E):  {d_vax_req:.2f} log10")

# Check at m = 0.050 and m = 0.150 for the writeup table
for m_q in [0.025, 0.050, m_rep, 0.150, 0.250]:
    jq = int(np.argmin(np.abs(m_vals - m_q)))
    i0 = np.where(is_ptc[:, jq])[0]
    iv = np.where(is_ptc_vax[:, jq])[0]
    s0 = f"{debulk_vals[i0[0]]:.2f}" if len(i0) else ">3.0"
    sv = f"{debulk_vals[iv[0]]:.2f}" if len(iv) else ">3.0"
    print(f"  m={m_vals[jq]:.3f}: base min debulk = {s0} log | 1.4x vax min debulk = {sv} log")

scenarios = [
    ("No debulk (0.0 log)",                    0.0, B_E,  "#b91c1c", "-",  2.2),
    ("Partial debulk (1.1 log)",               1.1, B_E,  "#d97706", "--", 2.0),
    ("Dec-19 CRISPR debulk (1.8 log)",         1.8, B_E,  "#0f766e", "-",  2.6),
    ("1.1 log debulk + CD8+ vaccine boost",    1.1, 1.40, "#2563eb", "-.", 2.2),
]

traj_results = []
for label, dlog, be_val, col, ls, lw in scenarios:
    t_arr, V_arr, E_arr = integrate_traj(L0_BASE * 10**(-dlog), m_rep, b_e=be_val, days=365.0, dt=0.01)
    traj_results.append((label, t_arr, V_arr, E_arr, col, ls, lw))
    print(f"  {label:38s}: peak V = {np.max(V_arr):10.1f}, day-365 V = {V_arr[-1]:9.1f}, day-365 E = {E_arr[-1]:6.2f}")

# --- PLOTTING ---
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.7), dpi=180)
fig.patch.set_facecolor("#fbfbfa")

# Panel A: Phase diagram
ax1.set_facecolor("#ffffff")
cmap_bin = ListedColormap(["#fde2e2", "#d1fae5"])
ax1.pcolormesh(m_vals, debulk_vals, is_ptc.astype(float), cmap=cmap_bin, shading="nearest", alpha=0.92)

# Dec-19 realistic 3-dose LNP -> eVLP CRISPR debulk band (1.5 - 2.2 logs)
ax1.axhspan(1.5, 2.2, color="#0f766e", alpha=0.14, zorder=2)
ax1.axhline(1.5, color="#0f766e", ls=":", lw=1.1, zorder=3)
ax1.axhline(2.2, color="#0f766e", ls=":", lw=1.1, zorder=3)
ax1.text(0.442, 1.85, "Dec-19 CRISPR\ndebulk window\n(1.5–2.2 logs)", ha="right", va="center",
         fontsize=8.3, fontweight="bold", color="#115e59",
         bbox=dict(boxstyle="round,pad=0.25", fc="#f0fdfa", ec="#0f766e", lw=0.8, alpha=0.94))

# Separatrices
ax1.plot(sep_x, sep_y, color="#111827", lw=2.4, label="PTC boundary (baseline CD8⁺)", zorder=4)
ax1.plot(sep_vx, sep_vy, color="#2563eb", lw=2.1, ls="--", label="With CD8⁺ vaccine boost (1.4× b_E)", zorder=4)

# Regime dividers
ax1.axvline(m_bi_min, color="#7f1d1d", ls=":", lw=1.1, alpha=0.7)
if m_ec_min > 0:
    ax1.axvline(m_ec_min, color="#065f46", ls=":", lw=1.1, alpha=0.7)

# Panel B host markers
ax1.scatter([m_rep, m_rep, m_rep], [0.0, 1.1, 1.8],
            c=["#b91c1c", "#d97706", "#0f766e"], edgecolors="white", s=64, lw=1.2, zorder=6)
ax1.annotate("", xy=(m_rep, 1.72), xytext=(m_rep, 0.08),
             arrowprops=dict(arrowstyle="->", color="#111827", lw=1.4), zorder=5)

# Region labels
ax1.text(0.015, 2.88, "Always\nrebound",
         fontsize=8.0, fontweight="bold", color="#991b1b", ha="left", va="top")
ax1.text(0.22, 2.86, "Bistable PTC\n(debulking tips rebound → control)",
         fontsize=8.6, fontweight="bold", color="#065f46", ha="center", va="top")
if m_ec_min > 0:
    ax1.text(0.5*(m_ec_min + m_vals[-1]), 2.86, "Elite\ncontrol",
             fontsize=8.3, fontweight="bold", color="#065f46", ha="center", va="top")
ax1.text(0.18, 0.14, "Viral rebound (CTL exhaustion)",
         fontsize=8.5, fontweight="bold", color="#991b1b", ha="center", va="bottom")

ax1.set_xlim(m_vals[0], m_vals[-1])
ax1.set_ylim(0.0, 3.0)
ax1.set_xlabel("CD8⁺ CTL killing potency, m (mL · cell⁻¹ · day⁻¹)", fontsize=10, fontweight="bold")
ax1.set_ylabel("Pre-interruption reservoir debulking (log₁₀)", fontsize=10, fontweight="bold")
ax1.set_title("A. Conway–Perelson bistability: debulking vs. CD8⁺ control", fontsize=11, fontweight="bold", pad=10)
ax1.legend(loc="lower right", fontsize=8.1, framealpha=0.95, edgecolor="#d1d5db")

# Panel B: Trajectories at m_rep
ax2.set_facecolor("#ffffff")
for label, t_arr, V_arr, _, col, ls, lw in traj_results:
    ax2.plot(t_arr, np.maximum(V_arr, 1.0), color=col, ls=ls, lw=lw, label=label)

ax2.axhline(1000.0, color="#6b7280", ls=":", lw=1.2)
ax2.text(358, 1250, "RIO rebound cutoff (1,000 c/mL)", ha="right", va="bottom", fontsize=8.2, color="#4b5563")
ax2.axhline(50.0, color="#0f766e", ls=":", lw=1.1, alpha=0.85)
ax2.text(358, 36, "Clinical suppression (<50 c/mL)", ha="right", va="top", fontsize=8.2, color="#0f766e")

ax2.set_yscale("log")
ax2.set_xlim(0, 365)
ax2.set_ylim(1.0, 3.0e6)
ax2.set_xlabel("Days after stopping suppressive ART", fontsize=10, fontweight="bold")
ax2.set_ylabel("Plasma viral RNA (copies / mL)", fontsize=10, fontweight="bold")
ax2.set_title(f"B. Post-interruption trajectories (bistable host, m = {m_rep:.3f})", fontsize=11, fontweight="bold", pad=10)
ax2.legend(loc="center right", bbox_to_anchor=(0.98, 0.56), fontsize=8.2, framealpha=0.95, edgecolor="#d1d5db")
ax2.grid(True, which="major", alpha=0.25, color="#9ca3af")

fig.suptitle(
    "Can a 1.5–2.2 log CRISPR debulk enable functional cure? Conway–Perelson PTC model (teaching simulation)",
    fontsize=12.2, fontweight="bold", y=0.98, color="#111827"
)
fig.text(
    0.5, 0.01,
    "Illustrative ODE model adapted from Conway & Perelson (PNAS 2015); HIV-borrowed viral/CTL rates, NOT fitted to feline data. Assumes prior suppressive ART (unproven in chronic FIV). Not veterinary advice.",
    ha="center", fontsize=8.1, color="#4b5563", style="italic"
)

plt.tight_layout(rect=[0.0, 0.04, 1.0, 0.94])
out_path = "renders/20261220_functional_cure_bistability.png"
plt.savefig(out_path, dpi=180, facecolor=fig.get_facecolor())
print(f"\nSaved {out_path}")
