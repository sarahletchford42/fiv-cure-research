#!/usr/bin/env python3
"""
FIV reservoir re-anchoring (ILLUSTRATIVE / TEACHING MODEL).
Date: 2026-12-10

Yesterday (2026-12-09) we ran a 4-compartment viral-dynamics toy model with
HIV-borrowed rates. Today's job: ground the numbers in real feline
measurements from opened sources, then re-run a simpler two-pool
proviral-DNA model that respects what was actually measured.

Anchors (opened sources, cited in the companion write-up):
  Kim et al., Viruses 2023, 15(4):822. PMC10146003 / PMID 37112803
    - cART: DTG 2.5 mg/kg + TDF 20 mg/kg + FTC 40 mg/kg SC daily,
      weeks 5-24 post FIV-C inoculation (~19 weeks on drug).
    - Peak blood viral RNA ~ week 2: ~3.4e7 copies/mL (cART arm),
      ~1.1e7 (placebo).
    - Peak blood proviral DNA ~ week 2: ~3.3e5 copies / 10^6 cells (cART),
      ~4.9e4 (placebo).
    - Blood viral RNA and proviral DNA declined after the peak in BOTH
      arms and were NOT significantly different between cART and placebo
      over the study (Table S1 / Results 3.2). cART did NOT suppress
      blood viremia relative to placebo in this regimen.
  Murphy et al., Viruses 2012, 4(5):878. PMID 22754653
    - Latency in peripheral CD4+ T-cells ~8 months post inoculation.
    - ~1 infected cell per ~10^3 CD4+ T-cells; ~1 DNA copy/cell.
    - ~1 in 10 proviral copies capable of transcription
      -> ~90% of measured provirus is transcriptionally silent.

THIS IS NOT A FIT. We do not digitise every point from Figure 3.
We use the published peak magnitudes and the published null result
(no cART-vs-placebo difference in blood provirus) to set:
  (a) starting reservoir size at chronic-ish setpoint, and
  (b) an upper bound on detectable decay under this cART over 19 weeks.

No cat should receive human antiretrovirals except on a veterinarian's call.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[1] / "renders" / "20261210_FIV_proviral_anchor.png"

# ---- Anchors from Kim et al. 2023 (order-of-magnitude means at peak) ----
KIM_PEAK_PROV_CART = 3.26e5  # copies / 10^6 cells, cART arm, week 2
KIM_PEAK_PROV_PLAC = 4.94e4  # copies / 10^6 cells, placebo arm, week 2
KIM_TREAT_WEEKS = 19  # week 5 -> week 24
KIM_TREAT_DAYS = KIM_TREAT_WEEKS * 7

# Murphy 2012 latency composition
MURPHY_TX_FRACTION = 0.1  # ~1/10 transcriptionally competent
MURPHY_SILENT = 1.0 - MURPHY_TX_FRACTION

# Starting setpoint: geometric mean of the two published peak arms, then
# drop ~10x to a "chronic" blood-provirus level (Kim reports post-peak
# decline in BOTH arms; we do not claim a fitted chronic value).
SETPOINT_PROV = math.sqrt(KIM_PEAK_PROV_CART * KIM_PEAK_PROV_PLAC) / 10.0

# HIV Siliciano-like latent half-life for contrast (~44 months)
HIV_HL_YEARS = 44.0 / 12.0
HIV_DL = math.log(2) / (HIV_HL_YEARS * 365.25)  # per day

# Soft lower bound: a 2-fold drop in 19 weeks would be the smallest
# cART-driven separation one might expect to notice. HL = 19 weeks.
BOUND_HL_DAYS = float(KIM_TREAT_DAYS)
BOUND_DL = math.log(2) / BOUND_HL_DAYS

# Essentially flat over the Kim window (HL ~ 20 yr)
FLAT_DL = math.log(2) / (20 * 365.25)


def exponential_decay(L0: float, dL: float, days: np.ndarray) -> np.ndarray:
    return L0 * np.exp(-dL * days)


def main() -> None:
    years = 3.0
    days = np.linspace(0, years * 365.25, 800)
    L0 = SETPOINT_PROV
    L0_silent = L0 * MURPHY_SILENT
    L0_activeish = L0 * MURPHY_TX_FRACTION

    L_hiv = exponential_decay(L0, HIV_DL, days)
    L_bound = exponential_decay(L0, BOUND_DL, days)
    L_flat = exponential_decay(L0, FLAT_DL, days)

    # Hypothetical LRA that reactivates the silent pool aggressively
    # (teaching multiplier only — no validated feline LRA).
    shock_mult = 25.0
    dL_shock = BOUND_DL * shock_mult
    L_shock_silent = exponential_decay(L0_silent, dL_shock, days)
    L_shock_total = L_shock_silent + exponential_decay(L0_activeish, BOUND_DL, days)

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.8), constrained_layout=True)

    ax = axes[0]
    ax.semilogy(days / 365.25, L_hiv, color="#c0392b", lw=2.2,
                label="HIV-like HL ~ 3.7 yr (Siliciano borrow)")
    ax.semilogy(days / 365.25, L_bound, color="#2980b9", lw=2.2,
                label="Soft Kim bound: HL = 19 wk (2x in treatment window)")
    ax.semilogy(days / 365.25, L_flat, color="#27ae60", lw=2.2,
                label="No measurable drug-driven decay (HL ~ 20 yr)")
    ax.axvspan(0, KIM_TREAT_DAYS / 365.25, color="#bdc3c7", alpha=0.35,
               label="Kim cART window (19 wk)")
    ax.axhline(L0, color="#7f8c8d", ls=":", lw=1,
               label=f"setpoint ~ {L0:.1e} / 1e6 cells")
    ax.set_xlabel("Years after chronic setpoint (simulation)")
    ax.set_ylabel("Blood proviral DNA\n(copies / 1e6 cells)")
    ax.set_title("A. Re-anchored total-provirus decay laws")
    ax.set_xlim(0, years)
    ax.set_ylim(1e1, 1e5)
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(True, which="both", alpha=0.3)

    ax = axes[1]
    ax.semilogy(days / 365.25, np.full_like(days, L0_silent), color="#8e44ad",
                lw=1.5, ls="--",
                label=f"Silent pool at t=0 (~{MURPHY_SILENT*100:.0f}% of setpoint)")
    ax.semilogy(days / 365.25, np.full_like(days, L0_activeish), color="#e67e22",
                lw=1.5, ls="--",
                label=f"Tx-competent pool at t=0 (~{MURPHY_TX_FRACTION*100:.0f}%)")
    ax.semilogy(days / 365.25, L_flat, color="#27ae60", lw=2.0,
                label="Total under no drug-driven decay")
    ax.semilogy(days / 365.25, L_shock_total, color="#c0392b", lw=2.2,
                label="Hypothetical LRA on silent pool (teaching only)")
    ax.axvspan(0, KIM_TREAT_DAYS / 365.25, color="#bdc3c7", alpha=0.35)
    ax.set_xlabel("Years after chronic setpoint (simulation)")
    ax.set_ylabel("Proviral DNA\n(copies / 1e6 cells)")
    ax.set_title("B. Murphy ~90% silent split + shock illustration")
    ax.set_xlim(0, years)
    ax.set_ylim(1e1, 1e5)
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(True, which="both", alpha=0.3)

    fig.suptitle(
        "FIV blood-provirus anchor (ILLUSTRATIVE — not a fit to Kim Figure 3)\n"
        "Kim et al. Viruses 2023 PMC10146003 · Murphy et al. Viruses 2012 PMID 22754653",
        fontsize=11,
    )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=160)
    print(f"Wrote {OUT}")
    print(f"SETPOINT_PROV ~ {SETPOINT_PROV:.3e} copies/1e6 cells")
    print(f"silent~{L0_silent:.3e}  tx~{L0_activeish:.3e}")
    print(f"HIV HL years={HIV_HL_YEARS:.2f}  Kim-bound HL days={BOUND_HL_DAYS}")
    for name, arr in [("hiv", L_hiv), ("bound", L_bound), ("flat", L_flat)]:
        i_ix = int(np.searchsorted(days, KIM_TREAT_DAYS))
        print(f"  {name}: L(0)={arr[0]:.3e}  L(19wk)={arr[i_ix]:.3e}  fold={arr[0]/arr[i_ix]:.2f}")


if __name__ == "__main__":
    main()
