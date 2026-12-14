#!/usr/bin/env python3
"""
2026-12-14 - Audit of in-vivo antiretroviral trials in cats, and what they
imply for the reservoir model built on 2026-12-09 / 2026-12-10.

Part 1 is a literature table. Every row was read as a real PubMed abstract
(PMIDs given) on 2026-12-14. Nothing here was measured by me.

Part 2 is an ILLUSTRATIVE reservoir model (prediction, not measurement):
if antiretroviral therapy only blocks a fraction eps of new infection
events, the reservoir cannot fall below a floor (1 - eps) * L0, no matter
how long therapy runs. Max achievable fold reduction = 1 / (1 - eps).

No cat should receive human antiretrovirals except on a veterinarian's call.
"""
from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT_PNG = ROOT / "renders" / "20261214_cat_ART_evidence_vs_reservoir_floor.png"
OUT_TSV = ROOT / "data" / "20261214_cat_antiretroviral_invivo_trials.tsv"

# ---------------------------------------------------------------------------
# Part 1. In-vivo antiretroviral studies in cats (abstracts opened 2026-12-14)
# phase: prophylaxis | acute | chronic
# effect: suppression seen (1) / none-or-not-vs-control (0)
# ---------------------------------------------------------------------------
TRIALS = [
    # year, drug, phase, n_treated, viral-load outcome, suppressed?, pmid
    (1993, "ZDV (AZT), prophylactic", "prophylaxis", 0,
     "prevents early viremia and CD4 decline, not primary infection", 1, "8381867"),
    (1995, "AZT, field cats, 5 mg/kg TID", "chronic", 9,
     "clinical recovery 6/9; no viral load measured; anemia/Heinz bodies", 0, "7495172"),
    (1995, "ZDV, early", "acute", None,
     "early suppression of viremia does not alter spread of infection", 1, "7749786"),
    (2000, "ZDV monotherapy, 8-wk-old cats", "acute", None,
     "viral burden significantly reduced in PBMC, plasma, thymus; thymic lesions and CD4 decline unchanged",
     1, "10952586"),
    (2002, "AZT/3TC, pre/at inoculation", "prophylaxis", 12,
     "83% fully protected when started 3 d pre-inoculation; 33% at inoculation", 1, "11943320"),
    (2002, "AZT/3TC, chronically infected", "chronic", None,
     "no anti-FIV activity; severe adverse reactions in some cats", 0, "11943320"),
    (2008, "AZT >5 yr, naturally infected", "chronic", 8,
     "K64R / K70R RT substitutions in 25% / 37.5% of treated cats (resistance signature)",
     0, "18550661"),
    (2011, "Fozivudine tidoxil 45 mg/kg q12h", "acute", 6,
     "plasma and cell-associated viremia down for first 2 wk only; all cats infected by wk 6; no adverse effects",
     1, "21457319"),
    (2015, "(R)-PMPDAP (tenofovir analogue)", "chronic", 6,
     "Karnofsky 33%->65%, plasma viral load fell in most cats; uncontrolled, n=6, concurrent meds",
     1, "24782459"),
    (2023, "cART: DTG 2.5 + TFV 20 + FTC 40 mg/kg, 18 wk", "chronic", 6,
     "blood dyscrasias normalised by wk 16, BUT no significant difference in viremia in blood or saliva vs placebo",
     0, "37112803"),
    (2026, "TAF 1.5/5/15 mg/kg x45 d (FeLV, not FIV)", "chronic", None,
     "dose-dependent drop in tissue viral load, viremia and shedding; no obvious hepatic/renal toxicity",
     1, "42945807"),
]

# ---------------------------------------------------------------------------
# Part 2. Residual-replication floor (ILLUSTRATIVE)
# dL/dt = -dL*L + (1-eps)*s0, with s0 = dL*L0 so that eps=0 is flat.
# => L(t) = L0 * [ (1-eps) + eps*exp(-dL*t) ];  L(inf) = (1-eps)*L0
# ---------------------------------------------------------------------------
L0 = 1.3e3            # chronic blood provirus setpoint, copies/1e6 cells (2026-12-10 anchor)
HL_DAYS = 44.0 / 12.0 * 365.25   # HIV latent-pool half-life borrow (~3.7 yr)
DL = math.log(2) / HL_DAYS
EPS = [0.0, 0.50, 0.90, 0.99, 0.999]


def traj(eps: float, days: np.ndarray) -> np.ndarray:
    return L0 * ((1 - eps) + eps * np.exp(-DL * days))


def main() -> None:
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_TSV.open("w") as fh:
        fh.write("year\tintervention\tphase\tn_treated\toutcome\tsuppression_reported\tpmid\turl\n")
        for yr, drug, phase, n, out, sup, pmid in TRIALS:
            fh.write(f"{yr}\t{drug}\t{phase}\t{n if n is not None else 'NR'}\t{out}\t{sup}\t"
                     f"{pmid}\thttps://pubmed.ncbi.nlm.nih.gov/{pmid}/\n")

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.6), constrained_layout=True)

    # --- Panel A: evidence strip ---
    ax = axes[0]
    phase_y = {"prophylaxis": 2, "acute": 1, "chronic": 0}
    for k, (yr, drug, phase, n, out, sup, pmid) in enumerate(TRIALS):
        felv = "FeLV" in drug
        ax.scatter(yr, phase_y[phase],
                   s=170,
                   marker="o" if sup else "X",
                   color="white" if felv else ("#27ae60" if sup else "#c0392b"),
                   edgecolor="#27ae60" if felv else "k", linewidth=1.4 if felv else 0.6,
                   zorder=3)
        dy = (16, -24, 30, -38)[k % 4]
        ax.annotate(drug.split(",")[0], (yr, phase_y[phase]),
                    textcoords="offset points", xytext=(0, dy),
                    ha="center", fontsize=7.0,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color="#95a5a6"))
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["chronic\n(treat an infected cat)", "acute\n(start at/just after infection)",
                        "prophylaxis\n(start before infection)"], fontsize=8)
    ax.set_xlabel("Publication year")
    ax.set_ylim(-0.9, 2.9)
    ax.set_xlim(1990, 2029)
    ax.grid(True, axis="x", alpha=0.3)
    ax.set_title("A. Every in-vivo antiretroviral study in cats I could open\n"
                 "circle = viral-load suppression reported, X = none vs control",
                 fontsize=10)
    ax.axhspan(-0.9, 0.5, color="#c0392b", alpha=0.06)

    # --- Panel B: reservoir floor ---
    ax = axes[1]
    days = np.linspace(0, 20 * 365.25, 900)
    colors = ["#7f8c8d", "#2980b9", "#8e44ad", "#e67e22", "#27ae60"]
    for eps, c in zip(EPS, colors):
        y = traj(eps, days)
        ax.semilogy(days / 365.25, y, lw=2.1, color=c,
                    label=f"ART blocks {eps*100:g}% of new infections -> floor {1/(1-eps) if eps<1 else float('inf'):.0f}x")
    ax.axvspan(0, 18 * 7 / 365.25, color="#bdc3c7", alpha=0.35,
               label="Kim 2023 cART window (18 wk)")
    ax.annotate("open circle in panel A = FeLV, not FIV", (0.02, 0.02), xycoords="axes fraction", fontsize=6.5, color="#7f8c8d")
    ax.set_xlabel("Years of uninterrupted therapy (simulation)")
    ax.set_ylabel("Blood proviral DNA (copies / 1e6 cells)")
    ax.set_ylim(0.5, 3e3)
    ax.set_xlim(0, 20)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.4, loc="lower left")
    ax.set_title("B. ILLUSTRATIVE: the reservoir floor set by residual replication\n"
                 "max fold reduction = 1/(1-efficacy); kinetics borrowed from HIV",
                 fontsize=10)

    fig.suptitle("Cats have never been shown to be durably virally suppressed on ART\n"
                 "Literature audit (PubMed, opened 2026-12-14) + illustrative model. "
                 "Not veterinary advice.", fontsize=11)
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=160)
    print("Wrote", OUT_PNG)
    print("Wrote", OUT_TSV)

    n_chronic = sum(1 for t in TRIALS if t[2] == "chronic")
    n_chronic_sup = sum(1 for t in TRIALS if t[2] == "chronic" and t[5] == 1)
    print(f"chronic-phase studies: {n_chronic}, reporting suppression: {n_chronic_sup}")
    for eps in EPS:
        print(f"eps={eps:<6} floor={(1-eps)*L0:9.2f} copies/1e6 cells  max fold={1/(1-eps) if eps<1 else float('inf'):.1f}")
    # time to get within 10% of floor
    print(f"time constant 1/dL = {1/DL/365.25:.2f} yr (HIV latent half-life borrow)")


if __name__ == "__main__":
    main()
