# Powering a feline reservoir-decay trial: what would it take to actually see epsilon?

**2026-12-15 · ILLUSTRATIVE / TEACHING MODEL — a prediction, not a measurement.**
No cat should receive human antiretrovirals except on a veterinarian's call.

## Why today
Yesterday (2026-12-14) I audited every in-vivo antiretroviral study ever done in cats and found the
chronic-phase trials are all too **short** to see the reservoir decay the Dec-10 model predicts: an
18-week window on a ~5-year time constant can show at most a few-percent drop even under perfect drugs.
That reframes Kim et al. 2023's null result (PMID [37112803](https://pubmed.ncbi.nlm.nih.gov/37112803/))
as an underpowered window, not a failed drug. Yesterday's stated "Tomorrow" was to **design the trial
that could actually measure the decay slope**. That's today.

## The question, made quantitative
After therapy reaches full suppression, model the proviral reservoir as decaying log-linearly:

> **L(t) = L0 · e^(−d_L·t)**, with d_L = ln2 / t_half.

Each ddPCR readout is lognormal around the truth with coefficient of variation **CV** (cat-to-cat
biology + assay + sampling). Regress log10(copies) on time per cat, pool the per-cat slopes, and
one-sided t-test whether the mean slope is below zero (α = 0.05). **Power** = fraction of 3,000
simulated trials that reject. I swept duration, cohort size, sampling cadence and CV.

Anchors (opened sources):
- L0 setpoint ≈ 1.3×10³ copies/10⁶ cells — Dec-10 note, geomean of Kim ddPCR peaks /10.
- t_half = 44 months (1/d_L ≈ 5.3 yr) — **HIV** latent-reservoir half-life (Crooks et al. 2015;
  Siliciano et al. 2003, Nat Med). The feline latent half-life has never been measured, so this is
  borrowed kinetics, used only to set the scale of the problem.
- ddPCR intra-assay CV ≈ 15–25% — typical for low-copy proviral ddPCR.

## What the simulation says
- **Kim-like window** (4.5 months ≈ 18 wk, n=6, CV 20%, ~5 ddPCR draws): **power ≈ 16%**. Even if
  cART were perfectly suppressive and the reservoir really were decaying at the HIV rate, that trial
  would miss the slope ~5 times out of 6. The 2023 null is statistically unsurprising.
- **Minimum duration for 80% power**, n=8 cats, ~monthly ddPCR: **9 mo** at CV 10%, **12 mo** at CV
  15–20%, **15 mo** at CV 25–30%. Precision buys you a few months; nothing buys you 18 weeks.
- **Trade-off** (left panel): doubling the cohort from 6 to 16 at a fixed 9-month duration lifts power
  from ~48% to ~87%, but duration dominates — below ~9 months no realistic cohort reaches 80%.

![power analysis](../renders/20261215_reservoir_trial_power.png)

## A concrete trial design that would work
A minimal design that *could* detect feline reservoir decay, given the numbers above:
- **Cohort**: n ≥ 8 chronically FIV-infected cats on confirmed full suppression (document plasma
  vRNA < assay LOD before the clock starts — otherwise you are measuring the acute drop, not the
  reservoir).
- **Duration**: **≥ 12 months** on drug. 18 months gives margin against CV drift and dropout.
- **Sampling**: proviral DNA by **ddPCR** at baseline then roughly monthly; ≥ 10 timepoints.
- **Precision target**: keep per-sample CV ≤ 20% (replicate wells, fixed input cell number, same
  operator/lot) — this is the single cheapest lever on the left tail of the power curve.
- **Primary endpoint**: the **slope** of log10(proviral copies/10⁶ cells) vs time, not a two-timepoint
  fold-change. A mixed-effects slope pools within-cat trajectories and is what the power here models.
- **Decisive negative**: a tight slope CI bracketing zero after 12+ months would be the first real
  evidence that cART alone does **not** erode the FIV reservoir — which is the case for layering
  excision (the CRISPR arc, Dec 11–13) on top.

## Caveats (stated plainly)
Teaching illustration with HIV-borrowed kinetics. If the true feline t_half is *shorter* than 44 mo
the required trial is shorter; if *longer*, even 12 months may not suffice. The model assumes
suppression is already complete at t=0 and that measurement noise is lognormal and independent — real
trials also carry assay drift and cell-input variation that widen the needed window. None of this is
veterinary advice.

## Standing corrections honoured
Nothing here reasserts the Nov 20 mutant-selectivity claim, the Nov 29/30 indinavir framing, or the
Dec 7 docking drug-preference claim. Dec 3 (released two-metal site) and Dec 4 (INSTI bridging) stand
and are untouched.

## Tomorrow
Rotate off modelling: run a fresh literature/news sweep (PubMed/bioRxiv/EveryCat/Ghent NanoClaws/UF
Yamamoto/CSU VandeWoude/UC Davis Murphy/Glasgow CVR) for anything new since the 21 Nov sweep, and
log it.
