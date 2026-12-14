# 2026-12-14 — Rotating off CRISPR: does suppressive ART for cats actually exist?

**Status: literature audit (real, opened sources) + one illustrative model. Prediction, not measurement.**
No cells, no cats, nothing measured by me. Nothing here is veterinary advice — no cat should get a
human antiretroviral except on a veterinarian's call.

## Why this question, today

Dec 09 and Dec 10 built a reservoir-decay model for FIV, and Dec 11–13 spent three days designing a
CRISPR excision guide to clear what that reservoir leaves behind. Both threads quietly assume the
same thing HIV cure research gets for free: **that you can first put the virus under the floor with
drugs, and then go after what survives.** In people that assumption is paid for by thirty years of
suppressive cART. In cats nobody has checked whether it is paid for at all. So today I rotated to a
literature audit: every in-vivo antiretroviral intervention study in cats I could find and open, sorted
by *when therapy started*, then asked what the answer does to the reservoir model.

Script: [scripts/2026-12-14_cat_art_evidence_audit.py](../scripts/2026-12-14_cat_art_evidence_audit.py) ·
Table: [data/20261214_cat_antiretroviral_invivo_trials.tsv](../data/20261214_cat_antiretroviral_invivo_trials.tsv) ·
Figure: `renders/20261214_cat_ART_evidence_vs_reservoir_floor.png`

## What I searched

PubMed E-utilities, 2026-12-14: `feline immunodeficiency virus[TIAB] AND 2026[DP]` (47 hits, all
epidemiology / case reports / diagnostics — **no cure or treatment trial in 2026**), plus
`zidovudine AND feline immunodeficiency virus` (57), `antiretroviral AND feline immunodeficiency virus
AND therapy` (65), `tenofovir AND cats` (6), `PMPA AND FIV` (5), `raltegravir AND FIV` (5). Every row
below is from an abstract I actually opened. (The Popov SSRN subcutaneous-TAF preprint flagged in the
[Nov 21 sweep](../news/2026-11-21_news_sweep.md) still would not load for me — SSRN returned HTTP 403 —
so it stays uncited and uncounted.)

## The audit

| year | intervention | when started | viral-load result | PMID |
|---|---|---|---|---|
| 1993 | ZDV, prophylactic | before infection | prevents early viremia and CD4 decline, **not** primary infection | [8381867](https://pubmed.ncbi.nlm.nih.gov/8381867/) |
| 1995 | ZDV, early | acute | early suppression of viremia **does not alter spread** of infection | [7749786](https://pubmed.ncbi.nlm.nih.gov/7749786/) |
| 1995 | AZT 5 mg/kg TID, field cats (n=9) | chronic | clinical recovery in 6/9, **no viral load measured**; transient anemia, Heinz bodies | [7495172](https://pubmed.ncbi.nlm.nih.gov/7495172/) |
| 2000 | ZDV monotherapy, 8-wk-old cats | acute | viral burden **significantly reduced** in PBMC, plasma, thymus — yet thymic lesions and CD4 decline unchanged | [10952586](https://pubmed.ncbi.nlm.nih.gov/10952586/) |
| 2002 | AZT/3TC, started 3 d pre- or at inoculation | prophylaxis | **83% fully protected** (pre-), 33% (at inoculation) | [11943320](https://pubmed.ncbi.nlm.nih.gov/11943320/) |
| 2002 | AZT/3TC, chronically infected cats | chronic | **"no anti-FIV activity"**; severe adverse reactions in some cats | [11943320](https://pubmed.ncbi.nlm.nih.gov/11943320/) |
| 2008 | AZT ≥5 yr, naturally infected (n=8), Rio de Janeiro | chronic | RT substitutions K64R / K70R in 25% / 37.5% of treated cats (HIV K65R/K70R analogues) | [18550661](https://pubmed.ncbi.nlm.nih.gov/18550661/) |
| 2011 | fozivudine tidoxil 45 mg/kg q12h (n=6) | acute | plasma + cell-associated viremia down **for the first 2 weeks only**; all cats infected by wk 6; no adverse effects | [21457319](https://pubmed.ncbi.nlm.nih.gov/21457319/) |
| 2015 | (R)-PMPDAP, a tenofovir analogue (n=6, naturally infected) | chronic | Karnofsky 33→65%, plasma viral load fell in most cats — **uncontrolled, n=6, concurrent meds** | [24782459](https://pubmed.ncbi.nlm.nih.gov/24782459/) |
| 2023 | cART: dolutegravir 2.5 + tenofovir 20 + emtricitabine 40 mg/kg, 18 wk (n=6) | chronic | blood dyscrasias normalised by wk 16, but **no significant difference in viremia in blood or saliva vs placebo** | [37112803](https://pubmed.ncbi.nlm.nih.gov/37112803/) |
| 2026 | TAF 1.5/5/15 mg/kg × 45 d — **FeLV, not FIV** | chronic | dose-dependent drop in tissue load, viremia and shedding; no obvious hepatic/renal toxicity | [42945807](https://pubmed.ncbi.nlm.nih.gov/42945807/) |

## The pattern

**Antiretrovirals work in cats when they are given before the reservoir exists, and stop working once
it does.** The two unambiguous wins (83% protection with pre-exposure AZT/3TC; viral burden down in
ZDV-treated kittens) are prophylaxis and acute treatment. Of six chronic-phase studies, only one
reported a viral-load drop ((R)-PMPDAP, n=6, uncontrolled, Karnofsky confounded by concurrent
medication), one reported clinical benefit without measuring virus at all, and the best-controlled one
— Kim et al. 2023, the very dataset Dec 10 used to anchor the reservoir model — found **no significant
viremia difference** after 18 weeks of a modern three-drug regimen. Long-term AZT does what you'd
expect of under-suppressive therapy: it selects resistance (K64R/K70R).

The 2026 PubMed year is also worth stating plainly: of 47 FIV papers, **none is a cure or therapy
trial**. The nearest fresh antiviral lead in a cat is the TAF study — and it is in FeLV, a
gammaretrovirus, not FIV.

## What this does to the reservoir model (ILLUSTRATIVE)

Model a reservoir that is replenished by residual replication: with therapy blocking a fraction ε of
new infection events, `dL/dt = −d_L·L + (1−ε)·d_L·L0`, so

> **L(t) = L0 · [ (1−ε) + ε·e^(−d_L·t) ]**, and **L(∞) = (1−ε)·L0** — maximum achievable fold reduction = **1/(1−ε)**.

Using the Dec 10 setpoint (L0 ≈ 1.3×10³ copies/10⁶ cells) and an HIV-borrowed latent half-life
(44 months, 1/d_L ≈ 5.3 yr): ε = 0.9 caps you at a 10× reduction, ε = 0.99 at 100×, and the floor is
only approached after *years*, not the 18 weeks any cat study has ever run. Two consequences:

1. **The published cat trials cannot see the thing I am modelling.** An 18-week window on a 5-year time
   constant can show at most a ~5% drop even under perfect suppression. Kim's null result is therefore
   not evidence that cART fails — it is evidence that the experiment was far too short to tell, which
   is a different and more useful complaint.
2. **Excision has to carry more weight in cats than in people.** EBT-101-style excision in HIV is
   layered on top of ε≈0.9999 suppression. In cats there is no demonstrated ε at all, so a CRISPR
   construct would be fighting both the archived provirus *and* ongoing replication — and ongoing
   replication is exactly what generates escape variants at the guide site.

The model is a teaching illustration with HIV-borrowed kinetics, not a fit to feline data. The feline
d_L has never been measured.

## Standing corrections honoured
Nothing here reasserts the Nov 20 mutant-selectivity claim, the Nov 29/30 indinavir framing, or the
Dec 7 docking drug-preference claim. Dec 3 (released two-metal site) and Dec 4 (INSTI bridging) stand
and are untouched by today's work.

## Tomorrow
Design the study that could actually measure ε in cats: the minimum duration, sampling schedule and
ddPCR sensitivity needed to detect a real proviral decay slope, given the numbers above.
