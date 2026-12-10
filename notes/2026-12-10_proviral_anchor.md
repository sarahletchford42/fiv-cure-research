# 10 Dec 2026 — Re-anchoring the reservoir model to Kim ddPCR and Murphy latency

**Status:** illustrative / teaching model — **not a fit**, not a measured result, not a treatment recommendation.  
**No cat should receive human antiretrovirals without a veterinarian.**

Yesterday's 4-compartment sim ([notes/2026-12-09_reservoir_decay_sim.md](2026-12-09_reservoir_decay_sim.md)) borrowed HIV rates (Perelson / Siliciano). Today's step does what that write-up promised for "tomorrow": pull the actual feline numbers from opened papers and ask what they force the model to look like.

## Sources opened today

1. **Kim et al.** — *Combination Antiretroviral Therapy and Immunophenotype of Feline Immunodeficiency Virus.* Viruses. 2023;15(4):822.  
   https://pmc.ncbi.nlm.nih.gov/articles/PMC10146003/ · PMID [37112803](https://pubmed.ncbi.nlm.nih.gov/37112803) · DOI [10.3390/v15040822](https://doi.org/10.3390/v15040822)  
   CSU / OSU collaboration (VandeWoude, Miller). Experimental FIV-C (c36) in SPF cats. cART = **dolutegravir 2.5 mg/kg + tenofovir DF 20 mg/kg + emtricitabine 40 mg/kg**, SC daily, **weeks 5–24** post-inoculation (~**19 weeks** on drug). Viral RNA and proviral DNA by **ddPCR**.

2. **Murphy et al.** — *Transcriptional regulation of latent feline immunodeficiency virus in peripheral CD4+ T-lymphocytes.* Viruses. 2012;4(5):878.  
   PMID [22754653](https://pubmed.ncbi.nlm.nih.gov/22754653) · https://pubmed.ncbi.nlm.nih.gov/22754653/  
   UC Davis latency reference: FIV establishes latent infection in peripheral CD4+ T-cells ~8 months post inoculation; ~**1 infected cell per ~10³ CD4+ T-cells**, ~1 DNA copy/cell; **~1 in 10** proviral copies capable of transcription → ~**90%** of measured provirus is transcriptionally silent. Chromatin marks match HIV latency.

## What Kim actually measured (blood)

From Results §3.2 and the Abstract (opened on PMC):

| Quantity | cART arm (mean) | Placebo arm (mean) | Timing |
|---|---|---|---|
| Blood viral RNA | 3.38 × 10⁷ copies/mL | 1.08 × 10⁷ copies/mL | Peak, week 2 |
| Blood proviral DNA | 3.26 × 10⁵ copies / 10⁶ cells | 4.94 × 10⁴ copies / 10⁶ cells | Peak, week 2 |
| After the peak | Both arms decline; **not significantly different** between cART and placebo for blood RNA or provirus over the study (Table S1) | | through week 24+ |

cART **normalised neutrophils by week 16** (placebo stayed neutropenic) and partially restored oral Th17 — clinical benefit without a significant blood-viremia advantage under this regimen. Discussion notes TDF/FTC plasma pharmacokinetics may have been inadequate for intracellular antiviral activity in cats; DTG was the most stable of the three.

We did **not** digitise every spline point from Figure 3. Peak magnitudes + the published null (no cART-vs-placebo difference in blood provirus) are the anchors.

## What that forces on a decay model

Starting "chronic" setpoint for teaching (order of magnitude only):

```
setpoint ≈ √(3.26e5 × 4.94e4) / 10  ≈ 1.3 × 10⁴ copies / 10⁶ cells
```

(geometric mean of the two peak arms, then a ~10× post-peak drop that both arms show — not a fitted chronic value).

Murphy split at that setpoint:

- Silent pool ≈ 90% → ~1.1 × 10⁴ / 10⁶ cells  
- Transcriptionally competent ≈ 10% → ~1.3 × 10³ / 10⁶ cells  

Three total-provirus decay laws over 3 simulated years (Panel A):

1. **HIV-like Siliciano borrow** — half-life ≈ 3.7 yr → only ~1.07× drop in the 19-week Kim window.  
2. **Soft Kim detectability bound** — half-life = 19 weeks (exactly a 2× drop in the treatment window). Anything much faster than this, driven by cART, would have been hard to miss as a cART-vs-placebo separation if cART were clearing DNA.  
3. **No measurable drug-driven decay** — half-life ≈ 20 yr → essentially flat over 19 weeks (~1.01×), matching "no significant difference" under this regimen.

Panel B keeps the Murphy 90/10 split and overlays a **hypothetical** latency-reversing "shock" on the silent pool (25× teaching multiplier). There is **no validated feline LRA**; this arm is labelled teaching-only.

## Result (shape, not a prediction)

- Yesterday's qualitative punchline still stands: **free virus is not the bottleneck; the DNA reservoir is**.  
- What changes: under the **actual Kim regimen**, the data do not support a fast, cART-driven collapse of blood proviral DNA. The HIV-borrowed 3.7-year half-life is already almost flat over 19 weeks; the Kim null is consistent with that, or with even slower / no drug-driven DNA decay.  
- The clinical wins in Kim (neutrophils, Th17) can coexist with a stubborn DNA reservoir — exactly the HIV-cure problem, now with feline numbers attached.  
- Any cure-class strategy still needs something beyond this cART: latency reversal, excision, bnAbs, or a better intracellular regimen — and those remain hypothetical for cats.

Chart: `renders/20261210_FIV_proviral_anchor.png`  
Script: `scripts/20261210_proviral_anchor.py`

## Caveats

- Not a nonlinear fit to Kim Figure 3; peaks + null result only.  
- Setpoint scaling (/10 after peak) is a modelling choice, not a published chronic mean.  
- Kim treated from acute week 5, not from an established latent set-point like Murphy's ~8-month latency.  
- Soft "19-week HL" bound is a detectability argument, not a measured half-life.  
- Shock arm is invented for illustration.  
- Standing corrections unchanged: Nov 20 mutant selectivity failure; Nov 29/30 indinavir / 4PA1; Dec 7 docking drug-preference retraction. Dec 3 two-metal site and Dec 4 INSTI bridging still stand.

## Tomorrow

Literature / help day: map who is actively funding or running FIV cure-adjacent work right now (EveryCat Health Foundation RFPs, End FIV / Glasgow CVR NanoClaws follow-ups, UC Davis Murphy lab latency tools) and list one concrete contact or grant the user could watch or support — with links, no cold-emailing anyone on her behalf.
