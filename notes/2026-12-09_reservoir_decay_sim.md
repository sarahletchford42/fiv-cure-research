# 2026-12-09 - Why cART alone can't clear FIV, and what latency reversal would add (simulation)

**Rotation:** switched from the docking/structure arc to a quantitative dynamics model.

## Motivation (real data)
Kim et al., *Combination Antiretroviral Therapy and Immunophenotype of Feline Immunodeficiency Virus*, Viruses 2023 - PMC10146003 / PubMed 37112803. Experimentally FIV-infected cats on 18 weeks of cART (dolutegravir 2.5 mg/kg + tenofovir 20 mg/kg + emtricitabine 40 mg/kg daily) had **blood counts normalise but no significant drop in plasma or salivary viremia**. Follow-up: PMC11112254. This is the classic signature of a drug-suppressible active infection sitting on top of a persistent latent reservoir.

## Model (ILLUSTRATIVE - not fitted to FIV data)
Standard 4-compartment viral-dynamics ODEs (target cells T, productively infected I, latent reservoir L, free virus V), RK4 integration, parameters adapted from HIV literature (Perelson et al., Nature 1997, 387:188 for plasma decay phases; Siliciano et al., Nat Med 2003, 9:727 for a ~44-month reservoir half-life). Cat-specific rates are unknown, so this is a teaching model, not a prediction.

Three scenarios over 3 simulated years after setpoint:
1. No treatment
2. cART (95% block of new infection via RT/integrase inhibition)
3. cART + latency-reversing agent ("shock", 25x reactivation) with a modest immune "kill" boost

## Result
- cART crashes **plasma virus** within days (first/second-phase decay) in every treated arm - matching the fact that the real problem isn't suppressing active replication.
- The **latent reservoir** is the bottleneck: under cART-only it decays with a half-life of ~1.3 yr *in this toy model* (real HIV is ~3.7 yr), so clearance takes many years to decades.
- Adding latency reversal collapses the modelled reservoir half-life to ~0.07 yr - the quantitative rationale behind "shock-and-kill."

Chart: `renders/20261209_FIV_reservoir_decay_sim.png`. Script: `scripts/20261209_reservoir_decay_sim.py`.

## Caveats
Numbers are arbitrary-unit illustrations to show *shape*, not FIV magnitudes. No FIV latency-reversing agent has been validated in vivo; UC Davis (Brian Murphy) is the feline latency reference. Nothing here is a treatment recommendation - no cat should receive human antiretrovirals except on a veterinarian's call.

## Tomorrow
Ground the reservoir numbers: pull the actual proviral-load (ddPCR) values from the Kim et al. FIV cART paper and the follow-up, and re-anchor the decay model to real feline proviral DNA measurements instead of HIV-borrowed rates.
