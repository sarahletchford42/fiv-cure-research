# 17 Dec 2026 — Editing efficiency is cheap; delivery is the wall

**Status:** illustrative / teaching simulation — a **prediction, not a measurement**, not a fit to feline data, not a treatment recommendation. **No cat should receive any experimental therapy or human drug without a veterinarian.**

## Today's step

The last stretch built the two halves of a CRISPR-excision cure story separately: the **conserved dual-LTR excision guides** (an EBT-101–style single-construct, two-cut strategy — [Dec 11](2026-12-11_ltr_crispr_excision.md), [Dec 12](2026-12-12_sacas9_pam_rescan.md), [Dec 13](2026-12-13_ltr_annotation.md)) and the **reservoir model** anchored to Kim 2023 ddPCR and Murphy 2012 latency ([Dec 9](2026-12-09_reservoir_decay_sim.md), [Dec 10](2026-12-10_proviral_anchor.md), [Dec 15](2026-12-15_reservoir_trial_power.md)). Today I joined them into one question a translational team actually has to answer: **how good does in-vivo excision have to be — per-cell editing AND delivery reach — to sterilize the FIV reservoir within a cat's life, and which of those two knobs is the binding constraint?**

Script: [`scripts/20261217_crispr_excision_delivery_wall.py`](../scripts/20261217_crispr_excision_delivery_wall.py) · figure: [`renders/20261217_crispr_excision_delivery_wall.png`](../renders/20261217_crispr_excision_delivery_wall.png)

## The toy model (all parameters labelled; feline rates borrowed or order-of-magnitude)

- **Reservoir size.** Dec-10 anchor: ~1.3 × 10⁴ proviral copies per 10⁶ CD4⁺ cells. Teaching estimate of total CD4⁺ T-cells in a ~4 kg cat ≈ 1 × 10¹⁰ (human ~2 × 10¹¹ scaled ~17× by body mass). → initial latent reservoir **N₀ ≈ 1.3 × 10⁸ infected cells ≈ 8.1 logs** to clear to <1 copy.
- **Natural latent decay** between doses: half-life 44 months (Siliciano 2003, **HIV-borrowed** — the feline latent half-life has never been measured). Dec-10 already showed this is nearly flat on the Kim timescale, so it does little heavy lifting here.
- **Excision intervention**, dosed every 3 months (quarterly). Each dose reaches a fraction **f** of reservoir cells (**delivery / biodistribution**) and excises with per-reached-cell probability **ε** (**editing efficiency**). Effective per-dose clearance = f·ε; survivors per dose = (1 − f·ε). Reach is treated as re-randomised each dose (optimistic — see caveat).
- **Sanctuary term** (Panel B): a fraction **s** of the reservoir sits in delivery-inaccessible sites (gut-associated lymphoid tissue, CNS, bone marrow — the usual HIV sanctuaries). That fraction is never exposed to the editor and sets a hard floor at s·N₀.

## What the numbers say

**Panel A — time to clear (sanctuary = 0).** Quarterly doses, years to drop below 1 copy across the (delivery f, editing ε) plane:

| Scenario | Result |
|---|---|
| 90% reach × 90% edit (optimistic) | 11 doses / **2.8 yr** |
| 95% reach × 70% edit (broad reach, modest editor) | 17 doses / **4.2 yr** |
| 50% reach × 90% edit | 29 doses / **7.2 yr** |
| 30% reach × 95% edit (AAV-like biodistribution) | 49 doses / **12.2 yr** |
| 10% reach × 99% edit (near-perfect editor, poor reach) | **never within 15 yr** |

To clear 8.1 logs in ~8 doses (~2 years) needs an **effective per-dose clearance of ~0.90** (f·ε ≈ 0.90). The white frontier in Panel A is the cat-lifespan (15-yr) line: it is **almost vertical at low f and almost flat at high f** — once editing is good enough (ε ≳ 70–80%), pushing it higher barely moves the frontier, while **delivery reach moves it a lot**. The near-perfect-editor / poor-reach row never finishes. Editing efficiency is the cheap knob; delivery is the expensive one.

**Panel B — the delivery wall.** Even with per-dose clearance = 1 among reached cells, any reservoir in a sanctuary compartment survives. Because N₀ ≈ 1.3 × 10⁸, a sanctuary fraction as small as **s ≈ 8 × 10⁻⁹** already leaves ≥1 residual provirus. Realistic tissue-sanctuary fractions (10⁻³–10⁻¹) leave **10⁵–10⁷ residual cells** no matter how good the editor is. This is the feline restatement of why **EBT-101 did not sterilize in the first HIV trial** (Excision BioTherapeutics, 2024) — the cuts worked where the AAV went; the virus rebounded from where it didn't.

## Takeaways (shape, not a forecast)

1. **Reframes the whole excision program.** The headline metric for an FIV excision therapy should not be in-vitro editing % (easy to make look great); it should be **in-vivo biodistribution across lymphoid + sanctuary tissue**. A 99%-efficient editor that reaches 10% of the reservoir never cures; a 70%-efficient editor that reaches 95% does so in ~4 years.
2. **This is why NanoClaws-type targeting matters.** The Dec-16 sweep noted Van Cleemput's CD134-directed delivery (FWO NanoClaws). A CD134/CD4-tropic LNP or VLP that raises **f** is worth more to this model than any further gain in **ε** — delivery is the frontier-moving variable.
3. **Sterilizing cure vs functional control.** Panel B says a true last-provirus cure likely needs excision **plus** something that handles the sanctuary residual (a bnAb, a latency-reset, or lifelong containment). A realistic near-term goal is deep reduction + immune control, not sterilization — the HIV-field consensus, now with feline arithmetic attached.

## Caveats (honest limits)

- N₀, the CD4 pool, and sanctuary fractions are **order-of-magnitude teaching values**, not feline measurements. The 44-month half-life is HIV-borrowed.
- Reach is modelled as re-randomised each dose; correlated biodistribution (the same cells always reached) would make the delivery wall **worse**, not better, so the Panel-A times are optimistic.
- No model of editing-induced indels that leave a replication-competent but uncut provirus, nor of off-target effects — both would raise the bar further.
- Nothing here is a protocol. No cat should receive any experimental agent outside a veterinarian-run study.

## Tomorrow

Stress-test caveat #2: re-run Panel A with **correlated (sticky) delivery** — a fixed inaccessible fraction per animal rather than fresh randomisation each dose — to see how much the delivery wall hardens, and put a number on how much CD134-targeted reach (NanoClaws) would have to improve f to beat it.

## Sources opened / carried forward

- Kim et al., *Viruses* 2023;15(4):822 — PMID [37112803](https://pubmed.ncbi.nlm.nih.gov/37112803) (feline cART ddPCR anchor).
- Murphy et al., *Viruses* 2012;4(5):878 — PMID [22754653](https://pubmed.ncbi.nlm.nih.gov/22754653) (feline CD4⁺ latency).
- Siliciano et al., *Nat Med* 2003;9:727 — PMID [12754504](https://pubmed.ncbi.nlm.nih.gov/12754504) (HIV latent half-life, borrowed).
- Excision BioTherapeutics EBT-101 — first-in-human CRISPR HIV proviral-excision Phase 1; viral rebound after ATI reported 2024 (context for the delivery-wall analogy).