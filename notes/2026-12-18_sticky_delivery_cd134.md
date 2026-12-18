# 18 Dec 2026 — Sticky delivery and the CD134 targeting paradox

**Status:** illustrative / teaching simulation — a **prediction, not a measurement**, not a fit to feline data, not a treatment recommendation. **No cat should receive any experimental therapy or human drug without a veterinarian.**

## Today's step

Yesterday's model ([Dec 17](2026-12-17_crispr_excision_delivery_wall.md)) showed that in-vivo CRISPR excision of the FIV reservoir is bottlenecked by delivery reach (**f**), not per-cell editing (**ε**) — but its Panel A relied on an optimistic assumption (Caveat #2): **fresh re-randomisation on every dose**, meaning each quarterly dose hits a new random draw of the reservoir.

In a real cat, delivery is **correlated ("sticky")** across doses for two biological reasons grounded in the FIV literature:

1. **Anatomical stickiness.** Even when peripheral blood has undetectable plasma viral RNA, FIV persists in tissue reservoirs — spleen, mesenteric and popliteal lymph nodes, intestine, and B-cell lymphoid follicular domains, spanning both CD4⁺ and CD21⁺ leukocytes as well as macrophages and dendritic cells (Eckstrand et al., *PLoS One* 2017, PMID [28384338](https://pubmed.ncbi.nlm.nih.gov/28384338/); review in *J Gen Virol* 2017, PMID [28749325](https://pubmed.ncbi.nlm.nih.gov/28749325/)). Blood-borne nanoparticles do not uniformly re-sample poorly perfused tissue niches every three months.
2. **Receptor-state stickiness (the CD134 paradox for NanoClaws).** Ghent's NanoClaws project ([Dec 16](../news/2026-12-16_news_sweep.md), FWO [1SA1V26N](https://research.ugent.be/web/result/project/eb0e0c55-b32a-11f0-b2ed-81f632bafbf2/details/en)) targets **CD134 (OX40)**, the primary FIV binding receptor. That receptor is an **activation-upregulated** surface antigen on feline CD4⁺ T cells (Shimojima et al., *Science* 2004, PMID [14976315](https://pubmed.ncbi.nlm.nih.gov/14976315/); de Parseval et al., *PNAS* 2004, PMID [15326292](https://pubmed.ncbi.nlm.nih.gov/15326292/); Reggeti et al., *J Gen Virol* 2008, PMID [18089752](https://pubmed.ncbi.nlm.nih.gov/18089752/)). Yet FIV establishes transcriptionally silent latency in **resting** peripheral blood CD4⁺ T cells during the asymptomatic phase (Murphy et al., *Retrovirology* 2012, PMID [22314004](https://pubmed.ncbi.nlm.nih.gov/22314004/)). A CD134-targeted nanoparticle is well matched to activated, FIV-permissive cells, but resting latent cells that have downregulated CD134 — or non-T tissue reservoirs — behave as a sticky unreached subpopulation unless they cycle back into an accessible state between doses.

Today I stress-tested Caveat #2 by replacing fresh re-randomisation with a **two-compartment Markov mixing model**, quantified how fast the delivery wall hardens as dose-to-dose stickiness (**ρ**) rises, and calculated how much reach (**f**) CD134 targeting would have to buy to overcome it.

Script: [`scripts/20261218_sticky_delivery_cd134.py`](../scripts/20261218_sticky_delivery_cd134.py) · figure: [`renders/20261218_sticky_delivery_cd134.png`](../renders/20261218_sticky_delivery_cd134.png)

## The model (teaching extension of Dec 17)

- Same reservoir anchor as Dec 10 / Dec 17: **N₀ ≈ 1.3 × 10⁸** latent cells (~8.1 logs to clear to <1 copy), quarterly dosing (Δt = 3 months), HIV-borrowed natural latent half-life **t₁/₂ = 44 months** (Siliciano 2003, PMID [12754504](https://pubmed.ncbi.nlm.nih.gov/12754504/) — never measured in cats), and a strong fixed per-cell excision efficiency **ε = 90%**.
- At each dose, the reservoir is split into an **accessible** pool (equilibrium fraction **f**) and an **unreached** pool (fraction **1 − f**). Excision removes fraction **ε** of the accessible pool only; natural decay acts on both pools over the 3-month interval.
- Between doses, cells mix toward equilibrium with **stickiness ρ ∈ [0, 1]**:
  - **ρ = 0%** is yesterday's baseline (fresh re-randomisation every dose).
  - **ρ = 100%** means zero mixing (the unreached fraction **1 − f** is permanently locked out and decays only at the 44-month natural half-life).
  - **0 < ρ < 100%** captures partial trafficking / CD134 re-expression: fraction **ρ** of unreached cells stay unreached across a 3-month interval, while fraction **(1 − ρ)** re-mixes.

## What the numbers say

**Years of quarterly dosing to clear (<1 copy) at fixed ε = 90%:**

| Per-dose reach f | ρ = 0% (Dec-17 baseline) | ρ = 50% | ρ = 80% | ρ = 90% |
|---|---|---|---|---|
| 30% (AAV-like) | 13.0 yr (52 doses) | NEVER (~6.0 × 10² left) | NEVER (~1.5 × 10⁵ left) | NEVER (~9.0 × 10⁵ left) |
| 50% | 7.2 yr (29 doses) | 14.2 yr (57 doses) | NEVER (~8.4 × 10³ left) | NEVER (~1.9 × 10⁵ left) |
| 70% | 4.5 yr (18 doses) | 9.8 yr (39 doses) | NEVER (~3.5 × 10² left) | NEVER (~3.3 × 10⁴ left) |
| 90% | 2.8 yr (11 doses) | 6.8 yr (27 doses) | NEVER (~6.8 left) | NEVER (~3.0 × 10³ left) |
| 95% | 2.5 yr (10 doses) | 6.2 yr (25 doses) | NEVER (~1.6 left) | NEVER (~1.1 × 10³ left) |

**Minimum reach f needed at ε = 90%:**

| Stickiness ρ | Clear in ≤ 5 yr | Clear in ≤ 10 yr | Clear in ≤ 15 yr (cat lifespan) |
|---|---|---|---|
| 0% (fresh draw) | f ≥ 65.3% | f ≥ 38.1% | f ≥ 25.8% |
| 50% | f ≥ 99.3% | f ≥ 68.3% | f ≥ 47.4% |
| 70% | unattainable (<100%) | f ≥ 97.0% | f ≥ 73.8% |
| 80% | unattainable | unattainable | f ≥ 96.3% |
| ≥ 82% | unattainable | unattainable | **unattainable** (even f = 99% fails) |

In the purely sticky limit (**ρ = 100%**), even **99% reach** leaves **~5.05 × 10⁵ cells at 5 years** and **~7.63 × 10⁴ cells at 15 years**, because the locked-out 1% decays only at the 44-month natural rate.

## Takeaways (shape, not a forecast)

1. **Moderate stickiness more than doubles the bar.** Even ρ = 50% stretches a 90%-reach therapy from 2.8 yr to 6.8 yr, pushes the 5-year reach requirement from 65% to 99.3%, and knocks 30%-reach AAV-like delivery out of a cat's lifespan entirely.
2. **There is a hard "mixing wall" near ρ ≈ 82%.** Above ~82% quarterly stickiness, the slow-draining unreached compartment cannot drop by 8.1 logs within 15 years even if every accessible cell is edited on every dose. At that point, **raising f alone cannot save the strategy**.
3. **What this means for CD134-targeted NanoClaws.** Raising per-dose reach **f** on CD134⁺ cells is necessary, but if latently infected resting CD4⁺ cells stay CD134-low across doses (high ρ), CD134 targeting alone hits the mixing wall. Breaking the wall requires **lowering ρ** alongside raising **f** — for example, pairing CD134-targeted excision with a brief, vet-safe latency/activation pulse that transiently upregulates CD134 on resting memory cells before dosing, or pairing a CD134-targeted particle with a second pan-CD4 / lymphoid-tropic vector.

## Caveats (honest limits)

- N₀, the 44-month half-life (HIV-borrowed), and the quarterly mixing rate (1 − ρ) are **teaching parameters**, not feline measurements. Neither feline latent-reservoir turnover nor in-vivo CD134 cycling frequency on latently infected feline CD4⁺ cells has been measured longitudinally.
- A single scalar stickiness ρ simplifies a multi-compartment reality (blood vs. lymph node follicles vs. gut vs. CNS, and T-cell vs. macrophage/B-cell zones). Real multi-compartment decay would be multi-exponential and governed by the stickiest compartment.
- No model of anti-vector immunity (anti-LNP/VLP or anti-Cas9 antibodies across 10–50 quarterly doses), which would reduce effective **f** on later doses and harden the wall further.
- Nothing here is a protocol. No cat should receive any experimental agent outside a veterinarian-run study.

## Tomorrow

Model **anti-vector immunity / repeat-dose decay** (caveat #3 above): if neutralizing immunity or anti-Cas9 responses drop effective reach **f** after doses 1–3, compare a **few high-impact front-loaded doses** (e.g., LNP vs. VLP serotype switching) against chronic quarterly re-dosing — and check how many logs of reservoir reduction a 1-to-3-dose regimen can realistically buy.

## Sources opened / cited

- Shimojima et al., *Science* 2004;303(5661):1192–1195 — PMID [14976315](https://pubmed.ncbi.nlm.nih.gov/14976315/) (CD134 / OX40 as primary FIV receptor, T-cell activation antigen).
- de Parseval et al., *PNAS* 2004;101(35):13044–13049 — PMID [15326292](https://pubmed.ncbi.nlm.nih.gov/15326292/) (CD134 specifically upregulated on activated feline CD4⁺ T cells).
- Reggeti et al., *J Gen Virol* 2008;89(Pt 1):277–287 — PMID [18089752](https://pubmed.ncbi.nlm.nih.gov/18089752/) (CD134 and CXCR4 expression across feline lymphocytes, macrophages, and dendritic cells; CD134 increases with activation).
- Murphy et al., *Retrovirology* 2012;9:12 — PMID [22314004](https://pubmed.ncbi.nlm.nih.gov/22314004/) (FIV establishes latent infection in peripheral blood CD4⁺ T lymphocytes in vivo during asymptomatic phase).
- Eckstrand et al., *PLoS One* 2017;12(4):e0175327 — PMID [28384338](https://pubmed.ncbi.nlm.nih.gov/28384338/) (spleen, mesenteric lymph node, and intestinal tissue reservoirs during asymptomatic FIV despite undetectable plasma vRNA).
- Eckstrand et al., *J Gen Virol* 2017;98(8):1985–1998 — PMID [28749325](https://pubmed.ncbi.nlm.nih.gov/28749325/) (review of central and peripheral FIV reservoirs in cats).
- Siliciano et al., *Nat Med* 2003;9(6):727–728 — PMID [12754504](https://pubmed.ncbi.nlm.nih.gov/12754504/) (HIV latent half-life, borrowed).
- Ghent University / FWO NanoClaws project record (`1SA1V26N`, Jolien Van Cleemput, 2025–2029) — [research.ugent.be](https://research.ugent.be/web/result/project/eb0e0c55-b32a-11f0-b2ed-81f632bafbf2/details/en).
