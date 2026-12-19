# 19 Dec 2026 — Anti-vector immunity, repeat-dose decay, and why 1–3 CRISPR doses debulk rather than sterilize

**Status:** illustrative / teaching simulation — a **prediction, not a measurement**, not a fit to feline data, not a treatment recommendation. **No cat should receive any experimental agent or human drug outside a veterinarian-run study.**

## Today's step

Over the last two days, the delivery-wall model showed that in-vivo CRISPR excision of the FIV reservoir is bottlenecked first by delivery reach **f** and sanctuary fractions ([Dec 17](2026-12-17_crispr_excision_delivery_wall.md)) and second by dose-to-dose stickiness **ρ** when CD134-targeted particles miss resting latent CD4⁺ T cells ([Dec 18](2026-12-18_sticky_delivery_cd134.md)). Both models still assumed that **dose 10 reaches as many cells as dose 1**.

In real animals, repeated systemic delivery runs into **anti-vector and anti-Cas9 immunity**, grounded in four lines of published evidence:

1. **Systemic AAV is essentially a single-shot vector — and cats already carry variable anti-AAV antibodies.** In a survey of 230 Swiss client-owned domestic cats, 53% had pre-existing neutralizing antibodies (≥1:10) against at least one of AAV1–9 (Li et al., *PLoS One* 2019, PMID [30897117](https://pubmed.ncbi.nlm.nih.gov/30897117/)); a US survey found prevalent AAV-binding antibodies (median 50% across AAV1–11) even where neutralization was lower (Adachi et al., *Sci Rep* 2020, PMID [32572045](https://pubmed.ncbi.nlm.nih.gov/32572045/)). Once systemic AAV is given, induced neutralizing antibodies block standard readministration (Kenjo et al., *Nat Commun* 2021, PMID [34880218](https://pubmed.ncbi.nlm.nih.gov/34880218/); Li et al., *Mol Pharm* 2026, PMID [41674289](https://pubmed.ncbi.nlm.nih.gov/41674289/)).
2. **LNPs allow repeat dosing, but PEGylated LNPs lose efficacy via anti-PEG immunity.** Low-immunogenicity LNPs enable repeated CRISPR-Cas9 mRNA dosing in mice where AAV cannot be redosed (Kenjo et al., *Nat Commun* 2021, PMID [34880218](https://pubmed.ncbi.nlm.nih.gov/34880218/)). However, anti-PEG antibodies degrade repeat-dose efficacy of standard PEG-LNPs; replacing PEG with poly(acrylamido) lipids (PAM-lipids) rescued repeat-dose mRNA expression to 300% of PEG-LNPs and increased lymph-node expression 2.5-fold (Fiedler et al., *ACS Nano* 2026, PMID [42975285](https://pubmed.ncbi.nlm.nih.gov/42975285/)).
3. **Engineered VLPs (eVLPs) offer transient Cas9 RNP delivery with swappable surface glycoproteins.** Fourth-generation eVLPs package Cas9/base-editor RNPs directly and swap envelope glycoproteins to retarget tropism (Banskota et al., *Cell* 2022, PMID [35021064](https://pubmed.ncbi.nlm.nih.gov/35021064/); Raguram et al., *Cell* 2022, PMID [35798006](https://pubmed.ncbi.nlm.nih.gov/35798006/)) — the exact rationale for Ghent's NanoClaws project building both CD134-targeted LNPs and VLPs ([Dec 16](../news/2026-12-16_news_sweep.md)).
4. **Anti-Cas9 cellular immunity is shared across vectors.** Pre-existing antibodies and T cells against SaCas9 and SpCas9 are common in humans (Charlesworth et al., *Nat Med* 2019, PMID [30692695](https://pubmed.ncbi.nlm.nih.gov/30692695/)), and even intravenously injected liver-targeting LNP–SpCas9 mRNA induces Cas9-specific CD8⁺ and CD4⁺ T-cell responses upon repeat dosing in mice despite undetectable anti-Cas9 antibodies (Porenta et al., *CRISPR J* 2026, PMID [42299032](https://pubmed.ncbi.nlm.nih.gov/42299032/)).

Today I added **per-dose immune reach decay** to the reservoir model, mapped the exact retention threshold required to clear within a cat's 15-year lifespan, and compared chronic single-vector redosing against a **front-loaded 3-dose orthogonal modality switch** (e.g., CD134-PAM-LNP → CD134-eVLP-1 → CD134-eVLP-2).

Script: [`scripts/20261219_antivector_immunity_redosing.py`](../scripts/20261219_antivector_immunity_redosing.py) · figure: [`renders/20261219_antivector_immunity_redosing.png`](../renders/20261219_antivector_immunity_redosing.png)

## The model (teaching extension of Dec 17–18)

- Same anchor as Dec 10 / Dec 17 / Dec 18: **N₀ ≈ 1.3 × 10⁸** latent cells (**8.11 logs** to reach `<1` copy), fixed strong per-cell excision **ε = 90%**, quarterly dosing (**Δt = 3 months**), and HIV-borrowed natural latent half-life **t₁/₂ = 44 months** (Siliciano 2003 — never measured in cats; alone gives **1.23 logs** over 15 years).
- On quarterly dose *k* = 1, 2, …, effective delivery reach decays geometrically: **f_k = f₀ · γ^(k − 1)**, where **γ ∈ [0, 1]** is the fraction of prior reach retained per dose (1 − immune attenuation per dose).
- Because the geometric sum **∑ f_k = f₀ / (1 − γ)** is **finite** whenever **γ < 1**, any repeat-dose immune decay imposes a **hard mathematical ceiling** on how many logs of provirus CRISPR excision can *ever* remove, even with infinite doses.
- For **front-loaded orthogonal switching**, doses 1–3 use immunologically non-cross-reactive shells (e.g., PAM-LNP followed by two distinct eVLP pseudotypes), resetting vector neutralization back to **f₀** on each switch, with optional shared anti-Cas9 attenuation (**γ_Cas9 = 75%**) or Dec-18 CD134 stickiness (**ρ = 50%**).

## What the numbers say

**Single-vector quarterly redosing at strong initial reach (f₀ = 90%, ε = 90%, ρ = 0%):**

| Illustrative modality regime | Retention γ | After dose 1 | After dose 3 | After dose 12 (3 yr) | 15-yr total (excision ceiling) | Clears `<1` copy (≤15 yr)? | Residual at 15 yr |
|---|---|---|---|---|---|---|---|
| Systemic AAV-like | 5% | 0.74 logs | 0.80 logs | 0.99 logs | **1.97 logs** (0.74 exc) | NEVER | ~1.39 × 10⁶ |
| Single-envelope VLP | 25% | 0.74 logs | 0.90 logs | 1.10 logs | **2.08 logs** (0.85 exc) | NEVER | ~1.08 × 10⁶ |
| PEG-LNP w/ anti-PEG ABC | 60% | 0.74 logs | 1.22 logs | 1.61 logs | **2.59 logs** (1.36 exc) | NEVER | ~3.32 × 10⁵ |
| Low-immuno PAM-LNP | 85% | 0.74 logs | 1.67 logs | 3.21 logs | **4.54 logs** (3.31 exc) | NEVER | ~3.72 × 10³ |
| Ideal zero-immunity (Dec 17) | 100% | 0.74 logs | 2.23 logs | 8.90 logs | clears | **Dose 11 (2.8 yr)** | `<1` |

**Minimum per-dose retention γ needed to clear (`<1` copy) within 15 years (ε = 90%, ρ = 0%):**

| Initial reach f₀ | Minimum retention γ | Maximum tolerable reach loss per dose |
|---|---|---|
| 30% | **99.5%** | ≤ 0.5% / dose |
| 50% | **97.4%** | ≤ 2.6% / dose |
| 70% | **95.3%** | ≤ 4.6% / dose |
| 90% | **93.0%** | ≤ 7.0% / dose |
| 95% | **92.3%** | ≤ 7.7% / dose |
| 99% | **91.8%** | ≤ 8.3% / dose |

**Front-loaded 3-dose orthogonal modality switch (f₀ = 90%, ε = 90%):**

| 3-dose switch scenario | Dose 1 | Dose 2 | Dose 3 | Residual after dose 3 |
|---|---|---|---|---|
| Ideal switch (ρ = 0%, no Cas9 loss) | 0.74 logs | 1.48 logs | **2.23 logs** | ~7.74 × 10⁵ cells |
| Switch + shared anti-Cas9 decay (γ_Cas9 = 75%) | 0.74 logs | 1.17 logs | **1.45 logs** | ~4.58 × 10⁶ cells |
| Switch + Dec-18 CD134 stickiness (ρ = 50%) | 0.74 logs | 1.18 logs | **1.49 logs** | ~4.21 × 10⁶ cells |

To sterilize an 8.11-log reservoir in 3 orthogonal doses alone would require an effective per-dose kill (**ε · f₀**) of **99.80% per dose** — essentially unachievable in vivo.

## Takeaways (shape, not a forecast)

1. **The single-vector immunity cliff is razor-thin.** Even at an optimistic 90% initial reach and 0% stickiness, losing more than **7.0% of reach per dose** (γ < 93.0%) makes 15-year sterilization mathematically impossible — regardless of how many quarterly doses are given. Every realistic single-vector regime (AAV, single-VLP, PEG-LNP, and even 85%-retention PAM-LNP) stalls well short of `<1` copy.
2. **Modality switching beats chronic single-vector redosing in the first year.** Three front-loaded orthogonal doses (e.g., CD134-PAM-LNP → CD134-eVLP-1 → CD134-eVLP-2) buy **2.23 logs in 9 months**, outperforming *infinite* excision with AAV (0.74 logs), single-VLP (0.85 logs), or PEG-LNP (1.36 logs). That directly reinforces why NanoClaws is smart to develop **both** LNP and VLP platforms rather than betting on one vector.
3. **1–3 CRISPR doses are a debulking tool (~1.5–2.2 logs), not a standalone sterilizing cure.** Once anti-vector immunity, shared anti-Cas9 T cells, and CD134 stickiness are accounted for, front-loaded excision leaves **~10⁵–10⁶ residual latent cells**. That reframes the cure target: either pair CRISPR debulking with durable immune control (**functional cure / post-treatment control**) or solve tolerance/redosing well above γ > 93%.

## Caveats (honest limits)

- All γ values (5%, 25%, 60%, 85%) are **illustrative modality regimes**, not measured feline pharmacokinetics or neutralization curves. No repeat-dose CRISPR-LNP or eVLP study has been published in domestic cats.
- Real anti-vector immunity is often **step-function** (sharp drop after dose 1 when IgG seroconverts) rather than smooth geometric decay, which would make AAV and single-VLP ceilings even sharper than plotted.
- Pre-existing feline immunity to *Staphylococcus aureus* (SaCas9) or *Streptococcus pyogenes* (SpCas9) has not been surveyed at population scale in cats the way Charlesworth et al. measured it in humans.
- Nothing here is a protocol. No cat should receive any experimental agent outside a veterinarian-run study.

## Tomorrow

Pivot from the 3-day CRISPR delivery-wall series (Dec 17–19) to **HIV-to-FIV functional cure translation**: if realistic front-loaded CRISPR excision debulks the FIV reservoir by ~1.5–2.2 logs rather than sterilizing all 8.1 logs, what does human HIV post-treatment control (bnAbs, therapeutic vaccines, and CD8⁺ T-cell control trials) tell us about turning a debulked reservoir into durable ART-free remission in cats?

## Sources opened / cited

- Li et al., *PLoS One* 2019;14(1):e0210952 — PMID [30897117](https://pubmed.ncbi.nlm.nih.gov/30897117/) (pre-existing AAV neutralizing antibodies in 53% of 230 Swiss domestic cats).
- Adachi et al., *Sci Rep* 2020;10:10073 — PMID [32572045](https://pubmed.ncbi.nlm.nih.gov/32572045/) (AAV-binding antibodies across serotypes 1–11 in Northeastern US domestic cats).
- Kenjo et al., *Nat Commun* 2021;12:7101 — PMID [34880218](https://pubmed.ncbi.nlm.nih.gov/34880218/) (low-immunogenicity LNP allows repeated CRISPR-Cas9 mRNA dosing in vivo where AAV cannot be repeated).
- Fiedler et al., *ACS Nano* 2026 — PMID [42975285](https://pubmed.ncbi.nlm.nih.gov/42975285/) (poly(acrylamido) PEG-alternative lipids evade anti-PEG antibodies, rescue repeat-dose mRNA efficacy to 300% of PEG-LNPs, and enhance lymph-node/immune-cell delivery).
- Banskota et al., *Cell* 2022;185(2):250–265 — PMID [35021064](https://pubmed.ncbi.nlm.nih.gov/35021064/) (engineered virus-like particles delivering transient Cas9/base-editor RNPs with swappable glycoproteins).
- Raguram et al., *Cell* 2022;185(15):2806–2827 — PMID [35798006](https://pubmed.ncbi.nlm.nih.gov/35798006/) (review comparing viral vectors, LNPs, and VLPs for in-vivo gene editing).
- Charlesworth et al., *Nat Med* 2019;25(2):249–254 — PMID [30692695](https://pubmed.ncbi.nlm.nih.gov/30692695/) (pre-existing humoral and T-cell immunity to SaCas9 and SpCas9 in humans).
- Porenta et al., *CRISPR J* 2026 — PMID [42299032](https://pubmed.ncbi.nlm.nih.gov/42299032/) (IV LNP–SpCas9 mRNA induces SpCas9-specific CD8⁺ and CD4⁺ T-cell responses on repeat dosing in mice).
- Li et al., *Mol Pharm* 2026 — PMID [41674289](https://pubmed.ncbi.nlm.nih.gov/41674289/) (anti-vector antibodies block AAV redosing; tolerogenic rapamycin liposomes partially enable readministration).
