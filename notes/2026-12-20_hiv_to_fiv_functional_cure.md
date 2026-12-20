# Dec 20, 2026 — HIV-to-FIV functional cure translation: can a 1.5–2.2 log CRISPR debulk tip cats into post-treatment control?

> **Simulation & translation note (not a measurement, not veterinary advice).** The ODE model below is an illustrative teaching simulation adapted from [Conway & Perelson (PNAS 2015)](https://pubmed.ncbi.nlm.nih.gov/25870266/) using HIV-borrowed viral and CTL parameters — **not** fitted to feline clinical data. It also assumes prior suppressive antiretroviral therapy (ART), which our [Dec 14 audit](2026-12-14_cat_art_evidence_audit.md) showed has not yet been demonstrated in chronic-phase FIV. Never give cats human or experimental drugs outside a veterinarian-run study.

---

## 1. Why pivot from sterilizing cure to functional cure?

Over the last three days ([Dec 17](2026-12-17_crispr_excision_delivery_wall.md), [Dec 18](2026-12-18_sticky_delivery_cd134.md), [Dec 19](2026-12-19_antivector_immunity_redosing.md)), we stress-tested in-vivo dual-LTR CRISPR excision against the real-world delivery bottlenecks in a ~4 kg cat (~1.3 × 10⁸ latent cells, ~8.1 logs to sterilize):

- **Biodistribution wall (Dec 17):** Editing efficiency per reached cell is cheap; in-vivo reach (*f*) sets the frontier, and any unreached sanctuary >8 × 10⁻⁹ leaves residual provirus.
- **CD134 stickiness (Dec 18):** Targeting CD134 preferentially re-hits the same activated CD4⁺ subset, creating a hard Markov mixing wall.
- **Anti-vector & anti-Cas9 immunity (Dec 19):** Losing >7% of effective reach per repeat dose blocks 15-year sterilization even at 90% initial reach. A realistic, front-loaded **3-dose orthogonal switch (LNP → eVLP)** buys roughly **1.5–2.2 logs of reservoir debulking** — far short of sterilizing all 8.1 logs, but a ~30–160× reduction in intact proviral burden.

That raises the central translational question: **if CRISPR in vivo is a debulking tool rather than a sterilizer, what did 2026's landmark human HIV post-intervention control (PIC) trials teach us about turning a smaller reservoir into durable ART-free remission — and which pieces actually translate to domestic cats?**

---

## 2. What 2026 human HIV functional-cure trials actually showed

Three landmark 2026 clinical and mechanistic studies reshaped the HIV functional-cure field:

1. **RIO trial — long-acting dual bNAbs delay rebound and trim the intact reservoir** ([Lee et al., *Lancet HIV* 2026, PMID 42202839](https://pubmed.ncbi.nlm.nih.gov/42202839/); secondary & exploratory analyses in [Fumagalli et al., *Nat Med* 2026, PMID 42744897](https://pubmed.ncbi.nlm.nih.gov/42744897/), NCT04319367):
   - Double-blind, randomized, placebo-controlled phase 2 trial in 68 adults who started ART in early HIV infection (34 arm A: 3BNC117-LS + 10-1074-LS; 34 arm B: saline placebo) before analytical treatment interruption (ATI).
   - **Primary outcome (week 20):** **75%** (95% CI 61–92%) of bNAb recipients remained free of viral rebound (>1,000 copies/mL) vs **11%** (4–29%) on placebo (**HR 0.09**, 95% CI 0.04–0.21, *p* < 0.0001).
   - **Reservoir & humoral insight (Fumagalli 2026):** Arm A showed a **decrease in intact (but not defective) proviral DNA** between pre-infusion and pre-rebound, and longer time to rebound correlated with baseline sensitivity to autologous antibodies and 10-1074.
2. **Combination immunotherapy (vaccine + bNAbs + TLR9 agonist) — 7/10 post-intervention control driven by CD8⁺ T cells** ([Peluso et al., *Nature* 2026, PMID 41326736](https://pubmed.ncbi.nlm.nih.gov/41326736/), NCT04357821):
   - Single-arm proof-of-concept in 10 people living with HIV on ART combining: (1) an **HIV Gag conserved-element DNA + IL-12 prime / MVA boost** therapeutic vaccine, (2) two bNAbs (10-1074 + VRC07-523LS) plus the TLR9 agonist **lefitolimod** on ART, and (3) repeat bNAbs at ATI.
   - **Outcome:** **7 of 10 participants** achieved post-intervention control after stopping ART, **independent of residual plasma bNAb levels**. Control correlated with **robust early expansion of activated CD8⁺ T cells** against rebounding virus.
3. **CD8⁺ T-cell stemness precedes control** ([Kiani et al., *Nature* 2026, PMID 41326735](https://pubmed.ncbi.nlm.nih.gov/41326735/)):
   - Longitudinal profiling across four bNAb ATI trials showed that post-intervention controllers already had **superior pre-intervention HIV-specific CD8⁺ T-cell proliferative capacity, stem-cell-like memory phenotype, metabolic fitness, reduced exhaustion, and recall cytotoxicity** — which bNAbs boosted further without generating new HLA-optimal clonotypes.

**Takeaway from humans:** Durable ART-free remission does **not** require zero proviruses. It requires keeping the post-interruption viral spark small enough that **non-exhausted, stem-like CD8⁺ T cells** expand and suppress it before antigen overload exhausts them.

---

## 3. Mechanistic test: Conway–Perelson bistability with a 1.5–2.2 log CRISPR debulk

To connect Dec 19's **1.5–2.2 log CRISPR debulk** quantitatively to immune control, we implemented the classic 4-compartment quasi-steady-state ODE model of [Conway & Perelson (*PNAS* 2015, PMID 25870266)](https://pubmed.ncbi.nlm.nih.gov/25870266/) (`scripts/20261220_functional_cure_bistability.py`).

### Why bistability happens
Virus-specific CD8⁺ effectors (E) proliferate rapidly at low infected-cell density (I ~ K_B = 0.1 cells/mL, V ≈ 9 copies/mL) but **exhaust** at high antigen load (I ≳ K_D = 5.0 cells/mL, V ≈ 435 copies/mL):

    dE/dt = λ_E + [b_E · I / (K_B + I)] · E − [d_E · I / (K_D + I)] · E − μ_E · E

With R₀ = 2.26 (no CTLs), baseline intact reservoir scaled to our Dec 10 proviral anchor (L₀ = 1.3 × 10⁴ cells/mL), and RIO's rebound definition (clinical PTC = peak and day-365 plasma RNA < 1,000 copies/mL):

| CD8⁺ killing potency m (mL · cell⁻¹ · d⁻¹) | Regime (baseline CD8⁺) | Min debulk for PTC (baseline b_E = 1.0) | Min debulk with CD8⁺ vaccine boost (1.4× b_E) | Inside Dec-19 CRISPR window (1.5–2.2 logs)? |
|---:|---|---:|---:|---|
| ≤ 0.022 | Always rebound (exhausted/Treg-repressed) | >3.0 log₁₀ | >3.0 log₁₀ | No — immune rescue required first |
| 0.026 | Lower bistable edge | 2.96 log₁₀ | **1.56 log₁₀** | Only with vaccine boost |
| 0.050 | Mid-low bistable | **1.84 log₁₀** | **1.12 log₁₀** | Yes (alone or with vaccine) |
| **0.071** (Panel B) | **Representative bistable host** | **1.48 log₁₀** | **0.92 log₁₀** | **Yes** |
| 0.151 | Mid-high bistable | 0.92 log₁₀ | 0.48 log₁₀ | Yes (wide safety margin) |
| 0.248 | Near elite-control edge | 0.60 log₁₀ | 0.28 log₁₀ | Yes |

### Panel B trajectories (m = 0.071, representative bistable host)
- **No debulk (0.0 log):** Rebounds to peak 1.55 × 10⁷ copies/mL; CTLs exhaust (E_365 = 0.83 cells/mL); chronic setpoint 4.28 × 10⁵ copies/mL.
- **Partial debulk (1.1 log):** Still fails clinical control — acute rebound to 1.55 × 10⁷ copies/mL (before delayed post-rebound suppression).
- **Dec-19 CRISPR debulk (1.8 log):** Tiny early blip (peak 95 copies/mL), then **sustained suppression at 2.2 copies/mL (<50 copies/mL)** through day 365 (E_365 = 114 cells/mL).
- **1.1 log debulk + 1.4× CD8⁺ vaccine boost (Peluso 2026 / Yamamoto analog):** Peak 244 copies/mL, then **sustained suppression at 1.5 copies/mL** (E_365 = 724 cells/mL).

![Conway-Perelson bistability phase diagram and post-interruption trajectories](../renders/20261220_functional_cure_bistability.png)

---

## 4. What translates to cats — and what breaks

Mapping each pillar of the 2026 HIV functional-cure stack onto opened feline immunology literature exposes a sharp asymmetry:

| Human HIV functional-cure pillar | 2026 human status | Feline FIV reality (opened primary literature) | Translation verdict |
|---|---|---|---|
| **1. Pre-intervention suppressive cART** (lets CD8⁺ T cells rest & recover stemness) | Standard of care (<50 copies/mL for years before ATI) | **Missing prerequisite.** Our [Dec 14 audit](2026-12-14_cat_art_evidence_audit.md) found no antiretroviral regimen has yet proven durable chronic-phase plasma RNA suppression in FIV⁺ cats. | **Blocker #1.** Without cART suppression, cats sit on the far left of Panel A (chronic antigen exhaustion). |
| **2. Long-acting bNAb cocktail** (3BNC117-LS + 10-1074-LS in RIO) | 75% rebound-free at wk 20; trims intact reservoir (PMID 42202839, 42744897) | **Major gap.** [Bęczkowski et al. (Glasgow CVR, *J Gen Virol* 2015, PMID 25395594)](https://pubmed.ncbi.nlm.nih.gov/25395594/) screened 278 FIV Env pseudotypes across 38 naturally infected cats over 18 mo: **only 13% had cross-neutralizing antibodies**, and autologous NAb potency did not correlate with CD4 count or survival. No clinical-grade feline anti-FIV bnAb cocktail exists. | **Low near-term translatability** unless feline bnAbs are cloned and felinized first. |
| **3. Conserved-epitope T-cell vaccine** (Peluso 2026 Gag DNA/MVA) | Drives rapid CD8⁺ expansion → 7/10 PIC (PMID 41326736) | **Strongest feline match.** [Yamamoto et al. (UF, *Viruses* 2018, PMID 29789450)](https://pubmed.ncbi.nlm.nih.gov/29789450/) and [*Viruses* 2019, PMID 30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/) proved that heterologous FIV protection from Fel-O-Vax and a 4-epitope **conserved p24/RT MAP vaccine** (15/19 = **78.9% protected** vs 6/16 = 37.5% controls) is driven by **CD8⁺/CD4⁺ T-cell immunity**, not NAbs. | **Best near-term translational lever** for a feline functional-cure combo. |
| **4. Reversing CD8⁺ exhaustion / restoring stemness** (Kiani 2026) | Stem-like, low-exhaustion CD8⁺ T cells precede PIC (PMID 41326735) | **Specific feline mechanism known.** [Nag, De Paris & Fogle (*Viruses* 2018, PMID 29710792)](https://pubmed.ncbi.nlm.nih.gov/29710792/) showed that FIV-activated CD4⁺CD25⁺ Tregs induce **Foxp3 expression inside FIV-specific CD8⁺ T cells**, epigenetically silencing IL-2, TNF-α, and IFN-γ promoters — reversible in vitro by epigenetic modulation. | **Actionable research target** alongside suppressive cART. |

### Bottom line for FIV cure strategy
In cats, **a 1.5–2.2 log CRISPR excision debulk (Dec 19) is NOT wasted just because it cannot sterilize all 8.1 logs** — *provided* the cat is in the bistable CD8⁺ control zone. But the human bNAb-first playbook (RIO) does **not** port directly to cats because feline anti-FIV bnAbs are scarce (13% natural breadth, no clinical mAbs). Instead, the most realistic feline functional-cure stack is:
1. **Suppressive chronic feline cART** (still unproven — must be solved first to lift cats out of chronic antigen exhaustion),
2. **Front-loaded orthogonal CRISPR debulking** (1.5–2.2 logs via LNP → eVLP), paired with
3. **Conserved Gag p24 / RT T-cell vaccination** (building on Yamamoto's feline epitopes) + **CD8⁺ Treg/Foxp3 exhaustion relief** rather than waiting for feline bnAbs.

---

## Caveats & disclaimers

- **Not a feline fit:** All ODE rates (β, p/c, δ, K_B, K_D, b_E, d_E) are adapted from HIV-1 ([Conway & Perelson 2015](https://pubmed.ncbi.nlm.nih.gov/25870266/)); feline FIV burst size, reactivation rate, and Treg-suppressed CTL kinetics have not been jointly measured in vivo.
- **Deterministic approximation:** Stochastic reactivation bursts from a small reservoir (L₀ ~ 10¹–10² cells/mL) can still produce late, random rebound events ([Conway, Meily & Li, *J R Soc Interface* 2021, PMID 33849338](https://pubmed.ncbi.nlm.nih.gov/33849338/)).
- **Veterinary safety:** Nothing here is a clinical protocol. No cat should receive human antiretrovirals, CRISPR vectors, or immunotherapies outside a veterinarian-supervised study.

---

## Tomorrow

Follow the strongest feline translational lever identified today: **inspect conserved FIV Gag p24 / RT T-cell vaccine epitopes** ([Yamamoto et al., *Viruses* 2019, PMID 30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/)) against aligned FIV subtype A–E sequences and the experimental domestic cat MHC-I crystal structure (**FLA-E\*01801**, [Liang et al., *J Virol* 2018, PMID 29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/)) to evaluate how broadly a therapeutic feline CD8⁺ vaccine could cover circulating FIV strains.

---

## Sources opened / cited

- Lee MJ et al., *Lancet HIV* 2026 Aug — PMID [42202839](https://pubmed.ncbi.nlm.nih.gov/42202839/) (RIO phase 2 randomized placebo-controlled trial of 3BNC117-LS + 10-1074-LS at ATI: 75% vs 11% rebound-free at wk 20, HR 0.09).
- Fumagalli MJ et al., *Nat Med* 2026 Nov — PMID [42744897](https://pubmed.ncbi.nlm.nih.gov/42744897/) (RIO secondary/exploratory outcomes: reduction in intact but not defective proviruses in bNAb arm; autologous Ab sensitivity correlates with time to rebound).
- Peluso MJ et al., *Nature* 2026 — PMID [41326736](https://pubmed.ncbi.nlm.nih.gov/41326736/) (combination immunotherapy: Gag conserved-element DNA+IL-12/MVA vaccine + 10-1074/VRC07-523LS + lefitolimod → 7/10 post-intervention control driven by early CD8⁺ T-cell expansion).
- Kiani Z et al., *Nature* 2026 Feb — PMID [41326735](https://pubmed.ncbi.nlm.nih.gov/41326735/) (pre-intervention CD8⁺ T-cell stemness, proliferative capacity, and low exhaustion precede post-intervention control across four bNAb ATI trials).
- Conway JM & Perelson AS, *PNAS* 2015;112(17):5467–5472 — PMID [25870266](https://pubmed.ncbi.nlm.nih.gov/25870266/) (mathematical bistability model of post-treatment control via reservoir size vs. CTL strength).
- Conway JM, Meily P & Li JZ, *J R Soc Interface* 2021;18(177):20201015 — PMID [33849338](https://pubmed.ncbi.nlm.nih.gov/33849338/) (unified short- and long-term stochastic viral rebound model).
- Bęczkowski PM et al. (Hosie/Willett, Glasgow CVR), *J Gen Virol* 2015;96(Pt 3):671–682 — PMID [25395594](https://pubmed.ncbi.nlm.nih.gov/25395594/) (278 FIV Env pseudotypes from 38 naturally infected cats: only 13% cross-neutralizing Abs; NAb potency did not predict clinical outcome).
- Yamamoto JK et al., *Viruses* 2018;10(5):274 — PMID [29789450](https://pubmed.ncbi.nlm.nih.gov/29789450/) (Fel-O-Vax FIV lessons: anti-FIV T-cell immunity outweighs NAb immunity for heterologous protection).
- Yamamoto JK et al., *Viruses* 2019;11(1):67 — PMID [30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/) (conserved FIV/HIV p24 & RT multi-antigen peptide vaccine protects 15/19 = 78.9% cats via CD8⁺/CD4⁺ CTLs).
- Nag M, De Paris K & Fogle JE, *Viruses* 2018;10(5):227 — PMID [29710792](https://pubmed.ncbi.nlm.nih.gov/29710792/) (FIV-activated Tregs induce Foxp3 in feline CD8⁺ T cells, epigenetically repressing IL-2, TNF-α, and IFN-γ).
- Liang R et al., *J Virol* 2018;92(6):e01829-17 — PMID [29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/) (crystal structure of domestic cat MHC-I molecule FLA-E\*01801).
