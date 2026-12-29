# 29 Dec 2026 — The CD134 entry lever: a pan-CD134 blockade ages better than a CRD2-directed one

**Status: in-silico prediction + clearly-labelled simulation. Not a measurement. Not veterinary advice — none of these agents should be given to a cat outside a controlled study supervised by a vet, and no human drug should be given to a cat on the strength of anything here.**

## Why today

Yesterday (28 Dec) mapped FIV Env's glycan shield and found the V3 CXCR4-binding site (W394–W400, Hu 2010) conserved and glycan-free — FIV hides it by *timing*, not sugar: it only becomes available after Env engages CD134 (Willett 2008). The natural follow-on is to attack the first step instead. Cats already have real reagents aimed there:

* anti-CD134 antibodies and soluble CD134 block infection ex vivo, and FIV+ cats that spontaneously make **autoantibodies to CD134** have better health and survival ([de Parseval/Elder, PNAS 2009, PMID 19901342](https://pubmed.ncbi.nlm.nih.gov/19901342/));
* enforced covalent trimerisation of soluble feline **CD134L (OX40L)** makes a functional FIV antagonist ([Willett 2009, Mol Immunol 46:1020, PMID 19181384](https://pubmed.ncbi.nlm.nih.gov/19181384/));
* but a CD134+SU complex **vaccine** raised neutralising antibodies and still failed to protect cats on challenge ([Miller/VandeWoude 2018, npj Vaccines 3:16, PMID 29736270](https://pubmed.ncbi.nlm.nih.gov/29736270/)) — so the receptor axis is a *therapeutic* lever, not a vaccine shortcut.

The problem is that the Env–CD134 interaction is not one target. Strains differ in whether they need **cysteine-rich domain 2 (CRD2)** of CD134 ("complex" interaction, e.g. GL8) or only CRD1 ("simple", e.g. PPR, B2542), and the virus drifts from complex to simple as disease progresses.

## What I did

Script: `scripts/20261229_cd134_entry_lever.py` · results: `data/20261229_cd134_entry_lever.json` · figure: `renders/20261229_fiv_cd134_entry_lever.png`

**(1) Sequence side.** Re-used yesterday's 10-Env *Felis catus* panel (`data/env_panel_20261228.fasta`; Petaluma, PPR, CHN17, C36, subtype-C AF474246, isolates 10/15/26/30, 714), PPR (M36968.1) numbering. Computed per-residue divergence **and indel load** (an alignment-gap event count, since Willett 2010 found escape came from *length* as well as sequence polymorphism in V5), then genotyped every isolate at the two Willett 2008 CRD2-simplification positions.

**(2) Model side.** A hypothetical coverage model of two entry-blockade strategies across the course of infection, calibrated to the only real population-scale receptor-usage dataset: Bęczkowski 2014 typed **287 Envs from 39 naturally infected cats — 222 (77.4%) CRD2-dependent, 49 (17.0%) CRD2-independent, 16 (5.6%) intermediate**, with independence rising as disease progresses ([Retrovirology 11:95, PMID 25430586](https://pubmed.ncbi.nlm.nih.gov/25430586/)).

## What came out

| Result | Value |
|---|---|
| Mean Env divergence across the 10-cat panel | 15.6% |
| V3 CXCR4 site 394–400 | 22.9% divergent, **zero indels** in the panel |
| Most indel-rich variable window | **551–565** (NGTSNDNKMACPEDK), 44.8% divergent, indels in **50%** of the panel |
| Panel at position **271** (T271I = CRD2-simplifying) | **10/10 wild-type T** |
| Panel at position **342** (N342Y, FL4 adaptation) | **10/10 wild-type N** |
| Modelled escape half-point t50 (fit to the 2014 cross-section) | 5.0 years |
| CRD2-directed coverage at 1 / 3 / 5 / 8 y | 96% / 87% / **57%** / 20% |
| Pan-CD134 (CRD1 / CD134L-trimer) coverage, same times | 98% / 93% / 88% / 82% |
| CRD2-directed blockade drops below 90% / 50% | 2.6 y / 5.4 y |

**Three things worth keeping.**

1. **No field Env in the panel carries the FL4 culture-adaptation markers.** All ten domestic-cat Envs are T271/N342. The T271I shortcut to CRD2-independence (Willett 2008) is a *tissue-culture* route; in natural infection the drift to "simple" receptor usage that Bęczkowski 2014 documents has to be arriving by some other path. The indel-rich 551–565 window — the only region in Env where half the panel differs in *length* — is the kind of locus Willett 2010 implicated (V5 length/sequence polymorphism selected by neutralising antibody, which also altered sensitivity to soluble CD134 and anti-CD134). Treat 551–565 as a candidate for that locus: it is inferred from this panel's variability, not a published V5 coordinate.
2. **The conserved target and the escape target are different places.** The CXCR4 site has no indels at all; the receptor-simplification/escape signal is in a loop ~150 residues away. An agent aimed at the invariant site is not the one the virus is currently learning to dodge — it is just the one the virus keeps covered until the last moment.
3. **Stage matters more than potency for a CRD2-directed agent.** Under the model, a blockade that only sees CRD2-dependent virus loses half its reach by ~5.4 years post-infection (4.8–7.4 y across drift rates k = 0.4–1.8/yr, each re-fitted to the same 2014 anchor), while a CRD1/pan-CD134 agent stays above 74% at 12 years. That inverts the usual trial instinct: a CRD2-epitope antibody should be tested in **recently infected** cats, and anything intended for chronic FIV+ cats (the ones in shelters and homes) should be pan-CD134 — soluble CD134, the trimeric CD134L antagonist, or an antibody whose epitope is in CRD1.

The honest caveat on the pan-CD134 side: CD134/OX40 is a real T-cell costimulatory receptor, so a durable pan-CD134 blockade is an immunosuppressive intervention in an already immunodeficient cat. The model says nothing about that trade-off; it only counts which variants the agent can physically block. The model also assumes a single anchor dataset and an exponential (mean 3 y) distribution of time-since-infection at sampling; both are assumptions, stated in the JSON.

## Late-December news sweep

PubMed, all 2026 FIV records re-checked today: still nothing new on FIV therapy, cure or receptor biology since the 20–21 Nov items logged on 28 Dec. The newest records are surveillance and case reports — [free-ranging ocelot/bobcat pathogen prevalence in south Texas (J Wildl Dis, 4 Dec 2026)](https://pubmed.ncbi.nlm.nih.gov/43159628/), [refractory cutaneous nocardiosis in an FIV+ cat (Can Vet J, Dec 2026)](https://pubmed.ncbi.nlm.nih.gov/43101500/), [captive-felid surveillance in Polish zoos (Vet Res Commun, 26 Nov 2026)](https://pubmed.ncbi.nlm.nih.gov/43086559/), and [Toxoplasma seropositivity vs feline retroviral status in Thai captive felids (Int J Parasitol Parasites Wildl, Apr 2027 issue)](https://pubmed.ncbi.nlm.nih.gov/43195512/).

## How Sarah could help

Glasgow's Retrovirus Research Laboratory (Willett/Hosie) generated essentially every reagent above — the CRD-mapped anti-CD134 panel, the trimeric CD134L antagonist, and the CRD2-usage typing assay. A concrete, cheap ask: whether anyone has ever typed CRD2-dependence against **time since diagnosis** in a shelter cohort, which is the one measurement that would turn panel C of today's figure from a model into data.

## Sources

* Bęczkowski et al. 2014, *Retrovirology* 11:95 — [PMID 25430586](https://pubmed.ncbi.nlm.nih.gov/25430586/) (287 Envs / 39 cats; 77.4% CRD2-dependent)
* Willett et al. 2010, *Retrovirology* 7:38 — [PMID 20420700](https://pubmed.ncbi.nlm.nih.gov/20420700/) (V5 escape modulates the CD134 interaction)
* Willett et al. 2008, *Retrovirology* 5:77 — [PMID 18721458](https://pubmed.ncbi.nlm.nih.gov/18721458/) (T271I removes the CRD2 requirement; N342Y)
* Willett et al. 2009, *Mol Immunol* 46:1020 — [PMID 19181384](https://pubmed.ncbi.nlm.nih.gov/19181384/) (trimeric feline CD134L antagonist)
* de Parseval/Elder et al. 2009, *PNAS* — [PMID 19901342](https://pubmed.ncbi.nlm.nih.gov/19901342/) (anti-CD134 autoantibodies, better survival)
* Miller/VandeWoude et al. 2018, *npj Vaccines* 3:16 — [PMID 29736270](https://pubmed.ncbi.nlm.nih.gov/29736270/) (CD134+SU vaccine: neutralisation without protection)
* Hu et al. 2010, *PLoS ONE* 5:e10689 — [PMID 20502526](https://pubmed.ncbi.nlm.nih.gov/20502526/) (CXCR4-binding region of V3)

## Tomorrow

Take the 551–565 indel-rich window seriously: pull a larger GenBank *env* set and test whether length polymorphism there co-segregates with subtype or with the published CRD2-independent isolates (B2542 vs GL8), i.e. whether a sequence-only predictor of receptor usage is even possible.
