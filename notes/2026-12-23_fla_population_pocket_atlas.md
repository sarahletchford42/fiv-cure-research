# Population-Level Domestic Cat MHC-I (FLA-E, FLA-H, FLA-K) Pocket Atlas & Late-December 2026 FIV Sweep

**Date:** 23 Dec 2026  
**Topic:** Multi-locus feline MHC-I population immunogenetics (FLA-E / FLA-H / FLA-K) & late-December 2026 FIV cure sweep  
**Status:** Sequence-structure computational audit & literature sweep (predictions, not experimental MHC binding measurements; no veterinary advice)

> **Important caveats:** This audit classifies pocket-lining residues across domestic-cat (*Felis catus*) classical MHC-I protein sequences in NCBI GenBank by aligning them to the three experimental feline MHC-I crystal structures (**5XMF**, **7XQU**, **7XQS/T**). Pocket-residue chemistry is a **structural prediction, not an experimental peptide-binding IC50 or T-cell ELISpot measurement**. No experimental crystal structure exists yet for **FLA-H** or for any **Glu67** B-pocket allele. Never administer experimental agents, peptides, or human drugs to cats outside a veterinarian-run study.

---

## 1. Why this step matters

On Dec 22 we compared all four experimental feline MHC-I crystal structures (**FLA-E*01801** `5XMF`, **FLA-E*00301** `7XQU`, and **FLA-K*00701** `7XQS/7XQT`) and saw a sharp F-pocket split: both crystallized FLA-E alleles carried acidic `Asp77/Asp116` (anchoring basic P9 `R/K`), whereas crystallized `FLA-K*00701` carried neutral/hydrophobic `Asn77/Val116` (anchoring aromatic P9 `F`). That left two critical questions for an outbred feline FIV therapeutic T-cell vaccine:

1. **Is the `FLA-E` vs `FLA-K` F-pocket split a locus-wide rule or an allele-level coincidence?**
2. **What pocket chemistry does the uncrystallized third classical locus, `FLA-H`, actually have** across real domestic-cat alleles?

Today we pulled **all 388 *Felis catus* MHC class I protein records** in NCBI GenBank (including October 2026 direct submissions from NC State CVM alongside Okano/Shiina and Liang/Xia submissions), extracted every classical `FLA-E`, `FLA-H`, and `FLA-K` record with a complete mature α1–α2 domain (residues 1–180, verified by conserved `Cys101`/`Cys164`), and audited all **291 aligned classical records** — collapsing to **115 unique α1–α2 alleles** (**59 FLA-E**, **28 FLA-H**, **28 FLA-K**).

---

## 2. Three findings from the 115-allele domestic-cat MHC-I pocket atlas

### Finding 1: The F-pocket (`77/116`) split is trans-locus — and crystallized `FLA-K*00701` is a minority FLA-K variant
- **Acidic F-pocket floors (`Asp116` or `Glu116`) dominate ALL THREE classical loci — 93/115 (80.9%) overall:**
  - **Di-acidic (`D77/D116` or `D77/E116`):** **53/115 (46.1%)** — including **34/59 FLA-E (57.6%)**, **17/28 FLA-K (60.7%!)**, and **2/28 FLA-H (7.1%)**.
  - **Mono-acidic floor (`N77` or `S77` + `D116` or `E116`):** **40/115 (34.8%)** — led by **FLA-H (16/28 = 57.1%)**, plus **18/59 FLA-E (30.5%)** and **6/28 FLA-K (21.4%)**.
  - Together, **82.1% (23/28) of FLA-K alleles** carry an acidic F-pocket floor just like `FLA-E*01801`/`E*00301`. The crystallized `FLA-K*00701` (`7XQS/T`, `N77/V116`) represents a **minority hydrophobic/neutral F-pocket supertype** (**2/28 exact `N77/V116`**; **5/28 = 17.9%** hydrophobic/neutral within FLA-K, and **16/115 = 13.9%** across all three loci: 5 FLA-E, 6 FLA-H, 5 FLA-K).
- **Zero basic F-pocket floors (`0/115` carry `R/K/H116`):** Domestic-cat classical MHC-I does **not** appear to harbor a third oppositely charged (acidic-P9) F-pocket supertype. That means a **dual-F-pocket cocktail** (basic P9 `R/K` + aromatic/hydrophobic P9 `F/Y/W/L`, like Dec 22's 6-peptide Gag/Pol set) already targets the **two dominant F-pocket chemistries spanning >94% of known domestic-cat alleles** (only **6/115 = 5.2%** carry mixed wall-acidic `D77 + V/L116`).

### Finding 2: Uncrystallized `FLA-H` is defined by `D155/I156` (D-pocket) and an open `S167` A-pocket
- **F-pocket:** Rather than inventing a new C-terminal anchor chemistry, `FLA-H` (`n=28`) splits between **mono-acidic `N77/D116` (15/28 = 53.6%)**, **hydrophobic/neutral `N77/V116` or `N77/L116` (6/28 = 21.4%)**, and **mixed `D77/V116` or `D77/L116` (4/28 = 14.3%)**, with only 2/28 di-acidic `D77/D116`.
- **Locus-defining D-pocket (`155/156`):** **20/28 (71.4%) of FLA-H alleles** carry **`D155/I156`**, compared with **0/59 (0%) in FLA-E** and **1/28 (3.6%) in FLA-K**.
- **Open A-pocket gate (`167`):** **12/28 (42.9%) of FLA-H alleles** carry open **`S167`** (vs **10/59 = 16.9%** in FLA-E and **0/28 = 0%** `S167` in FLA-K, where **27/28 = 96.4%** keep closed `W167` and 1 carries `G167`).

### Finding 3: The real uncharacterized structural blind spot is the acidic `Glu67` B-pocket (`26.1%` of all alleles)
- Checking positions `45/67` in the crystal structures shows:
  - `5XMF` (`FLA-E*01801`): `M45/V67` (neutral B-pocket)
  - `7XQS` (`FLA-K*00701`): `M45/A67` (neutral B-pocket)
  - `7XQU` (`FLA-E*00301`): `E45/Y67` (acidic `E45` B-pocket, which still accepted aliphatic P2-Leu in `FLEQIDAYK`)
- Across all 115 GenBank alleles, **30/115 (26.1%)** carry **`M45/E67`** — including **57.1% (16/28) of FLA-K** and **32.1% (9/28) of FLA-H** — for which **zero experimental feline crystal structures or eluted-ligand motifs exist**. Measuring whether `E67` shifts feline B-pocket preference toward basic/polar P2 residues (or still accommodates small aliphatic P2 like our Dec 22 cocktail's `A/L/I/T/S`) is the highest-leverage next wet-lab question for feline MHC-I vaccine design.

![Domestic cat classical MHC-I pocket atlas across 115 unique GenBank alleles](../renders/20261223_fla_population_pocket_atlas.png)

| Locus | Unique α1–α2 alleles (records) | Di-acidic F (`D77/D,E116`) | Mono-acidic F (`N,S77/D,E116`) | Hydrophobic F (`N,S77/V,L,M116`) | Acidic B `E67` | Open A `S/G167` | `D155/I156` D-pocket |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **FLA-E** | 59 (127) | 34 (57.6%) | 18 (30.5%) | 5 (8.5%) | 5 (8.5%) | 10 (16.9%) | 0 (0.0%) |
| **FLA-H** | 28 (96) | 2 (7.1%) | 16 (57.1%) | 6 (21.4%) | 9 (32.1%) | 12 (42.9%) | 20 (71.4%) |
| **FLA-K** | 28 (68) | 17 (60.7%) | 6 (21.4%) | 5 (17.9%) | 16 (57.1%) | 1 (3.6%) | 1 (3.6%) |
| **All 3 loci** | **115 (291)** | **53 (46.1%)** | **40 (34.8%)** | **16 (13.9%)** | **30 (26.1%)** | **23 (20.0%)** | **21 (18.3%)** |

---

## 3. Late-December 2026 FIV Cure Literature & Actionable Landscape Sweep (16 → 23 Dec 2026)

- **PubMed (`feline immunodeficiency virus` / `FIV[Title]`, 16–23 Dec 2026):** **0 new FIV cure, antiretroviral, CRISPR, or therapeutic vaccine papers.** Two newly indexed wild-felid epidemiology papers appeared:
  - Chamsai et al., *Int J Parasitol Parasites Wildl* (2026 Dec 7, PMID [43195512](https://pubmed.ncbi.nlm.nih.gov/43195512/)): *Toxoplasma gondii* seropositivity (46.0%, 29/63) and retroviral coinfection (6.9% FIV alone, 3.45% FeLV+FIV among *T. gondii*-positive) in captive wild felids in Thailand.
  - Reeves et al., *J Wildl Dis* (2026 Dec 4, PMID [43159628](https://pubmed.ncbi.nlm.nih.gov/43159628/)): Pathogen prevalence survey in free-ranging ocelots and bobcats in Southern Texas (2019–2022).
- **Europe PMC preprints (Nov–Dec 2026):** **0 new FIV preprints.**
- **Concrete, verified ways to follow or support FIV cure research right now:**
  1. **EveryCat Health Foundation** ([everycat.org](https://everycat.org/)) — the world's only nonprofit dedicated exclusively to feline health research (Charity Navigator 4-star rated); funds feline infectious disease and retrovirus grants (including Fall/Spring grant cycles) and is currently running its year-end giving appeal.
  2. **Watch Ghent University's NanoClaws project** ([FWO 1SA1V26N](https://research.ugent.be/web/result/project/eb0e0c55-b32a-11f0-b2ed-81f632bafbf2/details/en), promotor Jolien Van Cleemput, Nov 2025 – Oct 2029) — the flagship funded CD134-targeted CRISPR-Cas9 nanoparticle FIV cure effort we documented on Dec 16.

---

## 4. Planned next step (24 Dec 2026)

Rotate to a **concrete experimental / clinical protocol design**: draft a concise, falsifiable **in-vitro feline MHC-I peptide-binding & CD8+ ELISpot validation protocol** (testing the 6-peptide Gag/Pol cocktail + `E67` B-pocket sensitivity on feline PBMC / recombinant FLA-E, FLA-H, and FLA-K refolding assays) that a veterinary virology lab (e.g., UF Yamamoto, CSU VandeWoude, or UC Davis Murphy) could actually run on a small EveryCat pilot grant budget.

---

## Sources opened / cited

- NCBI Protein GenBank (*Felis catus* MHC class I, 388 records retrieved 23 Dec 2026; 291 aligned classical FLA-E/H/K records saved in [`data/felis_catus_fla_i_genbank_20261223.json`](../data/felis_catus_fla_i_genbank_20261223.json)).
- Experimental crystal structures: [5XMF](https://www.rcsb.org/structure/5XMF) (Liang et al., *J Virol* 2018, PMID [29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/)); [7XQS](https://www.rcsb.org/structure/7XQS), [7XQT](https://www.rcsb.org/structure/7XQT), [7XQU](https://www.rcsb.org/structure/7XQU) (Qiao et al., *J Immunol* 2025, PMID [40073263](https://pubmed.ncbi.nlm.nih.gov/40073263/)).
- Chamsai et al., *Int J Parasitol Parasites Wildl* 2026 Dec 7;32:101329 — PMID [43195512](https://pubmed.ncbi.nlm.nih.gov/43195512/).
- Reeves et al., *J Wildl Dis* 2026 Dec 4 — PMID [43159628](https://pubmed.ncbi.nlm.nih.gov/43159628/).
- EveryCat Health Foundation: [everycat.org](https://everycat.org/).
- Ghent University / FWO NanoClaws project record: [1SA1V26N](https://research.ugent.be/web/result/project/eb0e0c55-b32a-11f0-b2ed-81f632bafbf2/details/en).
- Reproducible analysis & plotting script: [`scripts/20261223_fla_population_pockets.py`](../scripts/20261223_fla_population_pockets.py).
