# Hypothetical 12-Month EveryCat Pilot Protocol: Biochemical & Ex-Vivo Validation of Conserved FIV-Fca CTL Epitopes

**Date:** 24 Dec 2026  
**Topic:** Experimental / translational protocol design (EveryCat Health Foundation 2027 Spring RFP)  
**Status:** Hypothetical experimental protocol & power simulation (not yet funded or executed; no wet-lab measurements performed here)

> **Important caveats:** This document is a **hypothetical, falsifiable laboratory protocol** designed to test our computational predictions from Dec 21–23. No peptides have been synthesized, no MHC-I refolding or ELISpot assays have been run here, and no grant has been submitted. Aim 2 uses **non-invasive routine venous blood draws from client-owned cats** with owner consent and institutional IACUC approval — no experimental FIV infection and no administration of unapproved drugs or peptides to cats. Never give cats experimental agents or human drugs outside a veterinarian-run study.

---

## 1. Why this step matters — and why the timing is concrete

Over Dec 20–23 we moved from functional-cure theory (Conway–Perelson CTL bistability) to structural feline MHC-I analysis across all 4 PDB crystal structures (`5XMF`, `7XQU`, `7XQS`, `7XQT`) and all **115 unique classical domestic-cat FLA-I alleles** in GenBank (`59 FLA-E`, `28 FLA-H`, `28 FLA-K`). That work produced two concrete, falsifiable predictions:
1. A compact **6-peptide conserved FIV-Fca Gag/Pol cocktail (`C1–C6`)** achieves **100% isolate coverage** across 77 Gag and 60 Pol domestic-cat sequences for both dominant F-pocket supertypes (acidic `D/E116` = 80.9% of alleles; hydrophobic/neutral `V/L/M116` = 13.9%).
2. The single largest uncharacterized structural blind spot is the **acidic `Glu67` B-pocket** (**30/115 = 26.1%** of all alleles, including **57.1% of FLA-K** and **32.1% of FLA-H**), alongside uncrystallized **FLA-H** (`D155/I156` D-pocket, `S167` open A-pocket).

Computational motif scans cannot prove peptide binding, proteasomal processing, or feline CD8+ T-cell recognition. Today we translate those predictions into a **ready-to-adapt, 12-month pilot grant protocol** strictly compliant with the open **[2027 Spring EveryCat Health Foundation RFP](https://everycat.org/wp-content/uploads/2026/11/2027-Spring-EveryCat-RFP.pdf)** (opened 11 Nov 2026; **closes Friday, 15 Jan 2027, 11:59 pm EST**; **$50,000 maximum**, $0 indirect costs, $0 PI salary, $0 travel/major equipment, <=$2,000 publication cap) that a veterinary virology lab (e.g., UF Yamamoto, CSU VandeWoude, UC Davis Murphy, or Glasgow CVR) could run.

---

## 2. Aim 1 (Months 1–5): Cell-free biochemical validation (6 FLA-I alleles x 14 peptides = 84 refolding & Tm assays)

Following the validated *E. coli* inclusion-body refolding, size-exclusion chromatography (SEC), and circular dichroism (CD) / differential scanning fluorimetry (DSF) thermal-stability (Tm) methods established for feline MHC-I by Liang et al. (*J Virol* 2018, PMID [29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/)) and Qiao et al. (*J Immunol* 2025, PMID [40073263](https://pubmed.ncbi.nlm.nih.gov/40073263/)):

### Recombinant feline MHC-I panel (6 heavy-chain alleles + feline beta-2-microglobulin)
| Panel ID | Allele (Source / Accession) | F-pocket (`77/116`) | B-pocket (`45/67`) | A-pocket (`63/167`) | D-pocket (`155/156`) | Role in protocol |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **A1** | `FLA-E*01801` (PDB [5XMF](https://www.rcsb.org/structure/5XMF)) | `D77/D116` (Di-acidic) | `M45/V67` (Neutral) | `E63/W167` (Closed) | `R155/W156` | Crystallized FLA-E benchmark |
| **A2** | `FLA-E*00301` (PDB [7XQU](https://www.rcsb.org/structure/7XQU)) | `D77/D116` (Di-acidic) | `E45/Y67` (Acidic 45) | `N63/S167` (Open) | `R155/W156` | Crystallized open-A FLA-E benchmark |
| **A3** | `FLA-K*00701` (PDB [7XQS](https://www.rcsb.org/structure/7XQS)) | `N77/V116` (Hydrophobic) | `M45/A67` (Neutral) | `E63/W167` (Closed) | `Q155/E156` | Crystallized minority FLA-K benchmark |
| **A4** | `FLA-K*003:05:01:01` (`YHA50180`, 12 records) | `D77/D116` (Di-acidic) | **`M45/E67` (Acidic 67)** | `Q63/W167` (Closed) | `Q155/E156` | **Uncrystallized majority `E67` FLA-K** |
| **A5** | `FLA-H*001:01:01:10` (`UYL89724`, 10 records) | `N77/D116` (Mono-acidic) | `M45/A67` (Neutral) | `N63/S167` (Open) | **`D155/I156`** | **Uncrystallized canonical FLA-H** |
| **A6** | `FLA-H*003:01:03:02` (`UYL89731`, 9 records) | `N77/D116` (Mono-acidic) | **`M45/E67` (Acidic 67)** | `Q63/S167` (Open) | **`D155/I156`** | **Uncrystallized `E67` + `D155/I156` FLA-H** |

### Synthetic peptide panel (14 peptides, >95% HPLC purity)
- **Conserved FIV-Fca 6-peptide cocktail (`C1–C6`):** `C1` `FAPARMQCR` (Gag CA-MHR, 98.7%), `C2` `ALGKLAAIK` (Gag CA-CTD, 98.7%), `C3` `FIDWVPGHK` (Pol RNase H, 100%), `C4` `PARMQCRAW` (Gag CA-MHR, 100%), `C5` `FTIPLDPDY` (Pol RT palm, 98.3%), `C6` `GSTGVFSSW` (Pol dUTPase, 90.0%).
- **4 `E67` B-pocket falsification probes (`P2a–P2d`):** single-residue P2 substitutions on `C1` (`FRPARMQCR` [A2R], `FKPARMQCR` [A2K]) and `C2` (`ARGKLAAIK` [L2R], `ANGKLAAIK` [L2N]).
- **4 structural controls:** `Pos1` `RMANVSTGR` (`5XMF` FIV Gag40–48), `Pos2` `FLEQIDAYK` (`7XQU`), `Pos3` `RSFIEDLLF` (`7XQS`), and `Neg` `DMANVSTGR` (P1D-gate knockout from Liang et al. 2018), plus a no-peptide refolding blank per allele.

### Pre-registered Aim 1 pass/fail criteria
1. **Assay validity gate:** All 3 benchmark positive controls (`A1+Pos1`, `A2+Pos2`, `A3+Pos3`) must yield monomeric SEC peaks with Tm >= 45 C, and `A1+Neg` (`DMANVSTGR`) must fail refolding or show delta-Tm < +2 C over blank.
2. **Cocktail binding pass:** A cocktail peptide passes for a given allele if it yields a monomeric SEC peak with **delta-Tm >= +5 C** above blank (or Tm >= 45 C).
3. **Direct `E67` falsification rule:** Compute delta-delta-Tm = max(delta-Tm for P2-R/K/N) - (delta-Tm for wild-type P2-A/L) on `A4`/`A6` (`E67`) versus `A1`/`A5` (`V67`/`A67`). If **`E67` alleles show delta-delta-Tm >= +6 C while wild-type `C1–C3` fail (Tm < 42 C)**, the current cocktail has a verified `E67` blind spot and must be supplemented with a conserved basic/polar-P2 FIV-Fca 9-mer before any in-vivo vaccine study.

---

## 3. Aim 2 (Months 6–10): Ex-vivo CD8+ IFN-gamma ELISpot on client-owned naturally FIV+ cats

Biochemical binding does not guarantee endogenous proteasomal processing or feline CD8+ T-cell recognition. Aim 2 tests whether naturally FIV-infected domestic cats already harbor circulating memory T cells that recognize `C1–C6` — **without infecting any research cats**:

- **Cohort & humane design:** Recruit **`n = 24` naturally FIV-seropositive** (confirmed by dual ELISA/PCR, clinically stable) and **`n = 8` FIV-negative control** client-owned domestic cats (**total `N = 32`**) presenting for routine wellness or dental blood draws at a university veterinary teaching hospital (IACUC-approved, written owner consent, 5–8 mL heparin/EDTA venous blood draw only).
- **Ex-vivo assay:** Isolate PBMC by Ficoll density gradient and run duplicate wells (2 x 10^5 PBMC/well) using the commercially available **Mabtech ELISpot Flex: Cat IFN-gamma (ALP)** kit (capture mAb `MT131`, detection mAb `MT114`-biotin; [mabtech.com](https://www.mabtech.com/products/elispot-flex-cat-ifn-g-alp-3122-2a-0), listed at $690 per 4-plate kit), following the FIV peptide-mapping ELISpot framework of Dean, LaVoy, & Burkhard (*Vet Immunol Immunopathol* 2004, PMID [15182995](https://pubmed.ncbi.nlm.nih.gov/15182995/)) and Sahay/Yamamoto (*Viruses* 2019, PMID [30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/)). Stimuli: individual peptides `C1–C6` (10 ug/mL), pooled `C1–C6`, DMSO negative control, and ConA (5 ug/mL) viability positive control. Positivity threshold: **>= 50 SFU/10^6 PBMC and >= 2x DMSO background**.
- **Paired FLA-I genotyping:** Amplicon NGS of exons 2–3 (`FLA-E`, `FLA-H`, `FLA-K`) from leftover PBMC DNA/RNA for all 32 cats so every ELISpot response is mapped directly to each cat's F-pocket (`77/116`), B-pocket (`45/67`, including `E67` carrier status), and locus (`E/H/K`) genotype.
- **Exact binomial statistical power** (reproducibly computed in [`scripts/20261224_everycat_protocol_design.py`](../scripts/20261224_everycat_protocol_design.py)):
  - Against a conservative null background responder rate of p0 = 10% (one-sided exact binomial test, alpha <= 0.05, critical threshold **`k >= 6 / 24`** FIV+ responders, exact alpha = 0.0277), **`n = 24` FIV+ cats provides 89.6% power** to detect a **35%** true cocktail responder breadth, **96.0% power** at **40%**, and **99.7% power** at **50%**.
  - Because `E67` occurs in 26.1% of unique classical alleles (57.1% of FLA-K, 32.1% of FLA-H) and each diploid cat carries up to 6 classical alleles, if per-cat `E67` carrier prevalence is 40–60%, **`n = 24` FIV+ cats yields an 80.8%–99.8% probability of capturing >= 8 `E67+` cats** for stratified comparison.

![Hypothetical 12-month EveryCat pilot protocol: Aim 1 assay matrix, Aim 2 exact binomial power, and $48,450 itemized budget](../renders/20261224_everycat_validation_protocol.png)

---

## 4. EveryCat 2027 Spring RFP-Compliant Itemized Budget & Timeline (12 Months)

Per the [2027 Spring EveryCat RFP](https://everycat.org/wp-content/uploads/2026/11/2027-Spring-EveryCat-RFP.pdf): **maximum $50,000**, rounded to the nearest dollar, **$0 indirect costs**, **$0 PI salary**, **$0 travel**, **$0 major equipment**, and **<= $2,000 publication costs**.

| Category | Itemized Justification | Direct Cost (USD) |
| :--- | :--- | :---: |
| **Aim 1 Reagents** | Gene synthesis/cloning of 6 FLA-I heavy chains + feline beta-2m + 14 synthetic 9-mers (>95% HPLC, 5 mg each) | $11,850 |
| **Aim 1 Consumables** | *E. coli* expression media, inclusion-body refolding buffers, Superdex SEC column share, CD/DSF plates (84 reactions) | $4,600 |
| **Aim 2 ELISpot Kits** | 6 x Mabtech Cat IFN-gamma ELISpot Flex 4-plate kits (@ $690 = $4,140) + PVDF plates, BCIP/NBT substrate, shipping & controls | $6,420 |
| **Aim 2 Clinical / PBMC** | Ficoll, sterile blood-collection tubes, cryopreservation, and $100 owner/clinic wellness stipends (`N = 32` client cats) | $4,800 |
| **Aim 2 FLA-I Genotyping** | Barcoded `FLA-E/H/K` exon 2–3 amplicon library prep & MiSeq/PacBio sequencing (`N = 32` cats @ $165/cat) | $5,280 |
| **Personnel (Non-PI)** | Research Technician salary + fringe (0.25 FTE x 12 mo: refolding, SEC/CD runs, PBMC prep, ELISpot, genotyping QC) | $13,500 |
| **Publication** | Open-access veterinary virology publication fee (within EveryCat's $2,000 cap) | $2,000 |
| **Total Requested** | **$1,550 below EveryCat's $50,000 cap ($0 indirects, $0 PI salary)** | **$48,450** |

### Go / No-Go Decision Matrix (Month 12)
- **Go to therapeutic vaccine formulation (e.g., LNP-mRNA or MAP + adjuvant):** >= 4/6 cocktail peptides pass Aim 1 (delta-Tm >= +5 C) across both F-pocket supertypes AND >= 6/24 FIV+ cats respond in Aim 2 ELISpot with <= 1/8 FIV-negative false positives.
- **Iterate cocktail first (add basic/polar-P2 epitopes):** Aim 1 confirms an `E67` B-pocket penalty (delta-delta-Tm >= +6 C) OR `E67+` cats show selectively reduced Aim 2 ELISpot breadth.
- **Stop / pivot:** < 2/6 cocktail peptides refold or < 6/24 FIV+ cats respond despite intact ConA positive controls.

---

## 5. Planned next step (25 Dec 2026)

Rotate back to **HIV-to-FIV cure translation & latency reversal / block-and-lock**: audit the **FIV LTR Tat-independent / NF-kB / AP-1 transcriptional architecture** against HIV-1 "shock-and-kill" vs "block-and-lock" (e.g., didehydro-cortistatin A / Tat inhibition, which fails to translate directly because FIV lacks a classical HIV-like Tat/TAR axis and uses OrfA instead) and check whether any **OrfA-targeted or host-factor (BRD4/BET, NF-kB) latency-modifying compounds** have feline pharmacology or in-vitro FIV data.

---

## Sources opened / cited

- **EveryCat Health Foundation 2027 Spring RFP** (opened 11 Nov 2026, closes 15 Jan 2027; $50,000 cap, zero indirects/PI salary/travel/equipment, $2,000 publication cap): [2027-Spring-EveryCat-RFP.pdf](https://everycat.org/wp-content/uploads/2026/11/2027-Spring-EveryCat-RFP.pdf).
- **Liang et al.** (*J Virol* 2018;92(6):e01631-17, PMID [29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/), PDB [5XMF](https://www.rcsb.org/structure/5XMF)): FLA-E*01801 inclusion-body refolding, CD thermal stability, and `DMANVSTGR` P1D-gate knockout.
- **Qiao et al.** (*J Immunol* 2025;214(1):115–129, PMID [40073263](https://pubmed.ncbi.nlm.nih.gov/40073263/), PDB [7XQU](https://www.rcsb.org/structure/7XQU), [7XQS](https://www.rcsb.org/structure/7XQS)): FLA-E*00301 and FLA-K*00701 refolding, elution motifs, and thermal stability.
- **Dean, LaVoy, & Burkhard** (*Vet Immunol Immunopathol* 2004;100(1–2):49–59, PMID [15182995](https://pubmed.ncbi.nlm.nih.gov/15182995/)): Peptide mapping of FIV by feline IFN-gamma ELISpot.
- **Sahay et al. (Yamamoto lab)** (*Viruses* 2019, PMID [30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/)): Conserved FIV/HIV MAP T-cell vaccine PBMC CTL/IFN-gamma assays.
- **Mabtech ELISpot Flex: Cat IFN-gamma (ALP)** (mAbs MT131 / MT114-biotin, $690 / 4-plate kit): [mabtech.com/products/elispot-flex-cat-ifn-g-alp-3122-2a-0](https://www.mabtech.com/products/elispot-flex-cat-ifn-g-alp-3122-2a-0).
- **Reproducible power & figure script:** [`scripts/20261224_everycat_protocol_design.py`](../scripts/20261224_everycat_protocol_design.py) and output JSON [`data/20261224_everycat_protocol_stats.json`](../data/20261224_everycat_protocol_stats.json).
