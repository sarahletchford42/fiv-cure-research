# Multi-Allele Feline MHC-I (FLA-I) Pocket Comparison & Conserved FIV-Fca CTL Cocktail

**Date:** 22 Dec 2026  
**Topic:** Therapeutic T-cell vaccine / multi-allele feline MHC-I structural immunology  
**Status:** Computational structural analysis & sequence-motif prediction (not experimental peptide-binding IC50 or in-vivo immunogenicity)

> **Important caveats:** This analysis compares four experimental X-ray crystal structures of domestic cat MHC class I (**FLA-E\*01801**, **FLA-E\*00301**, **FLA-K\*00701**) and screens domestic-cat FIV-Fca sequences using **structure-inferred anchor motifs**. These are **predictions, not experimental binding measurements** (no MHC-I refolding or T-cell ELISpot was performed here). No experimental crystal structure exists yet for the third classical domestic-cat MHC-I locus (**FLA-H**). Never administer experimental agents, peptides, or human drugs to cats outside a veterinarian-run study.

---

## 1. Why this step matters

On Dec 20 we modeled why a functional FIV cure requires boosting CD8+ CTL effector strength (*m*) alongside reservoir debulking (Conway-Perelson post-treatment control bistability). On Dec 21 we audited Yamamoto's conserved Gag/Pol MAP vaccine epitopes against domestic-cat FIV-Fca (`n=77` Gag, `n=60` Pol) and the first feline MHC-I crystal structure, **FLA-E\*01801** ([PDB 5XMF](https://www.rcsb.org/structure/5XMF), Liang et al. 2018).

Outbred domestic cats, however, express **three classical polymorphic MHC-I loci — FLA-E, FLA-H, and FLA-K** (Okano et al., *Front Genet* 2020, DOI [10.3389/fgene.2020.00750](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2020.00750/full)). A therapeutic CTL vaccine designed around a single FLA-E allele would leave cats expressing divergent alleles uncovered. Today we compare **all four experimental feline MHC-I crystal structures currently in the PDB** — adding **FLA-E\*00301** ([7XQU](https://www.rcsb.org/structure/7XQU), 2.6 A) and **FLA-K\*00701** ([7XQS](https://www.rcsb.org/structure/7XQS), 2.69 A; [7XQT](https://www.rcsb.org/structure/7XQT), 2.8 A) from Qiao et al. (*J Immunol* 2025;214(1):115-129, PMID [40073263](https://pubmed.ncbi.nlm.nih.gov/40073263/)) — against **FLA-E\*01801** ([5XMF](https://www.rcsb.org/structure/5XMF), 2.1 A) to test whether a compact 4-6 peptide conserved Gag/Pol cocktail can cover all three solved alleles across circulating domestic-cat FIV-Fca.

---

## 2. Structural comparison of the four FLA-I crystal structures

*Numbering note:* Chain A of `5XMF` carries a **+1 residue-numbering offset** (`Gly2-Ser3-His4...` vs standard `Gly1/Ala1-Ser2-His3...` in `7XQS`/`7XQT`/`7XQU`). Subtracting 1 from `5XMF` heavy-chain residue numbers aligns all four alpha1-alpha2 domains (residues 1-180) identically.

- **Backbone architecture is tightly conserved:** Pairwise alpha1-alpha2 C-alpha RMSD across all 180 residues is **0.45-0.79 A** (`5XMF` vs `7XQU`: **0.71 A**, 90.6% identity; `5XMF` vs `7XQS`: **0.60 A**, 83.9% identity; `7XQS` vs `7XQT`: **0.45 A**; `7XQU` vs `7XQS`: **0.70 A**, 83.3% identity).
- **F-pocket (P9) splits FLA-E and FLA-K into mutually exclusive C-terminal supertypes:**
  - **FLA-E\*01801 (`5XMF`)** and **FLA-E\*00301 (`7XQU`)** share an **acidic F-pocket (`Asp77` + `Asp116`, net pocket charge -1)** that forms dual salt bridges to **basic P9 anchors**: P9-Arg in `5XMF` (`RMANVSTGR`) contacts `Asp77` at **2.8 A** and `Asp116` at **2.8 A**; P9-Lys in `7XQU` (`FLEQIDAYK`) contacts `Asp77` at **2.8 A** and `Asp116` at **2.6 A**.
  - **FLA-K\*00701 (`7XQS` / `7XQT`)** replaces both acidic residues with **neutral/hydrophobic `Asn77` + `Val116`** (plus `Val81`/`Leu95`, net pocket charge +1 from conserved `Lys146`), anchoring **bulky aromatic/hydrophobic P9-Phe** in both `RSFIEDLLF` (`7XQS`) and `RSAVEDLLF` (`7XQT`).
  - **Key structural takeaway:** Because FLA-E (`Asp77`/`Asp116` -> basic P9 `R`/`K`) and FLA-K (`Asn77`/`Val116` -> aromatic/hydrophobic P9 `F`/`Y`/`W`/`L`) have mutually exclusive F-pocket chemistries, **no single 9-mer peptide can simultaneously bind both loci**.
- **A-pocket (P1) gate is shared across loci (`FLA-E*01801` and `FLA-K*00701`) but naturally opened in `FLA-E*00301`:**
  - Both **FLA-E\*01801 (`5XMF`)** and **FLA-K\*00701 (`7XQS`/`7XQT`)** carry the **`Glu63`/`Trp167` P1D gate** (blocking acidic P1 and favoring basic/non-acidic P1; all three co-crystallized peptides carry P1-Arg).
  - **FLA-E\*00301 (`7XQU`)** carries **`Asn63`/`Ser167`** — the exact natural counterpart of the `W167S` mutation Liang et al. engineered in `5XMM` — opening the A-pocket to accept bulky aromatic P1-Phe (`FLEQIDAYK`).
- **D-pocket (P3) flips charge between loci:** Both FLA-E alleles carry **`Arg155`/`Trp156`** (net +1), whereas **FLA-K\*00701** carries **`Gln155`/`Glu156`** (net -1).

![3D structural comparison of FLA-E*01801, FLA-E*00301, and FLA-K*00701 peptide-binding grooves](../renders/20261222_fla_three_allele_pockets.png)

---

## 3. Multi-allele audit of Yamamoto MAPs & conserved FIV-Fca Gag/Pol cocktail

Using transparent, structure-inferred screening motifs (`FLA-E*01801`: P1 != D/E, P2 in {M,T,A,V,I,L,S}, P9 in {R,K}; `FLA-E*00301`: P1 open, P2 in {L,I,V,M,A,F}, P9 in {K,R}; `FLA-K*00701` strict: P1 != D/E, P2 in {S,T,A}, P9 in {F,Y,W}; broad: P2 in {S,T,A,V,M,L}, P9 in {F,Y,W,L,M}), we audited Yamamoto's MAP2v/3/4/5 peptides (Sahay et al., *Viruses* 2019, PMID [30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/)) and scanned all **77 domestic-cat FIV-Fca Gag** and **60 Pol** sequences (`data/fiv_fca_gag_77.fasta`, `data/fiv_fca_pol_60.fasta`):

1. **Why Yamamoto's MAP4 (`FAPARMQCRAWYLEA`, Gag CA-MHR) is a natural 3-allele super-epitope:**
   - MAP4 contains **both** a **Dual-FLA-E 9-mer** (`FAPARMQCR`, 76/77 = **98.7%** exact) **and** an overlapping **Strict FLA-K\*00701 9-mer** shifted by just 2 residues (`PARMQCRAW`, 77/77 = **100.0%** exact), plus a broad FLA-K 9-mer (`RMQCRAWYL`, 100.0%).
   - By contrast, **MAP5** (`GRRYVWCSLPQGWVLSPLIY`, 63.3% exact) contains no FLA-E 9-mer and only a broad FLA-K\*00701 candidate (`CSLPQGWVL`); **MAP2v** (`KKKSGKWRLLIDFRVLNKL`, 0.0% exact due to synthetic M9L) embeds Dual-FLA-E `LIDFRVLNK` and broad-FLA-K `RLLIDFRVL`; and **MAP3** (`AEVKLYLKQSLSIANA`, 92.2% exact) has **zero** 9-mers for any of the three solved alleles unless N-terminally extended by 1 aa (`T305` -> `TAEVKLYLK`, Dual-FLA-E, 96.1%).
2. **A compact 6-peptide conserved Gag+Pol cocktail achieves 100% isolate coverage across all three solved alleles:**

| ID | 9-mer | Gene / Domain | Exact FIV-Fca Conservation | Solved Alleles Covered |
| :--- | :--- | :--- | :---: | :--- |
| **C1** | `FAPARMQCR` | Gag CA-MHR (in MAP4) | **76/77 (98.7%)** | FLA-E\*01801 + FLA-E\*00301 |
| **C2** | `ALGKLAAIK` | Gag CA-CTD | **76/77 (98.7%)** | FLA-E\*01801 + FLA-E\*00301 |
| **C3** | `FIDWVPGHK` | Pol RNase H | **60/60 (100.0%)** | FLA-E\*01801 + FLA-E\*00301 |
| **C4** | `PARMQCRAW` | Gag CA-MHR (in MAP4) | **77/77 (100.0%)** | FLA-K\*00701 (strict) |
| **C5** | `FTIPLDPDY` | Pol RT palm (adj. `DIGDAY`) | **59/60 (98.3%)** | FLA-K\*00701 (strict) |
| **C6** | `GSTGVFSSW` | Pol dUTPase Motif V P-loop | **54/60 (90.0%)** | FLA-K\*00701 (strict) |

- **Isolate coverage:** Across domestic-cat FIV-Fca, **77/77 Gag isolates (100.0%)** and **60/60 Pol isolates (100.0%)** carry exact matches for **both** Dual-FLA-E (`E*01801` + `E*00301`) **and** Strict-FLA-K (`K*00701`) epitopes — with **3 independent epitopes per allele** (Gag + Pol combined) to resist single-site viral escape.
- **Compact 52-aa string-of-beads option:** Because `FAPARMQCR` (C1) and `PARMQCRAW` (C4) overlap inside the 11-mer `FAPARMQCRAW`, and `GSTGVFSSW` (C6) overlaps Dual-FLA-E `GVFSSWVDR` (90.0%) inside the 12-mer `GSTGVFSSWVDR`, just **5 short conserved segments (52 aa total)** encode **4 Dual-FLA-E + 3 Strict-FLA-K 9-mers**.

![Multi-allele FLA-I pocket divergence and FIV-Fca cocktail coverage](../renders/20261222_fla_multi_allele_cocktail.png)

---

## 4. Limitations & planned next step

- **Missing classical locus:** No experimental crystal structure or eluted-ligand motif exists yet for **FLA-H**; experimental feline MHC-I immunopeptidomics (or pan-allele modeling validated against feline refolding assays) is needed before claiming full outbred cat population coverage.
- **Processing & TCR immunogenicity not modeled:** Anchor-motif matching is necessary but not sufficient — proteasomal cleavage, TAP transport, and feline CD8+ T-cell repertoire availability require wet-lab validation.
- **Planned next step (Dec 23):** Run a **literature & clinical-landscape sweep** across PubMed, bioRxiv, EveryCat Health Foundation, End FIV, Ghent (Van Cleemput / NanoClaws), UF (Yamamoto), CSU (VandeWoude), UC Davis (Murphy), and Glasgow CVR for any new late-2026 FIV cure, antiretroviral, or feline MHC-I/vaccine papers, and identify one concrete **FLA-H pocket-sequence audit or actionable lab/funding step** for the user.

---

## Sources opened / cited

- Qiao P, Yue C, Peng W, ..., Gao GF, Wu G, Liu J. *J Immunol* 2025;214(1):115-129 — PMID [40073263](https://pubmed.ncbi.nlm.nih.gov/40073263/) / DOI `10.1093/jimmun/vkae006` (FLA-K\*00701 and FLA-E\*00301 crystal structures and coronavirus peptide cross-presentation).
- Liang R, Sun Y, Liu Y, ..., Xia C. *J Virol* 2018;92(6):e01631-17 — PMID [29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/) (FLA-E\*01801 crystal structure `5XMF` with FIV Gag40-48 `RMANVSTGR` and P1D gate `Glu63`/`Trp167`).
- Okano M, Miyamae J, Suzuki S, ..., Shiina T. *Front Genet* 2020;11:750 — DOI [10.3389/fgene.2020.00750](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2020.00750/full) (classical domestic-cat FLA-E, FLA-H, FLA-K loci and `K*00701` haplotype sharing).
- Sahay B, Aranyos AM, Mishra M, ..., Yamamoto JK. *Viruses* 2019;11(2):136 — PMID [30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/) (MAP2v/3/4/5 vaccine epitopes).
- RCSB PDB crystal structures: [5XMF](https://www.rcsb.org/structure/5XMF), [7XQS](https://www.rcsb.org/structure/7XQS), [7XQT](https://www.rcsb.org/structure/7XQT), [7XQU](https://www.rcsb.org/structure/7XQU).
- Domestic-cat FIV-Fca alignments: [`data/fiv_fca_gag_77.fasta`](../data/fiv_fca_gag_77.fasta) (`n=77`), [`data/fiv_fca_pol_60.fasta`](../data/fiv_fca_pol_60.fasta) (`n=60`).
- Reproducible scripts: [`scripts/20261222_render_fla_pockets.py`](../scripts/20261222_render_fla_pockets.py) and [`scripts/20261222_fla_multi_allele_pockets.py`](../scripts/20261222_fla_multi_allele_pockets.py).
