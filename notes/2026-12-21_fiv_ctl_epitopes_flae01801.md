# Dec 21, 2026 — Domestic cat MHC-I (FLA-E*01801) structural & conservation audit of FIV T-cell vaccine epitopes

> **Computational & structural audit note (not an in-vitro binding measurement, not veterinary advice).** The crystal geometry below comes directly from experimental X-ray data ([PDB 5XMF](https://www.rcsb.org/structure/5XMF), 2.1 Å; [Liang et al., *J Virol* 2018](https://pubmed.ncbi.nlm.nih.gov/29263258/)). All peptide conservation statistics and FLA-E*01801 motif scans are computational sequence analyses over GenBank domestic cat FIV (*Felis catus*, FIV-Fca) isolates — **not** experimental MHC binding or CTL killing measurements. Never give cats experimental vaccines or human drugs outside a veterinarian-run study.

---

## 1. Why this step?

Yesterday ([Dec 20](2026-12-20_hiv_to_fiv_functional_cure.md)), we translated 2026 human HIV functional-cure trials (RIO, Peluso *Nature*, Kiani *Nature*) into a Conway–Perelson post-treatment control model for cats. The takeaway was clear: if 1–3 doses of in-vivo CRISPR excision realistically deliver **1.5–2.2 logs of reservoir debulking** ([Dec 19](2026-12-19_antivector_immunity_redosing.md)), tipping a cat into durable ART-free remission requires a strong, stem-like **CD8⁺ cytotoxic T-cell (CTL) response** — making a conserved-epitope therapeutic T-cell vaccine the single highest-leverage partner to CRISPR debulking.

Today we test the concrete feline building blocks already in the literature:
1. **Yamamoto's protective multi-antigenic peptide (MAP) FIV vaccine** ([Sahay & Yamamoto et al., *Viruses* 2019, PMID 30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/)), whose four conserved Gag p24 and Pol RT peptides (`MAP2v`, `MAP3`, `MAP4`, `MAP5`) protected **12/13 (92.3%, preventable fraction 87.7%, *p* = 0.0057)** cats in Group 1bc (and **15/19 = 78.9%**, *p* = 0.0180 across all MAP groups) against heterologous FIV challenge via CD4⁺/CD8⁺ T-cell immunity.
2. **The experimental domestic cat MHC-I crystal structure bound to an FIV peptide: FLA-E\*01801 + FIV Gag40–48 (`RMANVSTGR`, RMA9)** ([PDB 5XMF](https://www.rcsb.org/structure/5XMF), 2.1 Å; mutant W167S in [PDB 5XMM](https://www.rcsb.org/structure/5XMM), 2.9 Å; [Liang et al., *J Virol* 2018, PMID 29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/)). *(Note: RCSB also holds three newer feline MHC-I structures solved with coronavirus peptides — FLA-K\*00701 in [7XQS](https://www.rcsb.org/structure/7XQS)/[7XQT](https://www.rcsb.org/structure/7XQT) and FLA-E\*00301 in [7XQU](https://www.rcsb.org/structure/7XQU) — making `5XMF` the only feline MHC-I crystal structure solved with an FIV peptide.)*

We ask three concrete questions:
- How conserved are Yamamoto's four MAP vaccine peptides and the crystallized `RMA9` peptide across **verified domestic cat FIV-Fca GenBank sequences**?
- Which embedded 9-mers actually satisfy the experimentally defined **FLA-E\*01801** binding motif?
- Does a proteome-wide scan of FIV-Fca Gag and Pol reveal even more conserved FLA-E\*01801-compatible 9-mers — including simple extensions of Yamamoto's own MAPs?

---

## 2. Experimental structural constraints from PDB 5XMF (FLA-E\*01801)

![Domestic cat MHC-I FLA-E*01801 binding FIV Gag40–48 (RMANVSTGR), PDB 5XMF](../renders/20261221_5XMF_FLAE01801_RMA9_groove.png)

In [PDB 5XMF](https://www.rcsb.org/structure/5XMF) (note: Chain A residue numbers in the PDB file are shifted by **+1** relative to canonical MHC-I numbering), Liang et al. established a sharp species-specific 9-mer binding motif for domestic cat **FLA-E\*01801**:

- **P1:** any residue **except D** (`P1 ≠ D`)
- **P2:** `M / T / A / V / I / L / S` (B pocket)
- **P9:** `R / K` (negatively charged F pocket)

Direct inter-atomic distances measured from `5XMF.pdb` confirm the physical basis of each pocket:
- **A pocket (P1D restriction gate):** **Trp167** (PDB `A:168`, **3.24 Å** to `P1 Arg NE`) walls off the left side of pocket A, forcing P1 side chains toward **Glu63** (PDB `A:64`, **2.72 Å** salt bridge/H-bond to `P1 Arg NH2`). Replacing P1 with negatively charged Asp causes electrostatic clash with Glu63 and abolishes refolding/binding (verified experimentally by the W167S mutant structure `5XMM` and CD melting in Liang et al.).
- **B pocket (P2 anchor):** Accommodates small-to-medium hydrophobic or polar side chains (`M, T, A, V, I, L, S`; `P2 Met` in `RMA9`).
- **F pocket (P9 basic anchor):** The negatively charged pocket floor formed by **Asp77** (PDB `A:78`, **2.79 Å** to `P9 Arg N`) and **Asp116** (PDB `A:117`, **2.81 Å** salt bridge to `P9 Arg NH2`) strongly favors basic **Arg** or **Lys** at P9.

---

## 3. Dataset hygiene: excluding wild-felid FIV (*Puma concolor* / PLV)

NCBI's taxon `"Feline immunodeficiency virus"` mixes domestic cat FIV (**FIV-Fca**) with wild-felid lentiviruses such as cougar/puma lentivirus (**FIV-Pco / PLVB**). Pulling full-length Pol proteins without host filtering pulls **88 wild-felid Pol sequences** (mostly *Puma concolor* isolates carrying a shifted `...ELNAK` C-terminus in RT that breaks the FIV-Fca `LIDFRVLNK` P9 anchor).

Filtering strictly on GenPept host/strain metadata (excluding puma, cougar, bobcat, lion, and PLV/Pco entries; removing sequences with ambiguous `X` residues and Swiss-Prot/RefSeq duplicates) leaves a verified domestic cat **FIV-Fca** dataset spanning subtypes A, B, C, and D across North America, South America, Europe, Japan, and New Zealand:
- **FIV-Fca Gag:** **77 isolates** (62 unique sequences), saved in [`data/fiv_fca_gag_77.fasta`](../data/fiv_fca_gag_77.fasta)
- **FIV-Fca Pol:** **60 isolates** (49 unique sequences), saved in [`data/fiv_fca_pol_60.fasta`](../data/fiv_fca_pol_60.fasta)

---

## 4. Conservation & FLA-E\*01801 motif audit results

![Conservation and FLA-E*01801 motif audit of Yamamoto MAP vaccine peptides and pan-FIV Gag/Pol 9-mers](../renders/20261221_fiv_ctl_epitope_conservation.png)

### A. Yamamoto MAP vaccine peptides & crystallized `RMA9`

| Peptide | FIV-Fca Locus | Sequence | Exact match (all / unique) | ≤1 mismatch | Embedded FLA-E\*01801 9-mer | Motif preserved |
| :--- | :--- | :--- | :---: | :---: | :--- | :---: |
| **RMA9 (5XMF xtal)** | Gag p15 40–48 | `RMANVSTGR` | **15/77 (19.5%)** / 14/62 (22.6%) | **77/77 (100%)** | `RMANVSTGR` | **77/77 (100%)** |
| **MAP4 (Fp9-3)** | Gag p24 249–263 | `FAPARMQCRAWYLEA` | **76/77 (98.7%)** / 61/62 (98.4%) | **77/77 (100%)** | `FAPARMQCR` | **77/77 (100%)** |
| **MAP3 (Fp14-3/4)** | Gag p24 306–321 | `AEVKLYLKQSLSIANA` | **71/77 (92.2%)** / 56/62 (90.3%) | 74/77 (96.1%) | *None* (8-mer `AEVKLYLK` ends at pos 8) | 0% |
| **T305+MAP3 (+1 aa)** | Gag p24 305–313 | `TAEVKLYLK` | **74/77 (96.1%)** / 59/62 (95.2%) | **77/77 (100%)** | `TAEVKLYLK` | **77/77 (100%)** |
| **MAP2-nat (FRT3)** | Pol RT 92–110 | `KKKSGKWRMLIDFRVLNKL` | **49/60 (81.7%)** / 39/49 (79.6%) | **60/60 (100%)** | `LIDFRVLNK` (50/60 exact, 83.3%) | **60/60 (100%)** |
| **MAP2v (M9L vac)** | Pol RT 92–110 | `KKKSGKWRLLIDFRVLNKL` | **0/60 (0.0%)** | 49/60 (81.7%) | `LIDFRVLNK` (downstream of M9L) | **60/60 (100%)** |
| **MAP5 (FRT7-1/2)** | Pol RT 168–187 | `GRRYVWCSLPQGWVLSPLIY` | **38/60 (63.3%)** / 35/49 (71.4%) | 56/60 (93.3%) | *None* (no C-terminal R/K) | 0% |

### Four concrete takeaways

1. **The crystallized `5XMF` peptide (`RMANVSTGR`) is a minority variant in circulating cats.** Only **15/77 (19.5%)** domestic cat Gag isolates carry `RMANVSTGR` (San Diego subtype-A sequence); **62/77 (80.5%)** carry **`RMANVTTGR`**, an S→T polymorphism at the central, solvent-exposed **P6 bulge** (magenta in the 3D figure). While the FLA-E\*01801 MHC anchors (P1/P2/P9) remain 100% intact, TCR recognition at P6 could diverge between S6 and T6 strains.
2. **Yamamoto's `MAP4` (`FAPARMQCRAWYLEA`, p24 249–263) is an exceptional pan-FIV anchor.** It is **98.7% exact (76/77)** across domestic cat FIV (the single variant `FTPARMQCRAWYLEA` substitutes A→T at P2, still an allowed B-pocket anchor), and its N-terminal 9-mer **`FAPARMQCR`** satisfies the FLA-E\*01801 motif in **100% (77/77)** of isolates.
3. **A one-residue N-terminal extension rescues an FLA-E\*01801 9-mer inside `MAP3`.** `MAP3` (`AEVKLYLKQSLSIANA`, p24 306–321) has no 9-mer ending in R/K because its conserved lysine sits at position 8. Prepending the native upstream p24 residue **T305** yields **`TAEVKLYLK`** (p24 305–313) — **96.1% exact (74/77)** and **100% motif-preserved (77/77)** — a concrete, minimal peptide-design tweak worth testing in any next-generation feline T-cell vaccine.
4. **Proteome-wide scan reveals an even cleaner pan-FIV FLA-E\*01801 hotspot around `MAP4` and two 100%-exact Pol 9-mers.**
   - In **Pol**, **`YTAFTLPRK`** (RT 154–162) and **`FIDWVPGHK`** (RNase H 559–567) are **100% exact (60/60)** across all verified domestic cat FIV-Fca isolates, and two 9-mers immediately upstream/overlapping `MAP2` (**`NTPVFAIKK`**, **`FAIKKKSGK`**) hit **95.0% exact (57/60)**.
   - In **Gag p24**, **`FAPARMQCR`** (in `MAP4`) sits inside a contiguous 28-aa conserved cluster (p24 249–276) flanked immediately by **`ALGKLAAIK`** (263–271, **98.7% exact**) and **`AAIKAKSPR`** (268–276, **98.7% exact**), alongside **`VSIFMEKAR`** (154–162, **98.7% exact**).

---

## 5. Limitations & next step

- **MHC polymorphism is the real bottleneck in outbred cats.** FLA-E\*01801 is only one domestic cat MHC-I allele. The fact that `MAP3` and `MAP5` carry zero FLA-E\*01801 9-mers yet drove strong CD8⁺ proliferation in Yamamoto's vaccinated cats (Table 2 of PMID 30717485) underscores that other cat FLA-I alleles (such as FLA-K\*00701 and FLA-E\*00301, whose structures are in `7XQS`–`7XQU`) cover different motifs.
- **Motif presence ≠ proven presentation or immunogenicity.** Proteasomal cleavage, TAP transport, and TCR repertoire are not captured by a 3-anchor sequence motif. Experimental refolding/tetramer or feline PBMC ELISpot assays are required to confirm `TAEVKLYLK`, `YTAFTLPRK`, and `FIDWVPGHK`.
- **Planned next step (Dec 22):** Compare the peptide-binding pockets of the three other feline MHC-I crystal structures (**FLA-K\*00701** in `7XQS`/`7XQT` and **FLA-E\*00301** in `7XQU`) against **FLA-E\*01801** (`5XMF`) to test whether a compact 4–6 peptide conserved Gag/Pol cocktail can achieve **multi-allele FLA-I coverage** across outbred domestic cats.

---

## Sources opened / cited

- Sahay B, Aranyos AM, Mishra M, ..., Yamamoto JK. *Viruses* 2019;11(2):136 — PMID [30717485](https://pubmed.ncbi.nlm.nih.gov/30717485/) / [PMC6409633](https://pmc.ncbi.nlm.nih.gov/articles/PMC6409633/) (Table 1 MAP2v/3/4/5 sequences; Table 2 immunogenicity; Table 3 12/13 = 92.3% protection in Group 1bc, 15/19 = 78.9% overall).
- Liang R, Sun Y, Liu Y, ..., Xia C. *J Virol* 2018;92(6):e01631-17 — PMID [29263258](https://pubmed.ncbi.nlm.nih.gov/29263258/) / [PMC5827386](https://pmc.ncbi.nlm.nih.gov/articles/PMC5827386/) (FLA-E\*01801 crystal structure with FIV Gag40–48 `RMANVSTGR`, P1D gate Glu63/Trp167, and binding motif).
- RCSB PDB experimental feline MHC-I structures: [5XMF](https://www.rcsb.org/structure/5XMF) (FLA-E\*01801/RMA9, 2.1 Å), [5XMM](https://www.rcsb.org/structure/5XMM) (FLA-E\*01801-W167S, 2.9 Å), [7XQS](https://www.rcsb.org/structure/7XQS), [7XQT](https://www.rcsb.org/structure/7XQT), [7XQU](https://www.rcsb.org/structure/7XQU).
- NCBI Protein / GenBank domestic cat FIV-Fca Gag (`n=77`) and Pol (`n=60`) sequences curated in [`data/fiv_fca_gag_77.fasta`](../data/fiv_fca_gag_77.fasta) and [`data/fiv_fca_pol_60.fasta`](../data/fiv_fca_pol_60.fasta).
- Reproducible scripts: [`scripts/20261221_render_5xmf_flae.py`](../scripts/20261221_render_5xmf_flae.py) and [`scripts/20261221_fiv_ctl_epitopes_flae.py`](../scripts/20261221_fiv_ctl_epitopes_flae.py).
