# Dec 26, 2026 — Structure-guided LEDGIN pocket audit on FIV integrase (PDB 4PA1): why HIV-1/HIV-2 LEDGINs collide with the rigid FIV wall while LEDGF/p75 still fits

> **In-silico structural superposition & sequence-conservation audit (prediction, not a binding assay, docking ranking, or clinical measurement).** No live cells, enzymes, or animals were tested. Respecting the [Dec 7 docking-ranking retraction](../site/journal.json), no docking scores or drug-preference rankings are claimed here. Nothing here is veterinary advice; **never administer human or experimental antiretroviral or latency-modifying drugs to a cat outside a veterinarian-run study.**

---

## 1. Question & experimental structures audited

Yesterday's [Dec 25 HIV-to-FIV latency audit](2026-12-25_fiv_ltr_latency_translation.md) noted that while FIV lacks HIV-1's Tat/TAR loop, **FIV integrase (IN) does depend on host LEDGF/p75** for chromosomal tethering and integration-site selection ([Llano et al. 2004, PMID 15308744](https://pubmed.ncbi.nlm.nih.gov/15308744/); [Busschots et al. 2005, PMID 15749713](https://pubmed.ncbi.nlm.nih.gov/15749713/); [Kang et al. 2006, PMID 16912328](https://pubmed.ncbi.nlm.nih.gov/16912328/)). In HIV-1 and HIV-2, **LEDGINs / ALLINIs** (allosteric integrase inhibitors that bind the LEDGF/p75 pocket at the IN catalytic core dimer interface) both inhibit integration and retarget residual proviruses into deeper latency ("block-and-lock"; [Christ et al. 2010, PMID 20473303](https://pubmed.ncbi.nlm.nih.gov/20473303/); [Bruggemans et al. 2026, PMID 42037386](https://pubmed.ncbi.nlm.nih.gov/42037386/)).

Today we asked a purely structural question: **could existing HIV-1 (or HIV-2-active) LEDGINs physically fit the FIV integrase dimer-interface pocket, or would feline-specific medicinal chemistry be required?**

We superposed two copies of the wild-type FIV integrase catalytic core domain crystal structure onto three HIV-1 IN CCD dimer co-crystals in a common coordinate frame:
- **FIV IN CCD (`PDB 4PA1`, 1.84 Å)** — [Galilee & Alian 2014 (*Structure*, PMID 25199694)](https://pubmed.ncbi.nlm.nih.gov/25199694/), wild-type Petaluma sequence (0 engineered core mutations vs UniProt `P16088`; `F187` intact), crystallized as a monomer in the asymmetric unit. Two copies were superposed onto the HIV-1 CCD dimer (`4NYF` chains A & B) with sub-angstrom backbone agreement (**0.912 Å Cα RMSD** over 127 atoms on Chain A; **0.820 Å Cα RMSD** over 118 atoms on Chain B).
- **HIV-1 IN CCD dimer + BI 224436 (`PDB 4NYF`, 1.90 Å)** — clinical-stage NCINI/LEDGIN, ligand `4BI` ([Fader et al. 2014, *ACS Med Chem Lett*, PMID 24900852](https://pubmed.ncbi.nlm.nih.gov/24900852/)).
- **HIV-1 IN CCD dimer + LEDGIN-6 / CX04328 (`PDB 3LPU`, 1.95 Å)** — prototype LEDGIN, ligand `976` ([Christ et al. 2010, *Nat Chem Biol*, PMID 20473303](https://pubmed.ncbi.nlm.nih.gov/20473303/)).
- **HIV-1 IN CCD dimer + LEDGF/p75 IBD (`PDB 2B4J`, 2.02 Å)** — native host cofactor complex ([Cherepanov et al. 2005, *PNAS*, PMID 16260736](https://pubmed.ncbi.nlm.nih.gov/16260736/)).

We then mapped every HIV-1 residue within 5.0 Å of `BI 224436`, `LEDGIN-6`, or the `LEDGF/p75` hotspot loop (`I365/D366`) onto its 3D-equivalent FIV residue, measured rigid-body heavy-atom distances, and audited conservation across **60 domestic-cat FIV-Fca Pol sequences** ([`data/fiv_fca_pol_60.fasta`](../data/fiv_fca_pol_60.fasta)).

Reproducible scripts: [`scripts/20261226_ledgin_pocket_audit.py`](../scripts/20261226_ledgin_pocket_audit.py) | [`scripts/20261226_render_ledgin_pocket.py`](../scripts/20261226_render_ledgin_pocket.py) | Data JSON: [`data/20261226_ledgin_pocket_audit.json`](../data/20261226_ledgin_pocket_audit.json).

![FIV Integrase 4PA1 vs HIV-1 LEDGIN Pocket Audit](../renders/20261226_ledgin_pocket_audit.png)

---

## 2. Three structural findings

### Finding 1 — Extreme pocket divergence: only 1 of 19 residues (5.3%) is conserved between HIV-1 and FIV
Across all 19 HIV-1 dimer-interface residues within 5.0 Å of BI 224436, LEDGIN-6, or the LEDGF/p75 hotspot loop, **only `B:L102 → B:L104`** is conserved (and even `L104` is `M` in 10% of FIV-Fca isolates). Every other wall and loop residue diverges, and those substitutions are **90–100% fixed across 60 domestic-cat FIV-Fca isolates**.

### Finding 2 — Rigid α1/α3 helix wall (Chain B) clashes directly with HIV-1 LEDGINs while sparing LEDGF/p75
Because the α1/α3 wall aligns tightly between FIV `4PA1` and HIV-1 `4NYF` (Cα distances 0.66–1.79 Å), these side-chain clashes are **not** apo-crystal loop artifacts:

| HIV-1 (`4NYF`) | FIV (`4PA1`) | FIV-Fca field (n = 60) | FIV vs BI 224436 (Å) | FIV vs LEDGIN-6 (Å) | FIV vs LEDGF/p75 IBD (Å) | Structural effect |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| `B:A128` | `B:G130` | **G 100%** (60/60) | 6.16 | 5.40 | 1.56 | **Not HIV-2's `A128M`!** FIV has glycine here — no position-128 steric bump. |
| `B:A129` | `B:V131` | **L 90%** (54 L, 4 V) | **2.31** | **2.01** | 3.53 | **Primary steric wall:** shifts the clash one residue over from 128 to 129; 90% of field FIV-Fca carries even bulkier `L131`, yet LEDGF/p75 clears it (3.53 Å). |
| `B:T125` | `B:K127` | **K 100%** (60/60) | **2.53** | 3.04 | 3.76 | Replaces small neutral Thr with bulky, positively charged Lys right against the LEDGIN scaffold; LEDGF/p75 clears it (3.76 Å). |
| `B:A98` | `B:V100` | **V 93.3%** (56 V, 2 L, 2 I) | 3.35 | **2.60** | 4.74 | Branched isopropyl floor narrows the pocket for LEDGIN-6 while staying 4.74 Å from LEDGF/p75. |
| `B:Q95` / `B:Y99` | `B:D97` / `B:K101` | **D 98.3% / K 100%** | 3.24 / 3.44 | 3.74 / 4.00 | 3.86 / 6.97 | Rewires polar/aromatic α1 wall into an acidic/basic pair. |
| `B:W132` | `B:Y134` | **Y 98.3%** (59 Y, 1 F) | 4.28 | 5.55 | 4.94 | Replaces Trp indole edge with Tyr. |

**Why this matters for HIV-2 / GS-9822 translation:** [Bruggemans et al. (2026, PMID 42037386)](https://pubmed.ncbi.nlm.nih.gov/42037386/) showed that Gilead's GS-9822 overcomes HIV-2's resistance to early LEDGINs because GS-9822 was optimized around HIV-1 `A128T` / HIV-2 `M128`. In FIV, position 128 is **`G130`** (smaller than alanine!), whereas the hard steric barrier sits one residue over at **`A129 → V131/L131`** plus **`T125 → K127`** and **`A98 → V100`**. Thus, HIV-2 activity does **not** predict FIV compatibility.

### Finding 3 — Distinguishing apo-monomer flexibility from side-chain loss on the α4/α5 connector loop (Chain A)
A key sanity check came from superposing **native LEDGF/p75 (`2B4J`)** onto `4PA1`:
- In the apo monomeric `4PA1` crystal, the α4/α5 connector (`P169–T172`) has ~1.5× elevated Cα B-factors (**26.6–33.2 Å²** vs **20.4 Å²** chain median) and sits **1.9–2.7 Å inward** relative to holo HIV-1 `4NYF`/`2B4J`. Because of that inward collapse, rigid-body `A:T172` and `A:S173` clash even with LEDGF/p75 `D366` (1.16–1.67 Å).
- Because FIV IN *does* bind LEDGF/p75 experimentally, this proves the α4/α5 loop undergoes **induced-fit opening** upon dimerization/cofactor binding — preserving the **backbone amide NHs** (`T172/S173`, equivalent to HIV-1 `E170/H171`) that hydrogen-bond LEDGF/p75 `D366`.
- However, even after that loop opens, FIV permanently lacks the **HIV-1 `H171` imidazole** (`A:S173`, 100% S in FIV-Fca) and replaces **`T174`** with bulkier **`A:N176`** (100% N in FIV-Fca), eliminating the side-chain H-bond/π network that anchors the *tert*-butoxy and quinoline pharmacophores of BI 224436 and LEDGIN-6.

---

## 3. Concrete takeaway & planned next step (27 Dec 2026)

- **Takeaway:** This structural audit cleanly explains the paradox of how FIV integrase retains host LEDGF/p75 tethering despite 94.7% pocket sequence divergence (LEDGF/p75 relies on the conserved `T172/S173` backbone amides and clears `V131/L131`, `K127`, and `V100`), while predicting that **off-the-shelf HIV-1 or HIV-2 LEDGINs (BI 224436, LEDGIN-6, GS-9822) will suffer severe steric/electrostatic incompatibility in FIV**. Developing a feline LEDGIN would require **de novo feline-specific medicinal chemistry** built around `G130`/`L131`/`K127`/`S173`/`N176` — reinforcing Dec 25's conclusion that **host-pathway mTOR inhibition (sirolimus / Felycin-CA1)** is the far faster near-term block-and-lock candidate to test ex vivo in FIV.
- **Planned next step (27 Dec 2026):** Draft a concrete, falsifiable **ex-vivo bench protocol & budget for testing sirolimus (rapamycin / Felycin-CA1 active ingredient) as an FIV block-and-lock agent** in latently FIV-infected feline CD4+ T cells (e.g., MYA-1 / primary FIV+ cat PBMCs under suppressive cART, comparing SAHA reactivation ± clinically achievable feline sirolimus concentrations from FDA CVM Felycin-CA1 PK data).

---

## Sources opened / cited
- **Galilee & Alian** (*Structure* 2014, [PMID 25199694](https://pubmed.ncbi.nlm.nih.gov/25199694/), [PDB 4PA1](https://www.rcsb.org/structure/4PA1)): 1.84 Å crystal structure of the wild-type FIV integrase catalytic core domain.
- **Fader et al.** (*ACS Med Chem Lett* 2014, [PMID 24900852](https://pubmed.ncbi.nlm.nih.gov/24900852/), [PDB 4NYF](https://www.rcsb.org/structure/4NYF)): Discovery and 1.90 Å co-crystal structure of clinical NCINI/LEDGIN BI 224436 with HIV-1 IN CCD dimer.
- **Christ et al.** (*Nat Chem Biol* 2010, [PMID 20473303](https://pubmed.ncbi.nlm.nih.gov/20473303/), [PDB 3LPU](https://www.rcsb.org/structure/3LPU)): Rational design and 1.95 Å co-crystal structure of LEDGIN-6 (CX04328) with HIV-1 IN CCD dimer.
- **Cherepanov et al.** (*PNAS* 2005, [PMID 16260736](https://pubmed.ncbi.nlm.nih.gov/16260736/), [PDB 2B4J](https://www.rcsb.org/structure/2B4J)): 2.02 Å structural basis for HIV-1 integrase recognition of LEDGF/p75 IBD.
- **Bruggemans et al.** (*Microbiol Spectr* 2026, [PMID 42037386](https://pubmed.ncbi.nlm.nih.gov/42037386/)): LEDGIN GS-9822 overcomes HIV-2 `M128` resistance to inhibit infection and enhance latency.
- **Llano et al.** (*J Virol* 2004, [PMID 15308744](https://pubmed.ncbi.nlm.nih.gov/15308744/)), **Busschots et al.** (*J Biol Chem* 2005, [PMID 15749713](https://pubmed.ncbi.nlm.nih.gov/15749713/)), & **Kang et al.** (*J Virol* 2006, [PMID 16912328](https://pubmed.ncbi.nlm.nih.gov/16912328/)): FIV integrase LEDGF/p75 interaction and integration-site targeting.
