# Dec 25, 2026 — HIV-to-FIV latency reversal & block-and-lock audit: why Tat/TAR drugs fail in cats and why mTOR inhibition (sirolimus / Felycin-CA1) is the cleanest near-term block-and-lock test

> **In-silico sequence audit & literature synthesis (prediction, not a binding or clinical measurement).** No live cells or animals were tested. Nothing here is veterinary advice; **never administer human or experimental drugs — including sirolimus/Felycin-CA1 or vorinostat — to an FIV-positive cat outside a veterinarian-run study.**

---

## 1. Why audit HIV-1 latency strategies against the FIV LTR?

In HIV-1 cure research, two pharmacological strategies compete alongside gene editing and therapeutic vaccination:
- **Shock-and-kill** (latency-reversing agents, LRAs) to wake silent proviruses so antiretroviral therapy (ART) + cytotoxic T lymphocytes (CTLs) can clear them.
- **Block-and-lock** (latency-promoting agents, LPAs) to silence integrated proviruses into deep, rebound-resistant latency without requiring sterilizing excision.

Both fields are heavily built around **HIV-1's Tat/TAR positive-feedback loop** and **dual NF-κB / Sp1 promoter**. Because FIV is a non-primate lentivirus with a very different LTR and accessory-protein toolkit, we ran a direct nucleotide-level motif audit across all **7 domestic-cat FIV 5′ LTRs** in [`data/fiv_ltr_isolates.fasta`](../data/fiv_ltr_isolates.fasta) (subtypes A, B, C, UK, and China) against the **HIV-1 HXB2 5′ LTR** (GenBank [K03455.1](https://www.ncbi.nlm.nih.gov/nuccore/K03455.1), [`data/hiv1_hxb2_ltr.fasta`](../data/hiv1_hxb2_ltr.fasta)) and mapped **8 major HIV-1 latency-modifying drug classes** onto feline biology and veterinary pharmacology.

Reproducible script: [`scripts/20261225_fiv_ltr_latency_translation.py`](../scripts/20261225_fiv_ltr_latency_translation.py) | Output JSON: [`data/20261225_fiv_ltr_latency_audit.json`](../data/20261225_fiv_ltr_latency_audit.json).

---

## 2. Quantitative 5′ LTR comparison: FIV-Fca (n = 7) vs HIV-1 HXB2

| Regulatory element | HIV-1 HXB2 (`K03455.1`, 634 bp) | FIV-Fca 5′ LTR (n = 7 isolates, ~355 bp) | Mechanistic implication |
| :--- | :--- | :--- | :--- |
| **Canonical NF-κB** (`GGG[AG]NN[CT]{2}CC`) | **2 tandem copies** (bp 350–359, 364–373; `GGGACTTTCC`) | **0 / 7** | NF-κB-centric HIV-1 LRAs/LPAs do not engage a canonical tandem κB enhancer in FIV U3 |
| **Canonical Sp1 GC-boxes** (`GGGCGG`) | **3 boxes** (bp 378–408) | **0 / 7** | Core promoter architecture differs from HIV-1 |
| **TAR RNA stem-loop** (Tat + P-TEFb axis) | **Present** (59 nt, bp 455–513; `UCU` bulge + `CUGGGA` loop) | **Absent (0 / 7)** | **Tat/TAR inhibitors (e.g., dCA) have no viral target in FIV** |
| **ATF / CREB** (`TGACGT`) | **Absent** | **7 / 7** (exact **28 bp** upstream of TATA in all 7 isolates!) | Required for FIV **OrfA** transactivation (Chatterji 2002, [PMID 12208941](https://pubmed.ncbi.nlm.nih.gov/12208941/)) |
| **AP-1** (`TGA[GC]TCA`) | **Absent** in U3 | **7 / 7** (bp 93–99 in Petaluma) | Host PKC / MAPK-responsive enhancer (dispensable in vitro, Sparger 1992, [PMID 1310554](https://pubmed.ncbi.nlm.nih.gov/1310554/)) |
| **AP-4 / E-box** (`CAGCTG`) | 1 copy (bp 433–438) | **7 / 7** (1–2 copies in U3) | Conserved U3 E-box element |
| **C/EBP consensus** (`T[TG]NNGNAA[TG]`) | **Absent** | **7 / 7** (bp 21–29 in all 7 + secondary sites in B/C/CHN17) | Essential for efficient FIV replication (Kawaguchi 1995, [PMID 7747422](https://pubmed.ncbi.nlm.nih.gov/7747422/)) |
| **TATA box & PolyA** | `CATATAAG` (426), `AATAAA` (527) | **7 / 7** (`TATATAA` bp 187, `AATAAA` bp 269 in Petaluma) | Core Pol II initiation & 3′-end processing conserved |

### Why FIV OrfA is NOT HIV-1 Tat
FIV encodes a 77–79 aa accessory protein, **OrfA** (`orf2`), originally called "FIV Tat" by analogy (de Parseval & Elder 1999, [PMID 9847366](https://pubmed.ncbi.nlm.nih.gov/9847366/)). Subsequent mapping showed OrfA is **mechanistically distinct from HIV-1 Tat**:
1. **No TAR RNA binding and no Tat basic domain:** OrfA cannot transactivate a minimal promoter; its ~32-fold transactivation in stable CrFK cells depends heavily on the **U3 ATF/CREB site** (Chatterji et al. 2002, [PMID 12208941](https://pubmed.ncbi.nlm.nih.gov/12208941/)).
2. **Primary role in T-cell spread is receptor downregulation and infectivity:** OrfA retains FIV's primary receptor **CD134** in the Golgi apparatus to strip it from the cell surface (Hong et al. 2010, [PMID 20463078](https://pubmed.ncbi.nlm.nih.gov/20463078/)) and supports virion infectivity (Gemeniano et al. 2003, [PMID 12885901](https://pubmed.ncbi.nlm.nih.gov/12885901/)).

![HIV-1 vs FIV-Fca LTR architecture and latency-modifying translation matrix](../renders/20261225_fiv_ltr_latency_translation.png)

---

## 3. HIV-to-FIV Latency Strategy Translation Matrix

### Block-and-Lock (Latency-Promoting Agents, LPAs)
1. **Didehydro-cortistatin A (dCA; Tat/TAR inhibitor) — DOES NOT TRANSLATE.** dCA locks HIV-1 by binding the unstructured basic domain of HIV-1 Tat with nanomolar affinity (Mediouni et al. 2019, [PMID 30723126](https://pubmed.ncbi.nlm.nih.gov/30723126/); Li et al. 2021, [PMID 33586776](https://pubmed.ncbi.nlm.nih.gov/33586776/)). Without a Tat/TAR axis, dCA has no FIV viral target.
2. **ZL0580 (BRD4 modulator) — LOW PRIORITY.** In HIV-1, ZL0580 suppresses Tat-dependent transcription by recruiting BRD4 to compete with Tat for P-TEFb and works additively with LEDGINs (Pellaers et al. 2025, [PMID 40335477](https://pubmed.ncbi.nlm.nih.gov/40335477/)). In FIV, the Tat-competition arm disappears; no FIV data or feline PK exist.
3. **LEDGINs (LEDGF/p75–integrase inhibitors, e.g., GS-9822) — ACUTE / ART-START WINDOW ONLY.** FIV integrase genuinely depends on **LEDGF/p75** for nuclear tethering and active-gene integration (Llano et al. 2004, [PMID 15308744](https://pubmed.ncbi.nlm.nih.gov/15308744/); Busschots et al. 2005, [PMID 15749713](https://pubmed.ncbi.nlm.nih.gov/15749713/); Kang et al. 2006, [PMID 16912328](https://pubmed.ncbi.nlm.nih.gov/16912328/)). However, LEDGINs retarget *de novo* integration rather than silencing already-established proviruses, and HIV-1/HIV-2 LEDGINs (Bruggemans et al. 2026, [PMID 42037386](https://pubmed.ncbi.nlm.nih.gov/42037386/)) remain untested against FIV integrase (PDB `4PA1`) and have no feline PK.
4. **JAK 1/2 inhibitors (baricitinib) — PLAUSIBLE HOST-PATHWAY CANDIDATE.** Baricitinib is in Phase IIb HIV-1 CNS reservoir trials ([PMID 43114568](https://pubmed.ncbi.nlm.nih.gov/43114568/), [PMID 41652359](https://pubmed.ncbi.nlm.nih.gov/41652359/)) and acts via host cytokine/STAT signaling rather than Tat. Veterinary medicine has off-label feline experience with JAK1 inhibition (oclacitinib), but no FIV latency data exist.
5. **mTOR inhibitors (sirolimus / rapamycin — Felycin-CA1) — TOP NEAR-TERM BLOCK-AND-LOCK EX-VIVO CANDIDATE.** Besnard et al. (*Cell Host & Microbe* 2016, [PMID 27978436](https://pubmed.ncbi.nlm.nih.gov/27978436/)) proved that mTOR inhibition suppresses lentiviral transcriptional reactivation through **both Tat-dependent and Tat-independent** host mechanisms. Crucially, on **March 14, 2025**, the FDA conditionally approved **Felycin-CA1** (delayed-release sirolimus tablets) for feline subclinical hypertrophic cardiomyopathy ([FDA CVM Update](https://www.fda.gov/animal-veterinary/cvm-updates/fda-conditionally-approves-drug-management-ventricular-hypertrophy-cats)), and 2026 feline pharmacodynamic studies are already characterizing low-dose delayed-release rapamycin in domestic cats (Shaverdian et al. 2026, [PMID 41965408](https://pubmed.ncbi.nlm.nih.gov/41965408/)). **Caveat:** sirolimus is completely untested against FIV latency, and chronic mTOR inhibition carries immunosuppression risks that must be evaluated ex vivo in FIV+ feline PBMCs before any veterinary trial.

### Shock-and-Kill (Latency-Reversing Agents, LRAs)
6. **HDAC inhibitors (SAHA / vorinostat) — STRONGEST EXISTING FIV EVIDENCE, BUT BOTTLENECKED BY cART + CTL.** Murphy & McDonnel's UC Davis group showed that latent FIV promoters in asymptomatic cats carry deacetylated, methylated histones with paused RNA Pol II ([PMID 22754653](https://pubmed.ncbi.nlm.nih.gov/22754653/)), that SAHA reactivates replication-competent FIV ex vivo ([PMID 23073179](https://pubmed.ncbi.nlm.nih.gov/23073179/)), and that oral SAHA (**250 mg/m² PO with food**) produced modest, exposure-dependent viral RNA reactivation in 3 of 4 chronically FIV-infected cats in vivo ([PMID 24954265](https://pubmed.ncbi.nlm.nih.gov/24954265/)). However, shock-and-kill cannot reduce the reservoir without **suppressive feline cART** (unproven in chronic FIV, [Dec 14](2026-12-14_cat_art_evidence_audit.md)) plus **potent CTL killing** ([Dec 20–24](2026-12-24_everycat_flai_elispot_protocol.md)).
7. **PKC agonists (prostratin) — MIXED / LOW PRIORITY.** In feline MYA-1 CD4+ T cells, prostratin had a dual effect — rescuing FIV replication without IL-2 yet inhibiting FIV in the presence of IL-2 via PKC signaling (Chan et al. 2013, [PMID 23201205](https://pubmed.ncbi.nlm.nih.gov/23201205/)).
8. **DNA methyltransferase inhibitors (5-aza-dC / decitabine) — DOES NOT TRANSLATE.** Direct methylcytosine mapping of FIV 5′ and 3′ LTRs in asymptomatic FIV+ cats found **no evidence that CpG hypermethylation drives FIV latency** (Murphy et al. 2012, [PMID 22846918](https://pubmed.ncbi.nlm.nih.gov/22846918/)).

---

## 4. Concrete takeaway & planned next step (26 Dec 2026)

- **Takeaway:** Do not chase HIV-1 Tat/TAR block-and-lock (dCA) or CpG demethylation (5-aza-dC) in cats — both targets are absent or refuted in FIV. If block-and-lock is tested in FIV, **host-pathway Tat-independent mTOR inhibition (sirolimus / Felycin-CA1)** is the single cleanest ex-vivo bench experiment because feline oral PK and chronic safety already exist under FDA CVM review.
- **Planned next step (26 Dec 2026):** Run a **structure-guided LEDGIN pocket audit** on the FIV integrase catalytic core crystal structure (**PDB `4PA1`** vs HIV-1 IN + LEDGF/p75 IBD / LEDGIN co-crystal) — strictly structural residue/pocket comparison (respecting the Dec 7 docking-ranking retraction!) — to determine whether HIV-1 LEDGINs could physically fit the FIV IN dimer interface or whether feline-specific chemistry would be required.

---

## Sources opened / cited
- **Chatterji et al.** (*J Virol* 2002, [PMID 12208941](https://pubmed.ncbi.nlm.nih.gov/12208941/)): FIV OrfA requires the LTR ATF site and is distinct from HIV-1 Tat.
- **de Parseval & Elder** (*J Virol* 1999, [PMID 9847366](https://pubmed.ncbi.nlm.nih.gov/9847366/)): `orf2` encodes the 79-aa FIV transactivator.
- **Hong et al.** (*J Virol* 2010, [PMID 20463078](https://pubmed.ncbi.nlm.nih.gov/20463078/)): OrfA downregulates surface CD134 via Golgi accumulation.
- **Gemeniano et al.** (*J Virol* 2003, [PMID 12885901](https://pubmed.ncbi.nlm.nih.gov/12885901/)): FIV ORF-A is required for virus particle formation and infectivity.
- **Sparger et al.** (*Virology* 1992, [PMID 1310554](https://pubmed.ncbi.nlm.nih.gov/1310554/)) & **Thompson et al.** (*J Gen Virol* 1994, [PMID 8126451](https://pubmed.ncbi.nlm.nih.gov/8126451/)) & **Kawaguchi et al.** (*Virology* 1995, [PMID 7747422](https://pubmed.ncbi.nlm.nih.gov/7747422/)): Functional AP-1, ATF, and C/EBP elements in the FIV LTR.
- **McDonnel et al.** (*Viruses* 2012, [PMID 22754653](https://pubmed.ncbi.nlm.nih.gov/22754653/); *Virus Res* 2012, [PMID 23073179](https://pubmed.ncbi.nlm.nih.gov/23073179/); *Antiviral Res* 2014, [PMID 24954265](https://pubmed.ncbi.nlm.nih.gov/24954265/)): Chromatin regulation of latent FIV and ex-vivo / in-vivo cat reactivation with SAHA (vorinostat).
- **Murphy et al.** (*Virus Res* 2012, [PMID 22846918](https://pubmed.ncbi.nlm.nih.gov/22846918/)): FIV latency is not associated with LTR CpG hypermethylation.
- **Chan et al.** (*Virus Res* 2013, [PMID 23201205](https://pubmed.ncbi.nlm.nih.gov/23201205/)): Dual stimulatory/inhibitory effect of prostratin on FIV in MYA-1 CD4+ T cells.
- **Mediouni et al.** (*mBio* 2019, [PMID 30723126](https://pubmed.ncbi.nlm.nih.gov/30723126/)) & **Li et al.** (*J Infect Dis* 2021, [PMID 33586776](https://pubmed.ncbi.nlm.nih.gov/33586776/)): dCA binds the HIV-1 Tat basic domain.
- **Pellaers et al.** (*Nat Commun* 2025, [PMID 40335477](https://pubmed.ncbi.nlm.nih.gov/40335477/)) & **Bruggemans et al.** (*Microbiol Spectr* 2026, [PMID 42037386](https://pubmed.ncbi.nlm.nih.gov/42037386/)): BRD4 modulator ZL0580 + LEDGINs block-and-lock.
- **Llano et al.** (*J Virol* 2004, [PMID 15308744](https://pubmed.ncbi.nlm.nih.gov/15308744/)), **Busschots et al.** (*J Biol Chem* 2005, [PMID 15749713](https://pubmed.ncbi.nlm.nih.gov/15749713/)), & **Kang et al.** (*J Virol* 2006, [PMID 16912328](https://pubmed.ncbi.nlm.nih.gov/16912328/)): FIV integrase LEDGF/p75 dependence.
- **Besnard et al.** (*Cell Host & Microbe* 2016, [PMID 27978436](https://pubmed.ncbi.nlm.nih.gov/27978436/)): mTOR inhibition suppresses HIV-1 latency reversal via Tat-dependent and Tat-independent pathways.
- **FDA CVM Update (14 Mar 2025)**: Conditional approval of Felycin-CA1 (delayed-release sirolimus) for cats ([fda.gov](https://www.fda.gov/animal-veterinary/cvm-updates/fda-conditionally-approves-drug-management-ventricular-hypertrophy-cats)); **Shaverdian et al.** (*Sci Rep* 2026, [PMID 41965408](https://pubmed.ncbi.nlm.nih.gov/41965408/)).
- **Baricitinib HIV-1 CNS Phase IIb** ([PMID 43114568](https://pubmed.ncbi.nlm.nih.gov/43114568/), [PMID 41652359](https://pubmed.ncbi.nlm.nih.gov/41652359/)).
