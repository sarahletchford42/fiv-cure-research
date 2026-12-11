# Dec 11, 2026 — A single conserved LTR guide could excise the whole FIV provirus (in-silico design)

**Status: prediction / design, not a measurement.** This is a computational guide-RNA design run.
No genome-wide off-target screen against the cat (_Felis catus_) genome, no cell work, no animals.
Nothing here is a treatment. Antiviral or gene-therapy decisions for a real cat are a veterinarian's call.

## Why this day
The last two days (Dec 9–10) argued, with a reservoir decay model anchored to Kim et al.'s ddPCR null,
that **cART alone cannot clear FIV** — the provirus sits in a long-lived, mostly transcriptionally silent
pool (Murphy et al. 2012, ~90% silent) that drug pressure barely erodes. If you can't *drain* the
reservoir, the other option borrowed from the HIV cure field is to **cut the provirus out of the genome**.

Excision BioTherapeutics' **EBT-101** does exactly this for HIV-1: an AAV-delivered SaCas9 with **two guide
RNAs** that make **three cuts** across the HIV 5′LTR and _gag_, snipping the integrated genome so no intact
virus can be made. It reached a first-in-human Phase 1 trial (NCT05144386, started 2022). The May 2024 ASGCT
readout: **safe and well tolerated, but it did not prevent viral rebound** at the initial dose in the three
participants who stopped ART (it may have delayed rebound in one). Lesson for a feline analog: excision is
promising and safe-looking, but **coverage** (hitting enough proviral copies, across the quasispecies) and
probably **pairing with latency reversal** matter.

Today I built the FIV version of the first design step: find Cas9 guides in the FIV **LTR** that are
(1) conserved across FIV subtypes and (2) positioned so a cut removes the whole provirus.

## The key structural fact that makes FIV easy here
A retroviral provirus is flanked by two **identical** LTRs (5′ and 3′). I confirmed this directly in FIV
Petaluma (GenBank **M25381**): the first ~355 bp recurs at genome position **9119** (the 3′ LTR). So a guide
whose 20-nt protospacer sits **inside the LTR** appears **twice** in the integrated genome — once in each LTR.
A single such guide makes a cut in both LTRs; repair/deletion between the two cut sites **drops the entire
provirus out**. (Contrast HIV designs that need an LTR guide *plus* a _gag_ guide.)

## Method
- Pulled 7 real domestic-cat FIV complete genomes spanning subtypes A/B/C from GenBank:
  **M25381** (Petaluma, A), **M36968** (PPR, A), **U11820** (USIL2489-7B, B),
  **AY600517** (FIV-C36, C), **AF474246** (subtype C), **MF352016** (CHN17), **X57002** (UK genomic RNA).
  Saved to \[data/fiv_ltr_isolates.fasta\].
- Scanned the Petaluma 5′ LTR (bp 0–355) on both strands for SpCas9 **NGG-PAM** 20-nt protospacers.
- Kept only guides that **occur exactly twice in the Petaluma genome** (occ = 2 → both LTR copies, no other
  in-genome site) and have GC 30–80% and no poly-T (U6 terminator) run.
- Scored **conservation** as the maximum Hamming mismatch of the protospacer against the homologous 5′ window
  of each of the other 6 isolates (lower = more universal).
- Reproducible script: \[scripts/2026-12-11_ltr_crispr_guides.py\].

## Result — two conserved, non-overlapping LTR guides
A multiplex pair (two cuts per LTR, EBT-101 style, to raise excision efficiency and lower escape):

| guide | LTR pos | strand | protospacer (5′→3′) | PAM | GC | max mismatch across 7 isolates |
|---|---|---|---|---|---|---|
| **gRNA-LTR2** | 246 | − | \`TGTATCTGTGGGAGCCTCAA\` | CCC | 50% | **0 — fully conserved** |
| **gRNA-LTR1** | 123 | + | \`AACCGCAAAACCACATCCTA\` | TGG | 45% | 1 (single mismatch, CHN17 only) |

\`gRNA-LTR2\` is **identical in all seven isolates across subtypes A, B and C** — the kind of universal site
you want so one construct covers field diversity. The two guides are ~120 bp apart and non-overlapping, so
together they make four cuts per provirus (two per LTR), the redundancy EBT-101 relies on.

![FIV LTR conserved guide landscape](../renders/20261211_FIV_LTR_crispr_guides.png)

## Honest limits (what would make or break this)
- **Off-targets:** I only checked the guides are unique *within the FIV genome*. A real design needs a
  genome-wide screen against **_Felis catus_** (Cas-OFFinder / CRISPRitz against felCat9) — not done here.
- **Conservation sample is tiny** (7 isolates). Field coverage needs hundreds of LTR sequences, incl. the
  more divergent subtypes and recombinants.
- **Delivery & reach:** EBT-101 showed excision alone didn't stop rebound — likely a coverage problem. In
  cats the same caveat holds; this would pair naturally with the shock-and-kill idea from the Dec 9–10 model.
- **PAM/enzyme:** worked SpCas9 (NGG) for guide space; AAV packaging favors the smaller **SaCas9** (NNGRRT
  PAM) as EBT-101 uses — re-scanning for SaCas9 PAMs at these loci is the next refinement.

## Sources (all opened)
- FIV genomes: GenBank M25381, M36968, U11820, AY600517, AF474246, MF352016, X57002 (NCBI efetch).
- Murphy B et al. 2012, transcriptionally silent FIV reservoir (prior-day citation).
- EBT-101 mechanism & Phase 1: aidsmap, "CRISPR gene therapy EBT-101 does not prevent HIV viral rebound,"
  14 May 2024 — https://aidsmap.com/news/crispr-gene-therapy-ebt-101-does-not-prevent-hiv-viral-rebound/ ;
  trial NCT05144386. Underlying HIV excision science: Kaminski et al. 2016 (Sci Rep); Dash et al. 2019 (Nat Commun).

## Tomorrow
Re-scan these two LTR loci for **SaCas9 (NNGRRT) PAM** protospacers — the AAV-packagable enzyme EBT-101 actually
uses — and report whether the fully-conserved pos-246 site survives the stricter PAM.
