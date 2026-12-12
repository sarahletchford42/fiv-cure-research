# Dec 12, 2026 — The AAV-sized enzyme loses the conserved FIV LTR site (and KKH wins it back)

**Status: in-silico design, not a measurement.** No _Felis catus_ genome-wide off-target screen,
no cells, no animals. Nothing here is a treatment, and antiviral or gene-therapy decisions for a
real cat are a veterinarian's call.

## Why this day
Yesterday (Dec 11) I found that because a provirus is flanked by two identical LTRs, a single
**SpCas9** guide inside the FIV LTR cuts twice and can drop the whole integrated genome out, and that
one such guide — **gRNA-LTR2**, pos 246, `TGTATCTGTGGGAGCCTCAA` — is identical across all seven
domestic-cat FIV genomes I pulled (subtypes A/B/C). The stated next step was the honest one: EBT-101,
the HIV-1 excision therapy this design copies, does **not** use SpCas9. It uses **SaCas9**, which is
>1 kb shorter so the enzyme *and* its guide cassette fit in one AAV (Ran et al., _Nature_ 2015). The
price is a much stricter PAM: **NNGRRT** instead of NGG, with a 21-nt spacer.

So: does the conserved site survive the enzyme you can actually deliver?

## Method
Same seven GenBank genomes as yesterday (M25381 Petaluma A, M36968 PPR A, U11820 B, AY600517 C,
AF474246 C, MF352016 CHN17, X57002 UK), same filters — 21-nt protospacer, occurs **exactly twice**
in the Petaluma genome (one copy per LTR and nowhere else), GC 30–80%, no poly-T — rescanning the
355 bp 5′ LTR on both strands for **NNGRRT** PAMs, then again for the **KKH SaCas9** variant's
relaxed **NNNRRT** PAM (Kleinstiver et al., _Nat Biotechnol_ 2015). Script:
[scripts/2026-12-12_ltr_sacas9_guides.py](../scripts/2026-12-12_ltr_sacas9_guides.py).

## Result — the answer is no, and then yes

**Wild-type SaCas9 (NNGRRT): the conserved site is gone.** The whole 355 bp LTR yields only **9**
NNGRRT protospacers on both strands, 8 of them dual-LTR-clean. **None** lies within ±25 bp of the
pos-246 site. The best available guides are mediocre on conservation:

| guide | LTR pos | strand | protospacer (5′→3′) | PAM | GC | max mismatch across 7 isolates |
|---|---|---|---|---|---|---|
| saLTR1 | 11 | + | `TTGGAACCCTGAAGAAATAGA` | AAGAAT | 38% | **2** |
| saLTR2 | 216 | + | `GAGTCTCTTTGTTGAGGACTT` | TTGAGT | 43% | 3 |

Two mismatches in a 21-mer is not a universal guide; it is a guide that works on Petaluma and starts
losing isolates in the field. That is a real cost of the AAV-sized enzyme, not a detail.

**SaCas9-KKH (NNNRRT): the conserved block comes back.** Relaxing one PAM position yields **23** extra
dual-LTR candidates, and **four of them are identical in all seven isolates** — and they sit exactly on
top of yesterday's conserved window:

| guide | LTR pos | strand | protospacer (5′→3′) | PAM | GC | max mismatch |
|---|---|---|---|---|---|---|
| **saKKH-248** | 248 | + | `CTTGAGGCTCCCACAGATACA` | ATAAAT | 52% | **0** |
| saKKH-233 | 233 | − | `GGGAGCCTCAAGGGAGAACTC` | AAAAGT | 62% | **0** |
| saKKH-239 | 239 | + | `GAGTTCTCCCTTGAGGCTCCC` | ACAGAT | 62% | **0** |
| saKKH-244 | 244 | + | `CTCCCTTGAGGCTCCCACAGA` | TACAAT | 62% | **0** |

`saKKH-248` is the reverse-complement neighbourhood of yesterday's SpCas9 winner: the LTR has one
conserved island around bp 230–250, and the question is only whether your enzyme's PAM can reach it.
SpCas9 can. Wild-type SaCas9 cannot. KKH SaCas9 can, and it still fits in AAV.

![SaCas9 PAM space in the FIV LTR](../renders/20261212_FIV_LTR_sacas9_guides.png)

## What this changes about the design
- A feline EBT-101 analog should be specified as **AAV–SaCas9-KKH**, not wild-type SaCas9, or it gives up
  the one universal target in the LTR.
- KKH is not free: its relaxed PAM is also a **broader off-target surface**, and Kleinstiver et al. report
  it at comparable but not identical specificity. That makes the _Felis catus_ off-target screen
  (Cas-OFFinder/CRISPRitz against felCat9) more urgent, not less — still not done here.
- The conserved island at bp ~230–250 is now the single most interesting ~20 bp of the FIV genome for this
  strategy, reachable by both SpCas9 and KKH. Worth checking what it actually is (it sits in the U3/R region,
  near the TATA/transcription-start neighbourhood) — conservation there may be functional constraint, which is
  exactly what makes an escape-resistant guide.

## Honest limits
Seven isolates is a tiny sample; four "0 mismatch" guides across seven genomes is suggestive, not proven
universality. Guide activity is not predicted here at all (no on-target efficiency scoring). And EBT-101's
own Phase 1 readout (safe, but did not prevent rebound at the initial dose, ASGCT 2024) says coverage and
delivery, not guide design, is the hard part.

## Sources (all opened)
- Ran FA et al., "In vivo genome editing using _Staphylococcus aureus_ Cas9," _Nature_ 520:186–191 (2015) —
  https://pubmed.ncbi.nlm.nih.gov/25830891/ (SaCas9 >1 kb shorter than SpCas9, single-AAV packaging; NNGRRT PAM).
- Kleinstiver BP et al., "Broadening the targeting range of _Staphylococcus aureus_ CRISPR-Cas9 by modifying
  PAM recognition," _Nat Biotechnol_ 33:1293–1298 (2015) — https://pubmed.ncbi.nlm.nih.gov/26524662/
  (KKH SaCas9 edits at NNNRRT sites, 2–4× more targets).
- FIV genomes: GenBank M25381, M36968, U11820, AY600517, AF474246, MF352016, X57002 (pulled Dec 11, in
  [data/fiv_ltr_isolates.fasta](../data/fiv_ltr_isolates.fasta)).
- EBT-101 Phase 1 (NCT05144386) readout: aidsmap, 14 May 2024 —
  https://aidsmap.com/news/crispr-gene-therapy-ebt-101-does-not-prevent-hiv-viral-rebound/

## Tomorrow
Characterise that conserved bp ~230–250 island: map it onto the FIV LTR's U3/R/U5 structure and known
promoter elements (TATA box, AP-1/ATF, transcription start) to see whether the universal guide site is
conserved because it is functionally constrained — and whether cutting there would also cripple the
promoter in any provirus that escapes full excision.
