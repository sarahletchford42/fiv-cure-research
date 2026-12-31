# 2026-12-31 — The guide island is conserved; its PAM is not. Half the SaCas9-KKH flagship's targets are already uncuttable

**Status: in-silico prediction, not a measurement.** Sequence analysis only — no cells, no cats,
no _Felis catus_ genome-wide off-target screen, no cleavage assay. Nothing here is a treatment, and
any antiviral or gene-therapy decision for a real cat is a veterinarian's call.

## Why this day

Dec 11–13 built the excision arm of this project on one idea: because a provirus sits between two
identical LTRs, a single conserved LTR guide cuts twice and can drop the whole provirus out. Those
days found an "invariant guide island" in the LTR R region and scored candidate guides by one
number — **protospacer mismatches across seven genomes**. Dec 12 promoted
[`saKKH-248`](2026-12-12_sacas9_pam_rescan.md) (`CTTGAGGCTCCCACAGATACA`) as the lead SaCas9-KKH
guide, and Dec 13 explained why the island is invariant: it is the R region between the
transcription start site and the polyadenylation signal.

Two things made today's test necessary. First, the protospacer is only half of a Cas9 target: the
**PAM lies outside it**, and a PAM that is absent is a cut that never happens, no matter how
conserved the 20–21 nt are. Dec 11–13 never checked whether the PAMs are conserved. Second, a
PubMed sweep for 1 Nov – 31 Dec 2026 (11 records, no therapy or cure work — the quiet-news finding
of Dec 30 still holds) returned two new genomics papers that say the old panel was too narrow:

- **Wanjala et al., _Viruses_ 18(11):1282, 18 Nov 2026** ([10.3390/v18111282](https://doi.org/10.3390/v18111282),
  [PMID 43093897](https://pubmed.ncbi.nlm.nih.gov/43093897/)) — 15 years of FIV surveillance on
  Tsushima Island: **subtype D1 51.7%**, A 40.6%, B 7.7%. The dominant local lineage is one my
  Dec 11–13 panel (A/B/C) never contained.
- **Facile et al., _Animals_ 16(22):3693, 20 Nov 2026** ([10.3390/ani16223693](https://doi.org/10.3390/ani16223693),
  [PMID 43087657](https://pubmed.ncbi.nlm.nih.gov/43087657/)) — a divergent Italian strain whose
  complete _env_ is only ~88% identical to subtype B and cannot be assigned a subtype at all.

So: widen the panel, and score the PAM.

## Method

Pulled every FIV record in GenBank nucleotide long enough to carry an LTR (`"Feline immunodeficiency
virus"[Organism]` with 7,000–12,000 nt, plus LTR-titled records of 150–1,500 nt; 141 records fetched
31 Dec 2026). Kept the ones that actually contain the LTR guide island — **28 records**, of which
**27 carry the full island** and **23 are distinct island haplotypes**. The panel includes the Japanese
LTR series **D31929–D31941** (13 LTRs), **S69205** (UK8), **AY600517** (FIV-C36) and **AF474246**
(subtype C), **MF352016** (CHN17), **M36968** (PPR), **U11820** (USIL2489-7B), **X57002** (UK),
**M25381 / NC_001482** (Petaluma) and three patent sequences. **MN630242** (GF6, Colombia) was
**excluded**: the record stops in mid-R, so its "best match" to an R-region guide is an alignment
artefact, not escape. The panel FASTA is [data/2026-12-31_fiv_ltr_panel.fasta](../data/2026-12-31_fiv_ltr_panel.fasta).

For each of the six published guides I took the best-matching protospacer on either strand inside the
LTR window, then read the **adjacent PAM on the protospacer's own strand** and tested it against the
enzyme's rule (NGG for SpCas9, NNNRRT for SaCas9-KKH). Script:
[scripts/20261231_ltr_pam_conservation.py](../scripts/20261231_ltr_pam_conservation.py).

## Result — every protospacer survives; two of six guides lose their PAM

Across the 23 distinct haplotypes, **all six protospacers are within 1 mismatch in 23/23**. The island
is real and it is wider than the old panel could show. The cut, however, is not:

| guide | enzyme | protospacer ≤1 mm | PAM intact | **cleavable** |
|---|---|---|---|---|
| gRNA-LTR1 | SpCas9 | 23/23 | **1/23** | **4%** |
| gRNA-LTR2 | SpCas9 | 23/23 | 23/23 | **100%** |
| saKKH-233 | SaCas9-KKH | 23/23 | 17/23 | **74%** |
| saKKH-239 | SaCas9-KKH | 23/23 | 23/23 | **100%** |
| saKKH-244 | SaCas9-KKH | 23/23 | 23/23 | **100%** |
| **saKKH-248** | SaCas9-KKH | 23/23 | **12/23** | **52%** |

PAM alleles over all 27 full-island records:

- `gRNA-LTR1`: **TGT**AAA ×25, **TGG**AAA ×2 — and the two are Petaluma deposited twice
  (M25381 = NC_001482). The NGG this guide needs exists in **one strain in the entire panel**.
- `gRNA-LTR2`: GGGAGA ×27 — invariant.
- `saKKH-239`: ACAGAT ×27; `saKKH-244`: TACAAT ×27 — invariant.
- `saKKH-233`: GAAAG**T** ×13, GAAAG**C** ×9, AAAAGT ×3, GAGAGT ×2.
- `saKKH-248`: ATAAA**T** ×13, ATAAA**A** ×12, ATTAAA ×2.

## Why the flagship guide's PAM drifts — the one base past the hexamer

Dec 13's annotation turns out to explain the failure it didn't test for. `saKKH-248` ends at Petaluma
LTR position 268, so its NNNRRT PAM occupies **269–274**, and the canonical polyadenylation hexamer
**AATAAA sits at 268–273**. The PAM therefore borrows five of its six bases from a signal the virus
cannot change — and takes its **sixth, the mandatory T, from position 274, the first base _outside_
the hexamer**. That base is under no obvious selection, and in the field it is A in 12/27 records.
The guide looked invariant precisely because it was read one base too short. `saKKH-239` and
`saKKH-244` sit far enough upstream that their whole PAM lies inside conserved R-region sequence,
which is why they hold at 27/27.

## What this changes

1. **`saKKH-248` is demoted.** It is not the lead SaCas9-KKH excision guide; it is a guide that
   cannot cut about half of the FIV LTR haplotypes in GenBank — not by evolving resistance, but on
   day one. Dec 12's and Dec 13's promotion of it is corrected here.
2. **`gRNA-LTR1` is retired.** Dec 11 listed it as the near-conserved SpCas9 backup; its NGG exists
   only in Petaluma. It should not appear in any later design.
3. **New lead pair: `saKKH-239` + `saKKH-244` (SaCas9-KKH, AAV-sized), with SpCas9 `gRNA-LTR2` as the
   non-AAV comparator.** All three are 100% cleavable across 23 haplotypes. 239 and 244 overlap, so a
   genuinely independent second cut still has to be found outside this island — that is the next job.
4. **The coverage models get a new multiplier.** Dec 17–19 modelled excision reach as delivery (_f_)
   times editing efficiency. Those runs implicitly assumed the target exists in every provirus. For a
   guide like `saKKH-248`, a **0.52 target-presence term** sits in front of everything else, and it
   does not improve with better LNPs or redosing. Dec 17's conclusion (delivery, not editing, is the
   wall) is unchanged for the surviving guides, because their term is 1.0.

## Limits

GenBank LTR coverage is thin and old: 13 of 23 haplotypes are the 1990s Japanese LTR series, and no
sequence-confirmed Tsushima D1 or Italian U-clade **LTR** is public — both new papers sequenced _env_
and pol-region fragments, not LTRs. So this is the widest LTR panel available, not a representative
sample of today's circulating virus, and the PAM frequencies above should be read as "at least this
much variation exists", not as population frequencies. No cleavage assay, no off-target screen; PAM
rules are the published consensus (Ran 2015; Kleinstiver 2015) and real enzymes tolerate some
deviation, which would only move guides in the hopeful direction.

![Guide conservation versus cleavability](../renders/20261231_ltr_pam_conservation.png)

## Tomorrow

Find a second, non-overlapping cleavable cut site: rescan the full 355 bp LTR of all 23 haplotypes
for SaCas9-KKH guides that are conserved **in protospacer and PAM together** and lie ≥30 bp from the
239/244 pair, so a two-cut EBT-101-style cassette has two independent targets rather than one island.

## Sources

- Wanjala et al., _Viruses_ 18:1282 (2026) — [10.3390/v18111282](https://doi.org/10.3390/v18111282)
- Facile et al., _Animals_ 16:3693 (2026) — [10.3390/ani16223693](https://doi.org/10.3390/ani16223693)
- Ran et al., _Nature_ 520:186 (2015), SaCas9/NNGRRT — [10.1038/nature14299](https://doi.org/10.1038/nature14299)
- Kleinstiver et al., _Nat Biotechnol_ 33:1293 (2015), SaCas9-KKH/NNNRRT — [10.1038/nbt.3404](https://doi.org/10.1038/nbt.3404)
- Greatorex et al., _RNA_ 14:2597 (2008), FIV RNA 5′ end — [PMC2590967](https://pmc.ncbi.nlm.nih.gov/articles/PMC2590967/)
- GenBank panel: [M25381](https://www.ncbi.nlm.nih.gov/nuccore/M25381), [NC_001482](https://www.ncbi.nlm.nih.gov/nuccore/NC_001482),
  [D31929–D31941](https://www.ncbi.nlm.nih.gov/nuccore/D31929), [S69205](https://www.ncbi.nlm.nih.gov/nuccore/S69205),
  [AY600517](https://www.ncbi.nlm.nih.gov/nuccore/AY600517), [AF474246](https://www.ncbi.nlm.nih.gov/nuccore/AF474246),
  [MF352016](https://www.ncbi.nlm.nih.gov/nuccore/MF352016), [M36968](https://www.ncbi.nlm.nih.gov/nuccore/M36968),
  [U11820](https://www.ncbi.nlm.nih.gov/nuccore/U11820), [X57002](https://www.ncbi.nlm.nih.gov/nuccore/X57002)
