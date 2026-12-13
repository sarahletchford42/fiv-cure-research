# 2026-12-13 — What the invariant CRISPR island actually is: the FIV LTR's R region, between the TSS and the polyA signal

**Status: in-silico annotation. Prediction, not measurement.** Motif search plus a published
transcription-start anchor on one reference LTR. No cells, no cats, no off-target screen.
Nothing here is veterinary advice; treatment for a real cat is a vet's call.

## Where this came from
Dec 11 found a dual-LTR SpCas9 excision guide (gRNA-LTR2) that is identical across seven
domestic-cat FIV genomes. Dec 12 showed wild-type SaCas9 (NNGRRT) cannot reach that island at all,
while SaCas9-KKH (NNNRRT) can — best candidate **saKKH-248**, `CTTGAGGCTCCCACAGATACA`. Both days
left the same question hanging: **why is that ~20 bp invariant when the rest of the LTR is not?**
A guide is escape-resistant only if the virus pays a price for mutating the target. So today I
mapped the regulatory anatomy of the 355 bp Petaluma 5′ LTR (GenBank [M25381.1](https://www.ncbi.nlm.nih.gov/nuccore/M25381.1),
`repeat_region 1..355`) onto the guide coordinates and the per-window conservation profile.
Script: [scripts/2026-12-13_ltr_annotation.py](../scripts/2026-12-13_ltr_annotation.py).

## Anchoring the transcription start site
Greatorex et al., *RNA* 14:2597 (2008) ([PMC2590967](https://pmc.ncbi.nlm.nih.gov/articles/PMC2590967/))
number FIV Petaluma genomic RNA nt 1 at the start of `GAGTCTCTTTGTTGAGGAC` (their T7 primer "1").
That sequence occurs once in the LTR, at **bp 217**. So for this reference LTR:

- **U3 = bp 1–216** (enhancer/promoter)
- **R starts at bp 217** (+1 of the genomic RNA)
- **U5** runs from the polyA cleavage site (~bp 290, estimated ~20 nt past AATAAA) to bp 355

That placement is self-consistent: the TATA box sits at **bp 187–193** (`TATATAA`), 24 bp upstream
of +1 — textbook spacing.

## The LTR's elements, by coordinate

| element | LTR bp | sequence | what the literature says |
|---|---|---|---|
| AP-1 | 93–99 | `TGACTCA` | **dispensable** for replication in feline T cells (Miyazawa et al., *J Gen Virol* 74:1573, 1993) and in vitro in PBMCs/macrophages (Sparger lab) |
| AP-4 E-box | 115–120 | `CAGCTG` | inside the 72 bp enhancer block deleted in the pSVΔ4 attenuated mutant |
| ATF/CRE | 159–164 | `TGACGT` | **required**: ΔATF proviruses are markedly restricted in feline PBMCs *and* macrophages ([Thompson/Sparger, *J Virol* 75:1054, 2001](https://pmc.ncbi.nlm.nih.gov/articles/PMC114003/); binding shown by [Ikeda et al., *J Gen Virol* 79:95, 1998](https://doi.org/10.1099/0022-1317-79-1-95)) |
| TATA box | 187–193 | `TATATAA` | core promoter |
| **+1 TSS** | **217** | — | start of R / genomic RNA |
| polyA signal | 269–274 | `AATAAA` | 3′-end processing, used from the **3′** LTR copy |

## The result: the invariant island is the R region, boxed in by the TSS and the polyA signal

Both guides land in **R**, not U3:

| guide | LTR bp | region | worst 21-nt-window mismatch across 7 isolates |
|---|---|---|---|
| gRNA-LTR2 (SpCas9) | 247–266 (−) | R | **0** |
| saKKH-248 (SaCas9-KKH) | 249–269 (+) | R | **0** |

And the conservation profile is blunt about it: the worst 21-nt window in all of U3 differs by up to
**10** nt across the seven isolates, while the window centred on bp ~250 differs by **0**. U3 — the
enhancer the virus tunes to its host's transcription factors — is the *most* variable part of the LTR.
The piece that gets copied into both the 5′ end and the 3′ end of every viral RNA is the *least*.

Two constraints plausibly explain it, and both are good news for an excision design:

1. **saKKH-248's PAM *is* the polyadenylation signal.** Its NNNRRT PAM occupies bp 270–275
   (`ATAAAT`), overlapping `AATAAA` at 269–274 by 5 bp. PAM-destroying escape is the cheapest way a
   provirus dodges Cas9 — here it would have to damage its own 3′-end processing signal to do it.
2. **The cut site sits in the 5′ leader.** The KKH blunt cut falls at bp ~266, i.e. ~50 nt into R,
   inside the RNA that Greatorex et al. show folds into stem–loops with a conserved long-range
   R/U5–*gag* interaction. Sequence there is structurally constrained, not free to drift.

![FIV LTR annotation vs. guide positions](../renders/20261213_FIV_LTR_annotation_vs_guides.png)

## What this changes about the design
- The Dec 11/12 guide set should be described as an **R-region** excision pair, not a generic "LTR"
  pair. That is a feature: R is the one LTR segment both copies must keep intact to make and
  polyadenylate viral RNA.
- It also argues against the intuition that the best excision target is the promoter. The U3
  enhancer, including the functionally essential ATF site, is *too variable* across subtypes A/B/C
  to carry a universal guide.
- Escape-cost argument now has a testable prediction: passaging virus under saKKH-248 pressure
  should yield few PAM mutants and more deletion/indel escapes, because the PAM is load-bearing.

## Honest limits
- Motif hits are **sequence matches**, not footprints. AP-1/ATF/AP-4 positions agree with the
  published FIV U3 element order, but only the ATF and AP-1 sites have published functional data,
  and that data is from FIV-PPR, not Petaluma.
- The R/U5 boundary at ~bp 290 is an **estimate** (AATAAA + ~20 nt), not a mapped cleavage site.
- Conservation is still only seven isolates, and still only subtypes A/B/C; and the *Felis catus*
  genome-wide off-target screen for the KKH guide remains undone — that is the next real step.

## Next
Run the off-target screen: KKH `NNNRRT` matches to saKKH-248 across felCat9 at ≤4 mismatches,
with a count of how many fall in exons, so the design finally has a specificity number attached.
