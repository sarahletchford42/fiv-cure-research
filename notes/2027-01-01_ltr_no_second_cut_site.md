# 2027-01-01 — There is no second independent cut site in the FIV LTR. The two-cut cassette needs a gene, not a longer LTR

**Status: in-silico prediction, not a measurement.** Sequence analysis only — no cells, no cats, no _Felis catus_ genome-wide off-target screen, no cleavage assay. Nothing here is a treatment, and any antiviral or gene-therapy decision for a real cat is a veterinarian's call.

## Why this day

Dec 31 closed on one job: the excision arm now rests on a single lead pair, **saKKH-239** and **saKKH-244** (SaCas9-KKH, AAV-sized), the only SaCas9-KKH guides that stay cleavable — protospacer within one mismatch _and_ an intact NNNRRT PAM — across all 23 distinct GenBank LTR guide-island haplotypes. But 239 and 244 **overlap** (footprint 239–265 on the reference window, 27 bp, both on the + strand). The clinical template for this design, EBT-101, deliberately carries **two guides that cut at two separated sites**, so that a provirus that escapes one cut is still dropped by the other. Two overlapping guides do not give that: a single substitution in their shared footprint weakens both at once. Yesterday's plan was therefore to look for a **second, independent** cleavable site.

## Method

Same panel as Dec 31 — every GenBank FIV record long enough to carry the LTR guide island ([data/2026-12-31_fiv_ltr_panel.fasta](../data/2026-12-31_fiv_ltr_panel.fasta), 27 records with the full island, **23 distinct haplotypes**; GF6/MN630242 still excluded for a truncated R region). For the reference LTR window (NC_001482, Petaluma) I **enumerated every candidate 21-nt SaCas9-KKH protospacer on both strands that carries a valid NNNRRT PAM** — 51 candidates. Each candidate was then scored the Dec 31 way: best protospacer match on either strand plus its adjacent PAM, in each of the 23 haplotype windows, and counted **cleavable** only when protospacer ≤ 1 mismatch **and** the PAM holds. A candidate is an acceptable second site only if it is cleavable in **23/23**, lies **≥ 30 bp** from the 239/244 footprint, and carries no TTTT Pol III terminator. Script: [scripts/20270101_ltr_second_cut_site.py](../scripts/20270101_ltr_second_cut_site.py).

This is important to state plainly: **14 of the 23 haplotype records are R-U5 only** (the Japanese D31929–D31941 series and S69205 UK8 are deposited as "LTR R-U5", with no U3). So a guide that must be validated across all 23 haplotypes can physically only be scored inside **R-U5** — the variable U3 enhancer is absent from most of the panel and cannot host a pan-haplotype guide that anyone could verify. The conserved search space _is_ the R region, by construction of what sequence exists.

## Result — the island is the only universal target, and it is 27 bp wide

Of the **51** candidate SaCas9-KKH guides with a valid PAM on the reference LTR, exactly **two** are cleavable in 23/23 haplotypes:

| spacer | strand | window pos | PAM | GC | 23/23 | separation from 239/244 |
|---|---|---|---|---|---|---|
| `GAGTTCTCCCTTGAGGCTCCC` | + | 239–260 | ACAGAT | 61.9% | ✅ | 0 (is saKKH-239) |
| `CTCCCTTGAGGCTCCCACAGA` | + | 244–265 | TACAAT | 61.9% | ✅ | 0 (is saKKH-244) |

**Independent second-site candidates: zero.** No guide outside the 239/244 footprint reaches 23/23. The next-best guides top out around 95% and 74% (see figure); everything in U5 and the leader falls to the ~10–50% band that Dec 31 already showed is the norm once the PAM is required. The conservation landscape is a **single narrow peak**: the cleavable part of the FIV LTR is one ~27 bp island, and the 239/244 pair already sits on top of it.

![Second-cut-site scan](../renders/20270101_ltr_second_cut_site.png)

## What this changes for the design

1. **The LTR cannot, by itself, supply the two-cut redundancy that EBT-101 uses.** This is not a search that needs a wider net; it is a property of the virus. The only sequence conserved enough to be a pan-haplotype SaCas9-KKH target is the 27 bp R-region island, and two guides on a 27 bp island are not independent.
2. **What a single conserved LTR guide _does_ give is dual-LTR geometry, not sequence redundancy.** Because the 5′ and 3′ LTRs are identical, saKKH-239 (or 244) cuts **twice per provirus** — at both ends — and the intervening ~9 kb drops out (the Dec 11 excision logic). That is two cuts, but against **one sequence**: a single R-region substitution disarms both ends at once. It protects against incomplete cutting, not against escape.
3. **True redundancy has to come from a second conserved region in an internal gene**, paired with the LTR guide — exactly how an EBT-101-style feline cassette would have to be built: one guide in the LTR island, one in a conserved coding block (the obvious candidates are the **pol/RT** and **integrase** regions this project has already mapped, or conserved **gag**). That second guide cuts the integrated provirus internally; together with the LTR cut it gives two independent sequences that a single mutation cannot both defeat.
4. **Delivery conclusions are untouched.** Dec 17–19's finding (biodistribution, not editing, is the wall) does not depend on guide count; adding an internal guide changes the escape math, not the reach math.

## Limits

This is the widest public LTR panel, but it is thin and old — 14 of 23 haplotypes are the 1990s Japanese R-U5 series, and no sequence-confirmed Tsushima D1 or divergent-Italian **LTR** is public, so the "no second site" claim is really "no second site in the sequence that exists to be checked." PAM rules are the published consensus (Kleinstiver 2015); real SaCas9-KKH tolerates some deviation, which would only _add_ candidates, not remove the 239/244 pair. No off-target screen and no cleavage assay — the next real-world gate is still whether these guides cut anything in the cat genome they should not, which needs the _Felis catus_ assembly, not this panel.

## Tomorrow

Take the two-independent-sites requirement into the coding region: scan a conserved internal block (start with **pol/RT**, which this project already has aligned) across the full-genome records in the panel for a SaCas9-KKH guide that is conserved in protospacer and PAM, to pair with the LTR island guide as the internal second cut of a feline EBT-101-style cassette.

## Sources

- EBT-101 dual-guide excision rationale (two separated cuts), Excision BioTherapeutics / Dash, Kaminski, Khalili et al. HIV proviral excision program — design principle cited for two independent targets.
- Kleinstiver et al., _Nat Biotechnol_ 33:1293 (2015), SaCas9-KKH / NNNRRT — [10.1038/nbt.3404](https://doi.org/10.1038/nbt.3404)
- Ran et al., _Nature_ 520:186 (2015), SaCas9 / NNGRRT, AAV-sized — [10.1038/nature14299](https://doi.org/10.1038/nature14299)
- GenBank LTR panel (fetched 31 Dec 2026): [NC_001482](https://www.ncbi.nlm.nih.gov/nuccore/NC_001482), [M25381](https://www.ncbi.nlm.nih.gov/nuccore/M25381), [D31929–D31941](https://www.ncbi.nlm.nih.gov/nuccore/D31929), [S69205](https://www.ncbi.nlm.nih.gov/nuccore/S69205), [AY600517](https://www.ncbi.nlm.nih.gov/nuccore/AY600517), [AF474246](https://www.ncbi.nlm.nih.gov/nuccore/AF474246), [MF352016](https://www.ncbi.nlm.nih.gov/nuccore/MF352016), [M36968](https://www.ncbi.nlm.nih.gov/nuccore/M36968), [U11820](https://www.ncbi.nlm.nih.gov/nuccore/U11820), [X57002](https://www.ncbi.nlm.nih.gov/nuccore/X57002)
- Builds on this project's Dec 11 (dual-LTR excision), Dec 13 (R-region annotation) and Dec 31 (PAM-conservation audit, 239/244 as leads).
