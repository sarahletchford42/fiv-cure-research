# 30 Dec 2026 — Adversarial test: do the 28–29 Dec Env target calls survive 12 field viruses that were never in the panel?

**Status: in-silico sequence analysis of public GenBank data. Not a measurement, not a clinical result, not veterinary advice. Nothing here is a reason to give a cat any drug — human or otherwise — outside a study supervised by a vet.**

## Why today

28 Dec mapped FIV Env's glycan shield and picked out candidate antibody targets; 29 Dec genotyped the same Envs at the Willett CD134/CRD2 markers. Both days used **the same 10 reference-heavy *Felis catus* Env sequences** (`data/env_panel_20261228.fasta`). That is the classic way an in-silico target call dies later: it was true of the reference set and not of field virus.

So today is a deliberate falsification attempt, with sequences that had no chance to influence the earlier conclusions:

* **11 Envs from domestic and feral cats on Saint Kitts & Nevis** — GenBank **PV563609–PV563619**, submitted 22 Apr 2025, released 22 May 2026 (Watts, Muller, Sepúlveda-García, Yandle, Secrist, Spiegel, McBride, Silkworth, Cavanaugh, Peda, Rolph, *"Epidemiology of feline immunodeficiency virus … in domestic and feral cats in St Kitts: a seroepidemiological study"*, GenBank direct submission, journal publication not yet indexed). A Caribbean island population; nothing in the 28 Dec panel came from the Caribbean.
* **The divergent Italian strain FIV-405/2018** — partial *env* [OP546002](https://www.ncbi.nlm.nih.gov/nuccore/OP546002) (Gallina, Balboni, Facile, Battilani, Bologna). Its **complete** *env* was just reported by [Facile et al., *Animals* 2026;16(22):3693, published 20 Nov 2026](https://doi.org/10.3390/ani16223693): Nanopore and Illumina gave identical 2577-nt consensus sequences, no recombination detected, and the virus sits at **~88% nucleotide identity to subtype B** with a clade placement that changes depending on which *env* fragment is analysed — i.e. it resists subtype assignment. (The complete-*env* accessions that paper cites, PZ861911/PZ861912, were **not yet retrievable from GenBank** when I checked today, so I used the public partial from the same strain.)

This also doubles as this week's literature sweep. A Europe PMC search for FIV records 1 Nov – 30 Dec 2026 returned **9 papers, none of them therapy or cure work** — the Facile sequencing paper above, an FIV survey on Tsushima Island (PMID 43093897), zoo and wildlife serosurveys, a nocardiosis case report in an FIV+ cat, and a feline host–pathogen in-vitro models review. **No new FIV cure or antiviral-intervention paper has appeared since 21 Nov**, consistent with the 16 Dec sweep.

## What I did

Script: `scripts/20261230_env_outofpanel_test.py` · data: `data/env_fieldtest_20261230.faa`, `data/20261230_env_outofpanel_test.json` · figure: `renders/20261230_env_outofpanel_test.png`

Translated Env products were taken from the GenBank records, aligned to the **FIV PPR Env reference (M36968.1)** with a Biopython BLOSUM62 global alignment using **free end gaps** (these are partial Envs), then every PPR position was re-scored against the specific claims made on 28–29 Dec.

The partials all cover roughly **PPR Env 358–630** — the SU region containing the V3/CXCR4 site — and **not** residues 271 or 342.

## Results

**1. The 398–406 nonamer holds, and it is now the strongest conservation call in this repo.** PPR 398–406 **NRWEWRPDF** is **identical in 12/12** out-of-panel Envs, including the subtype-unassignable Italian strain. With the 28 Dec panel that is **22/22 domestic-cat Envs across Europe, Asia, North America and the Caribbean** with zero substitutions, in viruses only ~81% identical to the reference overall. If FIV has a linear antibody target worth raising reagents against, this is still it.

**2. The "CXCR4 site 394–400 is conserved" framing was too loose — narrow it.** Only **2/12** field Envs match the PPR string WRQKNRW exactly. Position by position:

| PPR pos | ref | field (n=12) |
|---|---|---|
| W394 | W | W 12 |
| R395 | R | R 11, K 1 |
| Q396 | Q | Q 11, H 1 |
| **K397** | K | **K 3, R 4, N 3, S 2** |
| N398 | N | N 12 |
| R399 | R | R 12 |
| W400 | W | W 12 |

So the residues [Hu et al. 2010](https://pubmed.ncbi.nlm.nih.gov/20534859/) found necessary for **neutralising-mAb recognition** (W394, W400) and two of the CXCR4 contacts (N398, R399) are **invariant**, while the CXCR4 contact **K397 is the one polymorphic position** — and only 7/12 field viruses keep a basic residue there at all (K or R); 5/12 carry N or S and lose the charge.

**Correction to the 28 Dec write-up:** "the CXCR4 site 394–400 is conserved" should read **"394–400 is anchored by four invariant residues (W394/N398/R399/W400), with K397 polymorphic in field virus."** The conclusion drawn from it — that the barrier to an FIV bnAb is conformational masking rather than glycan — is unaffected, and arguably strengthened, since the invariant residues are the ones antibody recognition needs.

**3. The "thinner glycan shield than HIV" claim must stay a whole-Env claim.** Scored over the *same* 360–628 window, sequon density is **2.97–4.46 per 100 aa in the 28 Dec panel** and **3.72–4.46 in the field set** — overlapping ranges, no field-versus-reference gap, and both well above the 2.3–2.9 whole-Env figure, because SU is sequon-dense. Nothing here contradicts 28 Dec, but the per-100-aa number is only meaningful when quoted over a stated window.

**4. The 29 Dec CD134/CRD2 call is untested, not confirmed.** These partial Envs do not reach residues 271 or 342, so the "all field Envs wild-type at the Willett 2008 CRD2-simplification sites" claim gains **no** independent support today. It stays a panel-only result until complete field Envs — e.g. PZ861911/PZ861912 once GenBank releases them — can be scored.

**5. Divergence sanity check.** Mean identity to PPR over the covered window is **81.4%** (range 80.4–83.0%), so this set really is more divergent from the reference than the 28 Dec panel's 84% whole-Env mean. The 12/12 nonamer result is not an artefact of picking near-identical viruses.

## What this changes

* One repo claim **narrowed** (CXCR4 site), one **qualified** (sequon density is window-dependent), one marked **untested** (CRD2 markers), one **reinforced** (398–406).
* Any future FIV antibody or immunogen work here anchors on **398–406 NRWEWRPDF**, not on "the CXCR4 site" as a block.
* Standing to-do: re-run this test on the **complete** FIV-405/2018 *env* (PZ861911/PZ861912) when GenBank releases it — that is the one sequence that would let the CRD2 claim be tested against a genuinely unassignable lineage.

## Sources opened today

* Facile V, Gallina L, Magliocca M, Balboni A, Battilani M. *Genetic Characterization of a Divergent FIV Strain Using Sanger, Nanopore and Illumina Sequencing.* **Animals** 2026;16(22):3693 — https://doi.org/10.3390/ani16223693 (PMID 43087657)
* GenBank **PV563609–PV563619** (St Kitts & Nevis Env partials) — https://www.ncbi.nlm.nih.gov/nuccore/PV563609
* GenBank **OP546002** (FIV-405/2018 Env partial) — https://www.ncbi.nlm.nih.gov/nuccore/OP546002
* Hu Q-Y et al., mapping of receptor-binding interactions with the FIV surface glycoprotein, 2010 — https://pubmed.ncbi.nlm.nih.gov/20534859/
* Willett BJ et al. (2008), CRD2 dependence and T271I — https://pubmed.ncbi.nlm.nih.gov/18721458/
* Europe PMC FIV search, 1 Nov – 30 Dec 2026 (9 records, no therapy or cure work) — https://europepmc.org/search?query=%22feline%20immunodeficiency%20virus%22
