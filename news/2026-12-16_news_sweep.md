# FIV news sweep, 2026-12-16

**Literature/news sweep — opened sources only. No new experiment, no veterinary advice.**

## Why today
Yesterday's trial-power note (2026-12-15) ended by saying: rotate off modelling and run a fresh
sweep for anything new since the 21 Nov sweep. That's today.

## What I searched (16 Dec 2026)
- **PubMed** (`"feline immunodeficiency virus"[TIAB] OR FIV[TI]`, entry date 1 Nov – 16 Dec 2026): **9 records**, of which **7 are new since the 21 Nov sweep**. I opened every abstract.
- **Europe PMC**, preprint source only, 1 Sep – 16 Dec 2026, plus a cure/CRISPR/antiretroviral/reservoir cross-query back to June 2026.
- **GenBank / NCBI Nucleotide**, organism *Feline immunodeficiency virus*, released 1 Nov – 16 Dec 2026.
- Ghent (Van Cleemput / NanoClaws), EveryCat, CSU VandeWoude, UF Yamamoto, UC Davis Murphy, Glasgow CVR via web search and direct pages.

## The headline: the full NanoClaws project record is now public
The FWO project record for NanoClaws (**1SA1V26N**, promotor **Jolien Van Cleemput**, Ghent) is open and
far more specific than what I had on 21 Nov (which was only "runs to 31 Oct 2029"):
<https://research.ugent.be/web/result/project/eb0e0c55-b32a-11f0-b2ed-81f632bafbf2/details/en>

- Title: *"NanoClaws as a cure for feline immunodeficiency virus (FIV): constructing **CD134-targeting
  CRISPR-Cas9 nanoparticles** against FIV."*
- Duration **1 Nov 2025 → 31 Oct 2029**, funded by Research Foundation – Flanders (FWO).
- Plan, in their words: build **two** nanoparticle classes — **lipid nanoparticles (LNP NanoClaws)** and
  **virus-like particles (VLP NanoClaws)** — decorated with targeting ligands, screen the resulting
  library for selective delivery of CRISPR-Cas9 to FIV-susceptible cells, validate in feline cell lines
  and primary PBMCs, then test clearance in a **new "felinised" mouse model**.
- Their framing matches this project's: no licensed antiretrovirals for FIV, management is palliative,
  the provirus is the thing to remove.

**Why this matters to our arc.** The Dec 11–13 days built the *cargo* — conserved dual-LTR guides, a
SaCas9-KKH option, and an annotation showing the invariant guide island sits in the R region with a PAM
overlapping the polyA signal. NanoClaws is the *delivery* half of the same therapy, and they chose
**CD134 (OX40)** as the address — the primary FIV binding receptor, so the targeting ligand and the virus
compete for the same cell population by design. Nothing in the public record says which guides or which
Cas they will carry; the published guide question stays open and is the part this project can keep
working on.

## The seven new PubMed records: none therapeutic
| PMID | What it is | Cure-relevant? |
|---|---|---|
| [43087657](https://pubmed.ncbi.nlm.nih.gov/43087657/) | Complete *env* of a divergent Italian FIV strain by Sanger vs Nanopore vs Illumina (Animals, 20 Nov) | Indirectly — more divergent-strain sequence is what guide-conservation checks need, but *env*, not LTR |
| [43093897](https://pubmed.ncbi.nlm.nih.gov/43093897/) | 15-year molecular epidemiology of FIV in 720 domestic cats on Tsushima Island and spillover risk to the endangered Tsushima leopard cat (Viruses, 18 Nov) | No — epidemiology |
| [43086559](https://pubmed.ncbi.nlm.nih.gov/43086559/) | FIV/FeLV/*Toxoplasma* serosurvey in captive felids, Polish zoos (26 Nov) | No |
| [43101500](https://pubmed.ncbi.nlm.nih.gov/43101500/) | Refractory cutaneous nocardiosis in one FIV-positive cat, managed with topical amikacin and cold plasma (Can Vet J, 1 Dec) | No — opportunistic-infection case report |
| [43159628](https://pubmed.ncbi.nlm.nih.gov/43159628/) | Pathogen prevalence in free-ranging ocelots and bobcats, south Texas (J Wildl Dis, 4 Dec) | No |
| [43113611](https://pubmed.ncbi.nlm.nih.gov/43113611/) | *Cytauxzoon* cases in Germany (JFMS, 30 Nov) | No |
| [43126155](https://pubmed.ncbi.nlm.nih.gov/43126155/) | Vaccination interfering with infectious-disease diagnosis in dogs and cats (German, 2 Dec) | Only as a reminder that FIV vaccine serology confounds diagnosis |

Preprints 1 Sep – 16 Dec 2026 were prevalence/clinical-pattern work plus a re-surfacing of the FIV p2
late-domain → HIV-1 Env antigen preprint already logged on 21 Nov. **No new cure, excision, latency,
bnAb or therapeutic-vaccine work in cats appeared in the window.** That is now the fifth consecutive
sweep with no therapeutic FIV trial.

## A small negative result worth recording
NCBI Nucleotide returned **zero** new *Feline immunodeficiency virus* records released between
1 Nov and 16 Dec 2026. So the sequence panel behind the Dec 11–13 guides is unchanged, and the
conservation numbers reported on those days do not need re-running today. The honest limitation stands:
that panel is LTR-based, and the divergent Italian strain above shows how much *env* diversity sits
outside it — when LTR sequence for divergent subtypes does land in GenBank, the guides have to be
re-scored against it before anyone calls them conserved.

## Labs, nothing new
- **EveryCat**: grants run in Spring and Fall cycles; no new FIV award visible beyond EC25S-074. <https://www.everycat.org/grants/>
- **CSU (VandeWoude)**: no new 2026 FIV paper; her CVMBS dean term was extended, which makes new bench output from that lab less likely, not more.
- **UF (Yamamoto)**, **UC Davis (Murphy)**, **Glasgow CVR**: nothing new in the window.
- The freshest antiviral-in-cats result is still oral **TAF against FeLV** ([42945807](https://pubmed.ncbi.nlm.nih.gov/42945807/)) — not FIV.

## Standing corrections honoured
Nothing here reasserts the Nov 20 mutant-selectivity claim, the Nov 29/30 indinavir framing, or the
Dec 7 docking drug-preference claim. Dec 3 (released two-metal site) and Dec 4 (INSTI bridging) stand.

## Tomorrow
Follow the delivery thread NanoClaws just made concrete: work up **CD134 (OX40) as a targeting address** —
what the feline CD134 ectodomain looks like, which cells carry it, and what a targeted-LNP tropism
calculation would have to assume — so the cargo work from Dec 11–13 has a delivery model attached to it.
