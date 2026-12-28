# 2026-12-28 — Does FIV Env have a bnAb target? Glycan-shield map of 10 domestic-cat Env proteins

**Status: in-silico PREDICTION / sequence map, not a measurement, not clinical or vet advice. Never give cats human drugs without a vet.**

## Why today
The HIV cure/prevention field's biggest antibody lever is **broadly neutralizing antibodies (bnAbs)** — VRC01-class (CD4-binding site), 10-1074 (V3-glycan), PGT121/PG9 (V1V2-glycan) — used for ART-free remission trials and as a "kick-and-kill" partner. Previous days here covered CRISPR excision (Dec 11–19), T-cell vaccines and feline MHC-I (Dec 21–24), latency (Dec 25), integrase/LEDGINs (Dec 26) and the APOBEC3/Vif restriction lever (Dec 27). **No day has yet asked whether FIV Env even offers a bnAb-shaped target.** That is today's step: build the map from real sequences first, before anyone designs an immunogen.

## What I did
Pulled **10 complete Env polyproteins from *Felis catus* FIV genomes** on GenBank (lion FIV-Ple genomes EU117991/EU117992 were found in the same search and deliberately **excluded** — they are *Panthera leo* isolates, not domestic-cat virus):

Petaluma NC_001482.1 (subtype A), PPR M36968.1 (A), CHN17 MF352016.1, C36 AY600517.1 (C), AF474246.1 (subtype C), MW815633/634/635/636 (isolates 10, 15, 26, 30), PV976746.1 (isolate 714). HIV-1 **HXB2 gp160 (K03455.1)** was pulled as an outgroup yardstick.

Script: `scripts/20261228_fiv_env_glycan_shield_bnab.py` (Biopython global BLOSUM62 pairwise alignment to the **FIV PPR reference, M36968.1**, the numbering Hu et al. 2010 used). For every reference position I computed (a) % identity across the panel, (b) whether an **N-linked sequon (N-X-S/T, X≠P)** starts there in each isolate, and (c) a **crude linear "glycan shadow"** of ±10 residues around every sequon conserved in ≥80% of the panel. Then I ranked 9-mers that are highly conserved **and** outside every conserved glycan shadow.

Figure: `renders/20261228_fiv_env_glycan_shield_bnab.png`. Raw numbers: `data/20261228_env_glycan_shield_results.json`. Sequences: `data/env_panel_20261228.fasta`.

## Results

**1. The pipeline validates against published mutagenesis.** At PPR positions 394–400 the reference reads exactly **W394-R395-Q396-K397-N398-R399-W400** — the CXCR4-binding region of the V3 loop mapped by Hu et al. 2010 (R395, K397, R399 and N398 critical for CXCR4 binding; W394 and W400 required for recognition by neutralizing anti-V3 mAbs). Independent confirmation that the alignment and numbering are right.

**2. FIV's glycan shield is real but thinner than HIV's.** 20–25 sequons per Env, i.e. **2.3–2.9 sequons/100 aa**, versus **31 sequons / 3.6 per 100 aa** for HIV-1 HXB2 gp160 — roughly **25–35% less dense**. **21 sequons are conserved in ≥80% of the panel**, and they put only **~33% of Env inside a conserved glycan shadow**. In other words, two thirds of FIV Env is, on this crude linear measure, *not* shielded by a conserved glycan. Mean panel identity to the PPR reference is **84%**.

**3. The CXCR4 site is conserved-ish and glycan-free — and that is not enough.** The 394–400 window averages **77% identity** and sits **outside** every conserved glycan shadow. The adjacent 9-mer **398–406 (NRWEWRPDF) is 100% identical across all 10 isolates and glycan-free**. On paper that is a bnAb epitope. The reason FIV has no famous bnAb anyway is **conformational, not glycan**: the CXCR4-binding site is **cryptic until CD134 engagement** (Willett et al. 2008), exactly like the HIV co-receptor-binding site that 17b/48d-class antibodies see too late to neutralize. FIV's shield is **a timing lock, not a sugar wall.**

**4. Two conserved sequons are the ones cell-culture adaptation throws away.** The conserved-sequon list includes **N269 (N-N-T271)** and **N342 (N-T-S344)**. The vaccine-strain FL4 adaptations identified by Willett et al. 2008 are **T271I** and **N342Y** — both of which *destroy exactly these two conserved sequons*, and T271I changes the nature of the CD134 interaction (virus no longer needs CRD2 determinants of CD134). So the glycans the virus conserves in cats are the glycans it discards when it stops needing CD134. That makes **N269/N342 the FIV analogue of HIV's "V1V2 glycan cap"** — the part of the shield tied to receptor-use strategy.

**Top conserved, glycan-free 9-mers (PPR numbering, all 100% identical across the 10-isolate panel):** 15–23 EEAEELLDF · 196–204 DCWAPEEPA · 398–406 NRWEWRPDF · 439–447 AWIEFGCHR · 567–575 ILRNWYNPV · 632–640 TAIGMVTQY · 687–695 YTAFAMQEL · 696–704 GCNQNQFFC. (Several of the C-terminal ones lie in the TM/gp40 half, the region analogous to HIV's MPER — itself a real bnAb target class, 4E10/10E8.)

## What this predicts (testable, not measured)
- **Prediction A:** antisera raised against linear 398–406 peptide will bind recombinant FIV SU but neutralize poorly in primary (CD134-dependent) isolates, and better against CD134-independent FL4-like strains, because the site is only exposed post-CD134.
- **Prediction B:** an immunogen that *presents the CD134-triggered open conformation* — e.g. a stabilised SU–CD134 complex or a feline analogue of HIV SOSIP/CD4-bound-state trimers — is the plausible route to a feline bnAb, not more linear V3 peptide.
- **Prediction C:** knocking out the conserved N269/N342 glycans in a primary strain should widen neutralization sensitivity (glycan-hole effect), at the cost of altering CD134 dependence — a confound any such experiment must control for.

## Caveats
Ten isolates is a small panel, dominated by subtypes A and C; identity is measured **against one reference**, not full-MSA entropy. The ±10-residue "glycan shadow" is a **linear proxy** for a three-dimensional footprint; a real shield map needs a trimer structure, and this journal has not found an experimental FIV Env trimer structure in the PDB. Sequons predict *potential* glycosylation, not occupancy. Nothing here is a measurement or a treatment recommendation.

## Sources (all opened today)
- Hu Q-Y, Fink E, Hong Y, Wang C, Grant CK, Elder JH. *Fine definition of the CXCR4-binding region on the V3 loop of FIV surface glycoprotein.* PLoS ONE 2010;5(5):e10689 — https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0010689
- Willett BJ et al. *A single site for N-linked glycosylation in the envelope glycoprotein of FIV modulates the virus–receptor interaction.* (PMID 18721458) — https://pubmed.ncbi.nlm.nih.gov/18721458/
- GenBank Env sources: NC_001482.1, M36968.1, MF352016.1, AY600517.1, AF474246.1, MW815633–MW815636, PV976746.1; HIV-1 HXB2 K03455.1 (gp160 AAB50262.1).

## Literature sweep (also done today)
PubMed, "feline immunodeficiency virus", last 45 days: **10 records, none about FIV cure, antiretroviral therapy, CRISPR or vaccine.** They are epidemiology/co-infection reports (Tsushima Island FIV survey, *Viruses* 2026 Nov 18; divergent FIV strain characterised by Sanger/Nanopore/Illumina, *Animals* 2026 Nov 20; Polish zoo felid surveillance; Texas ocelot/bobcat survey; a nocardiosis case in an FIV+ cat; an animal-free feline host–pathogen model review). The divergent-strain genome is worth watching as a future addition to panels like today's. Consistent with the Dec 16 sweep: **no new FIV therapy paper since 21 Nov.**

## Tomorrow (planned)
Take the three C-terminal conserved glycan-free windows (567–575, 687–695, 696–704) and test whether they correspond to the **FIV TM/gp40 fusion machinery and an MPER-like region**, by aligning FIV TM against HIV-1 gp41 (HR1/HR2/MPER landmarks) — i.e. does FIV have a 10E8-shaped target, and is it reachable?
