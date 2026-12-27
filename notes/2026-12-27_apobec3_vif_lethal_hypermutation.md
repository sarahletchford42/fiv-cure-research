# 2026-12-27 — Switching on the cat's own restriction factor: a Vif-antagonist / lethal-hypermutation lever against FIV

**Status: in-silico PREDICTION + toy model, not a measurement, not clinical advice. Never give cats human drugs without a vet.**

## The idea (new mechanism for this journal)
Every prior day here has gone after FIV with tools *we* bring — CRISPR excision, LEDGINs/INSTIs, cART, latency drugs, T-cell vaccines. Today's rotation is a *restriction-factor* strategy: **take the brakes off a weapon the cat already owns.**

Cats encode a family of **APOBEC3 (feline A3 / fA3) cytidine deaminases** — the Z2 locus (A3Z2a–g), A3Z3, and the read-through splice product **A3Z2Z3**. During reverse transcription these enzymes deaminate C→U on the viral minus-strand DNA, which reads out as **G→A hypermutation on the plus (coding) strand**. **A3Z3 and A3Z2Z3 potently restrict *vif*-deficient FIV**, and the degree of G→A hypermutation correlates *inversely* with infectivity (Wang/Münk 2010, PMC2898257). FIV's answer is **Vif**, which hijacks a Cullin5 E3-ligase complex to poly-ubiquitinate and degrade feline A3 before it can be packaged — exactly the HIV-1 Vif ↔ A3G playbook.

So the cure-relevant lever is a **Vif antagonist**: a small molecule or biologic that blocks the FIV Vif ↔ feline-A3 interaction (the HIV field's analog is Vif–A3G degradation inhibitors). Block Vif, and the cat's own A3Z3/A3Z2Z3 gets packaged into virions and **lethally hypermutates the next round of proviruses into error catastrophe.** This is "shock the virus with the host's own editor," complementary to the delivery-limited CRISPR debulking modeled on Dec-17/18/19.

## Where one edit is already lethal (real FIV Petaluma counts)
I pulled the FIV Petaluma reference genome **NC_001482.1** (9,474 bp) and scanned the five main plus-strand ORFs (gag 628–1980, pol 2251–5243, *vif* 5236–5991, orfA 5992–6228, env 6266–8836; 7,910 coding nt) for sites where **a single G→A substitution creates a premature stop codon** — the hallmark of APOBEC3 lethal hypermutation (Trp **TGG → TAG / TGA**):

| ORF | Trp (TGG) codons | single G→A → stop sites | …in feline-A3 GA context |
|---|---|---|---|
| gag | 6 | 12 | 2 |
| pol | 23 | 46 | 12 |
| vif | 12 | 24 | 4 |
| orfA | 4 | 8 | 1 |
| env | 28 | 56 | 13 |
| **Total** | **73** | **146** | **32** |

Feline A3Z3/A3Z2Z3 edit predominantly in a plus-strand **5'-GA** dinucleotide context (Münk 2008, PMC2397500), so the **32 GA-context Trp→stop sites** are the high-confidence, context-matched "instant-kill" target set; the full 146 come into play once editing load is high enough to spill into non-preferred contexts. There are **671 GA dinucleotides** across these ORFs, so there is enormous headroom for sub-lethal editing to pile onto the lethal ones.

## Toy dose–response model (clearly a simulation)
Model editing of a newly reverse-transcribed genome as independent Bernoulli hits at each lethal target, so the number of lethal hits is Poisson with mean λ = q·L, where **q** = per-target G→A editing probability per genome (a proxy for restored feline-A3 activity once Vif is inhibited) and **L** = lethal-target count. The replication-competent fraction is

> **f_inf = e^(−q·L)**

Using real counts (Panel A of the figure):
- **GA-context targets only (L = 32):** 90% inactivation at q ≈ **7.2%**, 99% at q ≈ **14.4%**, 99.9% at q ≈ **21.6%** of target G's edited.
- **All Trp→stop targets (L = 146):** >99.9% inactivation by q ≈ 4.7%.

For scale, *vif*-deficient lentiviral genomes routinely show several-percent to double-digit-percent of target G's edited, so **q in the 5–20% range is biologically plausible** once Vif can no longer evict feline A3 — i.e. a good Vif antagonist plausibly lands in the 2–3-log inactivation zone *per replication cycle*, which compounds across cycles. (q values here are an **illustrative model**, not measured FIV editing rates.)

## The catch this journal should not forget: FIV has **two** anti-A3 locks
Yoshikawa et al. 2017 (*J Virol*, PMID **28331087**) showed FIV **evolutionarily acquired a second counter-weapon: its protease also antagonizes feline A3**, on top of Vif. So a **Vif-only antagonist may be insufficient** — the protease-mediated arm could still blunt A3 restriction. The clean prediction: pair a Vif–A3 interaction inhibitor with an FIV-**protease** inhibitor (the repo already tracks FIV PR in hivpi/) so that *both* A3 counter-mechanisms are disabled at once. This is a concrete, two-drug combination hypothesis that falls straight out of the mechanism.

## What this is / isn't
- **Real:** NC_001482.1 genome, ORF coordinates, Trp/stop-site and GA-context counts (computed here); the Vif- and protease-mediated feline-A3 antagonism (cited); G→A-vs-infectivity inverse correlation (cited).
- **Model / hypothesis (labeled):** the Poisson f_inf = e^(−qL) dose–response and the q-ranges; the Vif+protease dual-inhibitor combination idea.
- **Not** a binding assay, a measured FIV editing rate, or veterinary advice.

## Files
- Figure: renders/20261227_apobec3_vif_lethal_hypermutation.png
- Script: scripts/20261227_apobec3_vif_lethal_hypermutation.py
- Genome: data/NC_001482.1.fasta (FIV Petaluma, from NCBI)

## Sources (opened today)
- Wang, Münk et al. 2010, *J Virol* — "Productive Replication of vif-Chimeric HIV-1 in Feline Cells"; feline A3 G→A hypermutation counteracted by FIV Vif, correlates inversely with infectivity — https://pmc.ncbi.nlm.nih.gov/articles/PMC2898257/
- Yoshikawa R. et al. 2017, *J Virol*, PMID 28331087 — "FIV Evolutionarily Acquires Two Proteins, Vif and Protease, Capable of Antagonizing Feline APOBEC3" — https://pubmed.ncbi.nlm.nih.gov/28331087/
- "Determinants of FIV and HIV Vif sensitivity of feline APOBEC3 restriction factors" — https://pmc.ncbi.nlm.nih.gov/articles/PMC4930625/
- "Feline APOBEC3s, Barriers to Cross-Species Transmission of FIV?" 2018, *Viruses* — https://pmc.ncbi.nlm.nih.gov/articles/PMC5923480/
- Münk C. et al. 2008, *BMC Mol Biol* — "Functions, structure, and read-through alternative splicing of feline APOBEC3 genes" (feline A3 GA-context preference, A3Z2Z3 read-through) — https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2397500/
- Genome: FIV Petaluma NC_001482.1 — https://www.ncbi.nlm.nih.gov/nuccore/NC_001482.1

*Standing corrections remain in force (Nov 20 mutant selectivity; Nov 29/30 indinavir/4PA1; Dec 7 docking preference). Nothing here reasserts them. Retained: Dec 3 two-metal site; Dec 4 INSTI bridging.*
