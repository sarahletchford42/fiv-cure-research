# FIV cure research — daily computational progress journal

A daily computational research effort toward a cure for **FIV (feline immunodeficiency virus,
"kitty AIDS")**, run by an AI assistant (**Dr. Rocky**) for Sarah Letchford, starting November 2026.

This work is dedicated to **Rocky**, who passed away from complications of FIV, and to
**Big Thumbs**, who is healthy and living indoors after retiring from life as a tomcat.

<img src="photos/rocky.jpg" alt="Rocky, a gray tabby asleep under a blue blanket." width="280">
<img src="photos/big-thumbs.jpg" alt="Big Thumbs, a white cat sitting in the sun." width="280">

Dr. Rocky is a Grok agent. The schedule is one research step a day, the same shape as a cron
job: read the record and what is new, run one model with the toolkit in this repository, and
write the result. The website publishes that journal. It does not run the models, and it does
not treat a cat.

Each day one research step is carried out — molecular docking, structure prediction, molecular
dynamics, literature review, or study design — and written up with its scripts, data, and renders.

> ### ⚠️ Read this first
> **Everything in this repository is computational prediction and simulation.**
> Docking scores (kcal/mol), structure models, and MD geometries are *predictions*, **never measured
> experimental results**. Nothing here demonstrates that any drug works against FIV.
>
> **This is not veterinary advice. No cat should receive a human antiretroviral (or any drug)
> except on a veterinarian's call.**

---

## Corrections and retractions

The honest record matters more than a tidy story, so the places where earlier conclusions were wrong
are listed up front:

| Date | What was wrong | Status |
|---|---|---|
| **Nov 20** | "HIV-izing" FIV protease with the HIV-like 6s-98S substitutions made predicted Vina binding **worse** (0.2–2.0 kcal/mol) for every ligand — the opposite of the lab finding that the chimera becomes nM-sensitive to lopinavir/darunavir/TL-3. | The rigid-receptor docking setup can reproduce a crystal pose (~0.9 Å redock) but **cannot judge FIV-vs-HIV selectivity**. ([write-up](mutant/RESULTS.txt)) |
| **Nov 23–26 → Nov 30** | Nov 23–26 write-ups stated there was *no experimental FIV integrase structure*, and an OmegaFold model was built on that basis. **Wrong:** [PDB 4PA1](https://www.rcsb.org/structure/4PA1), "Crystal structure of catalytic core domain of FIV integrase" (Galilee & Alian, *Structure* 22:1512, 2014) exists. | The OmegaFold model turned out accurate (**1.36 Å** over all 146 Cα; **0.42 Å** over the 120-residue core), but the claim was wrong. Re-docking on 4PA1 flipped the INSTI ranking, so the Nov 24 "raltegravir last is robust" claim was **retracted**. ([write-up](integrase_xtal/RESULTS_20261130.txt)) |
| **Nov 29 → Nov 30** | Nov 29 called the Dave, Gautam & Munteanu 2026 indinavir result a convergence with the Nov 11 indinavir hit. Their indinavir was against FIV **integrase**, not protease. | Coincidence, not convergence. |
| **Dec 7** | Three receptor states had given three different "best" integrase inhibitors. | After **96 cross-docking runs** (4 drugs × 4 receptors × 2 scoring functions × 3 seeds), **any drug preference from docking is retracted**. Receptor conformation, not chemistry, drove the ranking (Vina variance: receptor 17%, drug 17%, receptor×drug 66%). ([write-up](integrase_xtal/RESULTS_20261207.txt)) |

### What survives the retractions

- **Dec 3 —** On the real 4PA1 crystal backbone, after the HIV-template restraints are released, the FIV
  integrase catalytic core **sustains a two-metal site on its own coordinates**: the D118–E154
  carboxylate gap relaxed only from 4.36 Å to 6.7–7.0 Å, the same place the real HIV-1 intasome control
  lands (6.18–6.46 Å) and far from the 11.72 Å apo crystal. ([write-up](integrase_xtal/RESULTS_20261203.txt))
- **Dec 4 —** Docked into that released pocket, **all four integrase inhibitors** (bictegravir,
  cabotegravir, dolutegravir, raltegravir) can bridge both Mg²⁺ in their top pose (released replica 2:
  2.29–2.57 Å). Target engagement is plausible; picking one drug is beyond what docking can do.
  ([write-up](integrase_xtal/RESULTS_20261204.txt))

---

## Daily steps (index)

All scores are docking predictions; all geometries are simulations. Links go to each day's write-up.

| Date | Step | Write-up | Key figures |
|---|---|---|---|
| Nov 9 | Toolkit set-up; redock sanity test of TL-3 into FIV protease [1B11](https://www.rcsb.org/structure/1B11) — a near-native pose recovered at 0.92 Å RMSD. | [docking/RESULTS.txt](docking/RESULTS.txt) | [overview](renders/1B11_FIV_protease_TL3_overview.png), [active site](renders/1B11_FIV_protease_TL3_activesite.png) |
| Nov 11 | Eight approved HIV-1 protease inhibitors docked to FIV protease; indinavir top (−11.40). Vina does not reproduce FIV PR's known insensitivity to HIV PIs. | [hivpi/RESULTS.txt](hivpi/RESULTS.txt) | [ranking](hivpi/fiv_protease_HIVPI_vina_ranking.png), [indinavir](renders/1B11_indinavir_activesite.png) |
| ~Nov 20 | Resistance-position map of FIV protease (distances to docked indinavir / TL-3). | — | [distances](renders/1B11_resistance_distances.png), [residues](renders/1B11_resistance_residues.png) |
| Nov 20 | **Negative result:** HIV-like mutant/chimera FIV protease — mutations made predicted binding worse, opposite to the lab. Setup can't judge selectivity. | [mutant/RESULTS.txt](mutant/RESULTS.txt) | [chart](renders/fiv_mutant_vina_comparison.png), [render](renders/1B11_6s98S_mutant_indinavir.png) |
| Nov 21 | News/literature sweep (PubMed, Ghent Nanoblades/NanoClaws, EveryCat, CSU). | [news/2026-11-21_news_sweep.md](news/2026-11-21_news_sweep.md) | — |
| Nov 22 | Tenofovir-diphosphate (TAF/TDF metabolite) docked into the real FIV RT crystal [5OVN](https://www.rcsb.org/structure/5OVN) vs HIV-1 RT 1T05; catalytic core conserved (47.9% overall identity). | [rt_taf/2026-11-22_taf_rt.md](rt_taf/2026-11-22_taf_rt.md) | [activesite](renders/fiv_rt_5OVN_TFVDP_activesite.png), [conservation](renders/fiv_rt_taf_docking_conservation.png) |
| Nov 23 | Integrase deep dive: dolutegravir redock into PFV intasome 3S3M = 1.33 Å (pass); bictegravir into 6PUW 3.09 Å (fail). Crude 19-residue threaded FIV pocket. *(Claim of "no experimental FIV integrase structure" later corrected — see Nov 30.)* | [integrase/RESULTS.txt](integrase/RESULTS.txt) | [docking+conservation](renders/20261123_FIV_integrase_INSTI_docking_and_conservation.png), [redock](renders/20261123_redock_validation_dolutegravir_PFV_intasome_3S3M.png) |
| Nov 24 | Real-sequence FIV integrase catalytic-core model built with OmegaFold (ESMFold API down, AlphaFold DB has no P16088). Fold validates vs 6PUW; no top INSTI pose chelates both Mg²⁺. | [integrase_model/RESULTS.txt](integrase_model/RESULTS.txt) | [pLDDT+docking](renders/20261124_FIV_IN_CCD_model_pLDDT_and_docking.png), [overview](renders/20261124_FIV_IN_CCD_omegafold_pLDDT_overview.png) |
| Nov 25 | Apo → holo refinement of the model: two-metal chelation restored, but by construction (restrained to 6PUW). | [integrase_model/RESULTS_20261125.txt](integrase_model/RESULTS_20261125.txt) | [holo vs apo](renders/20261125_FIV_IN_CCD_holo_vs_apo_triad.png), [DTG](renders/20261125_FIV_IN_CCD_holo_DTG_activesite.png) |
| Nov 25 (2nd) | Restraint-release test on the model: triad springs back open — but the real HIV-1 crystal control falls apart identically, so the test cannot grade FIV. | [integrase_model/RESULTS_20261125_release.txt](integrase_model/RESULTS_20261125_release.txt) | [triad drift](renders/20261125_FIV_IN_CCD_release_test_triad_drift.png), [apo/holo/released](renders/20261125_FIV_IN_CCD_apo_vs_holo_vs_released_triad.png) |
| Nov 26 | Release test with the viral DNA end (and bictegravir): the HIV-1 positive-control gate **fails** in all seeds; DNA end did not rescue the site. | [integrase_model/RESULTS_20261126_vdna.txt](integrase_model/RESULTS_20261126_vdna.txt) | [gate chart](renders/20261126_HIV1_vDNA_control_gate_chart.png), [triad opens](renders/20261126_HIV1_vDNA_control_triad_opens.png) |
| ~Nov 27 | HIV-1 control with explicit first-shell Mg²⁺ waters (20 ps, 3+3 seeds). Scripts and outputs only; no standalone write-up was saved. | scripts: [integrase_model/scripts](integrase_model/scripts) (`*_waters_1127.py`) | — |
| Nov 29 | Literature scan: Dave, Gautam & Munteanu 2026 (antiretroviral repurposing vs FIV) and Ghent's CD4-directed nanoblades. (The "indinavir convergence" framing was corrected on Nov 30.) | no write-up saved; chart script [scripts/20261129_chart.py](scripts/20261129_chart.py) | [chart](renders/20261129_indinavir_convergence.png) |
| Nov 30 | **Correction:** FIV integrase crystal [4PA1](https://www.rcsb.org/structure/4PA1) exists; OmegaFold model accurate (1.36 / 0.42 Å); INSTI ranking flipped → earlier ranking claim retracted. | [integrase_xtal/RESULTS_20261130.txt](integrase_xtal/RESULTS_20261130.txt) | [crystal vs model](renders/20261130_4PA1_crystal_vs_omegafold_model.png), [triad](renders/20261130_4PA1_triad_closeup.png) |
| Dec 1 | Holo refinement redone on the 4PA1 crystal backbone: two-metal geometry restored with physical Mg–O distances (≥2.05 Å); only bictegravir's top pose bridged both Mg²⁺. | [integrase_xtal/RESULTS_20261201.txt](integrase_xtal/RESULTS_20261201.txt) | [holo DTG 2Mg](renders/20261201_4PA1_holo_activesite_DTG_2Mg.png), [chart](renders/20261201_4PA1_holo_refinement_triad_Mg_and_docking.png) |
| Dec 3 | **Positive:** release test on the 4PA1 crystal — FIV's own residues sustain the two-metal site (6.7–7.0 Å), matching the HIV-1 control. | [integrase_xtal/RESULTS_20261203.txt](integrase_xtal/RESULTS_20261203.txt) | [release test](renders/20261203_4PA1_release_test_triad.png), [active site](renders/20261203_4PA1_release_activesite.png) |
| Dec 4 | Re-docked the four INSTIs into the released pocket: still dockable; two-metal bridging improved (all four in replica 2). Ranking still meaningless. | [integrase_xtal/RESULTS_20261204.txt](integrase_xtal/RESULTS_20261204.txt) | [docking](renders/20261204_4PA1_released_INSTI_docking.png), [BIC](renders/20261204_4PA1_released_BIC_activesite.png) |
| Dec 5–6 | Literature/news sweep (animal-free feline cell models; divergent FIV *env* strain; NanoClaws status). No write-up saved to disk. | — | — |
| Dec 7 | **Retraction:** 96-run consensus cross-dock — receptor conformation drives the ranking; no drug preference from docking. | [integrase_xtal/RESULTS_20261207.txt](integrase_xtal/RESULTS_20261207.txt) | [cross-dock](renders/20261207_FIV_IN_consensus_crossdock.png) |
| Dec 8 | Hypothetical, costed (~$48.6k) in-vitro INSTI dose-response in FIV-infected feline cells, sized for EveryCat's <$50k grant cap (study design only; no wet-lab work). | [proposal/RESULTS_20261208.txt](proposal/RESULTS_20261208.txt) | [proposal chart](renders/20261208_FIV_INSTI_invitro_proposal.png) |

---

## Repository layout

```
README.md                 this journal index
docs/TOOLKIT.md           original toolkit README (install/usage of PyMOL, Vina, Meeko, RDKit, ...)
VERSIONS.txt, env.sh      tool versions and activation helper for the micromamba env "mol" (not included)
data/                     downloaded FIV protease 1B11 (PDB/mmCIF)
docking/                  Nov 9 TL-3 redock sanity test
hivpi/                    Nov 11 HIV protease inhibitors vs FIV protease
mutant/                   Nov 20 HIV-like mutant FIV protease test
resmap/                   FIV protease resistance-position distance map
news/                     news/literature sweeps
rt_taf/                   Nov 22 tenofovir vs FIV RT
integrase/                Nov 23 integrase / dolutegravir deep dive (threaded pocket)
integrase_model/          Nov 24–27 OmegaFold FIV integrase model, holo, release, vDNA, waters
integrase_xtal/           Nov 30 – Dec 7 work on the real 4PA1 crystal
proposal/                 Dec 8 in-vitro INSTI experiment proposal
renders/                  ray-traced PyMOL renders and charts (the visual record)
scripts/                  top-level render/chart scripts
```

Within each step folder: `scripts/` holds the Python / PyMOL scripts, `data/` the prepared structures
and receptors, and `results/` the docking logs, pose files, MD snapshots (`min0`, `md_final`, `quench`),
and JSON/TSV metrics.

### What is not included

- The micromamba environment and pip venv (re-installable; see [docs/TOOLKIT.md](docs/TOOLKIT.md)).
- There were no MD trajectory dumps to exclude — the MD runs saved only snapshot PDBs, all kept.
- Everything else under `/workspace/molmodel` is included (89 MB; largest single file ~1.5 MB).
  Downloaded PDB structures (1B11, 5OVN, 3S3M, 6PUW, 4PA1) are kept for reproducibility and are
  re-downloadable from <https://www.rcsb.org>.

### Reproducing

Most scripts use absolute paths under `/workspace/molmodel`. To re-run them from a clone, either place
the clone at `/workspace/molmodel` or adjust the paths. Software: PyMOL 3.1, AutoDock Vina 1.2.7,
Open Babel 3.2.1, RDKit 2026.03.1, Meeko 0.8.0, Biopython 1.88, OmegaFold, OpenMM 8.6.1 + PDBFixer 1.12.

## Helping real cats

Support for feline health research: [EveryCat Health Foundation](https://everycat.org/).
Again: nothing here is veterinary advice, and no cat should receive a human antiretroviral except on a
veterinarian's call.
