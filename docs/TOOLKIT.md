# Molecular 3D graphics + docking toolkit (FIV cure workbench)

Persistent headless toolkit on this box for daily FIV-cure modeling.

## Environment

Primary env is a **micromamba** conda-forge env named `mol` (Python 3.11).  
There is also a secondary pip venv at `/workspace/molmodel/venv` (Python 3.13) with many of the same libs but **without** PyMOL or a working AutoDock Vina build — prefer `mol`.

```bash
source /workspace/molmodel/env.sh
# or one-shot:
export MAMBA_ROOT_PREFIX=/home/box/micromamba-root
/home/box/micromamba/micromamba run -n mol <command>
```

Micromamba binary: `/home/box/micromamba/micromamba`  
Env root: `/home/box/micromamba-root/envs/mol`

See `VERSIONS.txt` for pinned versions recorded at install time.

## Installed tools (conda env `mol`)

| Tool | Version | Invoke |
|------|---------|--------|
| PyMOL open-source | 3.1.0 | `pymol` / `pymol -cq script.pml` |
| AutoDock Vina | 1.2.7 (`vina` CLI + Python) | `vina --help` |
| Open Babel | 3.2.1 | `obabel` |
| RDKit | 2026.03.1 | `python -c "import rdkit; print(rdkit.__version__)"` |
| Meeko | 0.8.0 | `mk_prepare_ligand.py`, `mk_prepare_receptor.py`, `mk_export.py` |
| Biopython | 1.88 | `python -c "import Bio"` |
| py3Dmol | 2.5.4 | `python -c "import py3Dmol"` |

## Common commands

### PyMOL headless ray-traced PNG

```bash
source /workspace/molmodel/env.sh
pymol -cq /workspace/molmodel/scripts/render_1B11.pml
# or interactive-less one-liner:
pymol -cq -d 'load /workspace/molmodel/data/1B11-assembly1.cif, fiv; png /tmp/out.png, width=800, height=600, ray=1; quit'
```

### Download a PDB / assembly

```bash
curl -fsSL -o /workspace/molmodel/data/1B11.pdb https://files.rcsb.org/download/1B11.pdb
curl -fsSL -o /workspace/molmodel/data/1B11-assembly1.cif https://files.rcsb.org/download/1B11-assembly1.cif
```

### Prepare ligand + receptor for Vina (Meeko)

```bash
source /workspace/molmodel/env.sh
cd /workspace/molmodel/docking
# ligand from SDF/PDB:
mk_prepare_ligand.py -i ligand_xtal.sdf -o ligand.pdbqt
# receptor from PDB (altlocs common in older entries):
mk_prepare_receptor.py --read_pdb receptor_AB.pdb -o fiv_rec -p \
  --box_enveloping ligand_xtal.pdb --padding 8 \
  --charge_model gasteiger --compute_charges --default_altloc A -v box.txt
```

### Run AutoDock Vina

```bash
source /workspace/molmodel/env.sh
cd /workspace/molmodel/docking
vina --receptor fiv_rec.pdbqt --ligand ligand.pdbqt --config box_vina.txt \
  --out ligand_redocked.pdbqt --exhaustiveness 8 --num_modes 9 --seed 42
```

### Open Babel convert

```bash
source /workspace/molmodel/env.sh
obabel ligand_xtal.pdb -O ligand_xtal.sdf -h
obabel pose.pdbqt -O pose.sdf
```

### RDKit / Biopython quick checks

```bash
source /workspace/molmodel/env.sh
python -c "from rdkit import Chem; print(Chem.MolToSmiles(Chem.MolFromSmiles('CCO')))"
python -c "from Bio.PDB import MMCIFParser; print('ok')"
```

## Layout

```
/workspace/molmodel/
  README.md          # this file
  VERSIONS.txt
  env.sh             # activate mol env
  data/              # PDB/mmCIF downloads
  renders/           # ray-traced PNGs
  scripts/           # PyMOL .pml scripts
  docking/           # PDBQT, Vina logs, RESULTS.txt
  venv/              # optional Python 3.13 pip fallback (no PyMOL/Vina)
```

## First test structure

- **PDB:** [1B11](https://www.rcsb.org/structure/1B11)
- **Title:** STRUCTURE OF FELINE IMMUNODEFICIENCY VIRUS PROTEASE COMPLEXED WITH TL-3-093
- **Ligand:** 3TL (TL-3 / TL-3-093)
- **Renders:** `renders/1B11_FIV_protease_TL3_overview.png`, `renders/1B11_FIV_protease_TL3_activesite.png`
- **Docking notes:** `docking/RESULTS.txt`

## Day 2026-11-23 — FIV integrase / dolutegravir deep dive

**Question:** is the integrase-inhibitor route a better bet for cats than the RT route? **Working answer: yes, tentatively.**

- There is **no experimental FIV integrase structure** (confirmed: Savarino 2007 says so explicitly; only a 1996 unsolved apo dataset exists). Surrogates used, all PDB IDs verified live against the RCSB API:
  - [3S3M](https://www.rcsb.org/structure/3S3M) PFV intasome + 2 Mg + **dolutegravir** (ligand DLU), 2.49 Å — docking template
  - [6PUW](https://www.rcsb.org/structure/6PUW) HIV-1 CSC intasome + 2 Mg + **bictegravir** (ligand KLQ), 2.9 Å — reference + threading template
- **Redock validation:** dolutegravir into 3S3M = **1.33 Å RMSD** to crystal (PASS). Bictegravir into 6PUW = **3.09 Å (FAIL)**, metal chelation lost. Vina has no metal-coordination term — INSTI scores are rank-order hints only.
- **Sequence:** FIV Petaluma IN (UniProt P16088, 844–1124) vs HIV-1 HXB2 IN (P04585, 1148–1435) = **38.5% identity**, 59.7% BLOSUM62-similar. **DDE triad 100% conserved** (D64/D116/E152 → FIV D66/D118/E154); 22/26 key INSTI positions identical. Only drug-contact difference: **Y143→Gly** — a raltegravir liability, not a dolutegravir one.
- **Docking (kcal/mol, top pose):** DTG −11.40 (PFV) / −10.93 (HIV-1) / −10.83 (FIV model); BIC −11.41 / −10.37 / −10.62; CAB −10.73 / −9.78 / −10.68; RAL −10.55 / −10.35 / −10.11. DTG is the only one chelating both Mg²⁺ in all three.

Files: `integrase/RESULTS.txt` (full writeup + every citation), `integrase/scripts/`, `integrase/results/`, `integrase/data/`.
Renders: `renders/20261123_FIV_integrase_INSTI_docking_and_conservation.png`,
`renders/20261123_redock_validation_dolutegravir_PFV_intasome_3S3M.png`,
`renders/20261123_dolutegravir_best_pose_FIV_integrase_model_activesite.png`.

> The FIV integrase "model" is a **crude 19-residue pocket threading** onto 6PUW, no backbone change, no minimisation. It is not a structure. All docking is rough prediction, not proof. Never give a cat a human antiretroviral without a veterinarian.

## Day 2026-11-24 — real-sequence FIV integrase CCD model + INSTI re-dock

Replaced the Nov-23 19-residue pocket swap with a model built from the REAL FIV
sequence. Full writeup: `integrase_model/RESULTS.txt`.

- **AlphaFold DB has no P16088 entry** (re-verified: `https://alphafold.ebi.ac.uk/api/prediction/P16088` → HTTP 404, `{}`).
- **Boundaries taken from the UniProt annotation itself** ([P16088](https://rest.uniprot.org/uniprotkb/P16088.json)): Chain 844–1124 = Integrase; Domain 899–1049 = Integrase catalytic (CCD). IN-local = pol − 843 ⇒ triad **D66/D118/E154** = pol D909/D961/E997.
- **ESMFold public API is DOWN** — `api.esmatlas.com/foldSequence/v1/pdb/` returns HTTP 504 for every *uncached* sequence (even 22–60 aa); cached demo sequences return in 0.1 s. Fell back to **OmegaFold v1 run locally on CPU** (`/workspace/OmegaFold`, weights `https://helixon.s3.amazonaws.com/release1.pt`), also a single-sequence predictor with pLDDT-style B-factors.
- **Model quality:** CCD mean pLDDT **92.68** (median 96.0, 82.8% > 90); full 281-aa IN mean 81.9 (NTD 74.6 / CCD 87.3 / CTD 76.3). Worst region = the 140s loop (~59–65).
- **Fold validates:** CCD vs HIV-1 6PUW CCD `super` **0.97 Å / 799 atoms**, `cealign` 1.54 Å / 144 res; vs PFV 3S3M CCD 1.23 Å / 2.45 Å. The independently folded full-IN model's CCD reproduces it to **0.13 Å**.
- **Triad backbone perfect, rotamers apo:** CA offsets to the HIV-1 equivalents 0.2–0.8 Å, but D118–E154 carboxylates are 6.63 Å apart vs 4.36 Å (6PUW) / 4.40 Å (3S3M).
- **Docking (Vina 1.2.7, seed 42, e32 and e16, triad-centred 24 Å box), FIV CCD substituted into the 6PUW intasome context:** BIC −10.13, DTG −9.74, CAB −9.74, RAL −8.89 (yesterday's crude swap: −10.62 / −10.83 / −10.68 / −10.11). Isolated CCD without DNA/metals flattens to ≈ −7.3 for everything.
- **Honest negative:** no top pose chelates both Mg²⁺ in the new model (4–6 Å). The fold and the pocket location are validated; the metal geometry is not. Scores are rank hints only.

Renders: `renders/20261124_FIV_IN_CCD_model_pLDDT_and_docking.png`,
`renders/20261124_FIV_IN_CCD_omegafold_pLDDT_overview.png`,
`renders/20261124_FIV_IN_CCD_omegafold_DTG_activesite.png`.

> Still a prediction, not a structure and not proof. Never give a cat a human antiretroviral without a veterinarian.
