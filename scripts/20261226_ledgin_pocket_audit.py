#!/usr/bin/env python3
"""
2026-12-26: Structure-guided LEDGIN / LEDGF/p75 dimer-interface pocket audit
for FIV integrase catalytic core domain (PDB 4PA1) vs HIV-1 IN CCD co-crystals:
  - 4NYF: HIV-1 IN CCD dimer + BI 224436 (4BI) [Fader et al. 2014, PMID 24900852]
  - 3LPU: HIV-1 IN CCD dimer + LEDGIN-6 / CX04328 (976) [Christ et al. 2010, PMID 20473303]
  - 2B4J: HIV-1 IN CCD dimer + LEDGF/p75 IBD [Cherepanov et al. 2005, PMID 16260736]

Strictly structural residue, backbone H-bond, steric-clash, and sequence-conservation
audit. No docking-score drug-preference ranking (respecting the Dec 7 retraction).
"""

import json
import os
import math
from collections import Counter
import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser, PDBIO, Structure, Model, Chain
from Bio.Data.PDBData import protein_letters_3to1
import pymol
from pymol import cmd

REPO = "/workspace/fiv-cure-research"
DATA = os.path.join(REPO, "data")

def aa3to1(resname):
    return protein_letters_3to1.get(resname.strip().upper(), "X")

def heavy_atoms(residue):
    return [a for a in residue.get_atoms() if a.element != "H" and not a.get_name().startswith("H")]

def min_heavy_dist(res1_atoms, res2_atoms):
    dmin = 999.0
    pair = (None, None)
    for a1 in res1_atoms:
        c1 = a1.get_coord()
        for a2 in res2_atoms:
            d = float(np.linalg.norm(c1 - a2.get_coord()))
            if d < dmin:
                dmin = d
                pair = (a1.get_name(), a2.get_name())
    return dmin, pair

def main():
    pymol.finish_launching(["pymol", "-qc"])
    cmd.reinitialize()

    # Load reference HIV-1 dimer + BI 224436 (4NYF)
    cmd.load(os.path.join(DATA, "4NYF.pdb"), "hiv_4nyf")
    # Load 2B4J (HIV-1 dimer + LEDGF IBD)
    cmd.load(os.path.join(DATA, "2B4J.pdb"), "hiv_2b4j")
    # Load 3LPU biological dimer (2 models -> split into chains A and B)
    cmd.load(os.path.join(DATA, "3LPU_bio1.pdb"), "hiv_3lpu_raw")
    cmd.split_states("hiv_3lpu_raw", prefix="lpu_st")
    cmd.alter("lpu_st0002", "chain='B'")
    cmd.create("hiv_3lpu", "lpu_st0001 or lpu_st0002")
    cmd.delete("hiv_3lpu_raw lpu_st0001 lpu_st0002")

    # Load two copies of FIV 4PA1 (monomeric crystal) to reconstruct canonical CCD dimer
    cmd.load(os.path.join(REPO, "integrase_xtal/data/4PA1.pdb"), "fiv_A")
    cmd.load(os.path.join(REPO, "integrase_xtal/data/4PA1.pdb"), "fiv_B")
    cmd.alter("fiv_B", "chain='B'")

    # Align everything onto 4NYF dimer frame
    aln_fiv_A = cmd.super("fiv_A and name CA", "hiv_4nyf and chain A and name CA")
    aln_fiv_B = cmd.super("fiv_B and name CA", "hiv_4nyf and chain B and name CA")
    aln_2b4j = cmd.super("hiv_2b4j and (chain A or chain B) and name CA", "hiv_4nyf and (chain A or chain B) and name CA")
    aln_3lpu = cmd.super("hiv_3lpu and (chain A or chain B) and name CA", "hiv_4nyf and (chain A or chain B) and name CA")

    # Also check if 3LPU chain A/B matches 4NYF A/B or swapped (check distance from 976 to 4BI)
    d_direct = cmd.distance("_d1", "hiv_3lpu and chain A and resn 976", "hiv_4nyf and resn 4BI", mode=0)
    cmd.delete("_d1")

    cmd.create("fiv_dimer", "fiv_A or fiv_B")

    # Save aligned structures in common 4NYF coordinate frame
    fiv_dimer_path = os.path.join(DATA, "4PA1_dimer_on_4NYF.pdb")
    s_2b4j_path = os.path.join(DATA, "2B4J_on_4NYF.pdb")
    s_3lpu_path = os.path.join(DATA, "3LPU_on_4NYF.pdb")
    cmd.save(fiv_dimer_path, "fiv_dimer")
    cmd.save(s_2b4j_path, "hiv_2b4j")
    cmd.save(s_3lpu_path, "hiv_3lpu")

    print(f"Superposition RMSD (CA):")
    print(f"  4PA1 chain A -> 4NYF chain A: {aln_fiv_A[0]:.3f} A over {aln_fiv_A[1]} atoms")
    print(f"  4PA1 chain B -> 4NYF chain B: {aln_fiv_B[0]:.3f} A over {aln_fiv_B[1]} atoms")
    print(f"  2B4J dimer   -> 4NYF dimer:   {aln_2b4j[0]:.3f} A over {aln_2b4j[1]} atoms")
    print(f"  3LPU dimer   -> 4NYF dimer:   {aln_3lpu[0]:.3f} A over {aln_3lpu[1]} atoms")

    # Parse aligned structures in Biopython
    parser = PDBParser(QUIET=True, PERMISSIVE=True)
    st_4nyf = parser.get_structure("4NYF", os.path.join(DATA, "4NYF.pdb"))[0]
    st_fiv = parser.get_structure("FIV", fiv_dimer_path)[0]
    st_2b4j = parser.get_structure("2B4J", s_2b4j_path)[0]
    st_3lpu = parser.get_structure("3LPU", s_3lpu_path)[0]

    # Locate ligands
    lig_4bi = [r for r in st_4nyf["A"].get_residues() if r.get_resname() == "4BI"][0]
    lig_4bi_atoms = heavy_atoms(lig_4bi)

    # Pick whichever 976 copy in 3LPU is closest to 4BI
    cands_976 = []
    for ch_id in ["A", "B"]:
        for r in st_3lpu[ch_id].get_residues():
            if r.get_resname() == "976":
                d, _ = min_heavy_dist(heavy_atoms(r), lig_4bi_atoms)
                cands_976.append((d, ch_id, r))
    cands_976.sort(key=lambda x: x[0])
    lig_976_dist, lig_976_ch, lig_976 = cands_976[0]
    lig_976_atoms = heavy_atoms(lig_976)
    print(f"  Selected 3LPU ligand 976 (chain {lig_976_ch}), min dist to 4BI = {lig_976_dist:.2f} A")

    # Pick whichever LEDGF IBD chain (C or D) in 2B4J is closest to 4BI
    ibd_cands = []
    for ch_id in ["C", "D"]:
        atoms = [a for r in st_2b4j[ch_id].get_residues() if r.id[0] == " " for a in heavy_atoms(r)]
        d, _ = min_heavy_dist(atoms, lig_4bi_atoms)
        ibd_cands.append((d, ch_id, atoms))
    ibd_cands.sort(key=lambda x: x[0])
    ibd_dist, ibd_ch, ibd_atoms = ibd_cands[0]
    # Specifically extract LEDGF hotspot loop (362-370, 404-410)
    ibd_loop_atoms = [
        a for r in st_2b4j[ibd_ch].get_residues()
        if r.id[0] == " " and ((362 <= r.id[1] <= 370) or (404 <= r.id[1] <= 410))
        for a in heavy_atoms(r)
    ]
    print(f"  Selected 2B4J LEDGF/p75 IBD (chain {ibd_ch}), min dist to 4BI = {ibd_dist:.2f} A")

    # Check FIV dimer inter-chain clashes at the reconstructed interface (especially around F187K)
    fiv_A_res = [r for r in st_fiv["A"].get_residues() if r.id[0] == " "]
    fiv_B_res = [r for r in st_fiv["B"].get_residues() if r.id[0] == " "]

    # Build 3D CA-based residue mapping from HIV-1 4NYF (chains A, B) to FIV 4PA1 (chains A, B)
    def map_hiv_to_fiv(ch_id, hiv_res):
        if "CA" not in hiv_res:
            return None, 999.0
        ca = hiv_res["CA"].get_coord()
        best = (999.0, None)
        for fr in st_fiv[ch_id].get_residues():
            if fr.id[0] == " " and "CA" in fr:
                d = float(np.linalg.norm(ca - fr["CA"].get_coord()))
                if d < best[0]:
                    best = (d, fr)
        return best[1], best[0]

    # Collect all HIV-1 4NYF pocket residues within 5.0 A of 4BI, 976, or LEDGF hotspot loop
    pocket_rows = []
    for ch_id in ["A", "B"]:
        for hr in st_4nyf[ch_id].get_residues():
            if hr.id[0] != " ":
                continue
            hatoms = heavy_atoms(hr)
            d_hiv_4bi, _ = min_heavy_dist(hatoms, lig_4bi_atoms)
            d_hiv_976, _ = min_heavy_dist(hatoms, lig_976_atoms)
            d_hiv_ibd, _ = min_heavy_dist(hatoms, ibd_loop_atoms)
            if min(d_hiv_4bi, d_hiv_976, d_hiv_ibd) <= 5.0:
                fr, ca_dist = map_hiv_to_fiv(ch_id, hr)
                fatoms = heavy_atoms(fr) if fr else []
                d_fiv_4bi, p_4bi = min_heavy_dist(fatoms, lig_4bi_atoms) if fr else (999.0, (None, None))
                d_fiv_976, p_976 = min_heavy_dist(fatoms, lig_976_atoms) if fr else (999.0, (None, None))
                d_fiv_ibd, p_ibd = min_heavy_dist(fatoms, ibd_loop_atoms) if fr else (999.0, (None, None))
                pocket_rows.append({
                    "chain": ch_id,
                    "hiv_resnum": hr.id[1],
                    "hiv_aa": aa3to1(hr.get_resname()),
                    "hiv_label": f"{ch_id}:{aa3to1(hr.get_resname())}{hr.id[1]}",
                    "fiv_resnum": fr.id[1] if fr else None,
                    "fiv_aa": aa3to1(fr.get_resname()) if fr else None,
                    "fiv_label": f"{ch_id}:{aa3to1(fr.get_resname())}{fr.id[1]}" if fr else "—",
                    "ca_dist_A": round(ca_dist, 2),
                    "conserved_hiv_vs_fiv": (aa3to1(hr.get_resname()) == aa3to1(fr.get_resname())) if fr else False,
                    "d_hiv_4bi": round(d_hiv_4bi, 2),
                    "d_fiv_4bi": round(d_fiv_4bi, 2),
                    "fiv_4bi_pair": p_4bi,
                    "d_hiv_976": round(d_hiv_976, 2),
                    "d_fiv_976": round(d_fiv_976, 2),
                    "fiv_976_pair": p_976,
                    "d_hiv_ibd": round(d_hiv_ibd, 2),
                    "d_fiv_ibd": round(d_fiv_ibd, 2),
                })

    # Check canonical carboxylate H-bond anchor (HIV E170 / H171 backbone N -> ligand carboxylate O)
    # Find which chain has E170/H171 closest to 4BI
    anchor_info = {}
    for ch_id in ["A", "B"]:
        for rnum in [170, 171]:
            if rnum in st_4nyf[ch_id]:
                hr = st_4nyf[ch_id][rnum]
                fr, _ = map_hiv_to_fiv(ch_id, hr)
                if "N" in hr and fr and "N" in fr:
                    # Carboxylate oxygens in 4BI and 976
                    o_4bi = [a for a in lig_4bi_atoms if a.element == "O"]
                    o_976 = [a for a in lig_976_atoms if a.element == "O"]
                    d_h_4bi, p_h4 = min_heavy_dist([hr["N"]], o_4bi)
                    d_f_4bi, p_f4 = min_heavy_dist([fr["N"]], o_4bi)
                    d_h_976, p_h9 = min_heavy_dist([hr["N"]], o_976)
                    d_f_976, p_f9 = min_heavy_dist([fr["N"]], o_976)
                    # Also distance to LEDGF D366 OD1/OD2
                    d366 = st_2b4j[ibd_ch][366]
                    o_d366 = [a for a in heavy_atoms(d366) if a.get_name() in ("OD1", "OD2")]
                    d_h_ibd, _ = min_heavy_dist([hr["N"]], o_d366)
                    d_f_ibd, _ = min_heavy_dist([fr["N"]], o_d366)
                    if min(d_h_4bi, d_h_976, d_h_ibd) < 5.0:
                        anchor_info[f"{ch_id}:{aa3to1(hr.get_resname())}{rnum}->{aa3to1(fr.get_resname())}{fr.id[1]}"] = {
                            "hiv_N_to_4BI_O": round(d_h_4bi, 2),
                            "fiv_N_to_4BI_O": round(d_f_4bi, 2),
                            "hiv_N_to_976_O": round(d_h_976, 2),
                            "fiv_N_to_976_O": round(d_f_976, 2),
                            "hiv_N_to_D366_O": round(d_h_ibd, 2),
                            "fiv_N_to_D366_O": round(d_f_ibd, 2),
                        }

    # Audit FIV-Fca subtype conservation across 60 Pol sequences in data/fiv_fca_pol_60.fasta
    # Extract 4PA1 sequence (residues 59-209) and compare with P16088 (Petaluma WT) + 60 FIV-Fca Pol isolates
    seq_4pa1_list = [(r.id[1], aa3to1(r.get_resname())) for r in fiv_A_res]
    seq_4pa1 = "".join(aa for _, aa in seq_4pa1_list)
    pos_4pa1 = [num for num, _ in seq_4pa1_list]

    # Load WT Petaluma P16088 IN CCD
    wt_recs = list(SeqIO.parse(os.path.join(REPO, "integrase_model/data/FIV_IN_CCD_899_1049.fasta"), "fasta"))
    wt_seq = str(wt_recs[0].seq) if wt_recs else ""

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -1

    # Check engineered mutations in 4PA1 vs WT Petaluma
    wt_diffs = []
    if wt_seq:
        aln = aligner.align(seq_4pa1, wt_seq)[0]
        # Map aligned indices
        for (s1, e1), (s2, e2) in zip(aln.aligned[0], aln.aligned[1]):
            for i in range(e1 - s1):
                a1 = seq_4pa1[s1 + i]
                a2 = wt_seq[s2 + i]
                if a1 != a2:
                    wt_diffs.append({"fiv_resnum": pos_4pa1[s1 + i], "wt_petaluma": a2, "pdb_4pa1": a1})

    # Conservation across 60 FIV-Fca Pol sequences
    pol_recs = list(SeqIO.parse(os.path.join(DATA, "fiv_fca_pol_60.fasta"), "fasta"))
    col_counts = {num: Counter() for num in pos_4pa1}
    n_aligned_pol = 0
    for rec in pol_recs:
        s = str(rec.seq)
        alns = aligner.align(seq_4pa1, s)
        if not alns:
            continue
        best = alns[0]
        if best.score < 150:
            continue
        n_aligned_pol += 1
        for (s1, e1), (s2, e2) in zip(best.aligned[0], best.aligned[1]):
            for i in range(e1 - s1):
                col_counts[pos_4pa1[s1 + i]][s[s2 + i]] += 1

    # Attach FIV-Fca conservation to each pocket row
    for row in pocket_rows:
        fnum = row["fiv_resnum"]
        if fnum and fnum in col_counts and sum(col_counts[fnum].values()) > 0:
            c = col_counts[fnum]
            tot = sum(c.values())
            top_aa, top_n = c.most_common(1)[0]
            row["fiv_fca_consensus"] = top_aa
            row["fiv_fca_pct"] = round(100.0 * top_n / tot, 1)
            row["fiv_fca_dist"] = dict(c.most_common())
        else:
            row["fiv_fca_consensus"] = None
            row["fiv_fca_pct"] = None
            row["fiv_fca_dist"] = {}

    # Print summary tables
    print("\n=== 4PA1 ENGINEERED MUTATIONS VS WT FIV PETALUMA (P16088) ===")
    print(wt_diffs)

    print(f"\n=== POCKET RESIDUE AUDIT (aligned {n_aligned_pol}/{len(pol_recs)} FIV-Fca Pol isolates) ===")
    hdr = f"{'HIV-1':<8} {'FIV 4PA1':<9} {'CA_d':>5} {'Cons':>4} {'H_4BI':>6} {'F_4BI':>6} {'H_976':>6} {'F_976':>6} {'H_IBD':>6} {'F_IBD':>6} {'FIV-Fca (n=60)'}"
    print(hdr)
    print("-" * len(hdr))
    for r in pocket_rows:
        flag = "!!" if (r["d_fiv_4bi"] < 2.5 or r["d_fiv_976"] < 2.5) else ("*" if (r["d_fiv_4bi"] < 3.2 or r["d_fiv_976"] < 3.2) else " ")
        dist_str = "/".join(f"{k}{v}" for k, v in r["fiv_fca_dist"].items())
        print(f"{r['hiv_label']:<8} {r['fiv_label']:<9} {r['ca_dist_A']:>5.2f} {('Y' if r['conserved_hiv_vs_fiv'] else 'N'):>4} "
              f"{r['d_hiv_4bi']:>6.2f} {r['d_fiv_4bi']:>6.2f} {r['d_hiv_976']:>6.2f} {r['d_fiv_976']:>6.2f} "
              f"{r['d_hiv_ibd']:>6.2f} {r['d_fiv_ibd']:>6.2f} {r['fiv_fca_consensus']}({r['fiv_fca_pct']}%) [{dist_str}] {flag}")

    print("\n=== CANONICAL CARBOXYLATE BACKBONE-NH ANCHOR ===")
    for k, v in anchor_info.items():
        print(f"  {k}: {v}")

    # Save JSON
    out = {
        "date": "2026-12-26",
        "structures": {
            "fiv": {"pdb": "4PA1", "res_A": 1.84, "pmid": 25199694, "note": "Monomeric FIV IN CCD crystal (engineered F187K); canonical dimer reconstructed by superposing 2 copies onto 4NYF chains A & B"},
            "hiv_bi224436": {"pdb": "4NYF", "res_A": 1.90, "pmid": 24900852, "ligand": "4BI (BI 224436)"},
            "hiv_ledgin6": {"pdb": "3LPU", "res_A": 1.95, "pmid": 20473303, "ligand": "976 (LEDGIN-6 / CX04328)"},
            "hiv_ledgf": {"pdb": "2B4J", "res_A": 2.02, "pmid": 16260736, "partner": "LEDGF/p75 IBD"},
        },
        "superposition_ca_rmsd_A": {
            "4PA1_A_to_4NYF_A": {"rmsd": round(aln_fiv_A[0], 3), "n_atoms": aln_fiv_A[1]},
            "4PA1_B_to_4NYF_B": {"rmsd": round(aln_fiv_B[0], 3), "n_atoms": aln_fiv_B[1]},
            "2B4J_to_4NYF": {"rmsd": round(aln_2b4j[0], 3), "n_atoms": aln_2b4j[1]},
            "3LPU_to_4NYF": {"rmsd": round(aln_3lpu[0], 3), "n_atoms": aln_3lpu[1]},
        },
        "pdb_4pa1_vs_wt_petaluma_diffs": wt_diffs,
        "n_fiv_fca_pol_aligned": n_aligned_pol,
        "pocket_residues": pocket_rows,
        "backbone_nh_anchor": anchor_info,
    }
    out_path = os.path.join(DATA, "20261226_ledgin_pocket_audit.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")

if __name__ == "__main__":
    main()
