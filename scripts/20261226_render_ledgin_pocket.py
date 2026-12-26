#!/usr/bin/env python3
"""
2026-12-26: Render 3D PyMOL close-up + quantitative pocket-clash & FIV-Fca conservation figure
for the FIV IN (4PA1) vs HIV-1 IN (4NYF / 3LPU / 2B4J) LEDGIN pocket audit.
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from PIL import Image
import pymol
from pymol import cmd

REPO = "/workspace/fiv-cure-research"
DATA = os.path.join(REPO, "data")
RENDERS = os.path.join(REPO, "renders")
os.makedirs(RENDERS, exist_ok=True)

def render_pymol_panel(out_png):
    pymol.finish_launching(["pymol", "-qc"])
    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_transparency", 0.35)
    cmd.set("stick_radius", 0.16)
    cmd.set("dash_gap", 0.25)
    cmd.set("dash_radius", 0.06)
    cmd.set("label_size", 15)
    cmd.set("label_font_id", 7)
    cmd.set("label_outline_color", "white")
    cmd.set("label_bg_color", "white")
    cmd.set("label_bg_transparency", 0.25)
    cmd.set("depth_cue", 0)

    cmd.load(os.path.join(DATA, "4NYF.pdb"), "hiv")
    cmd.load(os.path.join(DATA, "4PA1_dimer_on_4NYF.pdb"), "fiv")
    cmd.load(os.path.join(DATA, "2B4J_on_4NYF.pdb"), "ibd_full")

    cmd.hide("everything")
    cmd.remove("solvent or resn CD or resn GOL or resn PO4")

    # Show ribbons: HIV-1 dimer in light gray, FIV dimer A in teal, B in salmon/coral
    cmd.show("cartoon", "hiv and polymer")
    cmd.color("gray80", "hiv and polymer")
    cmd.set("cartoon_transparency", 0.65, "hiv and polymer")

    cmd.show("cartoon", "fiv and polymer")
    cmd.color("tv_blue", "fiv and chain A")
    cmd.color("salmon", "fiv and chain B")
    cmd.set("cartoon_transparency", 0.20, "fiv and polymer")

    # BI 224436 (4BI) in gold sticks + subtle mesh/dots
    cmd.select("bi", "hiv and resn 4BI")
    cmd.show("sticks", "bi")
    cmd.color("brightorange", "bi and elem C")
    cmd.color("red", "bi and elem O")
    cmd.color("blue", "bi and elem N")
    cmd.set("stick_radius", 0.22, "bi")

    # LEDGF/p75 IBD hotspot loop (chain C, 364-367) in purple thin sticks
    cmd.select("ledgf_tip", "ibd_full and chain C and resi 365+366")
    cmd.show("sticks", "ledgf_tip")
    cmd.color("violetpurple", "ledgf_tip and elem C")
    cmd.color("red", "ledgf_tip and elem O")
    cmd.color("blue", "ledgf_tip and elem N")
    cmd.set("stick_radius", 0.13, "ledgf_tip")

    # Key FIV pocket residues as sticks
    cmd.select("fiv_wall", "fiv and chain B and resi 100+127+130+131")
    cmd.select("fiv_loop", "fiv and chain A and resi 172+173+176")
    cmd.show("sticks", "fiv_wall or fiv_loop")
    cmd.color("firebrick", "fiv and chain B and resi 131 and elem C")
    cmd.color("deepolive", "fiv and chain B and resi 127 and elem C")
    cmd.color("salmon", "fiv and chain B and resi 100+130 and elem C")
    cmd.color("marine", "fiv_loop and elem C")
    cmd.color("red", "(fiv_wall or fiv_loop) and elem O")
    cmd.color("blue", "(fiv_wall or fiv_loop) and elem N")

    # Show HIV-1 A129 and T125 as thin gray lines for contrast
    cmd.select("hiv_ref", "hiv and chain B and resi 125+128+129")
    cmd.show("lines", "hiv_ref")
    cmd.color("gray40", "hiv_ref")

    # Dashed clash indicators (V131 -> 4BI, K127 -> 4BI, N176 -> 4BI)
    cmd.distance("clash_v131", "fiv and chain B and resi 131 and sidechain", "bi", cutoff=2.8, mode=0)
    cmd.distance("clash_k127", "fiv and chain B and resi 127 and sidechain", "bi", cutoff=2.8, mode=0)
    cmd.distance("clash_n176", "fiv and chain A and resi 176 and sidechain", "bi", cutoff=2.5, mode=0)
    objs = set(cmd.get_object_list())
    for cname in ("clash_v131", "clash_k127", "clash_n176"):
        if cname in objs:
            cmd.color("red", cname)
            cmd.hide("labels", cname)
    cmd.set("dash_color", "red")

    # Frame cleanly on BI 224436 pocket
    cmd.center("bi")
    cmd.orient("bi")
    cmd.turn("y", 28)
    cmd.turn("x", -18)
    cmd.turn("z", 10)
    cmd.zoom("bi or fiv_wall or fiv_loop", buffer=2.5)
    cmd.clip("slab", 24)

    # Minimal, well-separated residue labels (avoid central crowding)
    cmd.label("fiv and chain B and resi 127 and name NZ", "'B:K127 (T125) 2.5 A'")
    cmd.label("fiv and chain B and resi 131 and name CG1", "'B:V131 (L 90%) 2.3 A'")
    cmd.label("fiv and chain B and resi 130 and name CA", "'B:G130 (A128)'")
    cmd.label("fiv and chain A and resi 176 and name ND2", "'A:T172-N176 loop'")
    cmd.label("bi and name O2", "'BI 224436'")
    cmd.set("label_color", "black")
    cmd.set("label_position", [0.5, 0.5, 2.5])

    cmd.ray(1400, 1250)
    cmd.png(out_png, dpi=200)
    cmd.quit()

def build_composite(pymol_png, out_png):
    with open(os.path.join(DATA, "20261226_ledgin_pocket_audit.json")) as f:
        audit = json.load(f)

    # Select the 11 core LEDGIN-contacting residues (within 4.5 A of 4BI or 976 in HIV-1)
    rows = [r for r in audit["pocket_residues"] if min(r["d_hiv_4bi"], r["d_hiv_976"]) <= 4.5]
    # Order: Chain B rigid alpha1/alpha3 wall first, then Chain A flexible alpha4/alpha5 loop
    chain_b = [r for r in rows if r["chain"] == "B"]
    chain_a = [r for r in rows if r["chain"] == "A"]
    ordered = chain_b + chain_a

    fig = plt.figure(figsize=(16, 9.2), dpi=180, facecolor="white")
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.05, 1.05], height_ratios=[3.2, 1.15],
                           wspace=0.34, hspace=0.36, left=0.02, right=0.98, top=0.88, bottom=0.08)

    fig.suptitle(
        "FIV Integrase (PDB 4PA1) vs. HIV-1 LEDGIN Pocket Audit (4NYF / 3LPU / 2B4J)",
        fontsize=15.5, fontweight="bold", y=0.965, color="#111827"
    )
    fig.text(
        0.5, 0.922,
        "Structural superposition & steric-contact audit (prediction, not a binding assay or docking ranking): 18/19 pocket residues diverge; rigid wall V131/L131 & K127 clash with HIV-1 LEDGINs but spare LEDGF/p75",
        ha="center", fontsize=10.2, color="#4B5563"
    )

    # Left panel: PyMOL 3D render spanning both rows
    ax_3d = fig.add_subplot(gs[:, 0])
    img = Image.open(pymol_png)
    ax_3d.imshow(img)
    ax_3d.axis("off")
    ax_3d.set_title(
        "A. BI 224436 (orange) & LEDGF D366 (purple) in FIV 4PA1 dimer",
        fontsize=11.2, fontweight="bold", pad=8, color="#1F2937"
    )
    ax_3d.text(
        0.02, 0.02,
        "Teal: FIV Chain A (α4/α5 loop)  |  Coral: FIV Chain B (α1/α3 wall)  |  Gray: HIV-1 4NYF\n"
        "Red dashes: FIV–BI 224436 heavy-atom clashes (<3.0 Å)  |  Cα RMSD = 0.82–0.91 Å",
        transform=ax_3d.transAxes, fontsize=8.6, color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#D1D5DB", alpha=0.92)
    )

    # Top-right: Grouped horizontal bar chart of minimum heavy-atom distances in FIV 4PA1
    ax_bar = fig.add_subplot(gs[0, 1])
    y = np.arange(len(ordered))
    h = 0.26
    labels = [
        f"{r['hiv_label']} → {r['fiv_label'].split(':')[1]}" + (" (L 90%)" if r["fiv_resnum"] == 131 else "")
        for r in ordered
    ]
    d_4bi = [min(r["d_fiv_4bi"], 6.5) for r in ordered]
    d_976 = [min(r["d_fiv_976"], 6.5) for r in ordered]
    d_ibd = [min(r["d_fiv_ibd"], 6.5) for r in ordered]

    ax_bar.barh(y - h, d_4bi, height=h, color="#EA580C", label="FIV vs BI 224436 (4NYF)")
    ax_bar.barh(y,     d_976, height=h, color="#F59E0B", label="FIV vs LEDGIN-6 (3LPU)")
    ax_bar.barh(y + h, d_ibd, height=h, color="#7C3AED", alpha=0.85, label="FIV vs LEDGF/p75 IBD (2B4J)")

    ax_bar.axvline(2.5, color="#DC2626", linestyle="--", linewidth=1.3, label="Severe clash (<2.5 Å)")
    ax_bar.axvline(3.2, color="#6B7280", linestyle=":", linewidth=1.1, label="Tight contact (3.2 Å)")

    # Separator between Chain B rigid wall and Chain A flexible loop
    sep = len(chain_b) - 0.5
    ax_bar.axhline(sep, color="#374151", linestyle="-", linewidth=1.0, alpha=0.6)
    ax_bar.text(6.48, sep - 0.35, "Chain B: rigid α1/α3 wall", ha="right", va="bottom", fontsize=8.0, fontweight="bold", color="#9A3412",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#FDBA74", alpha=0.92))
    ax_bar.text(6.48, sep + 0.35, "Chain A: flexible α4/α5 loop*", ha="right", va="top", fontsize=8.0, fontweight="bold", color="#1D4ED8",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#93C5FD", alpha=0.92))

    ax_bar.set_yticks(y)
    ax_bar.set_yticklabels(labels, fontsize=8.8)
    ax_bar.invert_yaxis()
    ax_bar.set_xlim(0, 6.6)
    ax_bar.set_xlabel("Minimum heavy-atom distance in superposed FIV 4PA1 dimer (Å, capped at 6.5)", fontsize=9.2)
    ax_bar.set_title("B. Steric-clash audit: rigid wall clashes LEDGINs, spares LEDGF", fontsize=11.0, fontweight="bold", pad=8, color="#1F2937")
    ax_bar.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)
    ax_bar.grid(axis="x", alpha=0.25)
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)

    # Bottom-right: FIV-Fca field conservation bar (n=60 domestic cat Pol isolates)
    ax_cons = fig.add_subplot(gs[1, 1])
    key_pos = [
        ("A98→V100", 100), ("T125→K127", 127), ("A128→G130", 130),
        ("A129→L131*", 131), ("W132→Y134", 134),
        ("E170→T172", 172), ("H171→S173", 173), ("T174→N176", 176)
    ]
    by_fnum = {r["fiv_resnum"]: r for r in audit["pocket_residues"] if r["fiv_resnum"]}
    x = np.arange(len(key_pos))
    pcts = [by_fnum[num]["fiv_fca_pct"] for _, num in key_pos]
    cons_aa = [by_fnum[num]["fiv_fca_consensus"] for _, num in key_pos]
    colors = ["#DC2626" if num in (131, 127, 100) else ("#2563EB" if num >= 170 else "#0D9488") for _, num in key_pos]

    bars = ax_cons.bar(x, pcts, color=colors, width=0.62, alpha=0.9)
    for bar, pct, aa in zip(bars, pcts, cons_aa):
        ax_cons.text(bar.get_x() + bar.get_width()/2, pct + 1.8, f"{aa} {pct:.0f}%", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#111827")

    ax_cons.set_xticks(x)
    ax_cons.set_xticklabels([lbl for lbl, _ in key_pos], fontsize=8.2, rotation=18, ha="right")
    ax_cons.set_ylim(0, 118)
    ax_cons.set_ylabel("FIV-Fca\n(n=60, %)", fontsize=8.6)
    ax_cons.set_title("C. Divergence fixed in 60 FIV-Fca isolates (*4PA1=V131; 90% field=L131)", fontsize=9.2, fontweight="bold", pad=6, color="#1F2937")
    ax_cons.grid(axis="y", alpha=0.25)
    ax_cons.spines["top"].set_visible(False)
    ax_cons.spines["right"].set_visible(False)

    fig.text(
        0.03, 0.015,
        "*Note: Apo monomeric 4PA1 α4/α5 loop (P169–T172, B-factors 26.6–33.2 Å² vs 20.4 Å² median) sits 1.9–2.7 Å inward (clashing even with LEDGF D366), indicating induced-fit flexibility on binding. Rigid-wall clashes (V131/L131, K127, V100) persist independently.",
        fontsize=7.9, color="#4B5563"
    )

    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"Saved composite figure: {out_png}")

if __name__ == "__main__":
    tmp_3d = os.path.join(RENDERS, "_tmp_20261226_ledgin_3d.png")
    final_png = os.path.join(RENDERS, "20261226_ledgin_pocket_audit.png")
    render_pymol_panel(tmp_3d)
    build_composite(tmp_3d, final_png)
    os.remove(tmp_3d)
