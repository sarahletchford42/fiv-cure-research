"""
2026-12-22: 3D structural comparison of all three experimentally solved domestic cat
MHC-I (FLA-I) peptide-binding grooves:
  - PDB 5XMF (2.1 A):  FLA-E*01801 / FIV Gag40-48 (RMANVSTGR)  [PDB +1 offset]
  - PDB 7XQU (2.6 A):  FLA-E*00301 / FECV (FLEQIDAYK)
  - PDB 7XQS (2.69 A): FLA-K*00701 / SARS-CoV-2 (RSFIEDLLF)

Renders three identically oriented top-down groove views in headless PyMOL,
highlighting the A-pocket P1 gate (63/167) and F-pocket P9 bifurcation (77/116),
and composites them into renders/20261222_fla_three_allele_pockets.png.
"""
from pathlib import Path
import pymol
from pymol import cmd
from PIL import Image, ImageDraw, ImageFont

ROOT = Path("/workspace/fiv-cure-research")
DATA = ROOT / "data"
OUT = ROOT / "renders/20261222_fla_three_allele_pockets.png"
TMP = ROOT / "renders/_tmp_20261222"
TMP.mkdir(parents=True, exist_ok=True)

pymol.finish_launching(["pymol", "-cq"])
cmd.reinitialize()
cmd.set("ray_opaque_background", 1)
cmd.bg_color("white")
cmd.set("antialias", 2)
cmd.set("ray_trace_mode", 1)
cmd.set("ray_shadows", 0)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_smooth_loops", 1)
cmd.set("stick_radius", 0.22)
cmd.set("dash_gap", 0.25)
cmd.set("dash_radius", 0.11)
cmd.set("depth_cue", 0)
cmd.set("orthoscopic", 1)

# Load structures
cmd.load(str(DATA / "7XQS.pdb"), "k007")
cmd.load(str(DATA / "7XQU.pdb"), "e003")
cmd.load(str(DATA / "5XMF.pdb"), "e018")

# Keep only primary complex (Chain A heavy chain, Chain C peptide)
cmd.remove("k007 and not (chain A+C)")
cmd.remove("e003 and not (chain A+C)")
cmd.remove("e018 and not (chain A+C)")
cmd.remove("solvent or inorganic")

# Normalize 5XMF heavy-chain numbering (-1 offset) so all three use standard MHC-I 1..180
cmd.alter("e018 and chain A", "resv=resv-1")
cmd.sort()

# Align all alpha1-alpha2 domains (1..180) onto 5XMF (e018)
r1 = cmd.align("e003 and chain A and resi 1-180 and name CA", "e018 and chain A and resi 1-180 and name CA")
r2 = cmd.align("k007 and chain A and resi 1-180 and name CA", "e018 and chain A and resi 1-180 and name CA")
print(f"PyMOL CA alignment RMSD: e003->e018 = {r1[0]:.2f} A, k007->e018 = {r2[0]:.2f} A")

# Orient top-down looking into the alpha1-alpha2 groove (N-term peptide left, C-term peptide right)
cmd.orient("e018 and chain A and resi 1-180")
# Check peptide N->C direction and orient cleanly: align peptide P1..P9 horizontally
# Let's compute vectors from e018 coordinates so N-term (P1) is LEFT, C-term (P9) is RIGHT, groove faces camera
import numpy as np
p1 = np.array(cmd.get_atom_coords("e018 and chain C and resi 1 and name CA"))
p9 = np.array(cmd.get_atom_coords("e018 and chain C and resi 9 and name CA"))
# Floor beta-sheet centroid vs alpha-helix centroid to get groove normal pointing toward +Z (camera)
floor_pts = [cmd.get_atom_coords(f"e018 and chain A and resi {r} and name CA") for r in [5, 7, 9, 24, 95, 97, 99, 114, 116]]
helix_pts = [cmd.get_atom_coords(f"e018 and chain A and resi {r} and name CA") for r in [63, 66, 70, 77, 146, 152, 159, 167]]
c_floor = np.mean(floor_pts, axis=0)
c_helix = np.mean(helix_pts, axis=0)
x_axis = p9 - p1
x_axis /= np.linalg.norm(x_axis)
z_axis = c_helix - c_floor
z_axis = z_axis - np.dot(z_axis, x_axis) * x_axis
z_axis /= np.linalg.norm(z_axis)
y_axis = np.cross(z_axis, x_axis)
y_axis /= np.linalg.norm(y_axis)

# Build PyMOL view matrix (3x3 rotation, center, camera distance)
# PyMOL set_view expects R columns or rows: row-major 3x3 where row0=x, row1=y, row2=z maps world->cam
R = np.vstack([x_axis, y_axis, z_axis])  # world to camera
# PyMOL's 9-element matrix in set_view is transpose of world->cam (camera basis in columns)
Rt = R.T
center = 0.5 * (p1 + p9)
view = [
    Rt[0,0], Rt[0,1], Rt[0,2],
    Rt[1,0], Rt[1,1], Rt[1,2],
    Rt[2,0], Rt[2,1], Rt[2,2],
    0.0, 0.0, -76.0,
    center[0], center[1], center[2],
    45.0, 115.0, -20.0
]

panels = [
    ("e018", "0x0e7490", "0x22d3ee", "FLA-E*01801  (PDB 5XMF, 2.1 Å)", "FIV Gag40–48: RMANVSTGR",
     "A-pocket: E63/W167 gate (P1-Arg)  |  F-pocket: D77/D116 acidic (P9-Arg, 2.8 Å)",
     [("chain C and resi 9 and name NH1+NH2+NE", "chain A and resi 77+116 and name OD1+OD2")]),
    ("e003", "0xb45309", "0xf59e0b", "FLA-E*00301  (PDB 7XQU, 2.6 Å)", "FECV: FLEQIDAYK",
     "A-pocket: N63/S167 OPEN (P1-Phe)  |  F-pocket: D77/D116 acidic (P9-Lys, 2.6–2.8 Å)",
     [("chain C and resi 9 and name NZ", "chain A and resi 77+116 and name OD1+OD2")]),
    ("k007", "0x9d174d", "0xf472b6", "FLA-K*00701  (PDB 7XQS, 2.69 Å)", "SARS-CoV-2: RSFIEDLLF",
     "A-pocket: E63/W167 gate (P1-Arg)  |  F-pocket: N77/V116 hydrophobic (P9-Phe)",
     []),
]

panel_imgs = []
for obj, pep_col, acc_col, title, sub, footer, hbonds in panels:
    cmd.hide("everything")
    cmd.show("cartoon", f"{obj} and chain A and resi 1-180")
    cmd.color("0xdbe4ee", f"{obj} and chain A and resi 1-180")
    # Highlight alpha1/alpha2 helices slightly darker
    cmd.color("0xcbd5e1", f"{obj} and chain A and ss H")

    # Show peptide as bold sticks
    cmd.show("sticks", f"{obj} and chain C")
    cmd.color(pep_col, f"{obj} and chain C and elem C")
    cmd.color("0x2563eb", f"{obj} and chain C and elem N")
    cmd.color("0xdc2626", f"{obj} and chain C and elem O")
    cmd.color("0xd97706", f"{obj} and chain C and elem S")

    # Highlight A-pocket gate (63, 167) and F-pocket anchors (77, 116)
    a_sel = f"{obj} and chain A and resi 63+167 and not (name C+O+N)"
    f_sel = f"{obj} and chain A and resi 77+116 and not (name C+O+N)"
    cmd.show("sticks", a_sel)
    cmd.show("sticks", f_sel)
    cmd.color("0x7c3aed", f"{a_sel} and elem C")  # purple for A-pocket gate 63/167
    # F-pocket: crimson for acidic D77/D116, emerald for neutral hydrophobic N77/V116
    f_col = "0x15803d" if obj == "k007" else "0xdc2626"
    cmd.color(f_col, f"{f_sel} and elem C")
    cmd.color("0x2563eb", f"({a_sel} or {f_sel}) and elem N")
    cmd.color("0xdc2626", f"({a_sel} or {f_sel}) and elem O")

    # Salt bridge dashes
    cmd.delete("sb_*")
    for idx, (s1, s2) in enumerate(hbonds):
        cmd.distance(f"sb_{idx}", f"{obj} and {s1}", f"{obj} and {s2}", cutoff=3.2, mode=0)
        cmd.color("0xdc2626", f"sb_{idx}")
        cmd.hide("labels", f"sb_{idx}")

    cmd.set_view(view)
    png_path = TMP / f"{obj}.png"
    cmd.ray(900, 620)
    cmd.png(str(png_path), dpi=180)
    panel_imgs.append((png_path, title, sub, footer, obj))

# Composite 3 panels side-by-side with crisp typography
W, H = 900, 620
pad = 24
header_h = 115
panel_head_h = 68
panel_foot_h = 54
canvas_w = 3 * W + 4 * pad
canvas_h = header_h + panel_head_h + H + panel_foot_h + 2 * pad

canvas = Image.new("RGB", (canvas_w, canvas_h), "white")
draw = ImageDraw.Draw(canvas)

def get_font(size, bold=False):
    paths = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/dejavu/DejaVuSans.ttf",
    ]
    for p in paths:
        if Path(p).exists():
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()

f_title = get_font(34, bold=True)
f_sub = get_font(21, bold=False)
f_ptitle = get_font(24, bold=True)
f_psub = get_font(19, bold=False)
f_pfoot = get_font(17, bold=True)
f_badge = get_font(17, bold=True)

draw.text((pad, 18), "Domestic Cat MHC-I (FLA-I) Crystal Structures: Pocket Divergence Across Three Solved Alleles", fill="#0f172a", font=f_title)
draw.text((pad, 64), "Aligned α1–α2 grooves (0.60–0.71 Å Cα RMSD) | Purple sticks: A-pocket gate (63/167) | Red sticks: acidic F-pocket (D77/D116) | Green sticks: hydrophobic F-pocket (N77/V116)", fill="#475569", font=f_sub)

for i, (png_path, ptitle, psub, pfoot, obj) in enumerate(panel_imgs):
    x0 = pad + i * (W + pad)
    y0 = header_h
    # Panel border
    draw.rectangle([x0, y0, x0 + W, y0 + panel_head_h + H + panel_foot_h], outline="#cbd5e1", width=2)
    draw.rectangle([x0 + 2, y0 + 2, x0 + W - 2, y0 + panel_head_h], fill="#f8fafc")
    draw.text((x0 + 16, y0 + 10), ptitle, fill="#0f172a", font=f_ptitle)
    draw.text((x0 + 16, y0 + 40), psub, fill="#334155", font=f_psub)

    im = Image.open(png_path).convert("RGB")
    canvas.paste(im, (x0 + 2, y0 + panel_head_h))

    # Overlay N-term / C-term / Pocket badges inside image corners
    draw.rounded_rectangle([x0 + 14, y0 + panel_head_h + 10, x0 + 278, y0 + panel_head_h + 42], radius=6, fill="#f5f3ff", outline="#c4b5fd", width=1)
    draw.text((x0 + 22, y0 + panel_head_h + 16), "← P1 (A-pocket: 63, 167)", fill="#6d28d9", font=f_badge)
    f_col_hex = "#15803d" if obj == "k007" else "#b91c1c"
    f_bg = "#f0fdf4" if obj == "k007" else "#fef2f2"
    f_bd = "#86efac" if obj == "k007" else "#fca5a5"
    draw.rounded_rectangle([x0 + W - 270, y0 + panel_head_h + 10, x0 + W - 14, y0 + panel_head_h + 42], radius=6, fill=f_bg, outline=f_bd, width=1)
    draw.text((x0 + W - 260, y0 + panel_head_h + 16), "P9 (F-pocket: 77, 116) →", fill=f_col_hex, font=f_badge)

    # Footer bar
    fy = y0 + panel_head_h + H
    draw.rectangle([x0 + 2, fy, x0 + W - 2, fy + panel_foot_h - 2], fill="#f1f5f9")
    draw.text((x0 + 14, fy + 16), pfoot, fill="#1e293b", font=f_pfoot)

canvas.save(OUT)
print(f"Saved composite render: {OUT} ({canvas.size})")
