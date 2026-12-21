"""
Render PDB 5XMF: domestic cat MHC-I FLA-E*01801 (Chain A) + FIV Gag40-48 peptide RMANVSTGR (Chain C).
Top-down TCR-facing view into the alpha1/alpha2 peptide-binding groove.
"""
from pymol import cmd
from PIL import Image, ImageDraw, ImageFont

PDB_PATH = "/workspace/fiv-cure-research/data/5XMF.pdb"
RAW_PNG = "/tmp/5xmf_raw.png"
OUT_PNG = "/workspace/fiv-cure-research/renders/20261221_5XMF_FLAE01801_RMA9_groove.png"

cmd.reinitialize()
cmd.load(PDB_PATH, "flae")
cmd.remove("solvent or inorganic")

cmd.select("groove", "chain A and resi 2-182")
cmd.select("pep", "chain C")
cmd.select("gate_A", "chain A and resi 64+168")
cmd.select("pocket_F", "chain A and resi 78+117")
cmd.select("pep_anchors", "chain C and resi 2+9")
cmd.select("pep_p6", "chain C and resi 6")

cmd.bg_color("white")
cmd.set("ray_opaque_background", 1)
cmd.set("antialias", 2)
cmd.set("ray_shadows", 0)
cmd.set("depth_cue", 0)
cmd.set("specular", 0.2)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_smooth_loops", 1)
cmd.set("stick_radius", 0.22)
cmd.set("float_labels", 1)

cmd.hide("everything")
cmd.show("cartoon", "groove")
cmd.color("lightblue", "groove")

cmd.create("groove_surf", "groove")
cmd.hide("everything", "groove_surf")
cmd.show("surface", "groove_surf")
cmd.color("gray90", "groove_surf")
cmd.set("transparency", 0.86, "groove_surf")

# Peptide sticks
cmd.show("sticks", "pep")
cmd.color("orange", "pep and elem C")
cmd.color("blue", "pep and elem N")
cmd.color("red", "pep and elem O")
cmd.color("yellow", "pep and elem S")
cmd.color("forest", "pep_anchors and elem C")
cmd.color("magenta", "pep_p6 and elem C")

# Key MHC pocket residues
cmd.show("sticks", "gate_A or pocket_F")
cmd.color("firebrick", "gate_A and elem C")
cmd.color("marine", "pocket_F and elem C")
cmd.color("blue", "(gate_A or pocket_F) and elem N")
cmd.color("red", "(gate_A or pocket_F) and elem O")

# Polar contacts
cmd.distance("salt_F", "chain C and resi 9 and elem N", "pocket_F and elem O", 3.6)
cmd.distance("hb_A", "chain C and resi 1 and elem N", "chain A and resi 64 and elem O", 3.6)
cmd.set("dash_color", "gray25")
cmd.set("dash_width", 2.8)
cmd.hide("labels", "salt_F")
cmd.hide("labels", "hb_A")

# View from TCR perspective straight down into the open groove (beta-sheet behind, helices framing top & bottom)
cmd.orient("groove")
cmd.turn("x", -10)
cmd.turn("z", 180)
cmd.zoom("pep or gate_A or pocket_F", buffer=10.0)

# Compact, crisp floating labels
cmd.set("label_font_id", 7)
cmd.set("label_size", 15)
cmd.set("label_color", "black")
cmd.set("label_outline_color", "white")
cmd.set("label_connector", 1)
cmd.set("label_connector_color", "gray45")
cmd.set("label_connector_width", 1.5)

labels = [
    ("chain A and resi 168 and name CZ2", "Trp167 (A wall)", (-5.0, 4.5, 4.0)),
    ("chain A and resi 64 and name CD", "Glu63 (P1D gate, 2.72 Å)", (-4.5, -5.0, 4.0)),
    ("chain C and resi 1 and name CA", "P1 Arg", (-1.5, 4.0, 4.0)),
    ("chain C and resi 2 and name SD", "P2 Met (B)", (0.5, -5.5, 4.0)),
    ("chain C and resi 6 and name OG", "P6 Ser (80.5% Thr)", (0.5, 5.0, 4.0)),
    ("chain A and resi 78 and name CG", "Asp77 (F, 2.79 Å)", (4.5, 4.5, 4.0)),
    ("chain A and resi 117 and name CG", "Asp116 (F, 2.81 Å)", (2.5, -5.8, 4.0)),
    ("chain C and resi 9 and name CZ", "P9 Arg (F anchor)", (5.5, -0.5, 4.0)),
]
# Keep 3D groove completely unobstructed; place clean callouts in the margins with PIL

cmd.ray(1800, 1100)
cmd.png(RAW_PNG, dpi=300)

im = Image.open(RAW_PNG).convert("RGB")
W, H = im.size
top_pad, bot_pad = 92, 82
canvas = Image.new("RGB", (W, H + top_pad + bot_pad), "white")
canvas.paste(im, (0, top_pad))
draw = ImageDraw.Draw(canvas)

try:
    font_title = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 32)
    font_sub = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 21)
    font_leg = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 18)
except Exception:
    font_title = font_sub = font_leg = ImageFont.load_default()

draw.text((36, 16), "Domestic Cat MHC-I FLA-E*01801 Binding FIV Gag40–48 (RMANVSTGR) — PDB 5XMF (2.1 Å)", fill="#111111", font=font_title)
draw.text((36, 56), "Experimental crystal structure (Liang et al., J Virol 2018): motif P1 ≠ D (Glu63/Trp167 gate), P2 ∈ {M,T,A,V,I,L,S}, P9 ∈ {R,K} (Asp77/Asp116 F pocket)", fill="#444444", font=font_sub)

legend_items = [
    ("#228B22", "P2 Met & P9 Arg (MHC anchors)"),
    ("#FF00FF", "P6 Ser (80.5% S→T in FIV-Fca)"),
    ("#FF8C00", "Other RMA9 residues"),
    ("#B22222", "A-pocket gate (Glu63, Trp167)"),
    ("#000080", "F-pocket floor (Asp77, Asp116)"),
]
x = 36
y = H + top_pad + 26
for col, text in legend_items:
    draw.rectangle([x, y + 3, x + 18, y + 20], fill=col)
    draw.text((x + 25, y), text, fill="#222222", font=font_leg)
    x += 25 + int(draw.textlength(text, font=font_leg)) + 28

# Clean margin callouts matching exact left=F-pocket, center=P6, right=A-pocket orientation
try:
    font_box_b = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 21)
    font_box = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 19)
except Exception:
    font_box_b = font_box = ImageFont.load_default()

def draw_callout(x0, y0, title, lines, accent):
    w, h = 345, 28 + 26 * len(lines) + 14
    draw.rounded_rectangle([x0, y0, x0 + w, y0 + h], radius=10, fill="#fafafa", outline=accent, width=3)
    draw.text((x0 + 14, y0 + 10), title, fill=accent, font=font_box_b)
    for idx, ln in enumerate(lines):
        draw.text((x0 + 14, y0 + 40 + 25 * idx), ln, fill="#222222", font=font_box)

draw_callout(36, top_pad + 40, "F pocket (C-term, left)", [
    "P9 Arg → Asp77 (2.79 Å)",
    "P9 Arg → Asp116 (2.81 Å)",
    "Prefers basic P9 ∈ {R, K}",
], "#0b4f8c")

draw_callout(W - 381, top_pad + 40, "A pocket (N-term, right)", [
    "P1 Arg → Glu63 (2.72 Å)",
    "P1 Arg → Trp167 (3.24 Å)",
    "Steric/charge gate: P1 ≠ D",
], "#a82020")

draw_callout(36, H + top_pad - 135, "Central bulge & B pocket", [
    "P6 Ser (magenta): 80.5% S→T",
    "P2 Met (green): B-pocket anchor",
    "Motif preserved in 77/77 FIV-Fca",
], "#8a1c7c")

canvas.save(OUT_PNG)
print("SAVED:", OUT_PNG)
