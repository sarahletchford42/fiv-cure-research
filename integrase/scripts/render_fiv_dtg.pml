# Best predicted pose: dolutegravir in the CRUDE FIV integrase active-site model
# (FIV Petaluma IN pocket residues threaded onto HIV-1 intasome 6PUW; 2 Mg2+ retained)
reinitialize
load /workspace/molmodel/integrase/data/FIV_IN_model_threaded.pdb, fivmod
load /workspace/molmodel/integrase/results/fiv/DTG_top_FIV.pdb, dtg
remove fivmod and solvent
hide everything
bg_color white
set ray_opaque_background, 1
set ray_interior_color, grey70

create prot, fivmod and polymer.protein
create dna,  fivmod and polymer.nucleic
create mg,   fivmod and resn MG
delete fivmod

show cartoon, prot
color grey85, prot
set cartoon_transparency, 0.80, prot
show cartoon, dna
set cartoon_nucleic_acid_mode, 4
set cartoon_nucleic_acid_color, deepteal
set cartoon_ring_mode, 3
set cartoon_ring_finder, 1
color deepteal, dna
set cartoon_transparency, 0.55, dna

show spheres, mg
color limegreen, mg
set sphere_scale, 0.40, mg

show sticks, dtg
color magenta, dtg and elem C
util.cnc("dtg")
color magenta, dtg and elem C

# catalytic DDE triad (HIV-1 numbering retained in the model: D64 / D116 / E152)
select ddetriad, prot and chain A and resi 64+116+152
show sticks, ddetriad and (sidechain or name CA)
color tv_orange, ddetriad and elem C

# the one changed drug-contact residue: HIV-1 Tyr143 -> Gly in FIV
select y143g, prot and chain A and resi 143
show sticks, y143g
color red, y143g and elem C
show spheres, y143g and name CA
set sphere_scale, 0.22, y143g and name CA
color red, y143g and name CA

# other pocket residues
select pocket, (prot and chain A within 4.5 of dtg) and sidechain and not (ddetriad or y143g)
show sticks, pocket
color skyblue, pocket and elem C

label ddetriad and resn ASP and name CG, "Asp%s" % (resi)
label ddetriad and resn GLU and name CD, "Glu%s" % (resi)
label y143g and name CA, "Gly143 (Tyr143 in HIV-1)"
set label_size, 17
set label_color, black
set label_outline_color, white
set label_bg_color, white
set label_bg_transparency, 0.25
set label_position, (1.2,1.4,5.0)
set label_position, (-1.0,-3.4,5.0), y143g
set label_font_id, 7

set stick_radius, 0.16
set stick_radius, 0.20, ddetriad
set stick_radius, 0.24, dtg
set valence, 0
set ray_shadows, 0
set antialias, 2
set specular, 0.3
set ambient, 0.28
set direct, 0.5
set ray_trace_mode, 0

set field_of_view, 20
orient (dtg or mg or ddetriad)
turn y, 25
turn x, 15
zoom (dtg or mg or ddetriad), 9.0
clip slab, 70
png /workspace/molmodel/renders/20261123_dolutegravir_best_pose_FIV_integrase_model_activesite.png, width=2200, height=1650, dpi=300, ray=1
