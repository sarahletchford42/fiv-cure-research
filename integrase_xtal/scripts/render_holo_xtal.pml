load /workspace/molmodel/integrase_xtal/results/holo/4PA1_holo_refined.pdb, rec
load /workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb, mg
load /workspace/molmodel/integrase_xtal/results/holo/DTG_top_pose.pdb, dtg
hide everything
bg_color white
show cartoon, rec
set cartoon_transparency, 0.55, rec
color grey80, rec
# triad
show sticks, rec and resi 66+118+154 and not (name C+N+O)
color orange, rec and resi 66+118+154 and elem C
label rec and resi 66 and name CB, "D66"
label rec and resi 118 and name CB, "D118"
label rec and resi 154 and name CB, "E154"
# Mg
show spheres, mg
set sphere_scale, 0.45, mg
color green, mg
# ligand (top-scoring pose, DTG)
show sticks, dtg
color magenta, dtg and elem C
set stick_radius, 0.18, dtg
# Mg - ligand chelation distances
distance che, dtg, mg, 3.6
color black, che
hide labels, che
set dash_width, 2.5
set label_size, 16
set label_color, black
set ray_opaque_background, 1
set ray_shadows, 0
set antialias, 2
orient (rec and resi 66+118+154) or mg or dtg
zoom ((rec and resi 66+118+154) or mg or dtg), 2.5
turn y, 15
png /workspace/molmodel/renders/20261201_4PA1_holo_activesite_DTG_2Mg.png, width=1600, height=1150, dpi=150, ray=1
