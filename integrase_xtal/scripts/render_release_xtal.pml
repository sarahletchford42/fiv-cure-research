
load /workspace/molmodel/integrase_xtal/results/release/prep_xholo_mg.pdb, start
load /workspace/molmodel/integrase_xtal/results/release/xholo_mglight_s1/quench.pdb, rel
hide everything
bg_color white
remove hydrogens
show cartoon, rel
set cartoon_transparency, 0.78, rel
color grey85, rel
show sticks, start and resi 66+118+154 and sidechain
color skyblue, start and resi 66+118+154 and elem C
show sticks, rel and resi 66+118+154 and sidechain
color salmon, rel and resi 66+118+154 and elem C
set stick_radius, 0.16
show spheres, start and resn MG
set sphere_scale, 0.32, start and resn MG
color palegreen, start and resn MG
show spheres, rel and resn MG
set sphere_scale, 0.32, rel and resn MG
color forest, rel and resn MG
label rel and resi 66 and name CB, "D66"
label rel and resi 118 and name CB, "D118"
label rel and resi 154 and name CB, "E154"
distance drel, rel and resi 118 and name OD1+OD2, rel and resi 154 and name OE1+OE2, 7.2, mode=4
color red, drel
distance dstart, start and resi 118 and name OD1+OD2, start and resi 154 and name OE1+OE2, 4.6, mode=4
color blue, dstart
set dash_width, 3.5
set dash_gap, 0.35
set label_size, 18
set label_color, black
set ray_opaque_background, 1
set ray_shadows, 0
set antialias, 2
orient (rel and resi 66+118+154)
zoom (rel and resi 66+118+154), 3.5
turn y, 20
turn x, -10
png /workspace/molmodel/renders/20261203_4PA1_release_activesite.png, width=1600, height=1150, dpi=150, ray=1

