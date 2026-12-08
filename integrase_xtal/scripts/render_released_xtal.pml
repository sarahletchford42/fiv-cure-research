load /workspace/molmodel/integrase_xtal/results/release/xholo_mglight_s1/quench.pdb, rec
load /workspace/molmodel/integrase_xtal/results/released/BIC_top_pose_s1.pdb, bic
hide everything
bg_color white
remove rec and hydrogens
show cartoon, rec and polymer
set cartoon_transparency, 0.55, rec
color grey80, rec
show sticks, rec and resi 66+118+154 and not (name C+N+O)
color orange, rec and resi 66+118+154 and elem C
label rec and resi 66 and name CB, "D66"
label rec and resi 118 and name CB, "D118"
label rec and resi 154 and name CB, "E154"
select mg, rec and resn MG
show spheres, mg
set sphere_scale, 0.45, mg
color green, mg
show sticks, bic
color cyan, bic and elem C
set stick_radius, 0.18, bic
distance che, bic, mg, 3.0
color black, che
set dash_width, 2.5
set label_size, 16
set label_color, black
set ray_opaque_background, 1
set ray_shadows, 0
set antialias, 2
orient (rec and resi 66+118+154) or mg or bic
zoom ((rec and resi 66+118+154) or mg or bic), 2.5
turn y, 15
png /workspace/molmodel/renders/20261204_4PA1_released_BIC_activesite.png, width=1600, height=1150, dpi=150, ray=1
