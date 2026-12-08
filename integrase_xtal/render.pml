
load /workspace/molmodel/integrase_xtal/data/4PA1_aligned6PUW.pdb, xtal
load /workspace/molmodel/integrase_model/data/FIV_CCD_aligned6PUW.pdb, mdl
hide everything
bg_color white
show cartoon, xtal or mdl
color grey70, xtal
color skyblue, mdl
set cartoon_transparency, 0.1
show sticks, (xtal or mdl) and resi 66+118+154 and not (name C+N+O)
color orange, xtal and resi 66+118+154 and elem C
color marine, mdl and resi 66+118+154 and elem C
load /workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb, mg
show spheres, mg
set sphere_scale, 0.4, mg
color green, mg
set_view (1,0,0,0,1,0,0,0,1,0,0,-120,143.45,164.25,178.27,80,160,-20)
orient (xtal or mdl)
zoom (xtal or mdl), 3
set ray_opaque_background, 1
set ray_shadows, 0
png /workspace/molmodel/renders/20261130_4PA1_crystal_vs_omegafold_model.png, width=1500, height=1050, dpi=150, ray=1
# close-up of the triad
orient (xtal and resi 66+118+154) or mg
zoom ((xtal and resi 66+118+154) or mg), 4
png /workspace/molmodel/renders/20261130_4PA1_triad_closeup.png, width=1400, height=1000, dpi=150, ray=1

