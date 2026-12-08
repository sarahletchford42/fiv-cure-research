load /workspace/molmodel/integrase_model/data/FIV_CCD_aligned6PUW.pdb, fivmodel
load /workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb, mgs
load /workspace/molmodel/integrase_model/results/DTG_top_FIVmodel.pdb, dtg
hide everything
show cartoon, fivmodel
spectrum b, red_yellow_green, fivmodel, 50, 100
set cartoon_transparency, 0.62
show spheres, mgs
color forest, mgs
set sphere_scale, 0.55, mgs
show sticks, dtg
color magenta, dtg and elem C
util.cnc("dtg")
show sticks, fivmodel and resi 66+118+154+119+120+145+148+150 and sidechain
color marine, fivmodel and resi 66+118+154 and elem C
label fivmodel and resi 66+118+154 and name CA, "%s%s" % (resn,resi)
label mgs and name MG, "Mg"
set label_size, 20
set label_color, black
set label_outline_color, white
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
orient (dtg or mgs)
zoom (dtg or mgs), 8
turn y, 20
turn x, 15
clip slab, 70
png /workspace/molmodel/renders/20261124_FIV_IN_CCD_omegafold_DTG_activesite.png, width=1700, height=1250, dpi=160, ray=1
