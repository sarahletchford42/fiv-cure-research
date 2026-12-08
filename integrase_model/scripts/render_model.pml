load /workspace/molmodel/integrase_model/data/FIV_CCD_aligned6PUW.pdb, fivmodel
load /workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb, mgs
load /workspace/molmodel/integrase_model/results/DTG_top_FIVmodel.pdb, dtg
hide everything
show cartoon, fivmodel
spectrum b, red_yellow_green, fivmodel, 50, 100
show spheres, mgs
color green, mgs
set sphere_scale, 0.45, mgs
show sticks, dtg
color magenta, dtg and elem C
show sticks, fivmodel and resi 66+118+154 and not name N+C+O
color cyan, fivmodel and resi 66+118+154 and elem C
set cartoon_transparency, 0.12
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
orient fivmodel
turn x, -10
png /workspace/molmodel/renders/20261124_FIV_IN_CCD_omegafold_pLDDT_overview.png, width=1600, height=1200, dpi=160, ray=1
# active site close-up
orient dtg
zoom dtg, 7
label fivmodel and resi 66+118+154 and name CA, "%s%s" % (resn,resi)
set label_size, 16
set label_color, black
png /workspace/molmodel/renders/20261124_FIV_IN_CCD_omegafold_DTG_activesite.png, width=1600, height=1200, dpi=160, ray=1
