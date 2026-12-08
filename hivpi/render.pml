load /workspace/molmodel/docking/receptor_AB.pdb, rec
load /workspace/molmodel/hivpi/indinavir_pose1.sdf, lig
load /workspace/molmodel/docking/ligand_xtal.sdf, tl3
hide everything
bg_color white
show cartoon, rec
color grey80, rec and chain A
color palecyan, rec and chain B
show sticks, lig
color yellow, lig and elem C
util.cnc("lig")
show sticks, tl3
color salmon, tl3 and elem C
set stick_radius, 0.16
select pocket, byres (rec within 5 of lig) and polymer
show sticks, pocket and not (name C+N+O)
color wheat, pocket and elem C
set cartoon_transparency, 0.55
orient lig
zoom lig, 5
set ray_opaque_background, 1
set antialias, 2
png /workspace/molmodel/renders/1B11_indinavir_activesite.png, width=1400, height=1000, dpi=150, ray=1
turn y, 90
png /workspace/molmodel/renders/1B11_indinavir_activesite_y90.png, width=1400, height=1000, dpi=150, ray=1
quit
