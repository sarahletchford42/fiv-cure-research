load /workspace/molmodel/docking/receptor_AB.pdb, rec
load /workspace/molmodel/hivpi/indinavir_pose1.sdf, ind
load /workspace/molmodel/docking/ligand_xtal.sdf, tl3
hide everything
bg_color white
show cartoon, rec
set cartoon_transparency, 0.6
color grey80, rec and chain A
color palecyan, rec and chain B
show sticks, ind
color yellow, ind and elem C
util.cnc("ind")
show sticks, tl3
color salmon, tl3 and elem C
util.cnc("tl3")
set stick_radius, 0.15
# nine resistance-equivalent residues
select nine, resi 16+25+37+59+71+73+85+105+107 and polymer
# contact subset (closest to ligand)
select contact, resi 37+55+56+59 and polymer
show sticks, nine and not (name C+N+O)
color marine, nine and elem C
show sticks, contact and not (name C+N+O)
color orange, contact and elem C
set stick_radius, 0.22, contact
orient ind
zoom ind, 6
set ray_opaque_background, 1
set antialias, 2
png /workspace/molmodel/renders/1B11_resistance_residues.png, width=1500, height=1050, dpi=150, ray=1
quit
