# Redock validation: docked vs crystal dolutegravir in the PFV intasome (PDB 3S3M)
reinitialize
load /workspace/molmodel/integrase/data/3S3M.pdb, xtal
load /workspace/molmodel/integrase/results/pfv/DTG_top_PFV.pdb, docked
remove xtal and solvent
remove xtal and resn GOL+SO4+NH4+HEZ
hide everything
bg_color white
set ray_opaque_background, 1
set ray_interior_color, grey70

create prot, xtal and polymer.protein
create dna,  xtal and polymer.nucleic
create mg,   xtal and resn MG
create dtgx, xtal and resn DLU

show cartoon, prot
color grey80, prot
set cartoon_transparency, 0.55, prot
show cartoon, dna
set cartoon_nucleic_acid_mode, 4
color deepteal, dna
set cartoon_ring_color, deepteal, dna
color deepteal, dna and elem C+N+O+P
set cartoon_ring_mode, 3
set cartoon_ring_finder, 1

show spheres, mg
color limegreen, mg
set sphere_scale, 0.42, mg

show sticks, dtgx
color yellow, dtgx and elem C
show sticks, docked
color magenta, docked and elem C
util.cnc("dtgx or docked")
color yellow, dtgx and elem C
color magenta, docked and elem C

# active-site residues near the ligand
select site, (prot within 5 of dtgx) and sidechain
show sticks, site
color salmon, site and elem C

set cartoon_nucleic_acid_color, deepteal
color deepteal, dna
set cartoon_ring_color, deepteal, dna
color deepteal, dna and elem C+N+O+P

set dash_width, 1.6
set dash_gap, 0.45
set dash_radius, 0.035
set dash_round_ends, 0

set stick_radius, 0.16
set stick_radius, 0.22, dtgx or docked
set ray_shadows, 0
set antialias, 2
set specular, 0.25
set ambient, 0.25
set direct, 0.5

orient dtgx
zoom dtgx, 8.0
turn x, -10
png /workspace/molmodel/renders/20261123_redock_validation_dolutegravir_PFV_intasome_3S3M.png, width=2000, height=1500, dpi=300, ray=1
