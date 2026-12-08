reinitialize
load /workspace/molmodel/data/1B11-assembly1.cif, fiv
hide everything
remove resn HOH
remove resn SO4
show cartoon, polymer
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
color marine, chain A and polymer
color salmon, chain A-2 and polymer
show sticks, resn 3TL
util.cnc resn 3TL
set stick_radius, 0.18, resn 3TL
show sticks, (resi 25 and polymer)
color yellow, resi 25 and polymer and elem C
set stick_radius, 0.22, resi 25 and polymer
bg_color white
set ray_opaque_background, on
set ray_shadows, 1
set antialias, 2
set ambient, 0.3
set specular, 0.4
set ray_trace_mode, 1
set ray_trace_gain, 0.05
set valence, 0
orient
zoom all, 2
png /workspace/molmodel/renders/1B11_FIV_protease_TL3_overview.png, width=1600, height=1200, dpi=150, ray=1
orient resn 3TL
zoom resn 3TL, 8
png /workspace/molmodel/renders/1B11_FIV_protease_TL3_activesite.png, width=1600, height=1200, dpi=150, ray=1
print("DONE")
quit
