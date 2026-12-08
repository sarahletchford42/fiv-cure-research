
from pymol import cmd
cmd.load("/workspace/molmodel/mutant/rec_6s98S.pdb","mut")
cmd.load("/workspace/molmodel/docking/receptor_AB.pdb","wt")
cmd.load("/workspace/molmodel/mutant/dock_6s98S_indinavir.pdbqt","ind")
cmd.set("state",1)
cmd.hide("everything")
cmd.bg_color("white")
cmd.show("cartoon","mut"); cmd.color("grey80","mut")
cmd.set("cartoon_transparency",0.55,"mut")
sel = "mut and chain A+B and resi 37+55+59+98+99+100 and not (name C+N+O)"
cmd.show("sticks", sel); cmd.color("marine", sel); cmd.util.cnc(sel)
cmd.show("sticks","ind"); cmd.color("yellow","ind and elem C")
cmd.set("stick_radius",0.18)
cmd.set("ray_opaque_background",1)
for ch in ("A","B"):
    for r,lab in ((37,"V37"),(55,"M55"),(59,"I59"),(98,"S98"),(99,"V99"),(100,"N100")):
        cmd.label(f"mut and chain {ch} and resi {r} and name CA", f'"{lab}{ch}"')
cmd.set("label_size",16); cmd.set("label_color","black")
cmd.orient("ind")
cmd.zoom("ind", 5)
cmd.set("ray_trace_mode",0)
cmd.png("/workspace/molmodel/renders/1B11_6s98S_mutant_indinavir.png", width=1600, height=1200, dpi=150, ray=1)
cmd.turn("y",90)
cmd.png("/workspace/molmodel/renders/1B11_6s98S_mutant_indinavir_y90.png", width=1600, height=1200, dpi=150, ray=1)
print("rendered")
