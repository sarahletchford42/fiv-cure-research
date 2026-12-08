from pymol import cmd
cmd.load("/workspace/molmodel/docking/receptor_AB.pdb","rec")
cmd.remove("rec and not (alt ''+A)")
cmd.alter("rec","alt=''")
cmd.sort()
cmd.remove("hydro")
cmd.save("/workspace/molmodel/mutant/_base.pdb","rec")
print("base done")
