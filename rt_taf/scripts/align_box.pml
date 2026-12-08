load data/5OVN.pdb, fivrt
load data/1T05.pdb, hivrt
create fiv_A, fivrt and chain A and polymer
create hiv_A, hivrt and chain A and polymer
cealign hiv_A, fiv_A
create tnv, hivrt and resn TNV
create mg_hiv, hivrt and resn MG
save out/fiv_A_aligned.pdb, fiv_A
save out/hiv_A.pdb, hiv_A
save out/tnv_crystal.pdb, tnv
iterate_state 1, tnv, print("TNV", name, x, y, z)
print("CENTER", cmd.centerofmass("tnv"))
print("RMSD_report done")
