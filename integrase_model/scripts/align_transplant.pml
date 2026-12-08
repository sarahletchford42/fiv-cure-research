load /workspace/molmodel/integrase_model/data/FIV_IN_CCD_omegafold_renum.pdb, fivccd
load /workspace/molmodel/integrase/data/6PUW.pdb, hiv
remove solvent
create hivA, hiv and chain A and polymer and resi 50-212
print cmd.super("fivccd","hivA")
save /workspace/molmodel/integrase_model/data/FIV_CCD_aligned6PUW.pdb, fivccd
create mg2, hiv and chain A and resn MG
save /workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb, mg2
create fivmg, fivccd or mg2
save /workspace/molmodel/integrase_model/data/FIV_CCD_plus2Mg.pdb, fivmg
print "MG atom count:", cmd.count_atoms("mg2")
