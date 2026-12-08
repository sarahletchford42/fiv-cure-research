load /workspace/molmodel/integrase_model/data/FIV_IN_CCD_omegafold_renum.pdb, fivccd
load /workspace/molmodel/integrase/data/6PUW.pdb, hiv
load /workspace/molmodel/integrase/data/3S3M.pdb, pfv
remove solvent
create hivA, hiv and chain A and polymer and resi 50-212
create pfvA, pfv and chain A and polymer and resi 115-275
print "=== super: FIV CCD model -> HIV-1 6PUW chain A CCD (50-212) ==="
print cmd.super("fivccd","hivA")
print "=== cealign: FIV CCD model -> HIV-1 6PUW CCD ==="
print cmd.cealign("hivA","fivccd")
print "=== super: FIV CCD model -> PFV 3S3M chain A CCD (115-275) ==="
print cmd.super("fivccd","pfvA")
print "=== cealign: FIV CCD model -> PFV 3S3M CCD ==="
print cmd.cealign("pfvA","fivccd")
