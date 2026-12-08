load /workspace/molmodel/integrase_model/data/FIV_IN_full_omegafold_renum.pdb, fivfull
load /workspace/molmodel/integrase/data/6PUW.pdb, hiv
load /workspace/molmodel/integrase/data/3S3M.pdb, pfv
remove solvent
create hivA, hiv and chain A and polymer and resi 50-212
create pfvA, pfv and chain A and polymer and resi 115-275
create fivfullCCD, fivfull and resi 56-206
print "full-IN CCD -> 6PUW CCD super:", cmd.super("fivfullCCD","hivA")
print "full-IN CCD -> 6PUW CCD cealign:", cmd.cealign("hivA","fivfullCCD")
print "full-IN CCD -> 3S3M CCD super:", cmd.super("fivfullCCD","pfvA")
print "full-IN CCD -> 3S3M CCD cealign:", cmd.cealign("pfvA","fivfullCCD")
load /workspace/molmodel/integrase_model/data/FIV_IN_CCD_omegafold_renum.pdb, ccdonly
print "full-IN CCD vs standalone CCD model super:", cmd.super("ccdonly","fivfullCCD")
