
load /workspace/molmodel/integrase_xtal/data/4PA1_clean.pdb, xtal
load /workspace/molmodel/integrase/data/6PUW.pdb, hiv
load /workspace/molmodel/integrase_model/data/FIV_CCD_aligned6PUW.pdb, model
remove solvent
create hivA, hiv and chain A and polymer and resi 50-212
print "super xtal->hivA:", cmd.super("xtal","hivA")
save /workspace/molmodel/integrase_xtal/data/4PA1_aligned6PUW.pdb, xtal
print "xtal vs model (in frame) CA align cycles=0:", cmd.align("xtal and name CA","model and name CA",cycles=0)
print "xtal vs model super:", cmd.super("xtal","model",cycles=0)
# rebuild composite with the crystal
load /workspace/molmodel/integrase_xtal/data/4PA1_aligned6PUW.pdb, fivx
remove hiv and resn KLQ
remove hiv and chain A and polymer and resi 50-212
alter fivx, chain="A"
alter fivx, segi="FIV"
create composite, fivx or hiv
save /workspace/molmodel/integrase_xtal/data/4PA1_in_6PUW_context.pdb, composite
print "composite atoms:", cmd.count_atoms("composite")
print "clashes <2.0 A:", cmd.count_atoms("hiv within 2.0 of fivx")

