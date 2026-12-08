# Composite receptor: FIV IN CCD model (OmegaFold, superposed) substituted for HIV-1 chain A CCD
# inside the 6PUW intasome context (viral DNA ends, 2 Mg2+, other protomers kept from 6PUW).
load /workspace/molmodel/integrase_model/data/FIV_CCD_aligned6PUW.pdb, fivccd
load /workspace/molmodel/integrase/data/6PUW.pdb, hiv
remove solvent
remove hiv and resn KLQ
remove hiv and chain A and polymer and resi 50-212
alter fivccd, chain="A"
alter fivccd, segi="FIV"
create composite, fivccd or hiv
save /workspace/molmodel/integrase_model/data/FIV_CCD_in_6PUW_context.pdb, composite
print "composite atoms:", cmd.count_atoms("composite")
print "clash check (<2.0 A between FIV model and retained 6PUW atoms):", cmd.count_atoms("hiv within 2.0 of fivccd")
print "close 6PUW chains near model:", cmd.get_chains("hiv within 5 of fivccd")
