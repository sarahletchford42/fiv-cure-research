"""Build a GAFF-ready SDF of bictegravir (PDB ligand KLQ) from the 6PUW crystal
coordinates + the RCSB chemical-component SMILES. The metal-chelating enol
oxygen is modelled DEPROTONATED (net charge -1), the form that chelates the two
Mg2+ in the intasome."""
from rdkit import Chem
from rdkit.Chem import AllChem
SMI='[O-]C1=C2N(C[C@H]3O[C@@H]4CC[C@@H](C4)N3C2=O)C=C(C(=O)NCc5c(F)cc(F)cc5F)C1=O'
tpl=Chem.MolFromSmiles(SMI)
pdb=Chem.MolFromPDBFile('/workspace/molmodel/integrase/data/BIC_xtal.pdb',removeHs=False,sanitize=False)
print('pdb heavy',pdb.GetNumAtoms(),'template heavy',tpl.GetNumAtoms())
m=AllChem.AssignBondOrdersFromTemplate(tpl,pdb)
m=Chem.AddHs(m,addCoords=True)
Chem.AssignStereochemistryFrom3D(m)
print('net charge',Chem.GetFormalCharge(m),'atoms',m.GetNumAtoms())
w=Chem.SDWriter('data/vdna/KLQ_bictegravir.sdf'); w.write(m); w.close()
print('wrote data/vdna/KLQ_bictegravir.sdf')
