from rdkit import Chem
from rdkit.Chem import AllChem
SM={
 'dolutegravir':('54726191','C[C@@H]1CCO[C@@H]2N1C(=O)C3=C(C(=O)C(=CN3C2)C(=O)NCC4=C(C=C(C=C4)F)F)O'),
 'raltegravir' :('54671008','CC1=NN=C(O1)C(=O)NC(C)(C)C2=NC(=C(C(=O)N2C)O)C(=O)NCC3=CC=C(C=C3)F'),
 'cabotegravir':('54713659','C[C@H]1CO[C@H]2N1C(=O)C3=C(C(=O)C(=CN3C2)C(=O)NCC4=C(C=C(C=C4)F)F)O'),
 'bictegravir' :('90311989','C1C[C@@H]2C[C@H]1N3[C@H](O2)CN4C=C(C(=O)C(=C4C3=O)O)C(=O)NCC5=C(C=C(C=C5F)F)F'),
}
for name,(cid,smi) in SM.items():
    m=Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m,randomSeed=42,useRandomCoords=False)
    AllChem.MMFFOptimizeMolecule(m,maxIters=2000)
    m.SetProp('_Name',f'{name}_PubChemCID{cid}')
    Chem.SDWriter(f'data/{name}.sdf').write(m)
    nrot=AllChem.CalcNumRotatableBonds(Chem.RemoveHs(m))
    print(f'{name:14s} CID {cid}  heavy={Chem.RemoveHs(m).GetNumAtoms():3d}  rotB={nrot}')
