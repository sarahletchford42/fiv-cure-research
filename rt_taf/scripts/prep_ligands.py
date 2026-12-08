from rdkit import Chem
from rdkit.Chem import AllChem
ligs={
 'TFV_DP':'C[C@@H](Cn1cnc2c(N)ncnc12)OCP(=O)(O)OP(=O)(O)OP(=O)(O)O',
 'dATP':'Nc1ncnc2c1ncn2[C@H]1C[C@H](O)[C@@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O1',
 'AZT_TP':'Cc1cn([C@H]2C[C@H](N=[N+]=[N-])[C@@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O2)c(=O)[nH]c1=O',
}
for n,s in ligs.items():
    m=Chem.MolFromSmiles(s); assert m, n
    m=Chem.AddHs(m)
    ps=AllChem.ETKDGv3(); ps.randomSeed=42
    AllChem.EmbedMolecule(m,ps); AllChem.MMFFOptimizeMolecule(m,maxIters=2000)
    m.SetProp('_Name',n)
    Chem.MolToMolFile(m,f'out/{n}.sdf')
    print(n,'atoms',m.GetNumAtoms(),'rotb',Chem.rdMolDescriptors.CalcNumRotatableBonds(m))
