from rdkit import Chem
from rdkit.Chem import AllChem
import sys
rows=[l.rstrip('\n').split('\t') for l in open('/workspace/molmodel/hivpi/smiles2.tsv') if l.strip()]
for name,cid,smi in rows:
    m=Chem.MolFromSmiles(smi)
    m=Chem.AddHs(m)
    ps=AllChem.ETKDGv3(); ps.randomSeed=42
    cids=AllChem.EmbedMultipleConfs(m,numConfs=10,params=ps)
    res=AllChem.MMFFOptimizeMoleculeConfs(m,maxIters=2000)
    best=min(range(len(cids)),key=lambda i:res[i][1])
    w=Chem.SDWriter(f'/workspace/molmodel/hivpi/{name}.sdf'); w.write(m,confId=cids[best]); w.close()
    print(name,cid,'ok',res[best][1])
