"""Symmetry-corrected heavy-atom RMSD of docked dolutegravir poses vs the 3S3M crystal pose."""
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
import subprocess, os
os.chdir('/workspace/molmodel/integrase')
ref_tmpl=Chem.MolFromSmiles('C[C@@H]1CCO[C@@H]2N1C(=O)C3=C(C(=O)C(=CN3C2)C(=O)NCC4=C(C=C(C=C4)F)F)O')
xtal=Chem.MolFromPDBFile('data/DTG_xtal.pdb',removeHs=True,sanitize=False)
print('crystal DTG heavy atoms:',xtal.GetNumAtoms())
ref=AllChem.AssignBondOrdersFromTemplate(ref_tmpl,xtal)
subprocess.run('obabel results/pfv/dolutegravir_PFV_out.pdbqt -O results/pfv/dolutegravir_PFV_poses.sdf -m'.split(),capture_output=True)
scores=[float(l.split()[1]) for l in open('results/pfv/dolutegravir_PFV.log') if l.strip()[:1].isdigit() and len(l.split())==4]
print('\n pose   Vina(kcal/mol)   RMSD_to_3S3M_crystal(A)')
best=None
for i in range(1,10):
    f=f'results/pfv/dolutegravir_PFV_poses{i}.sdf'
    if not os.path.exists(f): break
    p=Chem.RemoveAllHs(Chem.MolFromMolFile(f,removeHs=True,sanitize=False),sanitize=False)
    try: p=AllChem.AssignBondOrdersFromTemplate(ref_tmpl,p)
    except Exception: pass
    r=rdMolAlign.CalcRMS(p,ref)      # symmetry-aware, NO superposition (in-place / docking RMSD)
    print(f'  {i:>2}      {scores[i-1]:>7.2f}          {r:>6.2f}')
    if best is None: best=(i,scores[i-1],r)
print(f'\nTOP-RANKED POSE: Vina {best[1]:.2f} kcal/mol, in-place RMSD to crystal = {best[2]:.2f} A')
print('Validation criterion: RMSD < 2.0 A =>', 'PASS' if best[2]<2.0 else 'FAIL')
