import numpy as np, subprocess, os, json
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
os.chdir('/workspace/molmodel/integrase')
BIC='C1C[C@@H]2C[C@H]1N3[C@H](O2)CN4C=C(C(=O)C(=C4C3=O)O)C(=O)NCC5=C(C=C(C=C5F)F)F'
# --- redock validation 2: bictegravir vs its own 6PUW crystal pose ---
tm=Chem.MolFromSmiles(BIC)
x=Chem.MolFromPDBFile('data/BIC_xtal.pdb',removeHs=True,sanitize=False)
ref=AllChem.AssignBondOrdersFromTemplate(tm,x)
subprocess.run('obabel results/hiv/bictegravir_hiv_out.pdbqt -O results/hiv/bic_poses.sdf -m'.split(),capture_output=True)
p=Chem.RemoveAllHs(Chem.MolFromMolFile('results/hiv/bic_poses1.sdf',removeHs=True,sanitize=False),sanitize=False)
p=AllChem.AssignBondOrdersFromTemplate(tm,p)
print(f'REDOCK 2: bictegravir into HIV-1 intasome 6PUW, top pose RMSD to crystal = {rdMolAlign.CalcRMS(p,ref):.2f} A')

# --- Mg2+ / residue contacts of top poses ---
def rec_atoms(pdb, mgonly=False):
    out=[]
    for l in open(pdb):
        if not l.startswith(('ATOM','HETATM')): continue
        xyz=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
        rn=l[17:20].strip()
        if mgonly and rn!='MG': continue
        out.append((f'{l[21]}/{rn}{int(l[22:26])}', l[12:16].strip(), xyz))
    return out
sets={'PFV_3S3M':('data/rec_core.pdb','results/pfv/{}_PFV_out.pdbqt'),
      'HIV1_6PUW':('data/rec_hiv.pdb','results/hiv/{}_hiv_out.pdbqt'),
      'FIV_model':('data/FIV_IN_model_threaded.pdb','results/fiv/{}_fiv_out.pdbqt')}
summary={}
for tag,(rec,patt) in sets.items():
    ra=rec_atoms(rec)
    for drug in ['dolutegravir','raltegravir','cabotegravir','bictegravir']:
        f=patt.format(drug)
        coords=[];
        for l in open(f):
            if l.startswith('MODEL 2') or l.startswith('ENDMDL') and coords: break
            if l.startswith(('ATOM','HETATM')) and l[77:79].strip()!='HD':
                coords.append(np.array([float(l[30+8*i:38+8*i]) for i in range(3)]))
        coords=np.array(coords)
        mgd=sorted(round(min(np.linalg.norm(c-x) for c in coords),2) for n,an,x in ra if n.split('/')[1].startswith('MG'))
        near=set()
        for n,an,x in ra:
            if n.split('/')[1].startswith(('MG','ZN','HOH')): continue
            if min(np.linalg.norm(c-x) for c in coords)<4.0: near.add(n)
        summary[f'{tag}|{drug}']=dict(mg_min_dists=mgd,n_contacts=len(near),contacts=sorted(near))
        print(f'{tag:10s} {drug:14s} Mg-ligand min dists {mgd}  residues<4A: {len(near)}')
json.dump(summary,open('results/pose_contacts.json','w'),indent=2)
