import numpy as np, json
from pymol import cmd
cmd.load('results/holo/FIV_CCD_holo_refined.pdb','holo')
cmd.load('data/FIV_CCD_aligned6PUW.pdb','apo')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.load('/workspace/molmodel/integrase/data/3S3M.pdb','pfv')
cmd.remove('solvent')
cmd.create('hivA','hiv and chain A and polymer and resi 50-212')
cmd.create('pfvA','pfv and chain A and polymer and resi 115-275')
out={}
# backbone RMSD refined vs apo (same frame, no fit)
out['rmsd_refined_vs_apo_global_bb']=round(cmd.rms_cur('holo and name N+CA+C+O and polymer','apo and name N+CA+C+O and polymer'),3)
out['rmsd_refined_vs_apo_loop143_148_bb']=round(cmd.rms_cur('holo and resi 143-148 and name N+CA+C+O','apo and resi 143-148 and name N+CA+C+O'),3)
out['rmsd_refined_vs_apo_triad_sc']=round(cmd.rms_cur('holo and resi 66+118+154 and sidechain','apo and resi 66+118+154 and sidechain'),3)
# fold RMSD to crystals (super) - copies so alignment doesn't move holo permanently
cmd.create('h1','holo'); r=cmd.super('h1','hivA'); out['super_refined_vs_6PUW_CCD']={'rmsd':round(r[0],3),'atoms':r[1]}
cmd.create('h2','holo'); r=cmd.super('h2','pfvA'); out['super_refined_vs_3S3M_CCD']={'rmsd':round(r[0],3),'atoms':r[1]}
cmd.create('h3','holo'); r=cmd.cealign('hivA','h3'); out['cealign_refined_vs_6PUW_CCD']={'rmsd':round(r['RMSD'],3),'res':r['alignment_length']}
cmd.create('h4','holo'); r=cmd.cealign('pfvA','h4'); out['cealign_refined_vs_3S3M_CCD']={'rmsd':round(r['RMSD'],3),'res':r['alignment_length']}
# bond-length sanity on the rebuilt side chains (CA-CB, CB-CG, CG-OD/CD, CD-OE)
def dist(obj,r,a,b):
    pa=cmd.get_atom_coords(f'{obj} and resi {r} and name {a}')
    pb=cmd.get_atom_coords(f'{obj} and resi {r} and name {b}')
    return round(float(np.linalg.norm(np.array(pa)-np.array(pb))),3)
bonds={}
for r in (66,118):
    bonds[f'D{r}']={'CA-CB':dist('holo',r,'CA','CB'),'CB-CG':dist('holo',r,'CB','CG'),
                    'CG-OD1':dist('holo',r,'CG','OD1'),'CG-OD2':dist('holo',r,'CG','OD2')}
bonds['E154']={'CA-CB':dist('holo',154,'CA','CB'),'CB-CG':dist('holo',154,'CB','CG'),
               'CG-CD':dist('holo',154,'CG','CD'),'CD-OE1':dist('holo',154,'CD','OE1'),'CD-OE2':dist('holo',154,'CD','OE2')}
out['rebuilt_sidechain_bond_lengths_A']=bonds
# internal steric clashes <2.0 A among heavy atoms (non-bonded) within 10 A of triad centroid (drug cavity)
cmd.flag('ignore','holo','clear')
pairs=[]
model=cmd.get_model('holo and not hydro')
coords=np.array([a.coord for a in model.atom]); names=[(a.resi,a.resn,a.name) for a in model.atom]
tri=cmd.centerofmass('holo and resi 66+118+154 and name OD1+OD2+OE1+OE2')
tri=np.array(tri)
d=np.linalg.norm(coords[:,None,:]-coords[None,:,:],axis=2)
n=len(coords)
nclash=0; cavityclash=0; examples=[]
for i in range(n):
    for j in range(i+1,n):
        if d[i,j]<2.0:
            # skip bonded (same residue adjacent or <1.8 typical bond) -> only count if different residue and >2 apart in seq, or clearly nonbonded
            ri,rj=int(names[i][0]),int(names[j][0])
            if abs(ri-rj)<=1: continue
            nclash+=1
            dc=float(np.linalg.norm(coords[i]-tri))
            if dc<12:
                cavityclash+=1
                if len(examples)<12:
                    examples.append({'a':f'{names[i][1]}{names[i][0]}/{names[i][2]}','b':f'{names[j][1]}{names[j][0]}/{names[j][2]}','d':round(float(d[i,j]),2),'from_triad':round(dc,1)})
out['nonbonded_clashes_<2.0A_interres']=nclash
out['nonbonded_clashes_<2.0A_within12A_of_triad']=cavityclash
out['clash_examples']=examples
print(json.dumps(out,indent=2))
json.dump(out,open('results/holo/validation.json','w'),indent=2)
