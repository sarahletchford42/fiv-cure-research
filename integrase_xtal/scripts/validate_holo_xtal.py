import numpy as np, json
from pymol import cmd
cmd.load('results/holo/4PA1_holo_refined.pdb','holo')
cmd.load('data/4PA1_aligned6PUW.pdb','apo')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.load('/workspace/molmodel/integrase/data/3S3M.pdb','pfv')
cmd.remove('solvent')
cmd.create('hivA','hiv and chain A and polymer and resi 50-212')
cmd.create('pfvA','pfv and chain A and polymer and resi 115-275')
out={}
cmd.create('h1','holo'); r=cmd.super('h1','hivA'); out['super_refined_vs_6PUW_CCD']={'rmsd':round(r[0],3),'atoms':r[1]}
cmd.create('h2','holo'); r=cmd.super('h2','pfvA'); out['super_refined_vs_3S3M_CCD']={'rmsd':round(r[0],3),'atoms':r[1]}
cmd.create('ha','holo'); r=cmd.super('ha','apo'); out['super_refined_vs_apo_4PA1']={'rmsd':round(r[0],3),'atoms':r[1]}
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
# clashes within 12A of triad centroid
model=cmd.get_model('holo and not hydro')
coords=np.array([a.coord for a in model.atom]); names=[(a.resi,a.resn,a.name) for a in model.atom]
tri=np.array(cmd.centerofmass('holo and resi 66+118+154 and name OD1+OD2+OE1+OE2'))
n=len(coords); nclash=0; cavity=0; ex=[]
for i in range(n):
    dd=np.linalg.norm(coords[i+1:]-coords[i],axis=1)
    for jj,dij in enumerate(dd):
        j=i+1+jj
        if dij<2.0 and abs(int(names[i][0])-int(names[j][0]))>1:
            nclash+=1
            if float(np.linalg.norm(coords[i]-tri))<12:
                cavity+=1
                if len(ex)<8: ex.append({'a':f'{names[i][1]}{names[i][0]}/{names[i][2]}','b':f'{names[j][1]}{names[j][0]}/{names[j][2]}','d':round(float(dij),2)})
out['nonbonded_clashes_<2.0A_interres']=nclash
out['nonbonded_clashes_<2.0A_within12A_of_triad']=cavity
out['cavity_clash_examples']=ex
print(json.dumps(out,indent=2))
json.dump(out,open('results/holo/validation_xtal.json','w'),indent=2)
