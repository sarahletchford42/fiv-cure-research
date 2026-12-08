"""2026-12-01: HOLO-restrained refinement of the REAL 4PA1 crystal backbone.
Identical protocol to integrase_model/scripts/refine_holo.py (Nov 25), but the
starting coordinates are the experimental 4PA1 chain A (apo), not the OmegaFold model.
  1. Start from cleaned 4PA1 chain A superposed into the 6PUW frame.
  2. sculpt_activate on the CLEAN apo crystal -> reference bond/angle geometry is IDEAL.
  3. Copy 6PUW holo template coords onto triad side chains (D66<-D64,D118<-D116,
     E154<-E152) and 140s-loop backbone N,CA,C,O (FIV 143-148 <- HIV 141-146).
  4. flag fix: pin whole core + all loop CA + triad carboxylate O. Free the rest of
     each triad residue, loop non-CA atoms, res148 CA + res149 N (junction closure).
  5. sculpt_iterate: ideal springs pull freed atoms to physical geometry while pinned
     carboxylate O stay on the holo target -> physical rotamer reproducing holo chelation.
  6. Transplant the two 6PUW chain-A Mg2+ for geometry checks."""
import numpy as np, json
from pymol import cmd

cmd.load('data/4PA1_aligned6PUW.pdb','fiv')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.remove('solvent')
cmd.create('hivA','hiv and chain A and polymer and resi 50-212')
cmd.delete('hiv')
cmd.create('fiv_orig','fiv')

cmd.set('sculpt_field_mask', 0x1FF)
cmd.sculpt_activate('fiv')      # reference = clean apo crystal ideal geometry

def getxyz(obj,r,a,ch='A'):
    sel=f"{obj} and chain {ch} and resi {r} and name {a}"
    return cmd.get_atom_coords(sel) if cmd.count_atoms(sel)==1 else None
def setxyz(r,a,v):
    cmd.alter_state(1,f"fiv and resi {r} and name {a}","x,y,z=X,Y,Z",space={'X':v[0],'Y':v[1],'Z':v[2]})

# (a) triad side-chain atoms (copy holo 6PUW rotamer)
for fr,hr,atoms in [(66,64,['CB','CG','OD1','OD2']),(118,116,['CB','CG','OD1','OD2']),
                    (154,152,['CB','CG','CD','OE1','OE2'])]:
    for a in atoms:
        v=getxyz('hivA',hr,a)
        if v: setxyz(fr,a,v)
# (b) loop backbone 143-148 <- HIV 141-146
for fr in range(143,149):
    for a in ['N','CA','C','O']:
        v=getxyz('hivA',fr-2,a)
        if v: setxyz(fr,a,v)

cmd.save('results/holo/4PA1_holo_preSculpt.pdb','fiv')

cmd.flag('fix','fiv','set')
cmd.flag('fix','fiv and resi 66+118+154 and not name OD1+OD2+OE1+OE2','clear')
cmd.flag('fix','fiv and resi 143-148 and not name CA','clear')
cmd.flag('fix','fiv and resi 148 and name CA','clear')
cmd.flag('fix','fiv and resi 149 and name N','clear')
print('mobile atoms:',cmd.count_atoms('fiv and not flag 3'))
for i in range(8):
    s=cmd.sculpt_iterate('fiv',cycles=500)
    print(f'sculpt {500*(i+1)} cycles strain={s:.2f}')
cmd.sculpt_deactivate('fiv')

cmd.save('results/holo/4PA1_holo_refined.pdb','fiv')
cmd.load('/workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb','mg')
cmd.create('fiv_holo_mg','fiv or mg')
cmd.save('results/holo/4PA1_holo_plus2Mg.pdb','fiv_holo_mg')

rms_all=cmd.rms_cur('fiv and name N+CA+C+O and polymer','fiv_orig and name N+CA+C+O and polymer')
rms_loop=cmd.rms_cur('fiv and resi 143-148 and name N+CA+C+O','fiv_orig and resi 143-148 and name N+CA+C+O')
rms_tri=cmd.rms_cur('fiv and resi 66+118+154 and sidechain','fiv_orig and resi 66+118+154 and sidechain')
out={'rmsd_refined_vs_apo_global_bb':round(rms_all,3),
     'rmsd_refined_vs_apo_loop143_148_bb':round(rms_loop,3),
     'rmsd_refined_vs_apo_triad_sc':round(rms_tri,3)}
print('REFINE_RMSD',json.dumps(out))
json.dump(out,open('results/holo/refine_rmsd.json','w'),indent=2)
