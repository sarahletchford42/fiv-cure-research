"""2026-11-25: HOLO-restrained FIV IN CCD model (restrained-minimisation version).
Procedure (PyMOL 3.1 sculpting; no OpenMM/Modeller available):
  1. Start from OmegaFold FIV CCD superposed into the 6PUW frame.
  2. sculpt_activate on the CLEAN apo model  -> reference bond/angle geometry is IDEAL.
  3. Copy holo template coordinates onto:
       (a) triad side chains D66<-D64, D118<-D116, E154<-E152 (6PUW chain A), and
       (b) 140s-loop backbone N,CA,C,O  FIV 143-148 <- HIV 141-146.
  4. flag fix: pin the whole validated core + all loop CA (holo trace) + the triad
     carboxylate O atoms (holo metal-chelation target). Free: the rest of each triad
     residue and the loop non-CA atoms.
  5. sculpt_iterate: ideal bond/angle springs (from step 2) pull the freed atoms to
     physical geometry while the pinned carboxylate O stay at the holo target, so the
     triad adopts a PHYSICAL rotamer that reproduces holo chelation geometry.
  6. Transplant the two 6PUW chain-A Mg2+ (same frame) for geometry checks."""
import numpy as np, json
from pymol import cmd

cmd.load('data/FIV_CCD_aligned6PUW.pdb','fiv')
cmd.load('/workspace/molmodel/integrase/data/6PUW.pdb','hiv')
cmd.remove('solvent')
cmd.create('hivA','hiv and chain A and polymer and resi 50-212')
cmd.delete('hiv')
cmd.create('fiv_orig','fiv')

cmd.set('sculpt_field_mask', 0x1FF)
cmd.sculpt_activate('fiv')      # reference = clean apo ideal geometry

def getxyz(obj,r,a,ch='A'):
    sel=f"{obj} and chain {ch} and resi {r} and name {a}"
    return cmd.get_atom_coords(sel) if cmd.count_atoms(sel)==1 else None
def setxyz(r,a,v):
    cmd.alter_state(1,f"fiv and resi {r} and name {a}","x,y,z=X,Y,Z",space={'X':v[0],'Y':v[1],'Z':v[2]})

# (a) triad side-chain atoms
for fr,hr,atoms in [(66,64,['CB','CG','OD1','OD2']),(118,116,['CB','CG','OD1','OD2']),
                    (154,152,['CB','CG','CD','OE1','OE2'])]:
    for a in atoms:
        v=getxyz('hivA',hr,a)
        if v: setxyz(fr,a,v)
# (b) loop backbone
for fr in range(143,149):
    for a in ['N','CA','C','O']:
        v=getxyz('hivA',fr-2,a)
        if v: setxyz(fr,a,v)

cmd.save('results/holo/FIV_CCD_holo_preSculpt.pdb','fiv')

cmd.flag('fix','fiv','set')
cmd.flag('fix','fiv and resi 66+118+154 and not name OD1+OD2+OE1+OE2','clear')  # free triad except carboxylate O
cmd.flag('fix','fiv and resi 143-148 and not name CA','clear')                  # free loop except CA
cmd.flag('fix','fiv and resi 148 and name CA','clear')                          # free last loop CA for junction closure
cmd.flag('fix','fiv and resi 149 and name N','clear')                           # let C148-N149 relax to ideal
print('mobile atoms:',cmd.count_atoms('fiv and not flag 3'))
for i in range(8):
    s=cmd.sculpt_iterate('fiv',cycles=500)
    print(f'sculpt {500*(i+1)} cycles strain={s:.2f}')
cmd.sculpt_deactivate('fiv')

cmd.save('results/holo/FIV_CCD_holo_refined.pdb','fiv')
cmd.load('data/MG_from_6PUW_chainA.pdb','mg')
cmd.create('fiv_holo_mg','fiv or mg')
cmd.save('results/holo/FIV_CCD_holo_plus2Mg.pdb','fiv_holo_mg')

rms_all=cmd.rms_cur('fiv and name N+CA+C+O and polymer','fiv_orig and name N+CA+C+O and polymer')
rms_loop=cmd.rms_cur('fiv and resi 143-148 and name N+CA+C+O','fiv_orig and resi 143-148 and name N+CA+C+O')
print('backbone RMSD refined-vs-apo global %.3f loop %.3f'%(rms_all,rms_loop))
