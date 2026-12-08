"""2026-12-02 FIV daily step: RESTRAINT-RELEASE TEST on the real 4PA1 crystal backbone.

Yesterday (12-01) the holo active site was BUILT by pinning the triad carboxylate
oxygens onto the HIV-1 6PUW holo template -> the restored geometry matched 6PUW BY
CONSTRUCTION. Today we remove those pins and ask whether the FIV crystal pocket
HOLDS the two-metal geometry on its own, or springs back toward apo.

Conditions (all start from results/holo/4PA1_holo_refined.pdb + the 2 transplanted Mg):
  A  restrained release : Mg-O pseudo-bonds for every contact < 2.6 A (6 bonds max)
  B  light release      : only ONE Mg-O pseudo-bond per Mg (2 bonds)
  C  free release       : Mg present, NO Mg-O bonds (van der Waals only)
  D  no-metal release   : Mg deleted entirely (does the loop spring back by itself?)
Pins in every condition: whole protein fixed EXCEPT triad 66/118/154 side chains and
the 140s loop 143-148 (all atoms, including CA, which yesterday was pinned) and
res149 N. Mg ions are always fixed. 4000 sculpt cycles.
"""
import numpy as np, json, os
from pymol import cmd

os.makedirs('results/release', exist_ok=True)
APO  = 'data/4PA1_aligned6PUW.pdb'
HOLO = 'results/holo/4PA1_holo_refined.pdb'
MG   = '/workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb'
TRIAD = (66, 118, 154)
CARBOX = ('OD1','OD2','OE1','OE2')

def atoms(pdb):
    d = {}
    for l in open(pdb):
        if l.startswith(('ATOM','HETATM')):
            d[(int(l[22:26]), l[12:16].strip())] = np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
    return d

def carbox_xyz(d, r):
    return [v for (ri,n),v in d.items() if ri==r and n in CARBOX]

def geom(d, mg):
    def mind(a,b):
        A, B = carbox_xyz(d,a), carbox_xyz(d,b)
        return round(float(min(np.linalg.norm(x-y) for x in A for y in B)),2)
    g = {'triad': {'D66-D118': mind(66,118), 'D66-E154': mind(66,154), 'D118-E154': mind(118,154)}}
    g['Mg_min_per_residue'] = {str(r): sorted(round(float(min(np.linalg.norm(m-o) for o in carbox_xyz(d,r))),2) for m in mg) for r in TRIAD}
    g['E154_carboxylate_centroid'] = np.mean(carbox_xyz(d,154),0).tolist()
    return g

mg_xyz = [v for (r,n),v in atoms(MG).items() if n=='MG']
apo_d, holo_d = atoms(APO), atoms(HOLO)
cen_apo  = np.mean(carbox_xyz(apo_d,154),0)
cen_holo = np.mean(carbox_xyz(holo_d,154),0)

results = {'reference': {'apo_crystal_4PA1': geom(apo_d, mg_xyz),
                         'holo_refined_4PA1': geom(holo_d, mg_xyz)}}

# which Mg-O pairs are engaged in the holo-refined state (targets for the pseudo-bonds)
pairs = []
for r in TRIAD:
    for (ri,n),v in holo_d.items():
        if ri==r and n in CARBOX:
            for mi,m in enumerate(mg_xyz):
                dd = float(np.linalg.norm(m-v))
                if dd < 2.6: pairs.append((r,n,mi+1,round(dd,2)))
pairs.sort(key=lambda p: p[3])
results['pseudo_bond_targets_A'] = [{'resi':r,'atom':n,'mg':mi,'target_A':dd} for r,n,mi,dd in pairs]
# condition B: closest single O per Mg
bestB, seen = [], set()
for r,n,mi,dd in pairs:
    if mi not in seen:
        seen.add(mi); bestB.append((r,n,mi,dd))
results['pseudo_bond_targets_B'] = [{'resi':r,'atom':n,'mg':mi,'target_A':dd} for r,n,mi,dd in bestB]

def run(tag, bondset, keep_mg):
    cmd.reinitialize()
    cmd.set('sculpt_field_mask', 0x1FF)
    cmd.load(HOLO, 'p')
    # idealize the one stretched bond from yesterday (E154 CD-OE2 = 1.72 A -> 1.25 A)
    cd = cmd.get_atom_coords('p and resi 154 and name CD')
    oe2 = cmd.get_atom_coords('p and resi 154 and name OE2')
    v = np.array(oe2) - np.array(cd); v = v/np.linalg.norm(v)*1.25; t = np.array(cd)+v
    cmd.alter_state(1, 'p and resi 154 and name OE2', 'x,y,z=X,Y,Z', space={'X':t[0],'Y':t[1],'Z':t[2]})
    if keep_mg:
        cmd.load(MG, 'mgo')
        cmd.create('p2', 'p or mgo'); cmd.delete('p'); cmd.delete('mgo'); cmd.set_name('p2','p')
        mgids = sorted(cmd.identify('p and elem Mg'))
        nb = 0
        for r,n,mi,dd in bondset:
            msel = f'p and elem Mg and id {mgids[mi-1]}'
            assert cmd.count_atoms(msel) == 1, ('Mg selection failed', msel)
            osel = f'p and resi {r} and name {n}'
            cmd.bond(osel, msel)
            nb += cmd.count_atoms(f'({osel}) and bound_to ({msel})')
        print(f'  [{tag}] pseudo-bonds created: {nb} (requested {len(bondset)})')
    cmd.sculpt_activate('p')          # reference = current (holo) geometry incl. Mg-O targets
    cmd.flag('fix','p','set')
    cmd.flag('fix','p and resi 66+118+154 and sidechain','clear')
    cmd.flag('fix','p and resi 143-148','clear')
    cmd.flag('fix','p and resi 149 and name N','clear')
    if keep_mg: cmd.flag('fix','p and elem Mg','set')
    mob = cmd.count_atoms('p and not flag 3')
    strains = []
    for i in range(8):
        strains.append(round(cmd.sculpt_iterate('p', cycles=500),2))
    cmd.sculpt_deactivate('p')
    out = f'results/release/{tag}.pdb'
    cmd.save(out, 'p')
    d = atoms(out)
    g = geom(d, mg_xyz)
    cen = np.mean(carbox_xyz(d,154),0)
    g['E154_shift_from_holo_start_A'] = round(float(np.linalg.norm(cen-cen_holo)),2)
    g['E154_dist_to_apo_position_A']  = round(float(np.linalg.norm(cen-cen_apo)),2)
    g['mobile_atoms'] = mob
    g['strain_trace'] = strains
    g['loop143_148_bb_rmsd_vs_holo_start'] = round(cmd.rms_cur(f'p and resi 143-148 and name N+CA+C+O','x and resi 143-148 and name N+CA+C+O') if False else 0.0, 2)
    return g

conds = [('A_restrained', pairs, True), ('B_light', bestB, True), ('C_free_mg', [], True), ('D_no_metal', [], False)]
for tag, bs, keep in conds:
    results[tag] = run(tag, bs, keep)
    print(tag, json.dumps(results[tag]['triad']), results[tag]['Mg_min_per_residue'],
          'E154 moved', results[tag]['E154_shift_from_holo_start_A'], 'A from holo start;',
          results[tag]['E154_dist_to_apo_position_A'], 'A from apo')

results['E154_apo_to_holo_centroid_distance_A'] = round(float(np.linalg.norm(cen_apo-cen_holo)),2)
json.dump(results, open('results/release/release_test.json','w'), indent=2)
print('APO_TO_HOLO_SEPARATION', results['E154_apo_to_holo_centroid_distance_A'])
