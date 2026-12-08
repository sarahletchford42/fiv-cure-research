"""Aggregate the 2026-11-25 restraint-release runs.
All distances in A, angles in degrees. No superposition is used: every structure
is in the same 6PUW frame, so RMSDs are direct (in-frame) RMSDs."""
import json, glob, os, numpy as np
TRIAD={66:'ASP',118:'ASP',154:'GLU'}
CARB={'ASP':['OD1','OD2'],'GLU':['OE1','OE2']}
SC={'ASP':['CB','CG','OD1','OD2'],'GLU':['CB','CG','CD','OE1','OE2']}
BB=['N','CA','C','O']

def load(path):
    at={}; mg=[]
    for l in open(path):
        if not l.startswith(('ATOM','HETATM')): continue
        if l[17:20].strip()=='MG': mg.append(np.array([float(l[30+8*i:38+8*i]) for i in range(3)])); continue
        if l[76:78].strip()=='H' or l[12:16].strip().startswith('H'): continue
        try: ri=int(l[22:26])
        except ValueError: continue
        at[(ri,l[12:16].strip())]=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
    return at,mg

def rmsd(a,b,keys):
    k=[x for x in keys if x in a and x in b]
    if not k: return None,0
    d=np.array([a[x]-b[x] for x in k])
    return round(float(np.sqrt((d**2).sum()/len(k))),3),len(k)

def sym_chi_delta(c1,c2):
    """carboxylate terminal torsion is 180-degree degenerate (OD1/OD2 equivalent)"""
    d=abs(c1-c2)%360
    d=min(d,360-d)
    return round(min(d,abs(180-d)),1)
def chi_delta(c1,c2):
    d=abs(c1-c2)%360
    return round(min(d,360-d),1)

ref_apo,_=load('results/release/prep_apo_mg.pdb')
ref_hiv,_=load('results/release/prep_hiv_mg.pdb')
ref_holo,_=load('results/release/prep_holo_mg.pdb')
bbkeys=[(r,n) for r in range(56,207) for n in BB]
sckeys=[(r,n) for r,resn in TRIAD.items() for n in SC[resn]]
loopkeys=[(r,n) for r in range(143,149) for n in BB]

rows=[]
for s in sorted(glob.glob('results/release/*/summary.json')):
    d=json.load(open(s)); tag=d['tag']; run=os.path.dirname(s)
    for state,pdbf in [('md_final','md_final.pdb'),('quench','quench.pdb')]:
        p=os.path.join(run,pdbf)
        if not os.path.exists(p): continue
        at,mg=load(p)
        e={'tag':tag,'start':d['start'],'mg':d['mg'],'seed':d['seed'],'state':state}
        own={'holo':ref_holo,'apo':ref_apo,'hiv':ref_hiv}[d['start']]
        e['bb_rmsd_vs_own_start'],e['n_bb']=rmsd(at,own,bbkeys)
        e['triad_sc_rmsd_vs_own_start'],_=rmsd(at,own,sckeys)
        e['bb_rmsd_vs_holo'],_=rmsd(at,ref_holo,bbkeys)
        e['bb_rmsd_vs_apo'],_=rmsd(at,ref_apo,bbkeys)
        e['loop143_148_bb_rmsd_vs_holo'],_=rmsd(at,ref_holo,loopkeys)
        e['triad_sc_rmsd_vs_holo'],_=rmsd(at,ref_holo,sckeys)
        e['triad_sc_rmsd_vs_apo'],_=rmsd(at,ref_apo,sckeys)
        m=d['metrics_end_md'] if state=='md_final' else d['metrics_quench']
        for k in ('d_66_118','d_66_154','d_118_154','Mg1_minO','Mg2_minO','Mg1_Mg2',
                  'Mg1_66','Mg1_118','Mg1_154','Mg2_66','Mg2_118','Mg2_154'):
            if k in m: e[k]=m[k]
        # chi deviations vs the restrained holo start and vs apo
        hol=json.load(open('results/release/reference_geometry.json'))
        hstart={k:v for k,v in hol[0].items()}; astart={k:v for k,v in hol[1].items()}
        for r,resn in TRIAD.items():
            n=3 if resn=='GLU' else 2
            for j in range(1,n+1):
                key=f'chi{j}_{r}'
                if key in m and key in hstart:
                    terminal=(j==n)
                    f=sym_chi_delta if terminal else chi_delta
                    e[f'dchi{j}_{r}_vs_holo']=f(m[key],hstart[key])
                    e[f'dchi{j}_{r}_vs_apo']=f(m[key],astart[key])
        rows.append(e)
json.dump(rows,open('results/release/aggregate.json','w'),indent=1)

# compact table
hdr=['tag','state','bb_rmsd_vs_own_start','triad_sc_rmsd_vs_own_start','d_118_154','d_66_118','d_66_154','Mg1_minO','Mg2_minO','Mg1_Mg2',
     'triad_sc_rmsd_vs_holo','triad_sc_rmsd_vs_apo','bb_rmsd_vs_holo']
print('\t'.join(hdr))
for e in rows:
    print('\t'.join(str(e.get(h,'-')) for h in hdr))
print()
print('CHI DRIFT (deg, terminal carboxylate torsion treated as 180-degree degenerate)')
ck=[k for k in rows[0] if k.startswith('dchi')]
print('\t'.join(['tag','state']+ck))
for e in rows:
    if e['state']!='quench': continue
    print('\t'.join([e['tag'],e['state']]+[str(e.get(k,'-')) for k in ck]))
print()
print('restrained HOLO start: d118_154=4.356 d66_118=2.760 d66_154=2.535 Mg-O 2.05/2.05 MgMg 3.741')
print('APO start:             d118_154=6.627 d66_118=3.369 d66_154=2.674 Mg-O 1.74/1.37 MgMg 3.741')
