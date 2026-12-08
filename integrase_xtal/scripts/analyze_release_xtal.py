"""Aggregate the 2026-12-02 CRYSTAL-backbone restraint-release runs (4PA1).
Same metrics as integrase_model/scripts/analyze_release.py (Nov 25 model run).
All structures share the 6PUW frame, so RMSDs are direct, no superposition."""
import json, glob, os, numpy as np
TRIAD={66:'ASP',118:'ASP',154:'GLU'}
SC={'ASP':['CB','CG','OD1','OD2'],'GLU':['CB','CG','CD','OE1','OE2']}
BB=['N','CA','C','O']

def load(path):
    at={}; mg=[]
    for l in open(path):
        if not l.startswith(('ATOM','HETATM')): continue
        if l[17:20].strip()=='MG':
            mg.append(np.array([float(l[30+8*i:38+8*i]) for i in range(3)])); continue
        if l[76:78].strip()=='H' or l[12:16].strip().startswith('H'): continue
        try: ri=int(l[22:26])
        except ValueError: continue
        at[(ri,l[12:16].strip())]=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
    return at,mg

def rmsd(a,b,keys):
    k=[x for x in keys if x in a and x in b]
    if not k: return None
    d=np.array([a[x]-b[x] for x in k])
    return round(float(np.sqrt((d**2).sum()/len(k))),3)

ref_holo,_=load('results/release/prep_xholo_mg.pdb')
ref_apo,_ =load('results/release/prep_xapo_mg.pdb')
bbkeys=[(r,n) for r in range(59,210) for n in BB]
sckeys=[(r,n) for r,resn in TRIAD.items() for n in SC[resn]]
loopkeys=[(r,n) for r in range(143,149) for n in BB]

rows=[]
for s in sorted(glob.glob('results/release/x*/summary.json')):
    d=json.load(open(s)); run=os.path.dirname(s)
    for state,pdbf in [('md_final','md_final.pdb'),('quench','quench.pdb')]:
        p=os.path.join(run,pdbf)
        if not os.path.exists(p): continue
        at,mg=load(p)
        own=ref_holo if d['start']=='holo' else ref_apo
        e={'tag':d['tag'],'start':d['start'],'mg':d['mg'],'seed':d['seed'],'state':state,
           'bb_rmsd_vs_own_start':rmsd(at,own,bbkeys),
           'triad_sc_rmsd_vs_own_start':rmsd(at,own,sckeys),
           'triad_sc_rmsd_vs_holo':rmsd(at,ref_holo,sckeys),
           'triad_sc_rmsd_vs_apo':rmsd(at,ref_apo,sckeys),
           'loop143_148_bb_rmsd_vs_holo':rmsd(at,ref_holo,loopkeys),
           'loop143_148_bb_rmsd_vs_apo':rmsd(at,ref_apo,loopkeys)}
        m=d['metrics_end_md'] if state=='md_final' else d['metrics_quench']
        for k in ('d_66_118','d_66_154','d_118_154','Mg1_minO','Mg2_minO','Mg1_Mg2'):
            if k in m: e[k]=m[k]
        e['start_metrics']=d['metrics_start']
        rows.append(e)
json.dump(rows,open('results/release/aggregate_xtal.json','w'),indent=1)
hdr=['tag','state','d_118_154','d_66_118','d_66_154','Mg1_minO','Mg2_minO','Mg1_Mg2',
     'triad_sc_rmsd_vs_holo','triad_sc_rmsd_vs_apo','loop143_148_bb_rmsd_vs_holo',
     'loop143_148_bb_rmsd_vs_apo','bb_rmsd_vs_own_start']
lines=['\t'.join(hdr)]+['\t'.join(str(e.get(h,'-')) for h in rows_i) for rows_i in [hdr] ][:0]
for e in rows:
    lines.append('\t'.join(str(e.get(h,'-')) for h in hdr))
# starting references
sh=[e for e in rows if e['start']=='holo'][0]['start_metrics']
sa=[e for e in rows if e['start']=='apo'][0]['start_metrics']
lines.append('')
lines.append('HOLO-refined crystal start: ' + ' '.join(f'{k}={sh[k]}' for k in ('d_66_118','d_66_154','d_118_154','Mg1_minO','Mg2_minO','Mg1_Mg2') if k in sh))
lines.append('APO crystal start:          ' + ' '.join(f'{k}={sa[k]}' for k in ('d_66_118','d_66_154','d_118_154','Mg1_minO','Mg2_minO','Mg1_Mg2') if k in sa))
open('results/release/aggregate_table_xtal.txt','w').write('\n'.join(lines)+'\n')
print('\n'.join(lines))
