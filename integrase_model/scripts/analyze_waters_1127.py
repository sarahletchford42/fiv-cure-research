"""2026-11-27 aggregate the WITH-FIRST-SHELL-WATER release runs (results/waters/) and APPLY THE PRE-REGISTERED GATE.

GATE (set before any run finished, from the 2026-11-25 next-step note:
"check first that the REAL HIV-1 system now stays closed (4.3-4.4 A)"):
  A control variant PASSES only if, in EVERY seed,
    (i)  mean d(D118-E154) over the last 10 ps of the 20 ps MD  <= 5.0 A
         (6PUW crystal 4.356 A + 0.65 A thermal allowance), AND
    (ii) the quenched d(D118-E154)                              <= 4.80 A, AND
    (iii) Mg-Mg stays in 3.3-4.1 A (crystal 3.741 A) and both Mg keep a
          carboxylate O within 2.3 A.
  Only a PASSING control makes the matching FIV run interpretable.
"""
import json, glob, os, sys, numpy as np

GATE_MEAN=5.0; GATE_QUENCH=4.80; MGMG=(3.3,4.1); MGO=2.3
XTAL={'d_118_154':4.356,'d_66_118':2.760,'d_66_154':2.535,'Mg1_Mg2':3.741}

def series(rows,key): return [r[key] for r in rows if key in r]

def one(tag):
    sd=f'results/waters/{tag}'
    s=json.load(open(f'{sd}/summary.json'))
    rows=s.get('traj_metrics') or json.load(open(f'{sd}/traj_metrics.json'))
    t=np.array([r['time_ps'] for r in rows]); d=np.array([r['d_118_154'] for r in rows])
    last=d[t>=t.max()-10.0] if len(d) else d
    e={'tag':tag,'seed':s['seed'],'n_atoms':s['n_atoms'],'ligand':bool(s.get('ligand')),
       'ps_done':float(t.max()) if len(t) else 0.0,'n_frames':len(rows),
       'complete':'metrics_quench' in s,
       'd118_154_start':s['metrics_start']['d_118_154'],
       'd118_154_after_min':s['metrics_after_min']['d_118_154'],
       'd118_154_md_mean_last10ps':round(float(last.mean()),3) if len(last) else None,
       'd118_154_md_max':round(float(d.max()),3) if len(d) else None,
       'd118_154_md_min':round(float(d.min()),3) if len(d) else None}
    for state,key in (('md_final','metrics_end_md'),('quench','metrics_quench')):
        m=s.get(key)
        if not m: continue
        for k in ('d_66_118','d_66_154','d_118_154','Mg1_Mg2','Mg1_minO','Mg2_minO',
                  'Mg1_66','Mg1_118','Mg1_154','Mg2_66','Mg2_118','Mg2_154',
                  'Mg1_lig','Mg2_lig','Mg1_nO_2.6','Mg2_nO_2.6',
                  'Mg1_WW403','Mg1_WW409','Mg1_WW101','Mg2_WW403','Mg2_WW409','Mg2_WW101'):
            if k in m: e[f'{state}_{k}']=m[k]
    return e,rows

def judge(es):
    reasons=[]
    for e in es:
        if not e['complete']: reasons.append(f"{e['tag']}: incomplete"); continue
        if e['d118_154_md_mean_last10ps']>GATE_MEAN:
            reasons.append(f"{e['tag']}: mean last-10ps d118-154 {e['d118_154_md_mean_last10ps']} > {GATE_MEAN}")
        if e['quench_d_118_154']>GATE_QUENCH:
            reasons.append(f"{e['tag']}: quenched d118-154 {e['quench_d_118_154']} > {GATE_QUENCH}")
        mm=e.get('quench_Mg1_Mg2')
        if mm is not None and not (MGMG[0]<=mm<=MGMG[1]):
            reasons.append(f"{e['tag']}: quenched Mg-Mg {mm} outside {MGMG}")
        for k in ('quench_Mg1_minO','quench_Mg2_minO'):
            if e.get(k) is not None and e[k]>MGO:
                reasons.append(f"{e['tag']}: {k} {e[k]} > {MGO}")
    return ('PASS' if not reasons else 'FAIL'), reasons

if __name__=='__main__':
    groups={}
    for sd in sorted(glob.glob('results/waters/*/summary.json')):
        tag=os.path.basename(os.path.dirname(sd))
        groups.setdefault(tag.rsplit('_s',1)[0],[]).append(tag)
    out={'gate':{'mean_last10ps_max':GATE_MEAN,'quench_max':GATE_QUENCH,
                 'MgMg_range':list(MGMG),'Mg_O_max':MGO,'crystal':XTAL},'groups':{}}
    traj={}
    for g,tags in groups.items():
        es=[]
        for t in sorted(tags):
            e,rows=one(t); es.append(e); traj[t]=rows
        v,reasons=judge(es)
        out['groups'][g]={'runs':es,'verdict':v,'gate_failures':reasons}
    json.dump(out,open('results/waters/aggregate.json','w'),indent=1)
    json.dump(traj,open('results/waters/traj_all.json','w'),indent=1)
    hdr=['tag','ps_done','complete','d118_154_after_min','d118_154_md_mean_last10ps',
         'd118_154_md_max','quench_d_118_154','quench_d_66_118','quench_d_66_154',
         'quench_Mg1_Mg2','quench_Mg1_minO','quench_Mg2_minO','quench_Mg1_lig','quench_Mg2_lig',
         'quench_Mg1_nO_2.6','quench_Mg2_nO_2.6']
    lines=[]
    for g,v in out['groups'].items():
        lines.append(f"== {g}  VERDICT {v['verdict']}")
        lines.append('\t'.join(hdr))
        for e in v['runs']: lines.append('\t'.join(str(e.get(h,'-')) for h in hdr))
        for r in v['gate_failures']: lines.append('   gate: '+r)
        lines.append('')
    lines.append(f"crystal 6PUW start: d118_154=4.356 d66_118=2.760 d66_154=2.535 Mg-Mg=3.741")
    txt='\n'.join(lines)
    open('results/waters/aggregate_table.txt','w').write(txt+'\n')
    print(txt)
