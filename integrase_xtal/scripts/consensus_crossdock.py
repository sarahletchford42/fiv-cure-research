
import json, os, re, subprocess, time, itertools, statistics
base="/workspace/molmodel/integrase_xtal"
RECS={"apo_xtal":f"{base}/data/receptor_xtal_clean.pdbqt",
 "templated_holo":f"{base}/data/holo/receptor_holo_xtal_clean.pdbqt",
 "released_s1":f"{base}/data/released/rec_xholo_mglight_s1_clean.pdbqt",
 "released_s2":f"{base}/data/released/rec_xholo_mglight_s2_clean.pdbqt"}
LIGS={d:f"/workspace/molmodel/integrase/data/{d}.pdbqt" for d in ["bictegravir","cabotegravir","dolutegravir","raltegravir"]}
out=f"{base}/results/consensus"; os.makedirs(out,exist_ok=True)
res={}
t0=time.time()
for (rn,rp),(ln,lp),sf,seed in itertools.product(RECS.items(),LIGS.items(),["vina","vinardo"],[11,42,2718]):
    key=f"{rn}|{ln}|{sf}|{seed}"
    op=f"{out}/{rn}_{ln}_{sf}_{seed}.pdbqt"
    lg=f"{out}/{rn}_{ln}_{sf}_{seed}.log"
    if os.path.exists(lg):
        txt=open(lg).read()
    else:
        p=subprocess.run(["vina","--receptor",rp,"--ligand",lp,"--scoring",sf,
          "--center_x","143.45","--center_y","164.248","--center_z","178.273",
          "--size_x","24","--size_y","24","--size_z","24","--exhaustiveness","16",
          "--num_modes","9","--seed",str(seed),"--cpu","8","--out",op],capture_output=True,text=True)
        txt=p.stdout+p.stderr
        open(lg,"w").write(txt)
    m=re.search(r"^\s+1\s+(-?\d+\.\d+)",txt,re.M)
    res[key]=float(m.group(1)) if m else None
    print(key,res[key],round(time.time()-t0,1),flush=True)
json.dump(res,open(f"{out}/scores.json","w"),indent=1)
print("DONE",round(time.time()-t0,1))
