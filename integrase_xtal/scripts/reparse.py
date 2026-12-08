
import json,re,glob,os
base="/workspace/molmodel/integrase_xtal/results/consensus"
S={}
for f in glob.glob(base+"/*.log"):
    n=os.path.basename(f)[:-4]
    parts=n.rsplit("_",3)
    rn=parts[0]; ln=parts[1]; sf=parts[2]; seed=parts[3]
    m=re.search(r"^\s+1\s+(-?\d+(?:\.\d+)?)",open(f).read(),re.M)
    S[f"{rn}|{ln}|{sf}|{seed}"]=float(m.group(1))
json.dump(S,open(base+"/scores.json","w"),indent=1)
print(len(S), sum(1 for v in S.values() if v is None))
