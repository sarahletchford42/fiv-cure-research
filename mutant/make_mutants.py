
from pymol import cmd
import os
os.chdir("/workspace/molmodel/mutant")
src = "/workspace/molmodel/docking/receptor_AB.pdb"

VARIANTS = {
 "WT": [],
 "I37V": [(37,"VAL")],
 "V59I": [(59,"ILE")],
 "I37V_V59I": [(37,"VAL"),(59,"ILE")],
 "6s98S": [(37,"VAL"),(55,"MET"),(59,"ILE"),(98,"SER"),(99,"VAL"),(100,"ASN")],
}

# report native identities
cmd.load(src,"ref")
print("altlocs:", sorted({a.alt for a in cmd.get_model("ref").atom}))
for i in (37,55,59,98,99,100):
    print("native", i, cmd.get_model(f"ref and chain A and resi {i} and name CA").atom[0].resn)
cmd.delete("all")

for name, muts in VARIANTS.items():
    cmd.load(src,"m")
    cmd.remove("not alt ''+A")
    cmd.alter("all","alt=''")
    cmd.sort()
    if muts:
        cmd.wizard("mutagenesis")
        for resi, new in muts:
            for ch in ("A","B"):
                cmd.get_wizard().set_mode(new)
                cmd.get_wizard().do_select(f"/m//{ch}/{resi}")
                cmd.get_wizard().apply()
        cmd.set_wizard()
    out = f"rec_{name}.pdb"
    cmd.save(out, "m")
    # verify
    for resi,new in muts:
        for ch in ("A","B"):
            got = cmd.get_model(f"m and chain {ch} and resi {resi} and name CA").atom[0].resn
            assert got == new, (name,ch,resi,got,new)
    print("built", name, out, "ok")
    cmd.delete("all")
