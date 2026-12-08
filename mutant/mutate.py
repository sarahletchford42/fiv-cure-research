from pymol import cmd
import shutil

SRC="/workspace/molmodel/docking/receptor_AB.pdb"
OUT="/workspace/molmodel/mutant"

def prep_base():
    cmd.reinitialize()
    cmd.load(SRC,"rec")
    cmd.remove("rec and not (alt ''+A)")
    cmd.alter("rec","alt=''")
    cmd.sort()
    cmd.remove("hydro")
    cmd.save(f"{OUT}/_base.pdb","rec")

def mutate_one(inpdb, outpdb, ch, resi, tgt):
    cmd.reinitialize()
    cmd.load(inpdb,"m")
    cmd.wizard("mutagenesis")
    cmd.refresh_wizard()
    wiz=cmd.get_wizard()
    wiz.set_mode(tgt)
    wiz.do_select(f"m and chain {ch} and resi {resi}")
    cmd.refresh_wizard()
    best=1
    bs=list(getattr(wiz,"bump_scores",[]) or [])
    if bs:
        best=bs.index(min(bs))+1
        print(f"  {ch}/{resi}->{tgt}: {len(bs)} rotamers, best frame {best} strain {min(bs):.2f}")
    cmd.frame(best)
    wiz.apply()
    obj = [n for n in cmd.get_names() if n][0]
    cmd.remove(f"{obj} and hydro")
    cmd.save(outpdb, obj)
    cmd.set_wizard()

VARIANTS = {
    "I37V":      [("A",37,"VAL"),("B",37,"VAL")],
    "V59I":      [("A",59,"ILE"),("B",59,"ILE")],
    "I37V_V59I": [("A",37,"VAL"),("B",37,"VAL"),("A",59,"ILE"),("B",59,"ILE")],
    "quad":      [("A",37,"VAL"),("B",37,"VAL"),("A",55,"MET"),("B",55,"MET"),
                  ("A",56,"ILE"),("B",56,"ILE"),("A",59,"ILE"),("B",59,"ILE")],
}

prep_base()
for name,muts in VARIANTS.items():
    print("==== building", name, "====")
    cur=f"{OUT}/_base.pdb"
    for i,(ch,resi,tgt) in enumerate(muts):
        nxt=f"{OUT}/_tmp_{name}_{i}.pdb"
        mutate_one(cur,nxt,ch,resi,tgt)
        cur=nxt
    final=f"{OUT}/{name}.pdb"
    shutil.copy(cur,final)
    cmd.reinitialize(); cmd.load(final,"v")
    ok=True
    for (ch,resi,tgt) in muts:
        mm=cmd.get_model(f"v and chain {ch} and resi {resi} and name CA")
        got=mm.atom[0].resn if mm.atom else "MISSING"
        if got!=tgt: ok=False; print("  VERIFY FAIL",ch,resi,got,"!=",tgt)
    # also count atoms
    na=cmd.count_atoms("v and polymer")
    print(f"{name}: {'OK' if ok else 'FAIL'}  polymer_atoms={na} -> {final}")
print("ALL DONE")
