from pymol import cmd
import sys, shutil

OUT="/workspace/molmodel/mutant"

def curobj():
    ns=[n for n in cmd.get_names() if n]
    return ns[0]

def build(name, muts):
    cmd.reinitialize()
    cmd.load(f"{OUT}/_base.pdb","m")
    cmd.wizard("mutagenesis")
    for (ch,resi,tgt) in muts:
        obj=curobj()
        wiz=cmd.get_wizard()
        wiz.set_mode(tgt)
        wiz.do_select(f"{obj} and chain {ch} and resi {resi}")
        cmd.refresh_wizard()
        bs=list(getattr(wiz,"bump_scores",[]) or [])
        best=(bs.index(min(bs))+1) if bs else 1
        strain = f"{min(bs):.2f}" if bs else "n/a"
        cmd.frame(best)
        wiz.apply()
        sys.stderr.write(f"  {ch}/{resi}->{tgt}: {len(bs)} rot, frame {best}, strain {strain}\n")
    obj=curobj()
    cmd.set_wizard()  # cleanup; object may be deleted so save first
    # object deleted by set_wizard; instead save before
    # (handled below)

def build2(name, muts):
    cmd.reinitialize()
    cmd.load(f"{OUT}/_base.pdb","m")
    cmd.wizard("mutagenesis")
    for (ch,resi,tgt) in muts:
        obj=curobj()
        wiz=cmd.get_wizard()
        wiz.set_mode(tgt)
        wiz.do_select(f"{obj} and chain {ch} and resi {resi}")
        cmd.refresh_wizard()
        bs=list(getattr(wiz,"bump_scores",[]) or [])
        best=(bs.index(min(bs))+1) if bs else 1
        strain = f"{min(bs):.2f}" if bs else "n/a"
        cmd.frame(best)
        wiz.apply()
        sys.stderr.write(f"  {ch}/{resi}->{tgt}: {len(bs)} rot, frame {best}, strain {strain}\n")
    obj=curobj()
    cmd.remove(f"{obj} and hydro")
    final=f"{OUT}/{name}.pdb"
    cmd.save(final, obj)
    sys.stderr.write(f"SAVED {final} from {obj}\n")

VARIANTS = {
    "I37V":      [("A",37,"VAL"),("B",37,"VAL")],
    "V59I":      [("A",59,"ILE"),("B",59,"ILE")],
    "I37V_V59I": [("A",37,"VAL"),("B",37,"VAL"),("A",59,"ILE"),("B",59,"ILE")],
    "quad":      [("A",37,"VAL"),("B",37,"VAL"),("A",55,"MET"),("B",55,"MET"),
                  ("A",56,"ILE"),("B",56,"ILE"),("A",59,"ILE"),("B",59,"ILE")],
}
for name,muts in VARIANTS.items():
    sys.stderr.write(f"==== {name} ====\n")
    build2(name, muts)

# verify
for name,muts in VARIANTS.items():
    cmd.reinitialize(); cmd.load(f"{OUT}/{name}.pdb","v")
    ok=True
    for (ch,resi,tgt) in muts:
        mm=cmd.get_model(f"v and chain {ch} and resi {resi} and name CA")
        got=mm.atom[0].resn if mm.atom else "MISSING"
        if got!=tgt: ok=False; sys.stderr.write(f"  FAIL {ch}/{resi} {got}!={tgt}\n")
    na=cmd.count_atoms("v and polymer and name CA")
    sys.stderr.write(f"{name}: {'OK' if ok else 'FAIL'} CA={na}\n")
