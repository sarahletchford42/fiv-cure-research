# argv: inpdb outpdb chain resi target3
from pymol import cmd
import sys
inpdb,outpdb,ch,resi,tgt = sys.argv[-5:]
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
    sys.stderr.write(f"  {ch}/{resi}->{tgt}: {len(bs)} rotamers, best frame {best} strain {min(bs):.2f}\n")
cmd.frame(best)
wiz.apply()
obj=[n for n in cmd.get_names() if n][0]
cmd.remove(f"{obj} and hydro")
cmd.save(outpdb, obj)
sys.stderr.write(f"SAVED {outpdb} from obj {obj}\n")
