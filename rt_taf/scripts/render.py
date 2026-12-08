from pymol import cmd
cmd.load('data/5OVN.pdb','fivraw'); cmd.load('data/1T05.pdb','hivraw')
cmd.create('fiv','fivraw and polymer'); cmd.create('hiv_A','hivraw and chain A and polymer')
cmd.cealign('hiv_A','fiv')
cmd.load('out/fiv_TFV_DP_poses.sdf','fpose'); cmd.delete('fivraw')
cmd.create('tfv','fpose and state 1'); cmd.delete('fpose')
cmd.create('tnv_x','hivraw and resn TNV')
cmd.hide('everything')
cmd.bg_color('white'); cmd.set('ray_opaque_background',1)
cmd.show('cartoon','fiv'); cmd.color('grey80','fiv'); cmd.color('skyblue','fiv and chain A')
cmd.show('sticks','tfv'); cmd.color('yellow','tfv and elem C'); cmd.util.cnc('tfv')
site='fiv and chain A and resi 65+71+109+112+114+150+182+183+184+185'
cmd.show('sticks',site+' and not (name C+N+O)'); cmd.color('salmon',site+' and elem C')
cmd.set('cartoon_transparency',0.55)
cmd.orient('fiv'); cmd.zoom('fiv',3)
cmd.set('ray_trace_mode',0); cmd.set('antialias',2)
cmd.png('/workspace/molmodel/rt_taf/fiv_rt_5OVN_TFVDP_overview.png',width=1600,height=1200,dpi=200,ray=1)
# close-up
cmd.set('cartoon_transparency',0.75)
cmd.show('sticks','tnv_x'); cmd.color('green','tnv_x and elem C')
cmd.orient('tfv or '+site); cmd.zoom('tfv or '+site,2.5)
labels=[(65,'K65'),(71,'R71'),(109,'D109'),(112,'D112'),(114,'Y114'),(150,'Q150'),(182,'Y182'),(184,'D184'),(185,'D185')]
for r,t in labels:
    cmd.label(f'fiv and chain A and resi {r} and name CA',f'"{t}"')
cmd.set('label_size',20); cmd.set('label_color','black')
cmd.png('/workspace/molmodel/rt_taf/fiv_rt_5OVN_TFVDP_activesite.png',width=1600,height=1200,dpi=200,ray=1)
print('rendered')
