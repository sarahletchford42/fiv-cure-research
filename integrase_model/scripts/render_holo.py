from pymol import cmd
# ---------- Render 1: HOLO active site with DTG + 2 Mg ----------
cmd.reinitialize()
cmd.load('results/holo/FIV_CCD_holo_refined.pdb','holo')
cmd.load('data/MG_from_6PUW_chainA.pdb','mgs')
cmd.load('results/holo/DTG_top_FIVholo.pdb','dtg')
cmd.hide('everything')
cmd.show('cartoon','holo'); cmd.color('grey80','holo'); cmd.set('cartoon_transparency',0.55)
cmd.show('spheres','mgs'); cmd.color('forest','mgs'); cmd.set('sphere_scale',0.5,'mgs')
cmd.show('sticks','dtg and not hydro'); cmd.color('magenta','dtg and elem C'); cmd.util.cnc('dtg')
cmd.show('sticks','holo and resi 66+118+154 and sidechain')
cmd.color('marine','holo and resi 66+118+154 and elem C'); cmd.util.cnc('holo and resi 66+118+154')
cmd.show('sticks','holo and resi 143-148 and sidechain'); cmd.color('wheat','holo and resi 143-148 and elem C')
cmd.label('holo and resi 66+118+154 and name CA','"%s%s"%(resn,resi)')
cmd.label('mgs and name MG','"Mg"')
# dashed Mg-carboxylate coordination
for r in (66,118,154):
    cmd.distance(f'coord_{r}',f'mgs',f'holo and resi {r} and name OD1+OD2+OE1+OE2',2.6)
cmd.hide('labels','coord_*'); cmd.color('black','coord_*')
cmd.set('label_size',20); cmd.set('label_color','black'); cmd.set('label_outline_color','white')
cmd.bg_color('white'); cmd.set('ray_opaque_background',1); cmd.set('antialias',2); cmd.set('ray_shadows',0)
cmd.orient('dtg or mgs'); cmd.zoom('dtg or mgs',7); cmd.turn('y',15); cmd.turn('x',10)
cmd.png('/workspace/molmodel/renders/20261125_FIV_IN_CCD_holo_DTG_activesite.png',width=1700,height=1250,dpi=160,ray=1)
print('render1 done')

# ---------- Render 2: APO vs HOLO triad side-by-side ----------
cmd.reinitialize()
cmd.load('data/FIV_CCD_aligned6PUW.pdb','apo')
cmd.load('results/holo/FIV_CCD_holo_refined.pdb','holo')
cmd.load('data/MG_from_6PUW_chainA.pdb','mg_a'); cmd.create('mg_h','mg_a')
cmd.hide('everything')
# place holo shifted in X for side-by-side
cmd.translate([38,0,0],'holo',camera=0); cmd.translate([38,0,0],'mg_h',camera=0)
for obj,mg,col in [('apo','mg_a','salmon'),('holo','mg_h','palecyan')]:
    cmd.show('cartoon',obj); cmd.color('grey85',obj); cmd.set('cartoon_transparency',0.6,obj)
    cmd.show('sticks',f'{obj} and resi 66+118+154 and sidechain')
    cmd.color(col,f'{obj} and resi 66+118+154 and elem C'); cmd.util.cnc(f'{obj} and resi 66+118+154')
    cmd.show('spheres',mg); cmd.color('forest',mg); cmd.set('sphere_scale',0.5,mg)
    cmd.label(f'{obj} and resi 118+154 and name CA','"%s%s"%(resn,resi)')
cmd.bg_color('white'); cmd.set('ray_opaque_background',1); cmd.set('antialias',2); cmd.set('ray_shadows',0)
cmd.set('label_size',18); cmd.set('label_color','black'); cmd.set('label_outline_color','white')
cmd.orient('resi 66+118+154'); cmd.zoom('(apo or holo) and resi 66+118+154',4)
cmd.png('/workspace/molmodel/renders/20261125_FIV_IN_CCD_holo_vs_apo_triad.png',width=1800,height=1100,dpi=160,ray=1)
print('render2 done')
