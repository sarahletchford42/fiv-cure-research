"""2026-11-27 render: HIV-1 6PUW CCD + viral DNA end + 2 Mg + the three retained
first-shell crystal waters; crystal start vs released (no inhibitor) vs released
(+ bictegravir).  One camera for all panels.  COMPUTATIONAL PREDICTION.
Usage: pymol -cq scripts/render_waters_1127.py"""
import json, numpy as np
from pymol import cmd
SRC=[('xtal','results/waters/prep_hiv_dna_wat.pdb','marine','6PUW crystal start + 3 first-shell waters (restrained build)'),
     ('rel' ,'results/waters/hivwat_s1/quench.pdb','orange','RELEASED with waters, no inhibitor (hivwat_s1, quenched)'),
     ('relb','results/waters/hivwatbic_s1/quench.pdb','firebrick','RELEASED with waters + bictegravir (hivwatbic_s1, quenched)')]
view=None; info={}
for k,f,col,title in SRC:
    try: open(f)
    except OSError: print('skip missing',f); continue
    cmd.reinitialize(); cmd.load(f,'m'); cmd.remove('hydro')
    cmd.hide('everything')
    cmd.show('cartoon','m and polymer.protein'); cmd.color('grey80','m and polymer.protein')
    cmd.set('cartoon_transparency',0.72)
    cmd.show('cartoon','m and polymer.nucleic'); cmd.color('skyblue','m and polymer.nucleic')
    cmd.set('cartoon_ring_mode',3); cmd.set('cartoon_ring_finder',1)
    cmd.show('sticks','m and polymer.nucleic'); cmd.set('stick_radius',0.10,'m and polymer.nucleic')
    cmd.color('skyblue','m and polymer.nucleic and elem C')
    cmd.show('sticks','m and resi 66+118+154 and (sidechain or name CA)')
    cmd.color(col,'m and resi 66+118+154 and elem C'); cmd.util.cnc('m and resi 66+118+154')
    cmd.show('spheres','m and resn MG'); cmd.color('forest','m and resn MG')
    # the retained first-shell waters
    nwat=cmd.count_atoms('m and resn HOH and elem O')
    if nwat:
        cmd.show('spheres','m and resn HOH and elem O')
        cmd.set('sphere_scale',0.22,'m and resn HOH')
        cmd.color('deepteal','m and resn HOH and elem O')
        cmd.distance('mgw','m and resn MG','m and resn HOH and elem O',3.2)
        cmd.color('deepteal','mgw'); cmd.hide('labels','mgw')
    if cmd.count_atoms('m and resn KLQ'):
        cmd.show('sticks','m and resn KLQ'); cmd.color('yellow','m and resn KLQ and elem C')
        cmd.util.cnc('m and resn KLQ')
        cmd.distance('lig','m and resn MG','m and resn KLQ and elem O',2.8)
        cmd.color('yellow','lig'); cmd.hide('labels','lig')
    best=None
    for a in ('OD1','OD2'):
        for b in ('OE1','OE2'):
            pa=cmd.get_atom_coords(f'm and resi 118 and name {a}')
            pb=cmd.get_atom_coords(f'm and resi 154 and name {b}')
            d=float(np.linalg.norm(np.array(pa)-np.array(pb)))
            if best is None or d<best[0]: best=(d,a,b)
    cmd.distance('dBC',f'm and resi 118 and name {best[1]}',f'm and resi 154 and name {best[2]}')
    cmd.color('black','dBC')
    mgmg=None
    if cmd.count_atoms('m and resn MG')==2:
        p=cmd.get_model('m and resn MG').get_coord_list()
        mgmg=float(np.linalg.norm(np.array(p[0])-np.array(p[1])))
        cmd.distance('dmg','m and resn MG and rank 0','m and resn MG and not rank 0')
        cmd.color('forest','dmg')
    cmd.distance('mgc','m and resn MG','m and resi 66+118+154 and name OD1+OD2+OE1+OE2',2.7)
    cmd.color('splitpea','mgc'); cmd.hide('labels','mgc')
    cmd.label('m and resi 66+118+154 and name CB','"%s%s"%(resn,resi)')
    cmd.set('stick_radius',0.16,'m and resi 66+118+154'); cmd.set('sphere_scale',0.34,'resn MG')
    cmd.set('dash_width',3.2); cmd.set('dash_gap',0.3); cmd.set('dash_length',0.5)
    cmd.set('label_size',22); cmd.set('label_color','black'); cmd.set('label_outline_color','white')
    cmd.set('label_font_id',7); cmd.set('label_position',(0,1.6,0))
    cmd.bg_color('white'); cmd.set('ray_opaque_background',1); cmd.set('antialias',2); cmd.set('ray_shadows',0)
    if view is None:
        cmd.orient('m and ((resi 66+118+154 and sidechain) or resn MG or resn HOH)'); cmd.turn('x',-8)
        cmd.zoom('m and ((resi 66+118+154 and sidechain) or resn MG or resn HOH)',5.5)
        view=cmd.get_view()
    else: cmd.set_view(view)
    out=f'results/waters/panel_{k}.png'
    cmd.png(out,width=980,height=920,dpi=160,ray=1)
    info[k]={'panel':out,'title':title,'d118_154':round(best[0],3),
             'Mg_Mg':round(mgmg,3) if mgmg else None,'n_waters':nwat}
    print('panel',out,info[k])
json.dump(info,open('results/waters/panels.json','w'),indent=1)
