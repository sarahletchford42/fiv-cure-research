"""Three ray-traced panels in ONE camera: APO vs RESTRAINED-HOLO vs RELEASED FIV IN
catalytic triad (D66/D118/E154) + the two Mg2+. Panels are rendered separately and
composed by scripts/compose_release.py.  Usage: pymol -cq scripts/render_release.py -- <tag>"""
import sys, json
from pymol import cmd
tag=sys.argv[1]
src=[('apo','results/release/prep_apo_mg.pdb','salmon','APO model (Nov 24)'),
     ('holo','results/release/prep_holo_mg.pdb','marine','RESTRAINED HOLO (Nov 25, am)'),
     ('rel',f'results/release/{tag}/quench.pdb','orange',f'RELEASED (today, {tag})')]
view=None; info={}
for k,f,col,title in src:
    cmd.reinitialize()
    cmd.load(f,'m'); cmd.remove('hydro')
    cmd.hide('everything')
    cmd.show('cartoon','m and polymer'); cmd.color('grey90','m'); cmd.set('cartoon_transparency',0.75)
    cmd.show('sticks','m and resi 66+118+154 and (sidechain or name CA)')
    cmd.color(col,'m and resi 66+118+154 and elem C'); cmd.util.cnc('m and resi 66+118+154')
    cmd.show('spheres','m and resn MG'); cmd.color('forest','m and resn MG')
    # single shortest D118-E154 carboxylate contact
    import numpy as np
    best=None
    for a in ('OD1','OD2'):
        for b in ('OE1','OE2'):
            pa=cmd.get_atom_coords(f'm and resi 118 and name {a}')
            pb=cmd.get_atom_coords(f'm and resi 154 and name {b}')
            d=float(np.linalg.norm(np.array(pa)-np.array(pb)))
            if best is None or d<best[0]: best=(d,a,b)
    cmd.distance('dBC',f'm and resi 118 and name {best[1]}',f'm and resi 154 and name {best[2]}')
    cmd.color('black','dBC')
    info_d=best[0]
    cmd.distance('mgc','m and resn MG','m and resi 66+118+154 and name OD1+OD2+OE1+OE2',2.7)
    cmd.color('forest','mgc'); cmd.hide('labels','mgc')
    cmd.label('m and resi 66+118+154 and name CB','"%s%s"%(resn,resi)')
    cmd.set('stick_radius',0.16); cmd.set('sphere_scale',0.36,'resn MG')
    cmd.set('dash_width',3.2); cmd.set('dash_gap',0.3); cmd.set('dash_length',0.5)
    cmd.set('label_size',24); cmd.set('label_color','black'); cmd.set('label_outline_color','white')
    cmd.set('label_font_id',7); cmd.set('label_position',(0,1.6,0))
    cmd.bg_color('white'); cmd.set('ray_opaque_background',1); cmd.set('antialias',2); cmd.set('ray_shadows',0)
    if view is None:
        cmd.orient('m and resi 118+154 and name OD1+OD2+OE1+OE2'); cmd.turn('x',-8)
        cmd.zoom('m and (resi 66+118+154 and sidechain or resn MG)',3.2)
        view=cmd.get_view()
    else:
        cmd.set_view(view)
    out=f'results/release/panel_{k}.png'
    cmd.png(out,width=950,height=900,dpi=160,ray=1)
    info[k]={'panel':out,'title':title,'d118_154_shortest':round(info_d,3)}
    print('panel',out)
json.dump(info,open('results/release/panels.json','w'),indent=1)
