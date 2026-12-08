"""2026-12-02 RESTRAINT-RELEASE TEST on the REAL 4PA1 FIV IN CCD CRYSTAL backbone.
Same protocol as integrase_model/scripts/run_release.py (Nov 25 model run); only the
starting coordinates differ (Dec-1 holo-refined 4PA1 crystal / apo 4PA1 crystal).

Question: do FIV's own catalytic residues (D66/D118/E154) hold the holo,
two-metal geometry once the HIV-1 6PUW template restraints are removed?

Protocol: AMBER ff14SB + OBC2 implicit solvent (OpenMM 8.6.1, CPU platform).
  - Protein backbone heavy atoms restrained (k = 10 kcal/mol/A^2) EXCEPT the
    grafted 140s loop (resi 143-148), which is free.
  - ALL side chains free, including the triad carboxylates (this is the release).
  - Mg2+ : free / lightly restrained (1 kcal/mol/A^2 to the 6PUW site) / absent.
  - Energy minimise -> 100 ps Langevin MD at 300 K (4 fs, HMR) -> quench minimise.
Everything here is a computational PREDICTION, not a measurement.
"""
import sys, os, json, argparse
import numpy as np
from openmm.app import *
from openmm import *
import openmm.unit as u

TRIAD = {66:'ASP',118:'ASP',154:'GLU'}
CARBOX = {'ASP':['OD1','OD2'],'GLU':['OE1','OE2']}

def chi_atoms(resn):
    if resn=='ASP': return [('N','CA','CB','CG'),('CA','CB','CG','OD1')]
    return [('N','CA','CB','CG'),('CA','CB','CG','CD'),('CB','CG','CD','OE1')]

def dihedral(p0,p1,p2,p3):
    b0=p0-p1; b1=p2-p1; b2=p3-p2
    b1/=np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w))))

class Geom:
    """Index map + geometry metrics for one topology."""
    def __init__(self, topology):
        self.idx={}
        self.mg=[]
        for a in topology.atoms():
            r=a.residue
            if r.name=='MG': self.mg.append(a.index); continue
            try: ri=int(r.id)
            except ValueError: continue
            self.idx[(ri,a.name)]=a.index
    def metrics(self,pos):
        p=np.asarray(pos.value_in_unit(u.angstrom))
        out={}
        cx={r:[p[self.idx[(r,n)]] for n in CARBOX[TRIAD[r]] if (r,n) in self.idx] for r in TRIAD}
        for a,b in [(66,118),(66,154),(118,154)]:
            out[f'd_{a}_{b}']=round(float(min(np.linalg.norm(x-y) for x in cx[a] for y in cx[b])),3)
        for k,mi in enumerate(self.mg):
            m=p[mi]
            for r in TRIAD:
                out[f'Mg{k+1}_{r}']=round(float(min(np.linalg.norm(m-x) for x in cx[r])),3)
            out[f'Mg{k+1}_minO']=round(min(out[f'Mg{k+1}_{r}'] for r in TRIAD),3)
        if len(self.mg)==2:
            out['Mg1_Mg2']=round(float(np.linalg.norm(p[self.mg[0]]-p[self.mg[1]])),3)
        for r,resn in TRIAD.items():
            for j,quad in enumerate(chi_atoms(resn)):
                if all((r,n) in self.idx for n in quad):
                    out[f'chi{j+1}_{r}']=round(dihedral(*[p[self.idx[(r,n)]] for n in quad]),1)
        return out

class MetricReporter:
    def __init__(self,geom,interval,path,t0=0.0):
        self.g=geom; self._interval=interval; self.rows=[]; self.path=path; self.t0=t0
    def describeNextReport(self,sim):
        steps=self._interval-sim.currentStep%self._interval
        return {'steps':steps,'periodic':None,'include':['positions']}
    def report(self,sim,state):
        m=self.g.metrics(state.getPositions())
        m['time_ps']=round(state.getTime().value_in_unit(u.picosecond),3)
        self.rows.append(m)
        json.dump(self.rows,open(self.path,'w'),indent=1)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--start',choices=['holo','apo'],required=True)
    ap.add_argument('--mg',choices=['free','light','none'],required=True)
    ap.add_argument('--seed',type=int,required=True)
    ap.add_argument('--ps',type=float,default=100.0)
    ap.add_argument('--threads',default='2')
    ap.add_argument('--tag',required=True)
    a=ap.parse_args()
    outdir=f'results/release/{a.tag}'; os.makedirs(outdir,exist_ok=True)

    pdbfile={('holo','none'):'results/release/prep_xholo_nomg.pdb',
             ('holo','free'):'results/release/prep_xholo_mg.pdb',
             ('holo','light'):'results/release/prep_xholo_mg.pdb',
             ('apo','free'):'results/release/prep_xapo_mg.pdb',
             ('apo','light'):'results/release/prep_xapo_mg.pdb',
             ('apo','none'):'results/release/prep_xapo_mg.pdb'}[(a.start,a.mg)]
    pdb=PDBFile(pdbfile)
    ff=ForceField('amber14/protein.ff14SB.xml','amber14/tip3p.xml','implicit/obc2.xml')
    system=ff.createSystem(pdb.topology,nonbondedMethod=CutoffNonPeriodic,
        nonbondedCutoff=1.2*u.nanometer,constraints=HBonds,hydrogenMass=2.0*u.amu,
        soluteDielectric=1.0,solventDielectric=78.5)

    geom=Geom(pdb.topology)
    # ---- positional restraints ----
    bb={'N','CA','C','O'}
    rest=CustomExternalForce('k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
    rest.addPerParticleParameter('k')
    for p in ('x0','y0','z0'): rest.addPerParticleParameter(p)
    k_bb=10.0*u.kilocalorie_per_mole/u.angstrom**2
    k_mg=1.0*u.kilocalorie_per_mole/u.angstrom**2
    nbb=nmg=0
    for at in pdb.topology.atoms():
        pos=pdb.positions[at.index]
        if at.residue.name=='MG':
            if a.mg=='light':
                rest.addParticle(at.index,[k_mg,*pos]); nmg+=1
            continue
        try: ri=int(at.residue.id)
        except ValueError: ri=-1
        if at.name in bb and not (143<=ri<=148):
            rest.addParticle(at.index,[k_bb,*pos]); nbb+=1
    system.addForce(rest)
    print(f'[{a.tag}] restrained backbone atoms={nbb} Mg restrained={nmg}',flush=True)

    integ=LangevinMiddleIntegrator(300*u.kelvin,1/u.picosecond,0.004*u.picoseconds)
    integ.setRandomNumberSeed(a.seed)
    sim=Simulation(pdb.topology,system,integ,Platform.getPlatformByName('CPU'),{'Threads':a.threads})
    sim.context.setPositions(pdb.positions)

    rec={'tag':a.tag,'start':a.start,'mg':a.mg,'seed':a.seed,'ps':a.ps,'pdb_in':pdbfile}
    rec['metrics_start']=geom.metrics(pdb.positions)
    sim.minimizeEnergy(tolerance=5*u.kilojoule_per_mole/u.nanometer,maxIterations=2000)
    st=sim.context.getState(getPositions=True,getEnergy=True)
    rec['E_after_min_kJ']=round(st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole),1)
    rec['metrics_after_min']=geom.metrics(st.getPositions())
    PDBFile.writeFile(pdb.topology,st.getPositions(),open(f'{outdir}/min0.pdb','w'),keepIds=True)
    print(f'[{a.tag}] min done E={rec["E_after_min_kJ"]}',flush=True)

    sim.context.setVelocitiesToTemperature(300*u.kelvin,a.seed)
    mr=MetricReporter(geom,500,f'{outdir}/traj_metrics.json')   # every 2 ps
    sim.reporters.append(mr)
    sim.reporters.append(StateDataReporter(f'{outdir}/md.log',2500,step=True,time=True,
        potentialEnergy=True,temperature=True,speed=True))
    sim.step(int(a.ps/0.004))
    st=sim.context.getState(getPositions=True,getEnergy=True)
    rec['metrics_end_md']=geom.metrics(st.getPositions())
    PDBFile.writeFile(pdb.topology,st.getPositions(),open(f'{outdir}/md_final.pdb','w'),keepIds=True)
    print(f'[{a.tag}] md done',flush=True)

    sim.minimizeEnergy(tolerance=5*u.kilojoule_per_mole/u.nanometer,maxIterations=2000)
    st=sim.context.getState(getPositions=True,getEnergy=True)
    rec['E_after_quench_kJ']=round(st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole),1)
    rec['metrics_quench']=geom.metrics(st.getPositions())
    PDBFile.writeFile(pdb.topology,st.getPositions(),open(f'{outdir}/quench.pdb','w'),keepIds=True)
    rec['traj_metrics']=mr.rows
    json.dump(rec,open(f'{outdir}/summary.json','w'),indent=1)
    print(f'[{a.tag}] DONE quench E={rec["E_after_quench_kJ"]}',flush=True)
    print(json.dumps({k:rec[k] for k in ['metrics_start','metrics_after_min','metrics_end_md','metrics_quench']},indent=1),flush=True)

main()
