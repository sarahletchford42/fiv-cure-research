"""2026-11-27 RESTRAINT-RELEASE TEST, vDNA PRESENT **PLUS THE 6PUW FIRST-SHELL
Mg2+ WATERS** (explicit TIP3P, part of the solute, OBC2 kept for the bulk).
Identical in every other respect to 2026-11-26 scripts/run_vdna_wat.py; adds
Mg-water and Mg-O coordination metrics.  Outputs under results/waters/.

Same release protocol as 2026-11-25 (scripts/run_release.py) but the system now
contains the viral DNA end from 6PUW (chains E/F, nucleotides within 20 A of the
two Mg2+, whole residues) and, optionally, bictegravir (ligand KLQ).

  - Protein backbone N,CA,C,O restrained k = 10 kcal/mol/A^2 (resi 143-148 free,
    as on Nov 25).
  - DNA backbone heavy atoms (P,OP1,OP2,O5',C5',C4',C3',O3') restrained
    k = 10 kcal/mol/A^2 unless --dna-free.
  - ALL protein side chains free, including the D66/D118/E154 carboxylates.
  - Mg2+ free.  Ligand (if present) free.
  - minimise -> 20 ps Langevin 300 K, 4 fs + HMR -> quench minimise.
Numbering: FIV IN-local throughout (HIV-1 6PUW protein renumbered +2), so the
triad is 66/118/154 in both systems (= HIV-1 D64/D116/E152).
Everything here is a computational PREDICTION, not a measurement.
"""
import sys, os, json, argparse
import numpy as np
from openmm.app import *
from openmm import *
import openmm.unit as u

TRIAD={66:'ASP',118:'ASP',154:'GLU'}
CARBOX={'ASP':['OD1','OD2'],'GLU':['OE1','OE2']}
DNABB={'P','OP1','OP2',"O5'","C5'","C4'","C3'","O3'"}
DNARES={'DA','DC','DG','DT','DA5','DA3','DC5','DC3','DG5','DG3','DT5','DT3'}

def chi_atoms(resn):
    if resn=='ASP': return [('N','CA','CB','CG'),('CA','CB','CG','OD1')]
    return [('N','CA','CB','CG'),('CA','CB','CG','CD'),('CB','CG','CD','OE1')]

def dihedral(p0,p1,p2,p3):
    b0=p0-p1; b1=p2-p1; b2=p3-p2
    b1=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w))))

class Geom:
    def __init__(self,topology):
        self.idx={}; self.mg=[]; self.dna3=[]; self.lig=[]; self.wat=[]; self.allO=[]
        for a in topology.atoms():
            r=a.residue
            if r.name=='MG': self.mg.append(a.index); continue
            if r.name in ('HOH','WAT'):
                if a.element is not None and a.element.symbol=='O':
                    self.wat.append((r.chain.id+str(r.id),a.index)); self.allO.append(('wat',a.index))
                continue
            if a.element is not None and a.element.symbol=='O':
                self.allO.append(('lig' if r.name in ('KLQ','UNL','LIG') else ('dna' if r.name in DNARES else 'prot'),a.index))
            if r.name in ('KLQ','UNL','LIG'): self.lig.append(a.index); continue
            if r.name in DNARES:
                self.idx[('dna',r.chain.id,int(r.id),a.name)]=a.index
                continue
            try: ri=int(r.id)
            except ValueError: continue
            self.idx[(ri,a.name)]=a.index
        # 3'-terminal O3' of each DNA chain (the reactive viral DNA 3'-end)
        chains={}
        for k in self.idx:
            if k[0]=='dna': chains.setdefault(k[1],set()).add(k[2])
        for ch,rs in chains.items():
            hi=max(rs)
            if ('dna',ch,hi,"O3'") in self.idx:
                self.dna3.append((ch,hi,self.idx[('dna',ch,hi,"O3'")]))
    def metrics(self,pos):
        p=np.asarray(pos.value_in_unit(u.angstrom)); out={}
        cx={r:[p[self.idx[(r,n)]] for n in CARBOX[TRIAD[r]] if (r,n) in self.idx] for r in TRIAD}
        for a,b in [(66,118),(66,154),(118,154)]:
            out[f'd_{a}_{b}']=round(float(min(np.linalg.norm(x-y) for x in cx[a] for y in cx[b])),3)
        for k,mi in enumerate(self.mg):
            m=p[mi]
            for r in TRIAD: out[f'Mg{k+1}_{r}']=round(float(min(np.linalg.norm(m-x) for x in cx[r])),3)
            out[f'Mg{k+1}_minO']=round(min(out[f'Mg{k+1}_{r}'] for r in TRIAD),3)
            for ch,hi,i3 in self.dna3:
                out[f'Mg{k+1}_O3p_{ch}{hi}']=round(float(np.linalg.norm(m-p[i3])),3)
            if self.lig:
                out[f'Mg{k+1}_lig']=round(float(min(np.linalg.norm(m-p[i]) for i in self.lig)),3)
        for k,mi in enumerate(self.mg):
            m=p[mi]
            for wid,wi in self.wat:
                out[f'Mg{k+1}_W{wid}']=round(float(np.linalg.norm(m-p[wi])),3)
            coord={}
            for kind,oi in self.allO:
                if float(np.linalg.norm(m-p[oi]))<=2.60: coord[kind]=coord.get(kind,0)+1
            out[f'Mg{k+1}_nO_2.6']=int(sum(coord.values()))
            out[f'Mg{k+1}_nO_by_type']=coord
        if len(self.mg)==2:
            out['Mg1_Mg2']=round(float(np.linalg.norm(p[self.mg[0]]-p[self.mg[1]])),3)
        for r,resn in TRIAD.items():
            for j,q in enumerate(chi_atoms(resn)):
                if all((r,n) in self.idx for n in q):
                    out[f'chi{j+1}_{r}']=round(dihedral(*[p[self.idx[(r,n)]] for n in q]),1)
        return out

class MetricReporter:
    def __init__(self,geom,interval,path):
        self.g=geom; self._interval=interval; self.rows=[]; self.path=path
    def describeNextReport(self,sim):
        return {'steps':self._interval-sim.currentStep%self._interval,'periodic':None,'include':['positions']}
    def report(self,sim,state):
        m=self.g.metrics(state.getPositions())
        m['time_ps']=round(state.getTime().value_in_unit(u.picosecond),3)
        self.rows.append(m); json.dump(self.rows,open(self.path,'w'),indent=1)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pdb',required=True)
    ap.add_argument('--tag',required=True)
    ap.add_argument('--seed',type=int,required=True)
    ap.add_argument('--ps',type=float,default=20.0)
    ap.add_argument('--threads',default='2')
    ap.add_argument('--dna-free',action='store_true')
    ap.add_argument('--ligand-sdf',default=None)
    a=ap.parse_args()
    outdir=f'results/waters/{a.tag}'; os.makedirs(outdir,exist_ok=True)

    pdb=PDBFile(a.pdb)
    ffxml=['amber14/protein.ff14SB.xml','amber14/DNA.OL15.xml','amber14/tip3p.xml','implicit/obc2.xml']
    ff=ForceField(*ffxml)
    if a.ligand_sdf:
        # Build the ligand into the topology IN PROCESS from the SDF (real bond
        # orders / formal charges) instead of round-tripping through PDB, which
        # loses them and makes GAFF template matching fail.
        from openmmforcefields.generators import GAFFTemplateGenerator
        from openff.toolkit.topology import Molecule
        mol=Molecule.from_file(a.ligand_sdf)
        ltop=mol.to_topology().to_openmm()
        for r in ltop.residues(): r.name='KLQ'
        lpos=mol.conformers[0].to_openmm()
        mod=Modeller(pdb.topology,pdb.positions)
        mod.add(ltop,lpos)
        class _P: pass
        pdb=_P(); pdb.topology=mod.topology; pdb.positions=mod.positions
        gaff=GAFFTemplateGenerator(molecules=mol,forcefield='gaff-2.11',
                                   cache='data/vdna/gaff_klq_cache.json')
        ff.registerTemplateGenerator(gaff.generator)
    system=ff.createSystem(pdb.topology,nonbondedMethod=CutoffNonPeriodic,
        nonbondedCutoff=1.2*u.nanometer,constraints=HBonds,hydrogenMass=2.0*u.amu,
        soluteDielectric=1.0,solventDielectric=78.5)
    geom=Geom(pdb.topology)

    bb={'N','CA','C','O'}
    rest=CustomExternalForce('k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
    rest.addPerParticleParameter('k')
    for p in ('x0','y0','z0'): rest.addPerParticleParameter(p)
    k_bb=10.0*u.kilocalorie_per_mole/u.angstrom**2
    nbb=ndna=0
    for at in pdb.topology.atoms():
        pos=pdb.positions[at.index]; rn=at.residue.name
        if rn in ('MG','HOH','WAT','KLQ','UNL','LIG'): continue
        if rn in DNARES:
            if (not a.dna_free) and at.name in DNABB:
                rest.addParticle(at.index,[k_bb,*pos]); ndna+=1
            continue
        try: ri=int(at.residue.id)
        except ValueError: ri=-1
        if at.name in bb and not (143<=ri<=148):
            rest.addParticle(at.index,[k_bb,*pos]); nbb+=1
    system.addForce(rest)
    print(f'[{a.tag}] restrained protein bb={nbb} dna bb={ndna} atoms={system.getNumParticles()}',flush=True)

    integ=LangevinMiddleIntegrator(300*u.kelvin,1/u.picosecond,0.004*u.picoseconds)
    integ.setRandomNumberSeed(a.seed)
    sim=Simulation(pdb.topology,system,integ,Platform.getPlatformByName('CPU'),{'Threads':a.threads})
    sim.context.setPositions(pdb.positions)

    rec={'tag':a.tag,'pdb_in':a.pdb,'seed':a.seed,'ps':a.ps,'dna_free':a.dna_free,
         'ligand':a.ligand_sdf,'ff':ffxml,'n_atoms':system.getNumParticles(),
         'n_restrained_protein_bb':nbb,'n_restrained_dna_bb':ndna}
    rec['metrics_start']=geom.metrics(pdb.positions)
    sim.minimizeEnergy(tolerance=5*u.kilojoule_per_mole/u.nanometer,maxIterations=2000)
    st=sim.context.getState(getPositions=True,getEnergy=True)
    rec['E_after_min_kJ']=round(st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole),1)
    rec['metrics_after_min']=geom.metrics(st.getPositions())
    PDBFile.writeFile(pdb.topology,st.getPositions(),open(f'{outdir}/min0.pdb','w'),keepIds=True)
    json.dump(rec,open(f'{outdir}/summary.json','w'),indent=1)
    print(f'[{a.tag}] min done E={rec["E_after_min_kJ"]} d118_154={rec["metrics_after_min"]["d_118_154"]}',flush=True)

    sim.context.setVelocitiesToTemperature(300*u.kelvin,a.seed)
    mr=MetricReporter(geom,500,f'{outdir}/traj_metrics.json')
    sim.reporters.append(mr)
    sim.reporters.append(StateDataReporter(f'{outdir}/md.log',2500,step=True,time=True,
        potentialEnergy=True,temperature=True,speed=True))
    sim.step(int(a.ps/0.004))
    st=sim.context.getState(getPositions=True,getEnergy=True)
    rec['metrics_end_md']=geom.metrics(st.getPositions())
    PDBFile.writeFile(pdb.topology,st.getPositions(),open(f'{outdir}/md_final.pdb','w'),keepIds=True)
    sim.minimizeEnergy(tolerance=5*u.kilojoule_per_mole/u.nanometer,maxIterations=2000)
    st=sim.context.getState(getPositions=True,getEnergy=True)
    rec['E_after_quench_kJ']=round(st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole),1)
    rec['metrics_quench']=geom.metrics(st.getPositions())
    PDBFile.writeFile(pdb.topology,st.getPositions(),open(f'{outdir}/quench.pdb','w'),keepIds=True)
    rec['traj_metrics']=mr.rows
    json.dump(rec,open(f'{outdir}/summary.json','w'),indent=1)
    print(f'[{a.tag}] DONE quench d118_154={rec["metrics_quench"]["d_118_154"]}',flush=True)

main()
