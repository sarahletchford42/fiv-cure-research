"""2026-11-25 (release test) prep: build OpenMM-ready PDBs for the holo and apo
FIV IN CCD models, each with the two 6PUW Mg2+ as a separate chain."""
import sys
from pdbfixer import PDBFixer
from openmm.app import PDBFile, Modeller, ForceField
import openmm.unit as u

def build(protein_pdb, out_pdb, with_mg=True):
    fixer = PDBFixer(filename=protein_pdb)
    fixer.findMissingResidues(); fixer.missingResidues = {}
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms(); fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    mod = Modeller(fixer.topology, fixer.positions)
    if with_mg:
        mg = PDBFile('data/MG_from_6PUW_chainA.pdb')
        mod.add(mg.topology, mg.positions)
    with open(out_pdb,'w') as fh:
        PDBFile.writeFile(mod.topology, mod.positions, fh, keepIds=True)
    print(out_pdb, mod.topology.getNumAtoms(), 'atoms')

build('results/holo/FIV_CCD_holo_refined.pdb','results/release/prep_holo_mg.pdb',True)
build('results/holo/FIV_CCD_holo_refined.pdb','results/release/prep_holo_nomg.pdb',False)
build('data/FIV_CCD_aligned6PUW.pdb','results/release/prep_apo_mg.pdb',True)
