"""2026-12-02: pdbfixer prep for the CRYSTAL-backbone restraint-release test.
Same recipe as integrase_model/scripts/prep_release.py (Nov 25), but the inputs are
the real 4PA1 crystal structures: the Dec-1 holo-refined crystal and the apo crystal."""
from pdbfixer import PDBFixer
from openmm.app import PDBFile, Modeller
import os
os.makedirs('results/release', exist_ok=True)

def build(protein_pdb, out_pdb, with_mg=True):
    fixer = PDBFixer(filename=protein_pdb)
    fixer.findMissingResidues(); fixer.missingResidues = {}
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(False)
    fixer.findMissingAtoms(); fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    mod = Modeller(fixer.topology, fixer.positions)
    if with_mg:
        mg = PDBFile('/workspace/molmodel/integrase_model/data/MG_from_6PUW_chainA.pdb')
        mod.add(mg.topology, mg.positions)
    with open(out_pdb,'w') as fh:
        PDBFile.writeFile(mod.topology, mod.positions, fh, keepIds=True)
    print(out_pdb, mod.topology.getNumAtoms(), 'atoms')

build('results/holo/4PA1_holo_refined.pdb','results/release/prep_xholo_mg.pdb',True)
build('results/holo/4PA1_holo_refined.pdb','results/release/prep_xholo_nomg.pdb',False)
build('data/4PA1_aligned6PUW.pdb','results/release/prep_xapo_mg.pdb',True)
