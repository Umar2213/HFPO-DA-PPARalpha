import sys
from pdbfixer import PDBFixer
from openmm.app import PDBFile
p = sys.argv[1]
fx = PDBFixer(filename=p)
fx.findMissingResidues(); fx.missingResidues = {}     # don't add flanking residues
fx.findNonstandardResidues(); fx.replaceNonstandardResidues()
fx.removeHeterogens(False)                            # protein only
fx.findMissingAtoms(); fx.addMissingAtoms()           # rebuild missing HEAVY atoms
with open(p, "w") as fh:
    PDBFile.writeFile(fx.topology, fx.positions, fh, keepIds=True)
print("   missing heavy atoms rebuilt (pdbfixer):", p)
