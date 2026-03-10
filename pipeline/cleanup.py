"""Structure cleanup — PDBFixer (add H, fix residues, pH 7.4)."""

from __future__ import annotations

from pathlib import Path

from pdbfixer import PDBFixer
from openmm.app import PDBFile


def cleanup_structure(
    input_path: str | Path,
    output_path: str | Path,
    ph: float = 7.4,
) -> Path:
    """Clean up a PDB/CIF structure using PDBFixer.

    - Finds and replaces nonstandard residues
    - Finds and adds missing residues/atoms
    - Adds hydrogens at the specified pH
    - Adds solvent (water box) is NOT done here — that's in assemble.py

    Args:
        input_path: Path to input .pdb or .cif file.
        output_path: Path to write cleaned .pdb file.
        ph: pH for protonation (default 7.4).

    Returns:
        Path to the cleaned PDB file.
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fixer = PDBFixer(filename=str(input_path))
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)

    with open(output_path, "w") as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f)

    return output_path
