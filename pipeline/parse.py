"""Input parsing — accept .cif (Boltz-2) or .pdb (ColabFold/PDBFixer output)."""

from __future__ import annotations

import os
from pathlib import Path

from openmm.app import PDBFile, PDBxFile


def parse_structure(input_path: str | Path) -> tuple:
    """Parse a .cif or .pdb file and return (topology, positions, file_format).

    Returns:
        tuple: (topology, positions, format_str) where format_str is 'cif' or 'pdb'.
    """
    input_path = Path(input_path)
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    ext = input_path.suffix.lower()
    if ext == ".cif":
        structure = PDBxFile(str(input_path))
        return structure.topology, structure.positions, "cif"
    elif ext == ".pdb":
        structure = PDBFile(str(input_path))
        return structure.topology, structure.positions, "pdb"
    else:
        raise ValueError(f"Unsupported file format '{ext}'. Use .cif or .pdb")
