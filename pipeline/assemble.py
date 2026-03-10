"""OpenFE system assembly — build components for RBFE/ABFE calculations."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from rdkit import Chem


def extract_ligand(
    pdb_path: str | Path,
    ligand_name: str,
    output_path: str | Path,
) -> Path:
    """Extract a ligand from a PDB file by residue name.

    Uses RDKit to read the PDB, find atoms matching the ligand residue name,
    and write them to a separate PDB file.

    Args:
        pdb_path: Path to the input PDB file.
        ligand_name: 3-letter residue name of the ligand (e.g. 'LIG').
        output_path: Path to write the extracted ligand PDB.

    Returns:
        Path to the extracted ligand PDB file.
    """
    pdb_path = Path(pdb_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Read the PDB and find ligand atoms by residue name
    lines = pdb_path.read_text().splitlines()
    ligand_lines = []
    for line in lines:
        if line.startswith(("HETATM", "ATOM  ")):
            resname = line[17:20].strip()
            if resname == ligand_name:
                ligand_lines.append(line)

    if not ligand_lines:
        raise ValueError(
            f"No atoms found with residue name '{ligand_name}' in {pdb_path}"
        )

    with open(output_path, "w") as f:
        for line in ligand_lines:
            f.write(line + "\n")
        f.write("END\n")

    return output_path


def assemble_openfe_system(
    protein_pdb: str | Path,
    ligand_sdf: str | Path | None = None,
    output_dir: str | Path = ".",
) -> dict[str, Any]:
    """Assemble an OpenFE-compatible system from protein and optional ligand.

    Creates ProteinComponent and optionally SmallMoleculeComponent,
    combines them into a ChemicalSystem with solvent.

    Args:
        protein_pdb: Path to cleaned protein PDB.
        ligand_sdf: Path to ligand SDF/MOL file (optional).
        output_dir: Directory to write output files.

    Returns:
        Dict with component info and file paths.
    """
    import openfe

    protein_pdb = Path(protein_pdb)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Build protein component
    protein = openfe.ProteinComponent.from_pdb_file(str(protein_pdb))

    components: dict[str, Any] = {"protein": protein}
    component_info: dict[str, Any] = {
        "protein_pdb": str(protein_pdb),
    }

    # Build ligand component if provided
    if ligand_sdf is not None:
        ligand_sdf = Path(ligand_sdf)
        rdmol = Chem.MolFromMolFile(str(ligand_sdf), removeHs=False)
        if rdmol is None:
            # Try PDB format
            rdmol = Chem.MolFromPDBFile(str(ligand_sdf), removeHs=False)
        if rdmol is None:
            raise ValueError(f"Could not parse ligand file: {ligand_sdf}")

        ligand = openfe.SmallMoleculeComponent(rdmol)
        components["ligand"] = ligand
        component_info["ligand_sdf"] = str(ligand_sdf)

    # Build solvent component
    solvent = openfe.SolventComponent()
    components["solvent"] = solvent

    # Build chemical system
    system = openfe.ChemicalSystem(components)

    # Serialize the system
    system_json = output_dir / "chemical_system.json"
    system_json.write_text(system.to_dict().__repr__())

    component_info["chemical_system"] = str(system_json)
    component_info["n_components"] = len(components)

    return component_info


def write_manifest(
    output_dir: str | Path,
    protein_files: dict,
    ligand_files: dict | None,
    system_info: dict,
) -> Path:
    """Write a JSON manifest with paths to all generated files.

    Args:
        output_dir: Output directory.
        protein_files: Dict of protein parameterization outputs.
        ligand_files: Dict of ligand parameterization outputs (or None).
        system_info: Dict from assemble_openfe_system.

    Returns:
        Path to the manifest JSON file.
    """
    output_dir = Path(output_dir)
    manifest = {
        "protein": {k: str(v) for k, v in protein_files.items()},
        "system": {k: str(v) if isinstance(v, Path) else v for k, v in system_info.items()},
    }
    if ligand_files:
        manifest["ligand"] = {k: str(v) for k, v in ligand_files.items()}

    manifest_path = output_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2))
    return manifest_path
