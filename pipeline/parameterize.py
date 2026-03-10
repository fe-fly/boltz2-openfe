"""Protein + ligand parameterization.

Protein: tleap (ff14SB) → AMBER .prmtop/.inpcrd
Ligand:  antechamber → GAFF2 → ACPYPE → GROMACS .itp/.gro
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path


def parameterize_protein(
    pdb_path: str | Path,
    output_dir: str | Path,
    engine: str = "amber",
) -> dict[str, Path]:
    """Parameterize protein with tleap using ff14SB.

    Returns dict with paths to generated topology/coordinate files.
    """
    pdb_path = Path(pdb_path).resolve()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    prmtop = output_dir / "protein.prmtop"
    inpcrd = output_dir / "protein.inpcrd"

    tleap_input = f"""source leaprc.protein.ff14SB
source leaprc.water.tip3p
mol = loadpdb {pdb_path}
saveamberparm mol {prmtop} {inpcrd}
quit
"""
    tleap_file = output_dir / "tleap.in"
    tleap_file.write_text(tleap_input)

    tleap_bin = _find_tool("tleap")
    result = subprocess.run(
        [tleap_bin, "-f", str(tleap_file)],
        capture_output=True,
        text=True,
        cwd=str(output_dir),
    )
    if not prmtop.exists():
        raise RuntimeError(
            f"tleap failed to produce {prmtop}.\n"
            f"stdout: {result.stdout}\nstderr: {result.stderr}"
        )

    return {"prmtop": prmtop, "inpcrd": inpcrd}


def parameterize_ligand(
    ligand_pdb: str | Path,
    output_dir: str | Path,
    charge_method: str = "bcc",
    net_charge: int = 0,
) -> dict[str, Path]:
    """Parameterize ligand: antechamber → GAFF2 → ACPYPE → GROMACS files.

    Returns dict with paths to generated files (.itp, .gro, .mol2, etc.).
    """
    ligand_pdb = Path(ligand_pdb).resolve()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: antechamber — assign atom types with GAFF2
    mol2_path = output_dir / "ligand.mol2"
    antechamber_bin = _find_tool("antechamber")
    subprocess.run(
        [
            antechamber_bin,
            "-i", str(ligand_pdb),
            "-fi", "pdb",
            "-o", str(mol2_path),
            "-fo", "mol2",
            "-c", charge_method,
            "-nc", str(net_charge),
            "-at", "gaff2",
            "-s", "2",
        ],
        capture_output=True,
        text=True,
        cwd=str(output_dir),
    )
    if not mol2_path.exists():
        raise RuntimeError(f"antechamber failed to produce {mol2_path}")

    # Step 2: parmchk2 — generate missing parameters
    frcmod_path = output_dir / "ligand.frcmod"
    parmchk_bin = _find_tool("parmchk2")
    subprocess.run(
        [parmchk_bin, "-i", str(mol2_path), "-f", "mol2", "-o", str(frcmod_path), "-s", "gaff2"],
        capture_output=True,
        text=True,
        cwd=str(output_dir),
    )

    # Step 3: ACPYPE — convert to GROMACS format
    acpype_bin = _find_tool("acpype")
    subprocess.run(
        [
            acpype_bin,
            "-i", str(mol2_path),
            "-n", str(net_charge),
            "-a", "gaff2",
        ],
        capture_output=True,
        text=True,
        cwd=str(output_dir),
    )

    # Find ACPYPE output directory
    acpype_dirs = list(output_dir.glob("ligand.acpype"))
    if not acpype_dirs:
        # ACPYPE may name the dir differently
        acpype_dirs = [d for d in output_dir.iterdir() if d.is_dir() and "acpype" in d.name.lower()]

    results = {"mol2": mol2_path, "frcmod": frcmod_path}
    if acpype_dirs:
        adir = acpype_dirs[0]
        for suffix in (".itp", ".gro", ".top"):
            matches = list(adir.glob(f"*{suffix}"))
            if matches:
                dest = output_dir / f"ligand{suffix}"
                shutil.copy2(matches[0], dest)
                results[suffix.lstrip(".")] = dest

    return results


def _find_tool(name: str) -> str:
    """Find an AmberTools/ACPYPE binary, checking conda envs."""
    # Check common conda env locations
    search_paths = [
        Path.home() / "miniforge3" / "envs" / "AmberTools25" / "bin" / name,
        Path.home() / "miniforge3" / "envs" / "openmm" / "bin" / name,
        Path.home() / "miniforge3" / "bin" / name,
    ]
    for p in search_paths:
        if p.exists():
            return str(p)

    # Fall back to PATH
    which = shutil.which(name)
    if which:
        return which

    raise FileNotFoundError(
        f"Tool '{name}' not found. Install AmberTools/ACPYPE in a conda environment."
    )
