#!/usr/bin/env python
"""Boltz-2 / ColabFold → OpenFE prep pipeline.

Takes a Boltz-2 (.cif) or ColabFold (.pdb) output structure and prepares it
for OpenFE RBFE/ABFE calculations.

Usage:
    python prep.py input.cif --ligand LIG --output prep_output/ --engine amber
    python prep.py input.pdb --output prep_output/ --engine gromacs
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from pipeline.parse import parse_structure
from pipeline.cleanup import cleanup_structure
from pipeline.parameterize import parameterize_protein, parameterize_ligand
from pipeline.assemble import extract_ligand, assemble_openfe_system, write_manifest


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Prepare Boltz-2/ColabFold structures for OpenFE calculations."
    )
    parser.add_argument("input", help="Input structure file (.cif or .pdb)")
    parser.add_argument("--ligand", default=None, help="Ligand residue name (e.g. LIG)")
    parser.add_argument("--output", default="prep_output", help="Output directory")
    parser.add_argument(
        "--engine",
        choices=["amber", "gromacs"],
        default="amber",
        help="Target MD engine (default: amber)",
    )
    parser.add_argument("--ph", type=float, default=7.4, help="pH for protonation (default: 7.4)")
    parser.add_argument("--charge", type=int, default=0, help="Net charge of ligand (default: 0)")

    args = parser.parse_args(argv)
    input_path = Path(args.input)
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"[1/6] Parsing input: {input_path}")
    topology, positions, fmt = parse_structure(input_path)
    print(f"       Format: {fmt}, chains: {topology.getNumChains()}, "
          f"residues: {topology.getNumResidues()}, atoms: {topology.getNumAtoms()}")

    print(f"[2/6] Structure cleanup (pH {args.ph})")
    cleaned_pdb = output_dir / "cleaned.pdb"
    cleanup_structure(input_path, cleaned_pdb, ph=args.ph)
    print(f"       Written: {cleaned_pdb}")

    ligand_files = None
    ligand_pdb = None
    if args.ligand:
        print(f"[3/6] Extracting ligand '{args.ligand}'")
        ligand_pdb = output_dir / "ligand.pdb"
        extract_ligand(cleaned_pdb, args.ligand, ligand_pdb)
        print(f"       Written: {ligand_pdb}")
    else:
        print("[3/6] No ligand specified, skipping extraction")

    print(f"[4/6] Protein parameterization (ff14SB, engine={args.engine})")
    protein_dir = output_dir / "protein"
    protein_files = parameterize_protein(cleaned_pdb, protein_dir, engine=args.engine)
    print(f"       Generated: {', '.join(str(p.name) for p in protein_files.values())}")

    if ligand_pdb:
        print(f"[5/6] Ligand parameterization (GAFF2 → ACPYPE)")
        ligand_dir = output_dir / "ligand"
        ligand_files = parameterize_ligand(
            ligand_pdb, ligand_dir, net_charge=args.charge
        )
        print(f"       Generated: {', '.join(str(p.name) for p in ligand_files.values() if isinstance(p, Path))}")
    else:
        print("[5/6] No ligand, skipping parameterization")

    print("[6/6] OpenFE system assembly")
    system_info = assemble_openfe_system(
        cleaned_pdb,
        ligand_sdf=ligand_pdb if ligand_pdb else None,
        output_dir=output_dir,
    )
    print(f"       Components: {system_info['n_components']}")

    manifest_path = write_manifest(
        output_dir,
        protein_files=protein_files,
        ligand_files=ligand_files if ligand_files else {},
        system_info=system_info,
    )
    print(f"\nManifest written: {manifest_path}")
    print("Done!")


if __name__ == "__main__":
    main()
