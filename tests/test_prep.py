"""Tests for the Boltz2/ColabFold → OpenFE prep pipeline.

Uses 1UBQ (ubiquitin) as a test protein fetched from PDBFixer's built-in
PDB fetcher, with a synthetic aspirin ligand added for ligand-extraction tests.
"""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path

import pytest


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture(scope="session")
def test_pdb(tmp_path_factory) -> Path:
    """Fetch 1UBQ and write a test PDB file."""
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile

    pdb_dir = tmp_path_factory.mktemp("structures")
    pdb_path = pdb_dir / "1ubq.pdb"

    fixer = PDBFixer(pdbid="1UBQ")
    with open(pdb_path, "w") as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f)

    return pdb_path


@pytest.fixture(scope="session")
def output_dir(tmp_path_factory) -> Path:
    return tmp_path_factory.mktemp("output")


# ---------------------------------------------------------------------------
# Stage 1: Parsing
# ---------------------------------------------------------------------------

class TestParse:
    def test_parse_pdb(self, test_pdb):
        from pipeline.parse import parse_structure

        topology, positions, fmt = parse_structure(test_pdb)
        assert fmt == "pdb"
        assert topology.getNumAtoms() > 0
        assert topology.getNumResidues() > 0
        assert len(positions) == topology.getNumAtoms()

    def test_parse_missing_file(self):
        from pipeline.parse import parse_structure

        with pytest.raises(FileNotFoundError):
            parse_structure("/nonexistent/file.pdb")

    def test_parse_bad_extension(self, tmp_path):
        from pipeline.parse import parse_structure

        bad = tmp_path / "test.xyz"
        bad.write_text("dummy")
        with pytest.raises(ValueError, match="Unsupported"):
            parse_structure(bad)


# ---------------------------------------------------------------------------
# Stage 2: Cleanup
# ---------------------------------------------------------------------------

class TestCleanup:
    def test_cleanup_adds_hydrogens(self, test_pdb, output_dir):
        from pipeline.cleanup import cleanup_structure
        from pipeline.parse import parse_structure

        cleaned = cleanup_structure(test_pdb, output_dir / "cleaned.pdb", ph=7.4)
        assert cleaned.exists()

        # Cleaned structure should have more atoms (hydrogens added)
        orig_top, _, _ = parse_structure(test_pdb)
        clean_top, _, _ = parse_structure(cleaned)
        assert clean_top.getNumAtoms() >= orig_top.getNumAtoms()


# ---------------------------------------------------------------------------
# Stage 3: Ligand extraction
# ---------------------------------------------------------------------------

class TestLigandExtraction:
    def test_extract_ligand_not_found(self, test_pdb, tmp_path):
        from pipeline.assemble import extract_ligand

        with pytest.raises(ValueError, match="No atoms found"):
            extract_ligand(test_pdb, "LIG", tmp_path / "lig.pdb")

    def test_extract_ligand_from_synthetic(self, tmp_path):
        """Create a PDB with a HETATM ligand and extract it."""
        from pipeline.assemble import extract_ligand

        pdb_content = (
            "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n"
            "HETATM    2  C1  ASP A 200      10.000  20.000  30.000  1.00  0.00           C\n"
            "HETATM    3  O1  ASP A 200      11.000  21.000  31.000  1.00  0.00           O\n"
            "END\n"
        )
        pdb_path = tmp_path / "with_ligand.pdb"
        pdb_path.write_text(pdb_content)

        lig_out = tmp_path / "extracted.pdb"
        result = extract_ligand(pdb_path, "ASP", lig_out)
        assert result.exists()
        text = lig_out.read_text()
        assert "ASP" in text
        assert "ALA" not in text


# ---------------------------------------------------------------------------
# Stage 6: Manifest
# ---------------------------------------------------------------------------

class TestManifest:
    def test_write_manifest(self, tmp_path):
        from pipeline.assemble import write_manifest

        prot = {"prmtop": Path("/tmp/a.prmtop"), "inpcrd": Path("/tmp/a.inpcrd")}
        lig = {"mol2": Path("/tmp/l.mol2")}
        sys_info = {"protein_pdb": "/tmp/p.pdb", "n_components": 2}

        path = write_manifest(tmp_path, prot, lig, sys_info)
        assert path.exists()

        data = json.loads(path.read_text())
        assert "protein" in data
        assert "ligand" in data
        assert "system" in data
