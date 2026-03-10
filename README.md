# Boltz-2 / ColabFold → OpenFE Prep Pipeline

CLI pipeline that takes a Boltz-2 or ColabFold output structure and prepares it for OpenFE RBFE/ABFE calculations.

## Pipeline Stages

1. **Parse input** — accept `.cif` (Boltz-2) or `.pdb` (ColabFold/PDBFixer output)
2. **Structure cleanup** — PDBFixer (add H, fix residues, pH 7.4)
3. **Ligand extraction** — detect and extract small-molecule ligand using RDKit
4. **Protein parameterization** — tleap (ff14SB) → AMBER `.prmtop`/`.inpcrd`
5. **Ligand parameterization** — antechamber → GAFF2 → ACPYPE → GROMACS `.itp`/`.gro`
6. **OpenFE system assembly** — build `ChemicalSystem` with protein + ligand + solvent
7. **Output manifest** — JSON with paths to all generated files

## Usage

```bash
python prep.py input.cif --ligand LIG --output prep_output/ --engine amber
python prep.py input.pdb --output prep_output/ --engine gromacs
```

## Options

| Flag        | Default       | Description                          |
|-------------|---------------|--------------------------------------|
| `--ligand`  | None          | Ligand residue name (e.g. `LIG`)     |
| `--output`  | `prep_output` | Output directory                     |
| `--engine`  | `amber`       | Target MD engine (`amber`/`gromacs`) |
| `--ph`      | `7.4`         | pH for protonation                   |
| `--charge`  | `0`           | Net charge of ligand                 |

## Setup

```bash
conda env create -f environment.yml
conda activate boltz2-openfe
```

## Tests

```bash
pytest tests/ -v
```
