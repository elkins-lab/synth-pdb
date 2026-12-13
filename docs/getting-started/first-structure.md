# Your First Structure

This page walks you through the complete workflow for generating, validating, and visualising your first protein structure with `synth-pdb` — from a single command to an interactive 3D view in your browser.

## Prerequisites

Make sure `synth-pdb` is installed:

```bash
pip install synth-pdb
```

For energy minimization you also need OpenMM:

```bash
pip install synth-pdb[physics]
```

---

## Step 1: Generate a Structure

The quickest way to create a structure is by specifying a **sequence** and a **conformation**:

=== "Alpha Helix"

    ```bash
    synth-pdb --sequence "LKELEKELEKELEKEL" --conformation alpha --output helix.pdb
    ```

=== "Beta Sheet"

    ```bash
    synth-pdb --sequence "VTVTVTVTVTVTVT" --conformation beta --output sheet.pdb
    ```

=== "Random Length"

    ```bash
    synth-pdb --length 30 --conformation random --output random.pdb
    ```

The output is a full-atom PDB file with backbone + side-chain heavy atoms and hydrogens.

---

## Step 2: Visualise in Your Browser

Add `--visualize` to open an interactive 3D view immediately after generation:

```bash
synth-pdb --sequence "LKELEKELEKELEKEL" --conformation alpha --visualize
```

This launches a **3Dmol.js** viewer in your default browser (cartoon / spectrum by default; you can change style and color in the page controls).

### Optional: view a PDB you already have

If you already saved `helix.pdb` (or any experimental PDB), you do not need to regenerate—open it with the Python viewer API:

```python
from pathlib import Path
from synth_pdb.viewer import view_structure_in_browser

view_structure_in_browser(Path("helix.pdb").read_text(), filename="helix.pdb")
```

Dedicated guide: [View an Existing PDB](view-existing-pdb.md).

---

## Step 3: Validate the Structure

`synth-pdb` runs validation automatically and prints a report. To see a detailed quality report:

```bash
synth-pdb --sequence "LKELEKELEKELEKEL" --conformation alpha --output helix.pdb --validate
```

The report checks:

| Check | What it validates |
|-------|------------------|
| **Bond lengths** | Engh & Huber Z-scores vs. ideal geometry |
| **Ramachandran** | φ/ψ angles on MolProbity's Top8000 contours |
| **Rotamers** | Side-chain χ angles on MolProbity's Top8000 rotamer contours |
| **Steric clashes** | van der Waals overlap between non-bonded atoms |
| **Planarity** | Peptide ω angle deviation |

---

## Step 4: Energy Minimization (Optional)

For physically refined coordinates, add `--minimize`:

```bash
synth-pdb --sequence "LKELEKELEKELEKEL" --conformation alpha \
  --minimize --output helix_minimized.pdb
```

This runs **OpenMM L-BFGS minimization** with implicit OBC2 solvent and the AMBER force field. Typical runtime: 1–5 seconds on CPU.

---

## Step 5: Use the Python API

Everything available on the CLI is also accessible from Python. The public helpers are `generate_pdb_content` (or `PeptideGenerator`) and `PDBValidator`:

```python
from synth_pdb.generator import generate_pdb_content
from synth_pdb.validator import PDBValidator
from synth_pdb.viewer import view_structure_in_browser

# Generate (optionally with OpenMM minimization)
pdb_text = generate_pdb_content(
    sequence_str="LKELEKELEKELEKEL",
    conformation="alpha",
    minimize_energy=True,
)

# Validate
validator = PDBValidator(pdb_text)
validator.validate_all()
for violation in validator.get_violations():
    print(violation)

# Optional: open the same coordinates in the browser viewer
view_structure_in_browser(pdb_text, filename="helix.pdb")
```

---

## What's in the PDB File?

```text
ATOM      1  N   LEU A   1       2.345   1.234   0.000  1.00 15.23           N
ATOM      2  CA  LEU A   1       3.812   1.234   0.000  1.00 15.23           C
...
```

| Column | Field | Notes |
|--------|-------|-------|
| 7–11 | Serial | Atom number |
| 13–16 | Name | Atom name (N, CA, C, O, …) |
| 18–20 | Res name | 3-letter amino acid code |
| 23–26 | Res seq | Residue number |
| 31–54 | X, Y, Z | Cartesian coordinates (Å) |
| 61–66 | B-factor | Temperature factor — proxies for local flexibility |

The **B-factor** column in `synth-pdb` output encodes a physics-derived flexibility profile: high for terminal residues and loop regions, low for the hydrophobic core.

---

## Next Steps

- [Quick Start](quickstart.md) — more examples in 5 minutes
- [View an Existing PDB](view-existing-pdb.md) — use the viewer without generating
- [CLI Reference](../guides/cli-reference.md) — all command-line options
- [Documentation Map](../documentation-map.md) — find every topic in the docs
- [Interactive Tutorials](../tutorials/virtual_nmr_spectrometer.ipynb) — open in Google Colab
- [API Reference](../api/overview.md) — Python API documentation
