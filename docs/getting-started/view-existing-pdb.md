# View an Existing PDB File

`synth-pdb` includes a browser-based 3D viewer (3Dmol.js). You can use it **without generating a new structure**—for example to inspect an experimental PDB, a previously written synthetic file, or any PDB string you already have in memory.

This page is the dedicated walkthrough for that workflow. Related material also appears in:

- [Interactive Visualization](../visualization.md) — styles, controls, NOE cylinders, generate-and-view recipes
- [Visualization Examples](../examples/visualization.md) — PyMOL scripts, solvent, contact maps
- [Viewer API](../api/viewer.md) — Python reference for `view_structure_in_browser`

---

## Why this matters

Many users first meet `synth-pdb` as a **generator**. The same viewer is also a lightweight **PDB viewer**: load coordinates → open an interactive HTML page in your default browser. That is useful when you want to:

1. Inspect a file you already saved (`helix.pdb`, a decoy, a minimized model).
2. Browse sample structures shipped with the repo (e.g. ubiquitin `examples/1UBQ.pdb`).
3. Compare experimental vs synthetic coordinates side by side (open two viewer windows).
4. Teach structure without requiring PyMOL or a Jupyter notebook.

!!! tip "No CLI `--mode view` yet"
    Viewing an arbitrary file is currently done from **Python** (or after generation via `--visualize`). A dedicated CLI view mode may be added later; the Python API below is the supported path today.

---

## Minimal example (any PDB on disk)

```python
from pathlib import Path
from synth_pdb.viewer import view_structure_in_browser

# Experimental ubiquitin (shipped under examples/) — or any path you choose
pdb_path = Path("examples/1UBQ.pdb")
pdb_text = pdb_path.read_text()

view_structure_in_browser(
    pdb_text,
    filename=pdb_path.name,
    style="cartoon",
    color="spectrum",
)
```

This will:

1. Embed the PDB into a temporary HTML page with 3Dmol.js.
2. Open that page in your default web browser.
3. Let you rotate, zoom, pan, and change style/color from the on-page controls.

---

## Runnable script in the repo

A ready-to-run script lives at [`examples/view_existing_pdb.py`](https://github.com/elkins-lab/synth-pdb/blob/master/examples/view_existing_pdb.py):

```bash
# From the repository root (after: pip install -e .)
python examples/view_existing_pdb.py
python examples/view_existing_pdb.py examples/1D3Z.pdb --style stick --color element
```

---

## Generate once, view again later

Generation and viewing are independent steps. You can save a PDB with the CLI, then reopen it with the viewer API:

```bash
synth-pdb --sequence "LKELEKELEKELEKEL" --conformation alpha --output helix.pdb
```

```python
from pathlib import Path
from synth_pdb.viewer import view_structure_in_browser

view_structure_in_browser(Path("helix.pdb").read_text(), filename="helix.pdb")
```

Equivalent one-shot generate-and-view (no intermediate file required):

```bash
synth-pdb --sequence "LKELEKELEKELEKEL" --conformation alpha --visualize
```

---

## Optional: styles, colors, and hydrogen bonds

`view_structure_in_browser` accepts the same initial style/color vocabulary as the interactive controls:

| Argument | Useful values | Typical use |
|----------|---------------|-------------|
| `style` | `cartoon`, `stick`, `sphere`, `line` | Fold overview vs chemistry vs packing |
| `color` | `spectrum`, `chain`, `ss`, `element` | N→C rainbow, chain ID, secondary structure, CPK |
| `show_hbonds` | `True` / `False` | Backbone H-bonds as dashed lines |
| `restraints` | list of restraint dicts | NOE cylinders (usually from NEF generation) |
| `highlights` | list of highlight specs | PTMs / special sites |

Example — stick representation with element coloring (good for looking at a zinc site or disulfide):

```python
from pathlib import Path
from synth_pdb.viewer import view_structure_in_browser

view_structure_in_browser(
    Path("examples/1UBQ.pdb").read_text(),
    filename="1UBQ.pdb",
    style="stick",
    color="element",
    show_hbonds=True,
)
```

---

## Sample PDBs included with the repository

These files under `examples/` are convenient for viewer-only demos and teaching:

| File | Notes |
|------|--------|
| `1UBQ.pdb` | Ubiquitin (classic fold demo) |
| `1D3Z.pdb` | Ubiquitin NMR ensemble-related teaching structure |
| `1PIT.pdb`, `2KCU.pdb`, `3E0H.pdb`, `5PTI.pdb` | Additional sample coordinates |

---

## Related workflows

- **NOE cylinders after generation**: `synth-pdb --length 20 --minimize --gen-nef --visualize` — see [Interactive Visualization](../visualization.md#nmr-restraints-noes)
- **PyMOL restraint scripts** from an existing PDB + NEF: [Visualization Examples](../examples/visualization.md#2-pymol-scripting)
- **Streamlit GUI** (`streamlit_app.py`): generate structures and embed the same HTML viewer in a local web UI — launch with `streamlit run streamlit_app.py` from the repo root after installing Streamlit
