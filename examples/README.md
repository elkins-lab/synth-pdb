# Examples

This directory holds **canonical** interactive tutorials, sample PDB/BMRB files, and small helper scripts. MkDocs pages under `docs/tutorials/` are **symlinks** here (see `GEMINI.md`); always link to `examples/…` in READMEs and Colab badges.

## Quick paths

| Goal | Start here |
|------|------------|
| **View an existing PDB** (no generation) | [`view_existing_pdb.py`](view_existing_pdb.py) — see also [docs: View an Existing PDB](../docs/getting-started/view-existing-pdb.md) |
| Interactive Colab / Jupyter labs | [`interactive_tutorials/`](interactive_tutorials/) |
| ML datasets, decoys, PLMs | [`ml_integration/`](ml_integration/) |
| Zero-copy JAX / PyTorch / MLX handover | [`ml_loading/`](ml_loading/) |
| Sample coordinates for demos | `1UBQ.pdb`, `1D3Z.pdb`, `1PIT.pdb`, `2KCU.pdb`, `3E0H.pdb`, `5PTI.pdb` |

## Viewer-only (PDB as a viewer)

```bash
# From the repository root
python examples/view_existing_pdb.py
python examples/view_existing_pdb.py examples/1UBQ.pdb --style stick --color element
```

Equivalent Python:

```python
from pathlib import Path
from synth_pdb.viewer import view_structure_in_browser

view_structure_in_browser(Path("examples/1UBQ.pdb").read_text(), filename="1UBQ.pdb")
```

## Helper scripts (repo root `examples/*.py`)

| Script | Purpose |
|--------|---------|
| `view_existing_pdb.py` | Open any PDB in the browser 3Dmol viewer |
| `generate_egf.py` | EGF-inspired structure generation demo |
| `demo_force_ssbond.py` | Disulfide / SSBOND demonstration |
| `measure_ssbond_probability.py` | SSBOND frequency measurement helper |
| `test_steering.py` | Steering / restraint-related demo |
| `analyze_distance_distribution.py` | Distance distribution analysis |
| `validate_pre_pro_energy.py` | Pre-proline energy check |
| `parse_test.py` | Parsing smoke test |

## Tutorial folders

### `interactive_tutorials/`

Biophysics, NMR validation, dynamics, formats, quality dashboards, and related labs. Full catalog with Colab badges: root [`README.md`](../README.md) and [`docs/index.md`](../docs/index.md).

### `ml_integration/`

Dataset factory, hard decoys, orientograms, PLM embeddings, drug-discovery pipeline, contact-map / fitness-landscape explorers, etc.

### `ml_loading/`

Framework-specific zero-copy handover notebooks (`jax_handover`, `pytorch_handover`, `mlx_handover`).

## Documentation cross-links

- [Documentation Map](../docs/documentation-map.md) — where every topic lives in MkDocs
- [Examples Gallery](../docs/examples/gallery.md) — copy-paste CLI recipes
- [Visualization](../docs/visualization.md) / [Visualization Examples](../docs/examples/visualization.md)
