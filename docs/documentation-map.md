# Documentation Map

This page is a **map of existing documentation**. Nothing below replaces other pages; it tells you where each kind of information already lives so you can find it quickly.

!!! note "Lossless organization"
    Content that previously lived only in the README, scattered guides, or orphaned MkDocs pages remains intact. This map (and the restored site navigation) make that material easier to discover.

---

## Start here

| Goal | Go to |
|------|--------|
| Install the package | [Installation](getting-started/installation.md) |
| Generate a structure in 5 minutes | [Quick Start](getting-started/quickstart.md) |
| Walk through generate → validate → minimize | [First Structure](getting-started/first-structure.md) |
| **Open an existing PDB in the browser viewer** (no generation) | [View an Existing PDB](getting-started/view-existing-pdb.md) |
| Full CLI flag list | [Command-Line Reference](guides/cli-reference.md) / [Usage](usage.md) |

---

## By audience

| Audience | Primary guides | Hands-on |
|----------|----------------|----------|
| New users | [For Beginners](guides/beginners.md) | [First Structure](getting-started/first-structure.md), gallery examples |
| AI / ML researchers | [For AI/ML Researchers](guides/ml-researchers.md) | ML Integration tutorials, [Dataset / decoys](examples/advanced.md) |
| NMR spectroscopists | [For NMR Spectroscopists](guides/nmr-spectroscopists.md), [NMR Observables](nmr.md) | Ubiquitin / Virtual Spectrometer tutorials |
| Educators / visual learners | [Visualization](visualization.md), [View an Existing PDB](getting-started/view-existing-pdb.md) | Visual learning examples, Colab labs |
| Prompt / LLM users | [Prompt-to-Protein Interface](guides/prompt-interface.md) | — |
| Figure preparation | [Publication Figures](guides/publication-figures.md) | — |

---

## By topic

### Structure generation & chemistry

- CLI recipes: [Examples Gallery](examples/gallery.md), [Biologically-Inspired](examples/biological.md), [Advanced Features](examples/advanced.md), [Dark Proteome](examples/dark_proteome.md)
- Python API: [generator](api/generator.md), [special_chemistry](api/special_chemistry.md), [cofactors](api/cofactors.md)
- Science: [Scope and Limitations](science/scope-and-limitations.md), [NeRF Geometry](science/nerf-geometry.md), [Rotamers](science/rotamers.md), [Ramachandran](science/ramachandran.md), [Ground Truth Philosophy](science/ground-truth-philosophy.md)

### Visualization (including viewer-only)

- [View an Existing PDB](getting-started/view-existing-pdb.md) — load any PDB string/file
- [Interactive Visualization](visualization.md) — `--visualize`, controls, styles, NOEs
- [Visualization Examples](examples/visualization.md) — browser, PyMOL, solvent, contacts
- [Viewer API](api/viewer.md) — `view_structure_in_browser`
- [Technical Notes](technical_notes.md) — 3Dmol hydrogen display and related quirks

### Physics & quality

- [Physics Engine](physics.md), [Energy Minimization](science/energy-minimization.md)
- [validator](api/validator.md), [quality](api/quality.md), [scoring](api/scoring.md)
- [GNN Structure Scoring](science/gnn-structure-scoring.md), [Benchmarking](science/benchmarking.md)

### NMR & multimodal observables

- [NMR Observables](nmr.md), [NMR Theory](science/nmr-theory.md), [Ensemble Analysis](science/ensemble-analysis.md)
- [Multimodal Overview](science/multimodal.md) and [Multi-Modal Observables](science/multi-modal-observables.md) (both retained; complementary depth)
- CD: [CD Spectroscopy](biophysics/cd_spectroscopy.md)
- APIs: chemical_shifts, relaxation, nmr, rdc, saxs, cryo_em, cd_simulator, …

### Tutorials & examples on disk

- **Canonical notebooks** live under [`examples/`](https://github.com/elkins-lab/synth-pdb/tree/master/examples) (see also [`examples/README.md`](https://github.com/elkins-lab/synth-pdb/blob/master/examples/README.md)).
- `docs/tutorials/` contains **symlinks** to those notebooks for the MkDocs site (project policy).
- Catalogs also appear on the [home page](index.md) and in the root `README.md` (both kept; prefer `examples/…` URLs in Colab badges).

### Development & about

- [Contributing](development/contributing.md), [Architecture](development/architecture.md), [Testing](development/testing.md), [AI Strategy](development/ai_strategy.md), [Release](development/release.md)
- [Changelog](about/changelog.md), [Roadmap](about/roadmap.md), [Citation](about/citation.md), [License](about/license.md)

---

## Relationship to the root README

The repository root `README.md` remains a full, self-contained overview (tutorials, features, CLI excerpts, biophysics notes, glossary, references). The MkDocs site organizes the same topics into navigable sections and adds walkthroughs such as **viewer-only** usage. Prefer the docs site for browsing; use the README for a single-file GitHub landing page. Neither is intended to delete the other.
