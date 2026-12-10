# Quick Start

Get up and running with synth-pdb in 5 minutes.

## Installation

=== "PyPI (Recommended)"

    ```bash
    pip install synth-pdb
    ```

=== "From Source"

    ```bash
    git clone https://github.com/elkins-lab/synth-pdb.git
    cd synth-pdb
    pip install .
    ```

## Your First Structure

Generate a simple 10-residue alpha helix:

```bash
synth-pdb --length 10 --conformation alpha --output my_first_helix.pdb
```

This creates a PDB file with:
- Backbone and side-chain atoms, with hydrogens where supported by the selected generation path
- Seed-controlled generation for reproducible examples
- A synthetic structure intended for software testing and teaching

The default geometry is idealized. This is not a protein-folding prediction or an experimentally validated model. Optional minimization performs local energy relaxation; it does not establish that a structure is biologically correct. See [Scientific scope and limitations](../science/scope-and-limitations.md).

## Visualize It

View your structure interactively in the browser (generate **and** view):

```bash
synth-pdb --length 10 --conformation alpha --visualize
```

### View an existing PDB only

To open a file you already have (no generation), use the Python viewer API or the example script:

```python
from pathlib import Path
from synth_pdb.viewer import view_structure_in_browser

view_structure_in_browser(Path("my_first_helix.pdb").read_text(), filename="my_first_helix.pdb")
```

```bash
python examples/view_existing_pdb.py examples/1UBQ.pdb
```

Full walkthrough: [View an Existing PDB](view-existing-pdb.md).

## Add Physics

Generate a more realistic structure with energy minimization:

```bash
synth-pdb --length 20 --conformation alpha --minimize --output minimized.pdb
```

This requires the optional OpenMM integration (`pip install "synth-pdb[physics]"`) and uses OpenMM to:
- Regularize bond lengths and angles
- Resolve steric clashes
- Apply implicit solvent effects

## Next Steps

<div class="grid cards" markdown>

-   :material-book-open-variant:{ .lg .middle } __First Structure Tutorial__

    ---

    Detailed walkthrough of generating your first protein structure

    [:octicons-arrow-right-24: Start tutorial](first-structure.md)

-   :material-console:{ .lg .middle } __Command-Line Reference__

    ---

    Complete reference of all available options and flags

    [:octicons-arrow-right-24: View reference](../guides/cli-reference.md)

-   :material-image-multiple:{ .lg .middle } __Examples Gallery__

    ---

    Browse inspiring examples and copy-paste commands

    [:octicons-arrow-right-24: Explore gallery](../examples/gallery.md)

-   :material-robot:{ .lg .middle } __AI/ML Integration__

    ---

    Learn how to use synth-pdb for machine learning workflows

    [:octicons-arrow-right-24: ML guide](../guides/ml-researchers.md)

-   :material-eye:{ .lg .middle } __View an Existing PDB__

    ---

    Use the browser 3D viewer on any PDB file without generating

    [:octicons-arrow-right-24: Viewer-only guide](view-existing-pdb.md)

-   :material-map:{ .lg .middle } __Documentation Map__

    ---

    Find every topic across guides, science pages, APIs, and tutorials

    [:octicons-arrow-right-24: Open map](../documentation-map.md)

</div>

## Common Use Cases

### Testing Bioinformatics Tools

```bash
# Generate a test dataset
synth-pdb --mode dataset --num-samples 100 --output ./test_data
```

### Educational Demonstrations

```bash
# Show different secondary structures
synth-pdb --structure "1-10:alpha,11-20:beta" --visualize
```

### NMR Data Generation

```bash
# Generate structure with synthetic NMR observables
synth-pdb --length 30 --gen-nef --gen-relax --output nmr_test.pdb
```

## Synthetic Data Factories

For high-throughput AI training, `synth-pdb` includes a dedicated builder for multi-modal datasets:

```bash
# Generate 500 synchronized PDB, Cryo-EM, SAXS, and NMR samples
python3 scripts/build_multimodal_dataset.py --n 500 --output-dir my_ai_dataset
```

This factory leverages the **900x faster vectorized walker** to produce labeled training data in minutes.

## Getting Help

!!! question "Need help?"
    
    - 📖 Check the [User Guides](../guides/beginners.md)
    - 💬 Ask questions on [GitHub Discussions](https://github.com/elkins-lab/synth-pdb/discussions)
    - 🐛 Report bugs on [GitHub Issues](https://github.com/elkins-lab/synth-pdb/issues)
