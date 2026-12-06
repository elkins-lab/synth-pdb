# Beginners

Welcome to `synth-pdb`, a powerful tool designed to generate protein structures for various applications, especially in AI/ML research and educational settings. If you're new to protein modeling, computational structural biology, or simply looking for an efficient way to create diverse protein structures, you're in the right place!

## What is `synth-pdb`?

`synth-pdb` is a high-performance Python library that allows you to synthesize Protein Data Bank (PDB) files programmatically. It focuses on generating realistic and diverse protein structures, ranging from simple peptides to complex globular proteins, with control over various biophysical properties.

## Why use `synth-pdb`?

*   **AI/ML Data Generation:** Create large, diverse datasets of protein structures for training machine learning models in areas like protein folding, design, and function prediction.
*   **Education & Visualization:** Generate custom protein examples to illustrate structural biology concepts in classrooms or interactive tutorials.
*   **Hypothesis Testing:** Quickly prototype and test ideas about protein structure-function relationships.
*   **Flexibility:** Control parameters such as amino acid sequence, secondary structure elements, and global folds.

## Getting Started: Your First Protein

Before you begin, ensure you have `synth-pdb` installed. If not, please refer to the [Installation Guide](../getting-started/installation.md).

Once installed, generating a simple protein is straightforward. Let's create a small alanine peptide with the public generator API:

```python
from pathlib import Path
from synth_pdb.generator import generate_pdb_content

# Generate a simple 5-residue poly-alanine peptide (PDB text)
pdb_text = generate_pdb_content(sequence_str="AAAAA", conformation="alpha")

# Save it so you can open it in PyMOL, VMD, NGL Viewer — or the built-in browser viewer
output = Path("poly_ala_5.pdb")
output.write_text(pdb_text)
print(f"Generated protein: {output.resolve()}")
```

Equivalent class-based style (same underlying engine):

```python
from pathlib import Path
from synth_pdb.generator import PeptideGenerator

gen = PeptideGenerator("AAAAA")
peptide = gen.generate(conformation="alpha")
peptide.save("poly_ala_5.pdb")  # or: Path(...).write_text(peptide.pdb)
```

This creates a PDB file that you can visualize using tools like PyMOL, VMD, or NGL Viewer—or with `synth-pdb`'s own browser viewer (next section).

## View a PDB without generating

You can use `synth-pdb` merely as a **PDB viewer**. Pass any existing file (experimental or synthetic) to `view_structure_in_browser`:

```python
from pathlib import Path
from synth_pdb.viewer import view_structure_in_browser

# Sample ubiquitin shipped with the repository, or any path on your machine
view_structure_in_browser(
    Path("examples/1UBQ.pdb").read_text(),
    filename="1UBQ.pdb",
)
```

Full walkthrough: [View an Existing PDB](../getting-started/view-existing-pdb.md).

## Key Concepts

As you delve deeper into `synth-pdb`, you'll encounter concepts like:

*   **PDB Files:** The standard file format for recording protein and nucleic acid structures.
*   **Amino Acids:** The building blocks of proteins, linked together in a specific sequence.
*   **Residues:** Individual amino acid units within a protein chain.
*   **Torsional Angles (Phi/Psi):** Key angles that define the backbone conformation of a protein.

## Where to go next?

*   **Quick Start Guide:** Learn more about basic usage and features in the [Quick Start Guide](../getting-started/quickstart.md).
*   **View an Existing PDB:** Use the built-in 3D viewer without generating ([guide](../getting-started/view-existing-pdb.md)).
*   **Documentation Map:** Find every topic in the docs site ([map](../documentation-map.md)).
*   **Interactive Tutorials:** Explore practical examples and advanced functionalities in the [Tutorials](../tutorials/gfp_molecular_forge.ipynb) section.
*   **API Reference:** Dive into the detailed documentation of specific modules and functions in the [API Reference](../api/overview.md).

Happy generating!
