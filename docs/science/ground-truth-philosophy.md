# Ground Truth Philosophy: Geometry vs. Physics

This document outlines the philosophical and scientific rationale behind how `synth-pdb` defines "Ground Truth" for protein structures, particularly in the context of training and benchmarking AI models.

!!! important "Synthetic labels are not native-structure truth"
    Here, “ground truth” means the known construction target of a synthetic example, such as a requested sequence or idealized torsion pattern. It does not mean experimentally observed native structure. Generator output may have clashes, unrealistic packing, or other physical limitations. A low count under the built-in validator or a local energy minimum does not prove that a structure is biologically correct. See [Scientific Scope and Limitations](scope-and-limitations.md).

## The Central Tension: Idealism vs. Realism

In structural biology, there is a fundamental tension between two types of "Truth":

1.  **Geometric Truth (The Ideal)**: A structure defined by precise mathematical internal coordinates (torsions, bond lengths, angles).
2.  **Physical Truth (The Reality)**: A structure that has reached an energy minimum within a specific forcefield and solvent environment.

`synth-pdb` prioritizes **Geometric Truth** as the primary "Ground Truth" label.

## Why Non-Minimized Structures are "Truth"

For a structural biologist, a non-minimized structure with steric clashes looks "wrong." However, for a Machine Learning engineer, this structure is the most "honest" label possible.

### 1. Mathematical Determinism
The `synth-pdb` generator is a deterministic mathematical engine. When you request an alpha helix, it places atoms exactly at the Ramachandran centers (e.g., $\phi = -60^\circ, \psi = -45^\circ$). 
*   **The Signal**: The "Ground Truth" coordinates represent the **intent** of the generation.
*   **The Noise**: Steric clashes are "noise" resulting from the high-dimensional complexity of protein packing.

If we minimize the structure before calling it "truth," we allow a physics engine (like OpenMM) to rewrite our intent. We are no longer testing if an AI can learn to build an alpha helix; we are testing if it can learn the specific preferences of the **Amber14 forcefield**.

### 2. Forcefield Agnosticism
Physics engines are models, not reality. Every forcefield (Amber, CHARMM, OPLS) has its own biases. 
*   If we define ground truth as the output of an Amber14 minimization, our dataset is "biased" toward Amber14. 
*   An AI trained on this data might perform poorly on experimental data that doesn't perfectly match Amber's specific energetic curves.

By using the **NeRF-generated ideal geometry** as the construction label, we provide a stable, forcefield-independent reference point for controlled computational experiments. It should not be interpreted as a native-structure reference.

### 3. Measuring "Conformational Strain"
By preserving the non-minimized state as the reference, we can calculate a critical metric: **Strain-RMSD**.
*   **Formula**: $RMSD(GroundTruth, Minimized)$
*   **Interpretation**: If the RMSD is low (< 0.5 Å), the "ideal" geometric fold was physically plausible. If the RMSD is high (> 2.0 Å), the intended fold was physically impossible (a "clash-trap").

## The "Best of N" Strategy: Selecting by Measured Criteria

To satisfy both the Geometer and the Physicist, `synth-pdb` recommends a **Best of N** selection strategy rather than a **Minimize-to-Relax** strategy.

### The Algorithm
Instead of taking one structure and moving its atoms to resolve clashes, we:
1.  Generate $N$ independent versions of the structure using small stochastic "drifts" in torsion angles.
2.  Calculate the number of steric violations for each.
3.  **Select the one with zero or minimum violations.**

### What this selection does and does not establish
-   **No Forcefield Coordinate Changes**: The selected structure keeps its generated bond lengths and angles; selection does not itself move atoms.
-   **Lower Measured Violation Count**: It has fewer violations according to the selected validator checks among the sampled candidates. This is not a guarantee that it is clash-free under every criterion or at a physical energy minimum.
-   **Controlled Labels**: It retains the requested construction settings, which can be useful for learning or testing those patterns. It does not establish that the sequence naturally adopts that conformation.

## Practical Recommendations for ML Research

| Use Case | Recommended Ground Truth | Rationale |
| :--- | :--- | :--- |
| **Pre-training** | **Non-minimized** | Maximizes signal/noise ratio for geometric patterns. |
| **Fine-tuning** | **Best of N (Selected)** | Introduces physical plausibility without forcefield bias. |
| **Physical Audit** | **Minimized** | Use as a secondary check to see if the AI's "ideal" prediction is physically stable. |

## Scientific Conclusion

In `synth-pdb`, the generated structure records the **Source of Intent**: the settings used to construct a synthetic example. It can serve as a computational label for a task defined around those settings. It is not a claim about the sequence's native structure. Minimization is a separate analytical step, and experimental or independently curated references are needed to assess biological accuracy.

---

## See Also
- [NeRF Geometry](nerf-geometry.md) - The math behind the "Ideal" structure.
- [Energy Minimization](energy-minimization.md) - How to relax structures using OpenMM.
- [Validation Suite](../api/validator.md) - How we measure steric violations.
