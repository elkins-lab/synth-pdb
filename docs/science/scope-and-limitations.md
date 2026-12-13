# Scientific Scope and Limitations

`synth-pdb` generates synthetic protein-like structures with controlled sequences, secondary-structure patterns, and random seeds. The main purpose is to provide known, reproducible inputs for software tests, teaching, and exploratory benchmarks.

## Good fits

- Test PDB/mmCIF readers, writers, and downstream pipeline behavior.
- Build teaching examples where the requested sequence and conformation are known.
- Create controlled inputs for benchmarking geometry checks and analysis code.
- Generate synthetic examples for prototyping data-loading and ML workflows.

## Not a folding or structure-determination method

The generator does not infer a native three-dimensional fold from an amino-acid sequence. A requested helix, sheet, or mixed motif specifies a construction pattern; it is not evidence that this conformation is stable or biologically populated. Synthetic NMR, SAXS, Cryo-EM, and other observables are model outputs and should not be treated as experimental measurements.

Default coordinates are produced from idealized internal geometry and side-chain placement rules. Depending on sequence and options, structures may contain steric clashes, non-native packing, or other physical limitations. Validation checks can identify selected geometric problems, but passing those checks does not establish that a structure is native-like or physically realizable.

OpenMM minimization is an optional local relaxation under a selected force field and solvent model. It can improve local geometry, but it does not perform global folding or validate a generated structure against experiments. Results depend on the force field, starting coordinates, and settings.

## What the clash check catches

The validator's steric clash check is deliberately lenient. It reports a violation only when:

- two atoms that are not bonded to each other, and not both bonded to the same third atom, are closer than **0.5 Å**, or
- the Cα atoms of two non-adjacent residues are closer than **3.0 Å**.

This catches atoms built on top of each other, but not ordinary overlaps. Two non-bonded heavy atoms are normally at least about 3 Å apart, and clash checkers such as MolProbity flag hydrogen overlaps of 0.4 Å or more.

### Close contacts

The validator also reports **close contacts**: two atoms at least three bonds apart that are closer than

| Pair | Limit |
|---|---|
| two heavy atoms | 2.2 Å |
| any pair involving a hydrogen | 1.3 Å |
| any pair involving a metal ion | 1.8 Å |

These limits come from experimental structures. Across the twelve reference structures in this repository (including 1UBQ, 1D3Z, 1PGB, 2LGI, 1PIT and 5PTI), no heavy-atom pair comes closer than 2.29 Å and no pair involving a hydrogen closer than 1.38 Å, and the check reports nothing for any of them.

By default, close contacts are **warnings** (`PDBValidator.get_warnings()`, or "Notes" in the CLI output) and do not count as violations. With `--strict-clashes` (or `PDBValidator(..., strict_clashes=True)`) they count as violations, so `--guarantee-valid` and `--best-of-N` treat them as failures.

Most generated structures still have a few close contacts before minimization, mainly side chains: aromatic rings near the carbonyl one helical turn back, and crowded random coils. Over 20 seeds, strict mode would fail 1 of 20 twenty-residue helices, 4 of 20 thirty-residue strands, but 17 of 20 forty-residue helices and 19 of 20 thirty-residue random coils. After `--minimize` (requires `synth-pdb[physics]`), most structures pass. So for `--guarantee-valid --strict-clashes`, add `--minimize`. Making strict checking the default is planned once the generator's remaining close contacts are fixed.

## Benchmark guidance

For a benchmark, state the generator version, seed, sequence, conformation options, and any refinement settings. Keep generated structures separate from experimental reference structures, and report the metric being tested. Do not use the requested construction motif as an independent claim of native structure accuracy.

When comparing analysis tools, include real or independently curated reference cases where available. Synthetic cases are most informative for controlled edge cases, known input-output behavior, and reproducibility; they do not replace validation on experimental data.

## Choosing a mode

| Goal | Suggested starting point | Interpret the result as |
|---|---|---|
| Parser or pipeline tests | Seeded default generation | A deterministic synthetic input file |
| Teaching secondary structure | Explicit `--conformation` or `--structure` | A visual or geometric example of the requested pattern |
| Controlled geometry benchmark | Record seed and generation settings; run the validator separately | A known synthetic test case with measured violations |
| Local relaxation demonstration | Install `synth-pdb[physics]` and use `--minimize` | A force-field-relaxed starting structure, not a predicted native fold |
| Model assessment | Use an independent experimental/reference dataset alongside synthetic tests | Evidence limited to the selected reference and metric |

## Related documentation

- [Quick Start](../getting-started/quickstart.md)
- [Ground Truth Philosophy](ground-truth-philosophy.md)
- [Scientific Benchmarking](benchmarking.md)
- [Energy Minimization](energy-minimization.md)
- [Validation API](../api/validator.md)
