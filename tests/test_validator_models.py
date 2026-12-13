"""The validator reads one model at a time and is fast enough for real proteins.

Before: a 20-model NMR file (1PIT, 17,780 atoms) was validated as if all models
were one structure, each atom on top of its copies, and the all-pairs clash loop
ran for many minutes. Alternate locations were read as extra atoms.
"""

import time
from pathlib import Path

import biotite.structure.io.pdb as pdb
import numpy as np
import pytest

from synth_pdb.generator import generate_pdb_content
from synth_pdb.validator import PDBValidator

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
NMR = (EXAMPLES / "1PIT.pdb").read_text()  # 20 models, 889 atoms each


def test_reads_only_the_first_model_by_default() -> None:
    v = PDBValidator(pdb_content=NMR)
    assert len(v.atoms) == 889
    assert "MODEL" not in v.get_pdb_content()


def test_selects_a_model_by_position() -> None:
    first = PDBValidator(pdb_content=NMR)
    last = PDBValidator(pdb_content=NMR, model=20)
    assert len(last.atoms) == 889
    assert not np.allclose(first.atoms[1]["coords"], last.atoms[1]["coords"])
    with pytest.raises(ValueError, match="Model 21"):
        PDBValidator(pdb_content=NMR, model=21)


def test_validate_models_checks_each_model_separately() -> None:
    results = PDBValidator.validate_models(NMR)
    assert sorted(results) == list(range(1, 21))
    assert len({len(v) for v in results.values()}) > 1  # models differ


def test_atom_array_stack_uses_the_requested_model() -> None:
    import io

    stack = pdb.PDBFile.read(io.StringIO(NMR)).get_structure()
    v = PDBValidator(stack, model=2)
    assert len(v.atoms) == stack.array_length()
    np.testing.assert_allclose(v.atoms[0]["coords"], stack[1].coord[0], atol=1e-3)


def test_keeps_only_the_first_alternate_location() -> None:
    text = (EXAMPLES.parent / "artifacts" / "benchmark_cache" / "1CYO.pdb").read_text()
    records = [l for l in text.splitlines() if l.startswith(("ATOM", "HETATM"))]
    v = PDBValidator(pdb_content=text)
    keys = [
        (a["chain_id"], a["residue_number"], a["insertion_code"], a["atom_name"]) for a in v.atoms
    ]
    assert len(keys) == len(set(keys)) < len(records)


def test_clash_check_is_fast_on_a_real_nmr_file() -> None:
    v = PDBValidator(pdb_content=NMR)
    start = time.perf_counter()
    v.validate_steric_clashes()
    assert time.perf_counter() - start < 10.0  # was many minutes for the whole ensemble


def test_clash_messages_and_order_are_unchanged() -> None:
    # A chain and a copy of itself shifted by 0.3 A: every atom clashes with its
    # copy, and CA atoms of the copy are non-adjacent residues of the same chain.
    lines = [
        line
        for line in generate_pdb_content(sequence_str="ACDEFG", seed=1).splitlines()
        if line.startswith("ATOM")
    ]
    copy = [
        line[:6]
        + f"{len(lines) + k + 1:5d}"
        + line[11:22]
        + f"{int(line[22:26]) + 100:4d}"
        + line[26:30]
        + f"{float(line[30:38]) + 0.3:8.3f}"
        + line[38:]
        for k, line in enumerate(lines)
    ]
    v = PDBValidator(pdb_content="\n".join(lines + copy) + "\nEND\n")
    v.validate_steric_clashes()
    clashes = [x for x in v.violations if x.startswith("Steric clash (min distance)")]
    ca = [x for x in v.violations if x.startswith("Steric clash (CA-CA distance)")]
    assert len(clashes) == len(lines)  # each atom against its own copy
    assert len(ca) == 6
    # Same order as the former nested loop: by first atom, then second.
    assert clashes[0].startswith("Steric clash (min distance): Atoms N-1-A and N-101-A")
