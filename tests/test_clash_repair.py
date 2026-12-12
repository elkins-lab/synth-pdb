"""Side chains must not overlap other residues, and cis-prolines must stay out of helices.

Before the repair pass, ACDEFGHIKLMNPQRSTVWY built as a helix failed synth-pdb's own
validator for 14 of 20 seeds, most often a Trp19 ring hydrogen 0.4 A from Arg15 CB
(residues i and i+4 sit one helical turn apart). See synth_pdb.clash_repair.
"""

import io
import random

import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import numpy as np
import pytest

import synth_pdb.generator as generator
from synth_pdb.clash_repair import resolve_sidechain_clashes
from synth_pdb.geometry.sidechain import BACKBONE_ATOM_NAMES, reconstruct_sidechain
from synth_pdb.validator import PDBValidator

SEQUENCE = "ACDEFGHIKLMNPQRSTVWY"


def _structure(text: str) -> struc.AtomArray:
    return pdb.PDBFile.read(io.StringIO(text)).get_structure(model=1)


def _violations(text: str) -> list[str]:
    v = PDBValidator(pdb_content=text)
    v.validate_all()
    return list(v.get_violations())


@pytest.mark.slow
def test_helix_with_long_side_chains_passes_validator() -> None:
    # Seed 0 used to fail on Pro13 against the i-4 carbonyl, a backbone problem the
    # rotamer repair does not address; the helix now opens ahead of a mid-helix
    # proline (see test_proline_kink.py).
    failing = [
        s
        for s in range(13)
        if _violations(
            generator.generate_pdb_content(sequence_str=SEQUENCE, conformation="alpha", seed=s)
        )
    ]
    assert failing == []


def test_repair_resolves_a_known_clash_and_keeps_backbone(monkeypatch: pytest.MonkeyPatch) -> None:
    # Build without the repair pass: seed 7 puts Trp19 HH2 0.38 A from Arg15 CB.
    monkeypatch.setattr(generator, "resolve_sidechain_clashes", lambda peptide, rng: 0)
    raw = generator.generate_pdb_content(sequence_str=SEQUENCE, conformation="alpha", seed=7)
    assert any("Steric clash" in v for v in _violations(raw))

    atoms = _structure(raw)
    before = atoms.coord.copy()
    remaining = resolve_sidechain_clashes(atoms, random.Random(7))
    assert remaining == 0

    backbone = np.isin(atoms.atom_name, list(BACKBONE_ATOM_NAMES))
    np.testing.assert_array_equal(atoms.coord[backbone], before[backbone])
    assert not np.allclose(atoms.coord[~backbone], before[~backbone])

    repaired = io.StringIO()
    out = pdb.PDBFile()
    out.set_structure(atoms)
    out.write(repaired)
    issues = _violations(repaired.getvalue())
    assert not any("Steric clash" in v for v in issues)
    assert not any("Rotamer" in v for v in issues)  # re-drawn from the validator's library


def test_clean_structure_is_left_unchanged() -> None:
    atoms = _structure(generator.generate_pdb_content(sequence_str="AKLVEA", seed=1))
    before = atoms.coord.copy()
    assert resolve_sidechain_clashes(atoms, random.Random(0)) == 0
    np.testing.assert_array_equal(atoms.coord, before)


def test_seeded_generation_with_repair_is_reproducible() -> None:
    a = generator.generate_pdb_content(sequence_str=SEQUENCE, conformation="alpha", seed=7)
    b = generator.generate_pdb_content(sequence_str=SEQUENCE, conformation="alpha", seed=7)
    assert a == b


def test_reconstruct_sidechain_does_not_move_backbone() -> None:
    atoms = _structure(generator.generate_pdb_content(sequence_str="AWA", seed=2))
    before = atoms.coord.copy()
    reconstruct_sidechain(atoms, 2, {"chi1": [-60.0], "chi2": [90.0]}, "TRP", chain_id="A")
    backbone = np.isin(atoms.atom_name, list(BACKBONE_ATOM_NAMES))
    np.testing.assert_array_equal(atoms.coord[backbone], before[backbone])


def _omega_before_pro(text: str) -> float:
    atoms = _structure(text)
    _, _, omega = struc.dihedral_backbone(atoms)
    ca = atoms[atoms.atom_name == "CA"]
    pro = int(np.where(ca.res_name == "PRO")[0][0])
    return float(np.degrees(omega[pro - 1]))


def test_no_cis_proline_inside_a_helix() -> None:
    text = generator.generate_pdb_content(
        sequence_str="AAAAAPAAAAA", conformation="alpha", cis_proline_frequency=1.0, seed=1
    )
    assert abs(_omega_before_pro(text)) > 150.0


def test_cis_proline_still_allowed_outside_helices() -> None:
    text = generator.generate_pdb_content(
        sequence_str="AAAAAPAAAAA", conformation="beta", cis_proline_frequency=1.0, seed=1
    )
    assert abs(_omega_before_pro(text)) < 30.0
