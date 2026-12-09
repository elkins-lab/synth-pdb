"""Regression tests: generated structures must satisfy synth-pdb's own validator.

These guard the fixes for
- rotamers whose chi2+ angles were never applied (only chi1 was set),
- carbonyl O / amide H placed out of the peptide plane,
- random-mode psi being re-sampled between residue i and N(i+1),
- proline receiving physically impossible beta-preset phi values.
"""

from __future__ import annotations

import io
import logging

import biotite.structure as struc
import numpy as np
import pytest
from biotite.structure.io.pdb import PDBFile

from synth_pdb import BatchedGenerator
from synth_pdb.data import PROLINE_PHI, rotamer_backbone_class
from synth_pdb.generator import generate_pdb_content
from synth_pdb.validator import PDBValidator

SEEDS = range(6)


@pytest.fixture(autouse=True)
def _quiet_logs():
    logging.disable(logging.WARNING)
    yield
    logging.disable(logging.NOTSET)


def _structure(pdb_text: str) -> struc.AtomArray:
    return PDBFile.read(io.StringIO(pdb_text)).get_structure(model=1)


def _coord(atoms: struc.AtomArray, res_id: int, name: str) -> np.ndarray:
    return atoms.coord[(atoms.res_id == res_id) & (atoms.atom_name == name)][0]


def _violations(pdb_text: str) -> list[str]:
    validator = PDBValidator(pdb_text)
    validator.validate_all()
    return validator.get_violations()


@pytest.mark.parametrize("conformation", ["alpha", "beta", "random"])
def test_default_structures_have_no_rotamer_outliers(conformation: str) -> None:
    for seed in SEEDS:
        pdb = generate_pdb_content(length=15, conformation=conformation, seed=seed)
        rotamer = [v for v in _violations(pdb) if v.startswith("Rotamer violation")]
        assert not rotamer, f"{conformation} seed={seed}: {rotamer}"


@pytest.mark.parametrize("conformation", ["alpha", "beta"])
def test_regular_secondary_structure_is_mostly_violation_free(conformation: str) -> None:
    counts = [
        len(_violations(generate_pdb_content(length=15, conformation=conformation, seed=s)))
        for s in SEEDS
    ]
    # Before the fixes every structure had 3-11 violations.
    assert sum(counts) <= 3, counts
    assert counts.count(0) >= len(counts) - 2, counts


def test_random_coil_has_no_mixed_basin_ramachandran_outliers() -> None:
    outliers = []
    for seed in SEEDS:
        pdb = generate_pdb_content(length=15, conformation="random", seed=seed)
        outliers += [v for v in _violations(pdb) if v.startswith("Ramachandran")]
    # Before the fix (psi re-sampled independently of phi) this was ~20.
    assert len(outliers) <= 1, outliers


def _assert_peptide_planes(atoms: struc.AtomArray) -> None:
    res_ids = sorted(set(atoms.res_id.tolist()))
    for this_id, next_id in zip(res_ids[:-1], res_ids[1:]):
        c, o = _coord(atoms, this_id, "C"), _coord(atoms, this_id, "O")
        n_next, ca_next = _coord(atoms, next_id, "N"), _coord(atoms, next_id, "CA")
        # O(i) is cis to CA(i+1) across the peptide bond: dihedral ~0 degrees.
        o_dihedral = np.degrees(struc.dihedral(o, c, n_next, ca_next))
        assert abs(o_dihedral) < 10.0, f"O{this_id} out of plane: {o_dihedral:.1f} deg"
        h_mask = (atoms.res_id == next_id) & (atoms.atom_name == "H")
        if h_mask.any():
            h = atoms.coord[h_mask][0]
            # H(i+1) is trans to O(i): dihedral O-C-N-H ~180 degrees.
            h_dihedral = np.degrees(struc.dihedral(o, c, n_next, h))
            assert abs(abs(h_dihedral) - 180.0) < 10.0, (
                f"H{next_id} out of plane: {h_dihedral:.1f} deg"
            )
        assert np.linalg.norm(o - c) == pytest.approx(1.231, abs=0.01)


@pytest.mark.parametrize("conformation", ["alpha", "beta", "random"])
def test_serial_generator_peptide_planes(conformation: str) -> None:
    pdb = generate_pdb_content(sequence_str="ACDEFGHIKL", conformation=conformation, seed=3)
    _assert_peptide_planes(_structure(pdb))


@pytest.mark.parametrize("conformation", ["alpha", "beta"])
def test_batched_generator_peptide_planes(conformation: str) -> None:
    batch = BatchedGenerator("ACDEFGHIKL", n_batch=2, full_atom=True).generate_batch(
        seed=1, conformation=conformation
    )
    for model in batch.to_stack():
        _assert_peptide_planes(model)


@pytest.mark.parametrize("conformation", ["beta", "extended"])
def test_proline_phi_respects_ring_constraint(conformation: str) -> None:
    pdb = generate_pdb_content(sequence_str="VKVPVKV", conformation=conformation, seed=0)
    atoms = _structure(pdb)
    phi, _, _ = struc.dihedral_backbone(atoms)
    pro_index = 3  # residue 4 (0-based index 3)
    assert np.degrees(phi[pro_index]) == pytest.approx(PROLINE_PHI, abs=1.0)
    # Neighbouring non-proline residues keep the preset strand phi.
    assert np.degrees(phi[2]) < -100.0


def test_batched_proline_phi_matches_serial() -> None:
    batch = BatchedGenerator("VKVPVKV", n_batch=1, full_atom=True).generate_batch(
        seed=0, conformation="beta"
    )
    phi, _, _ = struc.dihedral_backbone(batch.to_stack()[0])
    assert np.degrees(phi[3]) == pytest.approx(PROLINE_PHI, abs=1.0)


def test_rotamer_backbone_class_rule() -> None:
    assert rotamer_backbone_class(None) is None
    assert rotamer_backbone_class(-57.0) == "alpha"
    assert rotamer_backbone_class(-135.0) == "beta"
    assert rotamer_backbone_class(60.0) == "beta"


def test_all_chi_angles_match_library_rotamer() -> None:
    from synth_pdb.data import AMINO_ACID_CHI_DEFINITIONS, BACKBONE_DEPENDENT_ROTAMER_LIBRARY

    pdb = generate_pdb_content(sequence_str="AAMAAQAAKAAWAA", conformation="alpha", seed=2)
    atoms = _structure(pdb)
    for res_id, res_name in [(3, "MET"), (6, "GLN"), (9, "LYS"), (12, "TRP")]:
        measured = {}
        for chi in AMINO_ACID_CHI_DEFINITIONS[res_name]:
            coords = [_coord(atoms, res_id, name) for name in chi["atoms"]]
            measured[chi["name"]] = float(np.degrees(struc.dihedral(*coords)))
        options = BACKBONE_DEPENDENT_ROTAMER_LIBRARY[res_name]["alpha"]

        def matches(rotamer: dict) -> bool:
            for key, values in rotamer.items():
                if key.startswith("chi") and key in measured:
                    diff = abs(measured[key] - values[0]) % 360.0
                    if min(diff, 360.0 - diff) > 2.0:
                        return False
            return True

        assert any(matches(r) for r in options), f"{res_name}{res_id}: {measured}"
