"""Histidine is written as HIS, and its ring hydrogens show the protonation form."""

import io

import numpy as np
import pytest
from biotite.structure.io.pdb import PDBFile
from biotite.structure.io.pdbx import CIFFile, get_structure

from synth_pdb import biophysics, physics
from synth_pdb.generator import generate_pdb_content

FORCE_FIELD_NAMES = ["HIE", "HID", "HIP"]

needs_openmm = pytest.mark.skipif(not physics.HAS_OPENMM, reason="needs OpenMM")
MINIMIZE = pytest.param(True, marks=needs_openmm)


def _ring_hydrogens(structure):
    """Map each histidine's residue number to its hydrogens on ND1 and NE2."""
    his = structure[structure.res_name == "HIS"]
    return {
        int(r): set(his.atom_name[his.res_id == r]) & {"HD1", "HE2"} for r in np.unique(his.res_id)
    }


def _generate(sequence, ph, minimize, **kwargs):
    content = generate_pdb_content(
        sequence_str=sequence,
        conformation="alpha",
        ph=ph,
        minimize_energy=minimize,
        seed=3,
        **kwargs,
    )
    return content, PDBFile.read(io.StringIO(content)).get_structure(model=1)


@pytest.mark.parametrize("minimize", [False, MINIMIZE])
@pytest.mark.parametrize("ph", [4.0, 7.4])
def test_histidine_is_an_ordinary_his_residue(ph, minimize):
    content, structure = _generate("AHKDHA", ph, minimize)

    assert not np.isin(structure.res_name, FORCE_FIELD_NAMES).any()
    assert set(structure.res_id[structure.res_name == "HIS"]) == {2, 5}
    assert not [line for line in content.splitlines() if line.startswith("HETATM")]


@pytest.mark.parametrize("minimize", [False, MINIMIZE])
def test_ring_hydrogens_follow_ph(minimize):
    _, acidic = _generate("AHKDHA", 4.0, minimize)
    _, neutral = _generate("AHKDHA", 7.4, minimize)

    assert _ring_hydrogens(acidic) == {2: {"HD1", "HE2"}, 5: {"HD1", "HE2"}}
    assert [len(h) for h in _ring_hydrogens(neutral).values()] == [1, 1]


@needs_openmm
def test_cyclic_peptide_keeps_the_acidic_form():
    _, structure = _generate("GHGAGA", 4.0, True, cyclic=True)

    assert _ring_hydrogens(structure) == {2: {"HD1", "HE2"}}


def test_mmcif_uses_his():
    content = generate_pdb_content(sequence_str="AHA", output_format="cif", seed=3)
    structure = get_structure(CIFFile.read(io.StringIO(content)), model=1)

    assert set(structure.res_name) == {"ALA", "HIS"}


@pytest.mark.parametrize("ph", [4.0, 7.4])
def test_nitrogen_that_binds_zinc_has_no_hydrogen(ph):
    _, structure = _generate("ACHGPHCA", ph, False)
    zinc = structure.coord[structure.res_name == "ZN"]
    assert len(zinc) == 1

    for res_id, hydrogens in _ring_hydrogens(structure).items():
        ring = structure[
            (structure.res_id == res_id) & np.isin(structure.atom_name, ["ND1", "NE2"])
        ]
        nearest = ring.atom_name[np.argmin(np.linalg.norm(ring.coord - zinc[0], axis=1))]
        assert hydrogens == ({"HE2"} if nearest == "ND1" else {"HD1"})


@needs_openmm
def test_minimization_keeps_the_zinc_bound_forms():
    _, raw = _generate("ACHGPHCA", 7.4, False)
    _, minimized = _generate("ACHGPHCA", 7.4, True)

    assert _ring_hydrogens(minimized) == _ring_hydrogens(raw)


@pytest.mark.parametrize(
    ("name", "expected"), [("HIE", {"HE2"}), ("HID", {"HD1"}), ("HIP", {"HD1", "HE2"})]
)
def test_standardize_histidines_keeps_the_right_hydrogens(name, expected):
    _, structure = _generate("AHA", 4.0, False)
    structure.res_name[structure.res_name == "HIS"] = name

    result = biophysics.standardize_histidines(structure)

    assert _ring_hydrogens(result) == {2: expected}
