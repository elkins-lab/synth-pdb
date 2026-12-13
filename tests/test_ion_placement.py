"""A placed metal ion must not sit on top of other atoms.

Before minimization, the four ligands of a detected zinc site can be up to 40 A
apart, so their centroid can fall on the backbone: on master every ion in a
30-residue alpha helix of ACDEFGHIKLMNPQRSTVWY... had another atom within about
1 A (as close as 0.24 A). See ``synth_pdb.cofactors._clear_ion_position``.
"""

import io

import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import numpy as np

from synth_pdb.cofactors import ION_MIN_CLEARANCE, _clear_ion_position, add_metal_ion
from synth_pdb.generator import generate_pdb_content
from synth_pdb.validator import PDBValidator


def _atoms(n: int) -> struc.AtomArray:
    atoms = struc.AtomArray(n)
    atoms.res_id = np.arange(1, n + 1)
    atoms.res_name = np.array(["CYS"] * n)
    atoms.atom_name = np.array(["SG"] * n)
    atoms.element = np.array(["S"] * n)
    atoms.chain_id = np.array(["A"] * n)
    return atoms


def test_ion_stays_at_a_clear_centroid() -> None:
    atoms = _atoms(5)
    atoms.coord = np.array([[2, 0, 0], [-2, 0, 0], [0, 2, 0], [0, -2, 0], [20, 20, 20]], float)
    np.testing.assert_allclose(_clear_ion_position(atoms, [0, 1, 2, 3], np.zeros(3)), 0.0)


def test_ion_moves_off_an_atom_at_the_centroid() -> None:
    atoms = _atoms(5)
    atoms.coord = np.array([[9, 0, 0], [-9, 0, 0], [0, 9, 0], [0, -9, 0], [0.3, 0, 0]], float)
    out = add_metal_ion(atoms, {"type": "ZN", "ligand_indices": [0, 1, 2, 3]})
    ion = out[out.element == "ZN"][0]
    assert np.linalg.norm(ion.coord - atoms.coord[4]) >= ION_MIN_CLEARANCE
    # Nearest clear point: no farther from the centroid than it has to be.
    assert np.linalg.norm(ion.coord) <= ION_MIN_CLEARANCE + 0.3 + 0.5


def test_placement_is_deterministic() -> None:
    atoms = _atoms(5)
    atoms.coord = np.array([[9, 0, 0], [-9, 0, 0], [0, 9, 0], [0, -9, 0], [0.3, 0, 0]], float)
    a = _clear_ion_position(atoms, [0, 1, 2, 3], np.zeros(3))
    b = _clear_ion_position(atoms, [0, 1, 2, 3], np.zeros(3))
    np.testing.assert_array_equal(a, b)


def test_generated_zinc_sites_keep_clear_of_the_backbone() -> None:
    sequence = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKL"
    for seed in (5, 6, 8, 14):  # each put ZN 0.2-0.5 A from a backbone atom on master
        text = generate_pdb_content(sequence_str=sequence, seed=seed)
        atoms = pdb.PDBFile.read(io.StringIO(text)).get_structure(model=1)
        zn = atoms[atoms.element == "ZN"]
        assert len(zn) == 1
        rest = atoms[atoms.element != "ZN"]
        assert np.linalg.norm(rest.coord - zn.coord[0], axis=1).min() >= 2.0
        v = PDBValidator(pdb_content=text)
        v.validate_all()
        assert not [x for x in v.get_violations() if "ZN" in x], seed
