"""A proline inside a helix must not overlap the carbonyls one turn back.

In an ideal alpha helix, the proline ring (CG, CD) sits 1.0-2.0 A from the carbonyl
O of residues i-3 and i-4. Both generators now open the turn ahead of a mid-helix
L-proline by changing psi of residues i-4, i-3 and i-2 (see
``synth_pdb.data.proline_kink_psi``).
"""

import io

import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import numpy as np
import pytest

from synth_pdb.batch_generator import BatchedGenerator
from synth_pdb.data import PROLINE_KINK_PSI, proline_kink_psi
from synth_pdb.generator import generate_pdb_content

# Proline at index 8 (residue 9), with eight helical residues on each side.
HELIX = "AAAAAAAAPAAAAAAA"
PRO = 8

# Closest the ring may come to the carbonyls one turn back. Before the kink the
# closest contact was 1.0-2.0 A; afterwards it is about 2.5 A or more, limited by
# the random omega noise every helix has.
MIN_RING_CONTACT = 2.4


def _atoms(text: str) -> struc.AtomArray:
    return pdb.PDBFile.read(io.StringIO(text)).get_structure(model=1)


def _ring_contact(atoms: struc.AtomArray, pro_res_id: int) -> float:
    """Closest distance from the proline's CG/CD to the O of residues i-3 and i-4."""
    ring = atoms[(atoms.res_id == pro_res_id) & np.isin(atoms.atom_name, ["CG", "CD"])]
    carbonyls = atoms[
        np.isin(atoms.res_id, [pro_res_id - 3, pro_res_id - 4]) & (atoms.atom_name == "O")
    ]
    assert len(ring) == 2 and len(carbonyls) == 2
    return float(np.linalg.norm(ring.coord[:, None] - carbonyls.coord[None], axis=2).min())


# -- The helper ----------------------------------------------------------------


def test_helper_returns_psi_for_the_three_residues_before_a_helical_proline() -> None:
    names = list(HELIX.replace("A", "ALA ").replace("P", "PRO ").split())
    helical = [True] * len(names)
    expected = {PRO - offset: psi for offset, psi in PROLINE_KINK_PSI.items()}
    got = {i: proline_kink_psi(i, names, helical) for i in range(len(names))}
    assert {i: v for i, v in got.items() if v is not None} == expected


@pytest.mark.parametrize(
    ("names", "helical", "why"),
    [
        (["ALA", "ALA", "ALA", "PRO", "ALA"], [True] * 5, "proline in the first turn"),
        (["ALA"] * 4 + ["D-PRO"] + ["ALA"], [True] * 6, "D-proline"),
        (["ALA"] * 4 + ["PRO", "ALA"], [True, True, False, True, True, True], "helix broken"),
        (["ALA"] * 4 + ["PRO", "ALA"], [True] * 4 + [False, True], "proline not helical"),
    ],
)
def test_helper_leaves_other_prolines_alone(
    names: list[str], helical: list[bool], why: str
) -> None:
    assert all(proline_kink_psi(i, names, helical) is None for i in range(len(names))), why


def test_helper_nearest_proline_wins() -> None:
    names = ["ALA"] * 6 + ["PRO", "PRO", "ALA"]
    # Index 4 is two before the first proline and three before the second.
    assert proline_kink_psi(4, names, [True] * len(names)) == PROLINE_KINK_PSI[2]


# -- The generators -----------------------------------------------------------


def test_helix_opens_ahead_of_a_mid_helix_proline() -> None:
    for seed in range(5):
        atoms = _atoms(generate_pdb_content(sequence_str=HELIX, seed=seed))
        _, psi, _ = struc.dihedral_backbone(atoms)
        for offset, value in PROLINE_KINK_PSI.items():
            assert np.degrees(psi[PRO - offset]) == pytest.approx(value, abs=0.5)
        assert _ring_contact(atoms, PRO + 1) >= MIN_RING_CONTACT


def test_drift_still_applies_to_the_kinked_residues() -> None:
    atoms = _atoms(generate_pdb_content(sequence_str=HELIX, seed=3, drift=10.0))
    _, psi, _ = struc.dihedral_backbone(atoms)
    deviations = [abs(np.degrees(psi[PRO - k]) - v) for k, v in PROLINE_KINK_PSI.items()]
    assert max(deviations) > 0.5


def test_explicit_psi_angles_are_not_overridden() -> None:
    n = len(HELIX)
    atoms = _atoms(
        generate_pdb_content(sequence_str=HELIX, seed=1, phi_list=[-57.0] * n, psi_list=[-47.0] * n)
    )
    _, psi, _ = struc.dihedral_backbone(atoms)
    assert np.degrees(psi[PRO - 3]) == pytest.approx(-47.0, abs=0.5)


def test_batched_generator_opens_the_helix_in_every_chain() -> None:
    stack = (
        BatchedGenerator(f"{HELIX}:{HELIX}", n_batch=2, full_atom=True)
        .generate_batch(seed=1, conformation="alpha")
        .to_stack()
    )
    # The batched output numbers residues across chains: chain B's proline is 9 + 16.
    for model in range(stack.stack_depth()):
        for pro_res_id in (PRO + 1, PRO + 1 + len(HELIX)):
            assert _ring_contact(stack[model], pro_res_id) >= MIN_RING_CONTACT
