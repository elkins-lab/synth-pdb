import numpy as np
import pytest

from synth_pdb.batch_generator import BatchedGenerator
from synth_pdb.orientogram import compute_6d_orientations


def test_orientations_basic_ala_ala():
    """Test 6D orientation calculation for a simple ALA-ALA dipeptide."""
    # B=1, L=2
    # Define coords for N, CA, C, CB for 2 residues
    # Atom names and residue indices
    atom_names = ["N", "CA", "C", "CB", "N", "CA", "C", "CB"]
    res_indices = [1, 1, 1, 1, 2, 2, 2, 2]

    # Simple coordinates: Residue 1 at origin area, Residue 2 shifted by 5A
    coords = np.zeros((1, 8, 3))
    # Res 1
    coords[0, 0] = [0, 0, 0]  # N
    coords[0, 1] = [1, 0, 0]  # CA
    coords[0, 2] = [2, 0, 0]  # C
    coords[0, 3] = [1, 1, 0]  # CB
    # Res 2
    coords[0, 4] = [5, 0, 0]  # N
    coords[0, 5] = [6, 0, 0]  # CA
    coords[0, 6] = [7, 0, 0]  # C
    coords[0, 7] = [6, 1, 0]  # CB

    orientations = compute_6d_orientations(coords, atom_names, res_indices, n_residues=2)

    # Assertions on output keys
    for key in ["dist", "omega", "theta", "phi"]:
        assert key in orientations
        assert orientations[key].shape == (1, 2, 2)

    # Check distances
    # CB1 at (1,1,0), CB2 at (6,1,0) -> dist = 5.0
    assert pytest.approx(orientations["dist"][0, 0, 1]) == 5.0
    assert pytest.approx(orientations["dist"][0, 1, 0]) == 5.0
    assert orientations["dist"][0, 0, 0] == 0.0


def test_orientations_batch():
    """Test that batch processing (B > 1) works correctly."""
    B, L = 2, 3
    atom_names = ["N", "CA", "C", "CB"] * L
    res_indices = []
    for i in range(1, L + 1):
        res_indices.extend([i] * 4)

    coords = np.random.rand(B, len(atom_names), 3)

    orientations = compute_6d_orientations(coords, atom_names, res_indices, n_residues=L)

    for key in ["dist", "omega", "theta", "phi"]:
        assert orientations[key].shape == (B, L, L)


def test_orientations_gly_reconstruction():
    """Test that Glycine virtual C-beta is correctly reconstructed."""
    # B=1, L=2 (ALA-GLY)
    atom_names = ["N", "CA", "C", "CB", "N", "CA", "C"]
    res_indices = [1, 1, 1, 1, 2, 2, 2]

    coords = np.zeros((1, 7, 3))
    # Res 1 (ALA)
    coords[0, 0] = [0, 0, 0]  # N
    coords[0, 1] = [1, 0, 0]  # CA
    coords[0, 2] = [1, 1, 0]  # C
    coords[0, 3] = [2, 0, 0]  # CB
    # Res 2 (GLY) - CB missing
    coords[0, 4] = [5, 0, 0]  # N
    coords[0, 5] = [6, 0, 0]  # CA
    coords[0, 6] = [6, 1, 0]  # C

    orientations = compute_6d_orientations(coords, atom_names, res_indices, n_residues=2)

    # Check that distances between CB1 and reconstructed CB2 are non-zero and reasonable
    assert orientations["dist"][0, 0, 1] > 0
    assert not np.isnan(orientations["dist"][0, 0, 1])

    # The output should have (1, 2, 2) for all keys
    for key in ["dist", "omega", "theta", "phi"]:
        assert orientations[key].shape == (1, 2, 2)
        assert not np.any(np.isnan(orientations[key]))


def test_orientations_edge_cases():
    """Test edge cases like single residue (L=1)."""
    atom_names = ["N", "CA", "C", "CB"]
    res_indices = [1, 1, 1, 1]
    coords = np.random.rand(1, 4, 3)

    orientations = compute_6d_orientations(coords, atom_names, res_indices, n_residues=1)

    assert orientations["dist"][0, 0, 0] == 0.0  # Same residue pair
    for key in ["omega", "theta", "phi"]:
        assert orientations[key].shape == (1, 1, 1)
        assert not np.isnan(orientations[key][0, 0, 0])


def test_virtual_cbeta_matches_real_cbeta():
    """Rebuilt C-betas land on the L side, where the real ones are."""
    n_residues = 8
    batch = BatchedGenerator("ACDEFHIK", n_batch=2, full_atom=True).generate_batch(
        seed=1, conformation="alpha"
    )
    names = np.array(batch.atom_names)
    residues = np.array(batch.residue_indices)
    real = compute_6d_orientations(batch.coords, batch.atom_names, residues.tolist(), n_residues)

    # Strip one C-beta at a time: every distance to it must barely move. Stripping
    # all of them would hide a mirror-image error, which largely cancels in a helix.
    for residue in range(1, n_residues + 1):
        keep = ~((names == "CB") & (residues == residue))
        rebuilt = compute_6d_orientations(
            batch.coords[:, keep], names[keep].tolist(), residues[keep].tolist(), n_residues
        )
        np.testing.assert_allclose(rebuilt["dist"], real["dist"], atol=0.25)
        for key in ("omega", "theta", "phi"):
            assert np.isfinite(rebuilt[key]).all()


def test_backbone_oxygen_is_not_read_as_cbeta():
    """N, CA, C, O input (four atoms per residue) gets rebuilt C-betas, not O."""
    n_residues = 8
    batch = BatchedGenerator("ACDEFHIK", n_batch=2, full_atom=True).generate_batch(
        seed=1, conformation="alpha"
    )
    names = np.array(batch.atom_names)
    residues = np.array(batch.residue_indices)

    def orientations(*atoms: str) -> dict[str, np.ndarray]:
        keep = np.isin(names, atoms)
        return compute_6d_orientations(
            batch.coords[:, keep], names[keep].tolist(), residues[keep].tolist(), n_residues
        )

    with_oxygen = orientations("N", "CA", "C", "O")
    without_oxygen = orientations("N", "CA", "C")
    for key in without_oxygen:
        np.testing.assert_allclose(with_oxygen[key], without_oxygen[key])
    real = orientations("N", "CA", "C", "CB")
    np.testing.assert_allclose(with_oxygen["dist"], real["dist"], atol=0.3)


def test_atom_order_does_not_matter():
    """Atoms are matched by name, so their order within a residue is irrelevant."""
    coords = np.random.default_rng(0).normal(size=(1, 8, 3))
    names = ["N", "CA", "C", "CB"] * 2
    residues = [1, 1, 1, 1, 2, 2, 2, 2]
    order = [3, 2, 1, 0, 7, 6, 5, 4]
    expected = compute_6d_orientations(coords, names, residues, 2)
    shuffled = compute_6d_orientations(coords[:, order], [names[i] for i in order], residues, 2)
    for key in expected:
        np.testing.assert_allclose(shuffled[key], expected[key])
