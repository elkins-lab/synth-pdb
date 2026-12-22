"""Regression checks for terminal oxygen topology and geometry."""

import numpy as np
import pytest

from synth_pdb.batch_generator import BatchedGenerator


@pytest.mark.parametrize("full_atom", [False, True])
@pytest.mark.parametrize("sequence", ["A", "ACDEFGHIK", "ACD:FGH", "A:G"])
def test_batch_terminal_oxygen(sequence: str, full_atom: bool) -> None:
    batch = BatchedGenerator(sequence, n_batch=3, full_atom=full_atom).generate_batch(
        seed=1, drift=5.0
    )
    names = np.asarray(batch.atom_names)
    residues = np.asarray(batch.residue_indices)
    chains = np.asarray(batch.atom_chain_ids)
    assert batch.coords.shape == (3, len(names), 3)
    assert len(names) == len(residues) == len(chains)
    assert np.count_nonzero(names == "OXT") == len(sequence.split(":"))
    assert np.isfinite(batch.coords).all()
    for chain in np.unique(chains):
        last = residues[chains == chain].max()
        mask = (chains == chain) & (residues == last)
        points = {}
        for atom in ("C", "O", "OXT"):
            indices = np.flatnonzero(mask & (names == atom))
            assert len(indices) == 1
            points[atom] = batch.coords[:, indices[0], :]
        a = points["O"] - points["C"]
        b = points["OXT"] - points["C"]
        norms = np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1)
        angle = np.degrees(np.arccos(np.clip(np.sum(a * b, axis=-1) / norms, -1, 1)))
        assert np.all((115.0 <= angle) & (angle <= 130.0))
        np.testing.assert_allclose(
            np.linalg.norm(points["O"] - points["OXT"], axis=-1), 2.2, atol=0.15
        )
        np.testing.assert_allclose(np.linalg.norm(b, axis=-1), 1.25, atol=0.12)
    assert np.count_nonzero(batch.to_stack().atom_name == "OXT") == len(sequence.split(":"))
    assert batch.to_pdb(0).count(" OXT") == len(sequence.split(":"))
