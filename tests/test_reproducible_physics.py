"""Seeded energy minimization and equilibration must be reproducible.

Before this was fixed, two `--minimize --seed 3` runs differed by 0.03-0.2 A per
atom: OpenMM's Modeller.addHydrogens places hydrogens with Python's global
`random` on a platform we did not choose, and the multi-threaded CPU platform is
not bit-for-bit deterministic. See synth_pdb.physics._reproducible_physics.
"""

import logging
import random

import numpy as np
import pytest

mm = pytest.importorskip("openmm", reason="OpenMM not installed; install synth-pdb[physics]")

from synth_pdb.generator import generate_pdb_content  # noqa: E402
from synth_pdb.physics import (  # noqa: E402
    EnergyMinimizer,
    _openmm_seed,
    _reproducible_physics,
)


def _atom_lines(pdb_text: str | bytes | None) -> list[str]:
    assert isinstance(pdb_text, str)
    return [ln for ln in pdb_text.splitlines() if ln.startswith(("ATOM", "HETATM", "SSBOND"))]


def test_seeded_minimization_is_reproducible() -> None:
    runs = [
        _atom_lines(generate_pdb_content(length=8, minimize_energy=True, seed=11)) for _ in range(2)
    ]
    assert runs[0] == runs[1]


@pytest.mark.slow
def test_seeded_cyclic_disulfide_minimization_is_reproducible() -> None:
    """SFTI-1: cyclic closure plus a disulfide exercises the jiggling step."""
    runs = [
        _atom_lines(
            generate_pdb_content(
                sequence_str="GRCTKSIPPICFPD", cyclic=True, minimize_energy=True, seed=3
            )
        )
        for _ in range(2)
    ]
    assert runs[0] == runs[1]
    assert any(ln.startswith("SSBOND") for ln in runs[0])


def test_seeded_physics_leaves_caller_state_untouched() -> None:
    cpu = mm.Platform.getPlatformByName("CPU")
    threads_before = cpu.getPropertyDefaultValue("Threads")
    random.seed(1234)
    np.random.seed(1234)
    expected = (random.random(), np.random.rand())

    random.seed(1234)
    np.random.seed(1234)
    with _reproducible_physics(7):
        assert cpu.getPropertyDefaultValue("Threads") == "1"
        random.random()
        np.random.rand()

    assert (random.random(), np.random.rand()) == expected
    assert cpu.getPropertyDefaultValue("Threads") == threads_before


@pytest.mark.parametrize("seed", [0, 1, -5, 2**40])
def test_openmm_seed_is_valid_and_nonzero(seed: int) -> None:
    # OpenMM treats a random-number seed of 0 as "pick one at random".
    value = _openmm_seed(seed)
    assert 0 < value < 2**31


def test_seeded_integrator_has_fixed_seed() -> None:
    minimizer = EnergyMinimizer(seed=42)
    assert minimizer._new_integrator().getRandomNumberSeed() == _openmm_seed(42)
    assert EnergyMinimizer()._new_integrator().getRandomNumberSeed() == 0


def test_nondeterministic_platform_with_seed_warns(caplog: pytest.LogCaptureFixture) -> None:
    with caplog.at_level(logging.WARNING, logger="synth_pdb.physics"):
        EnergyMinimizer(platform_name="OpenCL", seed=1)
    assert any("not bit-for-bit deterministic" in r.message for r in caplog.records)
