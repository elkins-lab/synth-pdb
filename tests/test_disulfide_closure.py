"""Disulfide closure must not leave the stiff pull force on for the whole minimization.

The pull force (k_pull = 1e8 kJ/mol/nm^2) closes S-S bonds within ~100 iterations.
Left on, single-precision rounding alone produces forces above the minimizer's
tolerance, so it ran until its line search stalled: 5-22 min single-threaded for
human EGF depending on the seed. See synth_pdb.physics.DISULFIDE_CLOSURE_ITERATIONS.
"""

from typing import Any

import numpy as np
import pytest

pytest.importorskip("openmm", reason="OpenMM not installed; install synth-pdb[physics]")

from openmm import app  # noqa: E402

from synth_pdb.generator import generate_pdb_content  # noqa: E402
from synth_pdb.physics import DISULFIDE_CLOSURE_ITERATIONS  # noqa: E402


def _sg_distance(pdb_text: str) -> float:
    sg = [
        np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        for ln in pdb_text.splitlines()
        if ln.startswith("ATOM") and ln[12:16].strip() == "SG"
    ]
    assert len(sg) == 2
    return float(np.linalg.norm(sg[0] - sg[1]))


@pytest.mark.slow
def test_disulfide_pull_is_switched_off_after_closure(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[tuple[Any, float | None]] = []
    original = app.Simulation.minimizeEnergy

    def spy(self: Any, *args: Any, **kwargs: Any) -> Any:
        try:
            k_pull = float(self.context.getParameter("k_pull"))
        except Exception:
            k_pull = None
        calls.append((kwargs.get("maxIterations"), k_pull))
        return original(self, *args, **kwargs)

    monkeypatch.setattr(app.Simulation, "minimizeEnergy", spy)

    pdb = generate_pdb_content(
        sequence_str="GCAGKDACG", conformation="random", minimize_energy=True, seed=1
    )

    # Stage 1: capped closure with the pull on. Stage 2: normal minimization with it off.
    assert calls[0] == (DISULFIDE_CLOSURE_ITERATIONS, pytest.approx(1e8))
    assert calls[1][1] == 0.0
    assert calls[1][0] == 0  # the caller's max_iterations (0 = until converged)

    # The force field's own S-S bond term keeps the disulfide closed.
    assert pdb.count("SSBOND") == 1
    assert 1.95 <= _sg_distance(pdb) <= 2.15
