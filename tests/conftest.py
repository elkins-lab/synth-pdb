import os
from collections.abc import Iterator

import pytest

# Plotting tests draw off-screen. matplotlib is optional (the `viz` extra), so
# suites run with a lighter install, such as the web demo's, still load.
try:
    import matplotlib
except ImportError:
    pass
else:
    matplotlib.use("Agg")

# Parallel test runs (pytest-xdist) pin OpenMM to the CPU platform.
#
# Several worker processes sharing one GPU through OpenCL can deadlock on macOS:
# a single unseeded minimization hung for 100 minutes on a GitHub macOS runner
# until its worker crashed, and the same happened locally with 8 workers. One
# OpenMM thread per worker also avoids oversubscribing the CPU, since xdist
# already starts one worker per core. Serial runs keep normal auto-detection.
_IN_XDIST_WORKER = bool(os.environ.get("PYTEST_XDIST_WORKER"))
if _IN_XDIST_WORKER:
    os.environ.setdefault("OPENMM_DEFAULT_PLATFORM", "CPU")  # contexts with no platform
    os.environ.setdefault("OPENMM_CPU_THREADS", "1")


@pytest.fixture(autouse=True)
def _pin_openmm_to_cpu_in_parallel_runs() -> Iterator[None]:
    """Before each test in an xdist worker, point synth-pdb's platform cache at CPU.

    synth-pdb probes CUDA/Metal/OpenCL explicitly unless the cache is set. It is
    re-pinned per test because some platform-selection tests reset it to None.
    """
    if _IN_XDIST_WORKER:
        try:
            import openmm

            from synth_pdb import physics

            physics._BEST_PLATFORM_CACHE["platform"] = openmm.Platform.getPlatformByName("CPU")
            physics._BEST_PLATFORM_CACHE["props"] = {}
        except ImportError:
            pass
    yield
