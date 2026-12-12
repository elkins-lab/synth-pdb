# Testing

This document describes the testing strategy and procedures for `synth-pdb`.

## Testing Framework

We use [pytest](https://docs.pytest.org/en/stable/) as our primary testing framework. Our test suite is designed to ensure the reliability and correctness of protein structure generation, biophysical calculations, and NMR predictions.

## Test Organization

The `tests/` directory is organized into several subdirectories based on the type of tests:

-   `unit/`: Tests for individual functions and classes in isolation.
-   `functional/`: Tests for end-to-end functionality of the CLI and core modules.
-   `integration/`: Tests that verify the interaction between different modules.
-   `geometry/`: Specialized tests for coordinate transformations and NeRF calculations.

## Running Tests

Run tests in parallel with `pytest-xdist` (part of the `dev` extra). While you work, run the quick tier, which skips tests marked `slow` and is what CI runs on pull requests:

```bash
pytest -n auto -m "not slow"
```

Before opening a pull request, run everything:

```bash
pytest -n auto
```

To run a specific test file:

```bash
pytest tests/test_generator.py
```

When tests run in parallel, `tests/conftest.py` pins OpenMM to the CPU platform with one thread per worker. Several processes sharing a GPU through OpenCL can deadlock on macOS. Serial runs keep normal GPU auto-detection.

Markers registered in `pyproject.toml`: `slow`, `network`, `gnn` and `benchmark`. Mark any test that takes more than a few seconds with `@pytest.mark.slow`, so the quick tier stays quick.

## Coverage

We use `pytest-cov` to measure code coverage. Aim for at least 80% coverage on all core modules.

To run tests with a coverage report:

```bash
pytest --cov=synth_pdb --cov-report=term-missing
```

This will generate a summary in the terminal showing the coverage percentage for each file.

## Continuous Integration (CI)

CI runs on GitHub Actions (`.github/workflows/test.yml`) in two tiers:

-   **Pull requests (quick tier):** four jobs: Ubuntu with Python 3.11 and 3.14, plus one macOS and one Windows job. Each runs `pytest -n auto -m "not slow"`. A new push to a pull request cancels its previous run.
-   **Pushes to `master`, nightly, and manual runs (full tier):** the full 16-job matrix (Linux, macOS, Windows × Python 3.11–3.14 × NumPy 1.26/2.2/2.3) runs every test with coverage, uploaded to Codecov.
-   **Static analysis:** one job runs `mypy` and `ruff` on every run.

Both tiers pass `--dist worksteal`, so an idle worker takes queued tests from a busy one instead of waiting behind a long test. Any single test fails after an hour (`pytest-timeout`), and jobs have time limits (quick 45 minutes, full 3 hours), so a stuck test fails and is named in the log.

A failure that only the full tier catches, such as one specific to an OS or NumPy version, shows up on `master` or in the nightly run within a day.

## Writing New Tests

When adding new features or fixing bugs, please include corresponding tests:
1.  **For Bugs:** Create a regression test that fails without the fix and passes with it.
2.  **For Features:** Add unit tests for the new functionality and integration tests for its usage within the system.

Please ensure all tests are well-documented and follow the existing naming conventions (`test_*.py`).
