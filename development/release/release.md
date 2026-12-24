# Release Process

The authoritative, step-by-step release guide is
[`PUBLISHING.md`](https://github.com/elkins-lab/synth-pdb/blob/master/PUBLISHING.md) in the
repository root. This page summarizes it.

## Versioning

synth-pdb follows [Semantic Versioning](https://semver.org/) (`MAJOR.MINOR.PATCH`).

The version is **not** written in `pyproject.toml`. It is derived from Git tags by
`setuptools_scm`: the tag `v2.1.0` produces package version `2.1.0`, and commits after a
tag get development versions such as `2.1.1.dev3+g1234abc`. Do not add a static
`version = ...` field.

## Release workflow

1. **Prepare a pull request** that moves the `CHANGELOG.md` "Unreleased" entries under the
   new version heading and updates `version` / `date-released` in `CITATION.cff`. Merge it
   once all CI checks pass.
2. **Check the build locally (optional):** `./scripts/check_release_build.sh` builds the wheel and sdist in a
   temporary directory and runs `twine check`. It never uploads anything.
3. **Tag the merged commit** on `master`:

    ```bash
    git switch master
    git pull --ff-only
    git tag -a vX.Y.Z -m "Release vX.Y.Z"
    git push origin vX.Y.Z
    ```

4. **Create a GitHub Release** for that tag. Publishing the release triggers
   `.github/workflows/publish.yml`, which builds the distributions and uploads them to
   PyPI through Trusted Publishing (no API token is stored in the repository).
5. **Verify:** confirm both files on [PyPI](https://pypi.org/project/synth-pdb/), install
   the release in a clean virtual environment and run a CLI smoke test
   (`synth-pdb --version`, a small generation).
6. **Downstream:** Zenodo archives the GitHub Release automatically. Update
   `bioconda_recipe/meta.yaml` with the new version and the sdist's SHA-256 from PyPI.

PyPI files are immutable. If a published artifact is wrong, release a new version rather
than trying to replace it.

## Documentation deployment

The `Deploy Documentation` workflow (`.github/workflows/docs.yml`) builds the site with
`mkdocs build --strict` and publishes it to
[https://elkins-lab.github.io/synth-pdb/](https://elkins-lab.github.io/synth-pdb/) on every
push to `master`.

To preview locally:

```bash
python -m pip install -r requirements-docs.txt
mkdocs serve
```

This starts a server at <http://127.0.0.1:8000> that reloads as you edit.

### Key plugins

- **mkdocstrings**: generates API documentation from Python docstrings.
- **mkdocs-jupyter**: renders the tutorial notebooks.
- **search**: site-wide search.
