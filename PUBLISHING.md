# Releasing synth-pdb

Releases are versioned from Git tags with `setuptools_scm` and published to PyPI by the GitHub Actions workflow at `.github/workflows/publish.yml`. The workflow uses PyPI Trusted Publishing (GitHub OIDC); maintainers do not need a long-lived PyPI token in GitHub secrets.

## Before a release

1. Choose the next semantic version after checking the latest GitHub tag and PyPI release. Use a patch release for backward-compatible fixes, a minor release for backward-compatible features, and a major release for intentional breaking API changes.
2. Add a `CHANGELOG.md` entry describing user-visible changes and any installation or compatibility impact.
3. Open and merge a pull request to the default branch. Require the relevant CI checks to pass, including tests, typing, linting, and documentation checks.
4. Build and inspect the distributions locally with the helper below. It uses an isolated temporary output directory and does not upload anything or remove existing build files.

```bash
python -m pip install build twine
./publish.sh
```

The helper builds both the wheel and source distribution and runs `twine check` on them. This supplements CI; it does not replace the test suite or a clean-install smoke check.

## Versioning

The package version is dynamic in `pyproject.toml`:

```toml
dynamic = ["version"]

[tool.setuptools_scm]
version_file = "synth_pdb/_version.py"
```

Do not add or edit a static `version = ...` field. `setuptools_scm` reads the version from the nearest version tag. Release tags use the `v` prefix, for example `v1.40.0`; the built package version is `1.40.0`. Commits after a tag receive development versions until the next release tag.

## Publish through GitHub Actions

1. From the merged default-branch commit, create and push an annotated tag for the chosen version:

   ```bash
   git switch master
   git pull --ff-only
   git tag -a v1.40.0 -m "Release v1.40.0"
   git push origin v1.40.0
   ```

   Substitute the actual next version. Confirm the tag points at the commit whose CI checks passed.

2. Create a GitHub Release using that existing tag. Publishing the GitHub Release triggers `.github/workflows/publish.yml`.
3. The workflow builds the wheel and source distribution, checks their metadata, stores them as workflow artifacts, then publishes those exact artifacts to PyPI using the `pypi` GitHub environment and Trusted Publishing.

The repository must be configured as a Trusted Publisher for the `pypi` environment and the `publish.yml` workflow. If the environment has required reviewers, approve the deployment after reviewing the release. Do not add a PyPI API token as a workflow secret.

## Step 5: Verify the published release

After the publish workflow succeeds:

1. Confirm the expected version and both distribution files appear on [PyPI](https://pypi.org/project/synth-pdb/).
2. Check the PyPI provenance/attestation links for the expected GitHub repository, `publish.yml` workflow, and release tag.
3. Install the release in a clean virtual environment and run a core CLI smoke check. If the release changes optional dependencies, also install and exercise the affected extras, such as `synth-pdb[physics]`.
4. Confirm the GitHub Release notes and `CHANGELOG.md` describe the same release.

PyPI uploads are immutable: a file cannot be replaced with another file under the same project version. If a release artifact is wrong, follow PyPI's guidance and publish a new version rather than trying to overwrite it.

## TestPyPI

The current GitHub Actions workflow publishes to production PyPI only. TestPyPI is optional and is not configured by `publish.sh`. If a TestPyPI release is needed, configure a separate Trusted Publisher for TestPyPI and a dedicated workflow/environment; do not reuse production credentials or manually upload with a long-lived token.

## References

- [PyPI Trusted Publishing](https://docs.pypi.org/trusted-publishers/)
- [PyPI provenance and attestations](https://docs.pypi.org/attestations/)
- [setuptools_scm versioning](https://setuptools-scm.readthedocs.io/en/stable/usage/)
