#!/usr/bin/env bash
# Build and validate release distributions locally. Publishing is handled by
# .github/workflows/publish.yml through PyPI Trusted Publishing.

set -euo pipefail

if [[ $# -gt 0 ]]; then
    echo "Usage: ./publish.sh" >&2
    echo "This helper validates a build only; create a GitHub Release to publish." >&2
    exit 2
fi

REPO_DIR="$(cd -- "$(dirname -- "$0")" && pwd)"
cd "$REPO_DIR"

CHECK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/synth-pdb-release.XXXXXX")"
trap 'rm -rf "$CHECK_DIR"' EXIT

echo "Building wheel and source distribution in a temporary directory..."
python -m build --sdist --wheel --outdir "$CHECK_DIR"

echo "Checking distribution metadata..."
python -m twine check "$CHECK_DIR"/*

echo "Validated release artifacts:"
ls -lh "$CHECK_DIR"
echo "Nothing was uploaded. Publish by creating a GitHub Release for a version tag."
