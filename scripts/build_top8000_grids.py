"""Build synth_pdb/reference_data/top8000.npz from the Richardson Lab's Top8000 grids.

The validator's Ramachandran and rotamer checks use MolProbity's Top8000
percentile contour grids (Williams et al. 2018; Hintze et al. 2016), published by
the Richardson Lab at Duke University under CC BY 4.0:
https://github.com/rlabduke/reference_data

This script downloads the grids at a pinned commit (or reads them from a local
directory) and stores them compactly: each grid becomes a float16 array (values
are fractions of the reference data at or below that density), with its axis
bounds and wrap flags alongside. The text files list only non-empty cells, so
every other cell is zero.

Usage:
    python scripts/build_top8000_grids.py            # download pinned commit
    python scripts/build_top8000_grids.py --local DIR  # use downloaded .data files
"""

from __future__ import annotations

import argparse
import urllib.request
from pathlib import Path

import numpy as np

COMMIT = "7b0c33dd2885380f44c49ede639d84d5e87abad9"  # rlabduke/reference_data, 2026-11-12
BASE = f"https://raw.githubusercontent.com/rlabduke/reference_data/{COMMIT}/Top8000"

RAMA = {
    "general": "rama8000-general-noGPIVpreP.data",
    "gly": "rama8000-gly-sym.data",
    "ileval": "rama8000-ileval-nopreP.data",
    "prepro": "rama8000-prepro-noGP.data",
    "transpro": "rama8000-transpro.data",
    "cispro": "rama8000-cispro.data",
}
ROTA = {
    name: f"rota8000-{name}.data"
    for name in (
        "arg",
        "asn",
        "asp",
        "cys",
        "gln",
        "glu",
        "his",
        "ile",
        "leu",
        "lys",
        "met",
        "phetyr",
        "pro",
        "ser",
        "thr",
        "trp",
        "val",
    )
}

OUT = Path(__file__).resolve().parents[1] / "synth_pdb" / "reference_data" / "top8000.npz"


def parse_grid(text: str) -> tuple[np.ndarray, np.ndarray]:
    """Parse one Top8000 ``.data`` grid.

    Returns:
        The values as an array with one axis per dimension, and a
        ``(n_dims, 3)`` array of ``(lower_bound, upper_bound, wraps)`` per axis.

    """
    dims: list[tuple[float, float, int, bool]] = []
    rows: list[list[float]] = []
    for line in text.splitlines():
        if line.startswith("#"):
            parts = line[1:].split()
            if len(parts) == 5 and parts[0].startswith("x") and parts[0].endswith(":"):
                dims.append((float(parts[1]), float(parts[2]), int(parts[3]), parts[4] == "true"))
            continue
        if line.strip():
            rows.append([float(x) for x in line.split()])
    values = np.zeros([n for _, _, n, _ in dims], dtype=np.float32)
    table = np.array(rows)
    index = []
    for k, (lo, hi, n, _) in enumerate(dims):
        width = (hi - lo) / n
        index.append(np.clip(np.floor((table[:, k] - lo) / width), 0, n - 1).astype(int))
    values[tuple(index)] = table[:, -1]
    axes = np.array([(lo, hi, float(wrap)) for lo, hi, _, wrap in dims], dtype=np.float64)
    return values, axes


def read(name: str, subdir: str, local: Path | None) -> str:
    if local is not None:
        return (local / name).read_text()
    with urllib.request.urlopen(f"{BASE}/{subdir}/{name}") as response:  # noqa: S310
        return str(response.read().decode())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--local", type=Path, help="Directory holding the .data files")
    args = parser.parse_args()

    arrays: dict[str, np.ndarray] = {}
    for prefix, files, subdir in (
        ("rama", RAMA, "Top8000_ramachandran_pct_contour_grids"),
        ("rota", ROTA, "Top8000_rotamer_pct_contour_grids"),
    ):
        for key, name in files.items():
            values, axes = parse_grid(read(name, subdir, args.local))
            arrays[f"{prefix}_{key}"] = values.astype(np.float16)
            arrays[f"{prefix}_{key}_axes"] = axes
            print(f"{prefix}_{key}: shape {values.shape}")
    arrays["source_commit"] = np.array(COMMIT)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT, **arrays)
    print(f"Wrote {OUT} ({OUT.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
