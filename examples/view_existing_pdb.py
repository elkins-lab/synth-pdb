#!/usr/bin/env python3
"""Open an existing PDB file in the synth-pdb browser viewer.

This does not generate a new structure. It only loads coordinates and launches
the 3Dmol.js HTML viewer — useful for inspecting experimental PDBs, previously
saved synthetic files, or the sample structures shipped under examples/.

Usage (from repository root, after installing synth-pdb):

    python examples/view_existing_pdb.py
    python examples/view_existing_pdb.py examples/1D3Z.pdb
    python examples/view_existing_pdb.py path/to/any.pdb --style stick --color element
"""

from __future__ import annotations

import argparse
from pathlib import Path

from synth_pdb.viewer import view_structure_in_browser

# Default: ubiquitin sample shipped with the repository
_REPO_ROOT = Path(__file__).resolve().parent
_DEFAULT_PDB = _REPO_ROOT / "1UBQ.pdb"


def main() -> None:
    parser = argparse.ArgumentParser(
        description="View an existing PDB file in the synth-pdb browser viewer "
        "(no structure generation)."
    )
    parser.add_argument(
        "pdb_path",
        nargs="?",
        default=str(_DEFAULT_PDB),
        help=f"Path to a PDB file (default: {_DEFAULT_PDB.name})",
    )
    parser.add_argument(
        "--style",
        default="cartoon",
        choices=["cartoon", "stick", "sphere", "line"],
        help="Initial 3D representation (default: cartoon)",
    )
    parser.add_argument(
        "--color",
        default="spectrum",
        choices=["spectrum", "chain", "ss", "element", "white"],
        help="Initial color scheme (default: spectrum)",
    )
    parser.add_argument(
        "--no-hbonds",
        action="store_true",
        help="Disable backbone hydrogen-bond display",
    )
    args = parser.parse_args()

    path = Path(args.pdb_path)
    if not path.is_file():
        raise SystemExit(f"PDB file not found: {path}")

    pdb_text = path.read_text(encoding="utf-8", errors="replace")
    view_structure_in_browser(
        pdb_text,
        filename=path.name,
        style=args.style,
        color=args.color,
        show_hbonds=not args.no_hbonds,
    )
    print(f"Opened viewer for {path.resolve()}")


if __name__ == "__main__":
    main()
