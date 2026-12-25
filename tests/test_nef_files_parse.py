"""The NEF files the command line writes can be read by a standard STAR parser."""

from pathlib import Path
from unittest.mock import patch

import pytest

from synth_pdb.main import main

pynmrstar = pytest.importorskip("pynmrstar")


def test_cli_nef_files_parse(tmp_path: Path) -> None:
    out = tmp_path / "x.pdb"
    argv = ["synth-pdb", "--sequence", "AHKDCGWE", "--conformation", "alpha", "--seed", "7"]
    argv += ["--gen-nef", "--gen-shifts", "--gen-relax", "--output", str(out)]
    with patch("sys.argv", argv):
        main()

    expected = {
        "x.nef": "nef_distance_restraint_list",
        "x_shifts.nef": "nef_chemical_shift_list",
        "x_relax.nef": "synth_nmr_relaxation_list",
    }
    assert {p.name for p in tmp_path.glob("*.nef")} == set(expected)
    for name, category in expected.items():
        entry = pynmrstar.Entry.from_file(str(tmp_path / name))
        categories = [frame.category for frame in entry]
        assert categories[:2] == ["nef_nmr_meta_data", "nef_molecular_system"]
        assert set(categories[2:]) == {category}
