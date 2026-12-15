"""Validation against MolProbity's Top8000 reference data.

Before: hand-drawn Ramachandran polygons, a short rotamer list matched within
40 degrees, and a flat 5-degree bond-angle tolerance. A 1.8 A crystal structure
(1UBQ) got 5 Ramachandran, 31 rotamer and 22 bond-angle violations; MolProbity
reports no Ramachandran outliers for it.
"""

import itertools
from pathlib import Path

import pytest

from synth_pdb.data import BACKBONE_DEPENDENT_ROTAMER_LIBRARY, ROTAMER_LIBRARY
from synth_pdb.generator import generate_pdb_content
from synth_pdb.top8000 import (
    _grids,
    ramachandran_category,
    ramachandran_status,
    rotamer_status,
)
from synth_pdb.validator import PDBValidator

ROOT = Path(__file__).resolve().parents[1]
CRYSTAL = [
    "examples/1UBQ.pdb",
    "artifacts/benchmark_cache/1PGB.pdb",
    "examples/3E0H.pdb",
    "artifacts/benchmark_cache/1D3Z.pdb",
]


def test_packaged_grids_and_provenance() -> None:
    grids = _grids()
    assert str(grids["source_commit"]) == "7b0c33dd2885380f44c49ede639d84d5e87abad9"
    assert grids["rama_general"].shape == (180, 180)
    assert grids["rota_lys"].shape == (36, 36, 36, 36)
    notice = (ROOT / "synth_pdb" / "reference_data" / "README.md").read_text(encoding="utf-8")
    assert "CC BY 4.0" in notice and "Richardson Lab" in notice


@pytest.mark.parametrize(
    ("category", "phi", "psi", "status"),
    [
        ("general", -63.0, -43.0, "Favored"),  # alpha helix
        ("general", -120.0, 130.0, "Favored"),  # beta strand
        ("general", 120.0, -60.0, "Outlier"),
        ("general", 0.0, 0.0, "Outlier"),
        ("gly", 80.0, 10.0, "Favored"),  # left-handed region, common for Gly
        ("transpro", -65.0, 145.0, "Favored"),  # polyproline II
        ("transpro", 60.0, 60.0, "Outlier"),  # proline phi is locked near -65
    ],
)
def test_ramachandran_points(category: str, phi: float, psi: float, status: str) -> None:
    assert ramachandran_status(category, phi, psi)[0] == status


def test_ramachandran_categories() -> None:
    assert ramachandran_category("GLY", "ALA", 180.0) == "gly"
    assert ramachandran_category("PRO", "ALA", 180.0) == "transpro"
    assert ramachandran_category("PRO", "ALA", 5.0) == "cispro"
    assert ramachandran_category("ALA", "PRO", 180.0) == "prepro"
    assert ramachandran_category("VAL", "ALA", 180.0) == "ileval"
    assert ramachandran_category("HIE", "ALA", 180.0) == "general"


def test_rotamer_points_and_symmetry() -> None:
    assert rotamer_status("LEU", [-66.0, 174.0])[0] == "Favored"  # mt
    assert rotamer_status("LEU", [180.0, 180.0])[0] == "Outlier"  # tt
    assert rotamer_status("ALA", []) is None
    # The Phe ring is symmetric: chi2 and chi2 + 180 are the same conformation.
    assert rotamer_status("PHE", [-65.0, 90.0]) == rotamer_status("PHE", [-65.0, -90.0])
    # Asp carboxylate likewise.
    assert rotamer_status("ASP", [-70.0, -15.0]) == rotamer_status("ASP", [-70.0, 165.0])


@pytest.mark.parametrize("path", CRYSTAL)
def test_crystal_structures_pass_the_backbone_checks(path: str) -> None:
    v = PDBValidator(pdb_content=(ROOT / path).read_text())
    v.validate_all()
    violations = v.get_violations()
    assert not [x for x in violations if x.startswith("Ramachandran")]
    assert len([x for x in violations if x.startswith("Bond angle")]) <= 3
    report = v.get_rotamer_quality_report()
    # Older structures have some real outliers (1PGB, from 1992: 5 of 46 side chains).
    assert report["outlier_pct"] < 15.0
    assert v.get_ramachandran_statistics()["favored_pct"] >= 98.0


def test_every_library_rotamer_is_favored() -> None:
    # The generator's rotamers must themselves pass: the valine, leucine and
    # glutamine entries were wrong before (see CHANGELOG).
    entries = [(res, rot) for res, rots in ROTAMER_LIBRARY.items() for rot in rots]
    entries += [
        (res, rot)
        for res, sets in BACKBONE_DEPENDENT_ROTAMER_LIBRARY.items()
        for rots in sets.values()
        for rot in rots
    ]
    for res, rot in entries:
        keys = sorted(k for k in rot if k.startswith("chi"))
        for chis in itertools.product(*(rot[k] for k in keys)):
            assessed = rotamer_status(res, list(chis))
            if assessed is not None:
                assert assessed[0] == "Favored", (res, chis, assessed)


@pytest.mark.parametrize("conformation", ["alpha", "beta", "ppii"])
def test_generated_regular_structures_pass(conformation: str) -> None:
    for seed in range(3):
        text = generate_pdb_content(
            sequence_str="ACDEFGHIKLMNPQRSTVWY", conformation=conformation, seed=seed
        )
        v = PDBValidator(pdb_content=text)
        v.validate_all()
        assert v.get_violations() == [], (conformation, seed)


def test_legacy_bond_angle_tolerance_is_kept() -> None:
    # The quality filter's features call validate_bond_angles(tolerance=...) and
    # were trained with the old fixed-tolerance rule.
    v = PDBValidator(pdb_content=(ROOT / "examples" / "1UBQ.pdb").read_text())
    v.validate_bond_angles(tolerance=5.0)
    legacy = len(v.violations)
    v.violations = []
    v.validate_bond_angles()
    assert legacy > len(v.violations)
