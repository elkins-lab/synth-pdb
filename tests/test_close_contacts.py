"""Close-contact warnings, calibrated on experimental structures.

The clash check only flags atoms under 0.5 A apart. Close contacts (heavy atoms
under 2.2 A, pairs with a hydrogen under 1.3 A, metal pairs under 1.8 A) are
reported as warnings, or as violations with ``strict_clashes=True``. None of the
experimental reference structures in the repository has any.
"""

import io
from pathlib import Path

import biotite.structure.io.pdb as pdb
import numpy as np
import pytest

from synth_pdb.generator import generate_pdb_content
from synth_pdb.validator import PDBValidator

ROOT = Path(__file__).resolve().parents[1]


def _first_model(path: Path) -> str:
    lines = []
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM", "HETATM")) and line[17:20] not in ("HOH", "WAT", "DOD"):
            if line[16] in " A":  # first alternate conformation only
                lines.append(line)
    return "\n".join(lines) + "\nEND\n"


def _contacts(validator: PDBValidator) -> list[str]:
    return [w for w in validator.get_warnings() if w.startswith("Close contact")]


@pytest.mark.parametrize("name", ["1UBQ.pdb", "1D3Z.pdb", "1PIT.pdb", "5PTI.pdb"])
def test_experimental_structures_have_no_close_contacts(name: str) -> None:
    v = PDBValidator(pdb_content=_first_model(ROOT / "examples" / name))
    v.validate_steric_clashes()
    assert _contacts(v) == []
    assert v.get_violations() == []


def test_atom_array_input_uses_full_bonds() -> None:
    # AtomArray input has no PDB text; bonds must still cover side chains, or
    # every side-chain bond would be reported as a contact.
    text = _first_model(ROOT / "examples" / "1UBQ.pdb")
    atoms = pdb.PDBFile.read(io.StringIO(text)).get_structure(model=1)
    v = PDBValidator(atoms)
    v.validate_steric_clashes()
    assert _contacts(v) == []


def _two_atoms(distance: float, elements: tuple[str, str] = ("C", "C")) -> str:
    rows = []
    for k, (res, element) in enumerate(zip((1, 3), elements)):
        name = element if element != "ZN" else "ZN"
        rows.append(
            f"HETATM{k + 1:5d} {name:<4} UNL A{res:4d}    {k * distance:8.3f}{0.0:8.3f}{0.0:8.3f}"
            f"  1.00  0.00          {element:>2}"
        )
    return "\n".join(rows) + "\nEND\n"


def test_close_heavy_pair_is_a_warning_then_a_strict_violation() -> None:
    text = _two_atoms(1.9)
    v = PDBValidator(pdb_content=text)
    v.validate_steric_clashes()
    assert len(_contacts(v)) == 1 and v.get_violations() == []
    strict = PDBValidator(pdb_content=text, strict_clashes=True)
    strict.validate_steric_clashes()
    assert any(x.startswith("Close contact") for x in strict.get_violations())


@pytest.mark.parametrize(
    ("distance", "elements", "reported"),
    [
        (2.3, ("C", "C"), False),
        (1.2, ("H", "H"), True),
        (1.4, ("H", "H"), False),
        (2.1, ("ZN", "S"), False),  # metal-ligand distance
        (1.6, ("ZN", "S"), True),
        (0.3, ("C", "C"), False),  # already a 0.5 A clash, not repeated
    ],
)
def test_limits_by_pair_type(distance: float, elements: tuple[str, str], reported: bool) -> None:
    v = PDBValidator(pdb_content=_two_atoms(distance, elements))
    v.validate_steric_clashes()
    assert bool(_contacts(v)) is reported


def test_histidine_variants_and_renamed_hydrogens_are_bonded() -> None:
    # Force fields name histidines HIE/HID/HIP; NMR files often call the amide H "HN".
    # Capped, so the test does not depend on the C-terminal carboxyl geometry.
    text = generate_pdb_content(sequence_str="AHAHAHA", seed=1, cap_termini=True)
    assert " HIS " in text
    renamed = text.replace(" H   ALA", " HN  ALA")
    variants = [text.replace(" HIS ", f" {name} ") for name in ("HIE", "HID", "HIP")]
    for content in (text, renamed, *variants):
        v = PDBValidator(pdb_content=content)
        v.validate_steric_clashes()
        assert _contacts(v) == []


def test_disulfide_is_not_a_contact() -> None:
    v = PDBValidator(pdb_content=_first_model(ROOT / "examples" / "5PTI.pdb"))
    v.validate_steric_clashes()
    assert "SSBOND" not in "".join(_contacts(v))
    assert _contacts(v) == []


def test_cli_flag_implies_validation_and_records_itself(tmp_path: Path) -> None:
    from unittest.mock import patch

    from synth_pdb.main import main

    out = tmp_path / "s.pdb"
    with patch(
        "sys.argv",
        [
            "synth_pdb",
            "--sequence",
            "AAAAA",
            "--seed",
            "1",
            "--strict-clashes",
            "--output",
            str(out),
        ],
    ):
        main()
    assert "--strict-clashes" in out.read_text()


def test_nme_cap_sits_in_the_peptide_plane() -> None:
    # The NME nitrogen used to land 0.9 A from the last carbonyl O (found by the
    # close-contact check): the cap assumed psi = 135 but O stayed where the free
    # C-terminus had put it.
    import biotite.structure as struc

    text = generate_pdb_content(sequence_str="ACDEFGHIKL", seed=1, cap_termini=True)
    atoms = pdb.PDBFile.read(io.StringIO(text)).get_structure(model=1)
    nme = atoms[atoms.res_name == "NME"].res_id[0]

    def g(res_id: int, name: str):  # type: ignore[no-untyped-def]
        return atoms[(atoms.res_id == res_id) & (atoms.atom_name == name)][0].coord

    angle = np.degrees(struc.angle(g(nme - 1, "O"), g(nme - 1, "C"), g(nme, "N")))
    assert 118.0 <= angle <= 127.0
    assert np.linalg.norm(g(nme - 1, "O") - g(nme, "CH3")) > 2.5
