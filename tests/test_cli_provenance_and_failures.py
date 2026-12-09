"""CLI provenance, --version, validator warnings, and loud failures for missing extras."""

from __future__ import annotations

import logging

import pytest

from synth_pdb import __version__, main
from synth_pdb.generator import generate_pdb_content
from synth_pdb.validator import PDBValidator


def _remark3_command(content: str) -> str:
    lines = content.splitlines()
    single = [line for line in lines if line.startswith("REMARK 3  Command: ")]
    if single:
        return single[0][len("REMARK 3  Command: ") :]
    return "".join(line[12:] for line in lines if line.startswith("REMARK 3    "))


def test_version_flag(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as excinfo:
        main.build_parser().parse_args(["--version"])
    assert excinfo.value.code == 0
    assert capsys.readouterr().out.strip() == f"synth-pdb {__version__}"


def test_header_records_version_and_exact_command(tmp_path, mocker) -> None:
    output = tmp_path / "helix.pdb"
    argv = ["--length", "6", "--conformation", "alpha", "--seed", "7", "--output", str(output)]
    mocker.patch("sys.argv", ["synth-pdb", *argv])
    main.main()

    content = output.read_text()
    assert f"REMARK 3  SYNTH-PDB VERSION: {__version__}" in content
    command = _remark3_command(content)
    # Every flag the user passed is recorded, including ones equal to defaults
    # (the old reconstruction silently dropped --conformation alpha).
    for token in argv:
        assert token in command


def test_build_command_string_quotes_arguments() -> None:
    import argparse

    command = main._build_command_string(
        argparse.Namespace(), argv=["--structure", "1-5:alpha,6-10:beta", "--seed", "1"]
    )
    assert command == "synth-pdb --structure 1-5:alpha,6-10:beta --seed 1"
    spaced = main._build_command_string(argparse.Namespace(), argv=["--prompt", "a helix"])
    assert spaced == "synth-pdb --prompt 'a helix'"


def test_api_header_records_version_without_command() -> None:
    pdb = generate_pdb_content(length=4, seed=1)
    assert f"REMARK 3  SYNTH-PDB VERSION: {__version__}" in pdb
    assert "REMARK 3  Command:" not in pdb


def test_minimize_without_openmm_raises(mocker) -> None:
    mocker.patch("synth_pdb.physics.HAS_OPENMM", False)
    with pytest.raises(ImportError, match=r"synth-pdb\[physics\]"):
        generate_pdb_content(length=5, minimize_energy=True, seed=1)


def test_cli_minimize_without_openmm_exits_nonzero(tmp_path, mocker) -> None:
    mocker.patch("synth_pdb.physics.HAS_OPENMM", False)
    output = tmp_path / "m.pdb"
    mocker.patch("sys.argv", ["synth-pdb", "--length", "5", "--minimize", "--output", str(output)])
    with pytest.raises(SystemExit) as excinfo:
        main.main()
    assert excinfo.value.code == 1
    assert not output.exists(), "No file should be written when minimization cannot run."


def test_cryo_em_without_mrcfile_exits_cleanly(mocker, caplog) -> None:
    mocker.patch("synth_pdb.cryo_em.HAS_MRCFILE", False)
    density = mocker.patch("synth_pdb.cryo_em.generate_density_map")
    mocker.patch("sys.argv", ["synth-pdb", "--mode", "cryo-em", "--length", "5"])
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit) as excinfo:
        main.main()
    assert excinfo.value.code == 1
    assert "synth-pdb[cryo-em]" in caplog.text
    density.assert_not_called()


ODD_CYS_SEQUENCE = "ACDEFGHIKLMNPQRSTVWY"  # one cysteine


def test_sequence_heuristics_are_warnings_in_validate_all() -> None:
    pdb = generate_pdb_content(sequence_str=ODD_CYS_SEQUENCE, conformation="alpha", seed=0)
    validator = PDBValidator(pdb)
    validator.validate_all()
    assert any("Cysteine Count" in w for w in validator.get_warnings())
    assert not any(v.startswith("Sequence improbability") for v in validator.get_violations())


def test_direct_sequence_check_still_reports_violations() -> None:
    pdb = generate_pdb_content(sequence_str=ODD_CYS_SEQUENCE, conformation="alpha", seed=0)
    validator = PDBValidator(pdb)
    validator.validate_sequence_improbabilities()
    assert any("Cysteine Count" in v for v in validator.get_violations())
    assert validator.get_warnings() == []


def test_guarantee_valid_succeeds_for_documented_command(tmp_path, mocker) -> None:
    """`synth-pdb --length 15 --guarantee-valid --max-attempts 200` used to give up."""
    output = tmp_path / "valid.pdb"
    mocker.patch(
        "sys.argv",
        [
            "synth-pdb",
            "--length",
            "15",
            "--guarantee-valid",
            "--max-attempts",
            "20",
            "--seed",
            "0",
            "--output",
            str(output),
        ],
    )
    main.main()
    assert output.exists()


def test_guarantee_valid_with_fixed_odd_cysteine_sequence(tmp_path, mocker) -> None:
    """A fixed sequence with one Cys could never pass before (retries cannot change it)."""
    output = tmp_path / "fixed.pdb"
    mocker.patch(
        "sys.argv",
        [
            "synth-pdb",
            "--sequence",
            ODD_CYS_SEQUENCE,
            "--guarantee-valid",
            "--max-attempts",
            "20",
            "--seed",
            "0",
            "--output",
            str(output),
        ],
    )
    main.main()
    assert output.exists()
