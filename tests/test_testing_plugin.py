"""The synth_pdb pytest plugin: fixtures for reproducible synthetic structures."""

from pathlib import Path

import pytest

from synth_pdb.nef_io import supports_chain_mapping
from synth_pdb.testing import SyntheticStructure, make_structure, write_nef_restraints

pytest_plugins = ["pytester"]


def test_default_structure(synth_pdb_structure: SyntheticStructure) -> None:
    atoms = synth_pdb_structure.atoms
    assert synth_pdb_structure.sequence == "ACDEFGHIKL"
    assert len(set(atoms.res_id)) == 10
    assert synth_pdb_structure.pdb.startswith("HEADER")


@pytest.mark.synth_pdb(sequence="AAAAAAAAAAAA", conformation="beta", seed=3)
def test_marker_changes_the_structure(synth_pdb_structure: SyntheticStructure) -> None:
    assert synth_pdb_structure.conformation == "beta"
    assert synth_pdb_structure.seed == 3
    assert len(set(synth_pdb_structure.atoms.res_id)) == 12


def test_same_arguments_give_the_same_structure() -> None:
    first = make_structure(sequence="ACDEF", seed=7)
    assert make_structure(sequence="ACDEF", seed=7) is first  # cached
    # Reproducible beyond the cache: a fresh build gives identical coordinates.
    from synth_pdb.generator import generate_pdb_content

    rebuilt = generate_pdb_content(sequence_str="ACDEF", conformation="alpha", seed=7)
    strip = lambda t: [l for l in t.splitlines() if l.startswith(("ATOM", "HETATM"))]  # noqa: E731
    assert strip(rebuilt) == strip(first.pdb)
    assert make_structure(sequence="ACDEF", seed=8).pdb != first.pdb


def test_factory_passes_generator_options(synth_pdb_factory) -> None:  # type: ignore[no-untyped-def]
    capped = synth_pdb_factory(sequence="AAAAA", seed=1, cap_termini=True)
    names = set(capped.atoms.res_name)
    assert {"ACE", "NME"} <= names
    assert capped.options == {"cap_termini": True}


def test_documented_examples_build(synth_pdb_factory) -> None:  # type: ignore[no-untyped-def]
    dimer = synth_pdb_factory(sequence="ACDEF:GHIKL", seed=1)
    assert set(dimer.atoms.chain_id) == {"A", "B"}
    mixed = synth_pdb_factory(sequence="AAAAAAAAAA", seed=1, structure="1-5:alpha,6-10:beta")
    assert len(set(mixed.atoms.res_id)) == 10


def test_atoms_are_fresh_copies(synth_pdb_structure: SyntheticStructure) -> None:
    first = synth_pdb_structure.atoms
    first.coord += 100.0
    assert (synth_pdb_structure.atoms.coord != first.coord).all()


def test_files(synth_pdb_file: Path, synth_nef_file: Path) -> None:
    assert synth_pdb_file.suffix == ".pdb" and "ATOM" in synth_pdb_file.read_text()
    nef = synth_nef_file.read_text()
    assert "nef_distance_restraint" in nef
    assert all(res in nef for res in ("ALA", "CYS", "ASP", "LEU"))  # the structure's residues


def test_nef_restraints_for_any_structure(tmp_path: Path) -> None:
    path = write_nef_restraints(make_structure(sequence="GAGAG", seed=2), tmp_path / "r.nef")
    assert "nef_distance_restraint" in path.read_text()


def test_plugin_works_in_a_user_test_suite(pytester: pytest.Pytester) -> None:
    # A test file in a separate project uses the fixtures without importing them.
    pytester.makepyfile(
        """
        import pytest

        def test_helix(synth_pdb_structure):
            assert synth_pdb_structure.atoms.res_id.max() == 10

        @pytest.mark.synth_pdb(sequence="ACDEFGHIKLMNPQRSTVWY", conformation="beta", seed=1)
        def test_strand(synth_pdb_file):
            assert synth_pdb_file.read_text().count(" CA ") == 20
        """
    )
    result = pytester.runpytest("-p", "synth_pdb", "--strict-markers")
    result.assert_outcomes(passed=2)


def _sequence_rows(nef: str) -> list[tuple[str, str, str]]:
    """Return (chain_code, sequence_code, residue_name) for each _nef_sequence row."""
    rows = []
    for line in nef.splitlines():
        parts = line.split()
        if len(parts) == 7 and parts[4] in {"start", "middle", "end", "single"}:
            rows.append((parts[1], parts[2], parts[3]))
    return rows


def test_nef_sequence_matches_a_three_letter_sequence(tmp_path: Path) -> None:
    """A dashed three-letter sequence names the right residues, one row each.

    `structure.sequence` echoes the caller's argument, so for three-letter input it
    used to be read one character at a time: a five-residue peptide was written as
    nineteen residues, "ALA LEU ALA UNK GLY ...".
    """
    structure = make_structure(sequence="ALA-GLU-ALA-ALA-ALA", conformation="alpha", seed=0)
    nef = write_nef_restraints(structure, tmp_path / "three.nef").read_text()

    rows = _sequence_rows(nef)
    assert [name for _, _, name in rows] == ["ALA", "GLU", "ALA", "ALA", "ALA"]
    assert {chain for chain, _, _ in rows} == {"A"}


requires_chain_mapping = pytest.mark.skipif(
    not supports_chain_mapping(),
    reason="the installed synth-nmr writes only one chain to NEF",
)


@requires_chain_mapping
def test_nef_declares_every_chain(tmp_path: Path) -> None:
    """Both chains are declared, each numbered from 1 with its own sequence."""
    structure = make_structure(
        sequence="ALA-GLU-ALA-ALA-ALA:GLY-SER-VAL-THR-LEU", conformation="alpha", seed=0
    )
    nef = write_nef_restraints(structure, tmp_path / "two.nef").read_text()

    rows = _sequence_rows(nef)
    assert [(c, s, n) for c, s, n in rows if c == "A"] == [
        ("A", "1", "ALA"),
        ("A", "2", "GLU"),
        ("A", "3", "ALA"),
        ("A", "4", "ALA"),
        ("A", "5", "ALA"),
    ]
    assert [(c, s, n) for c, s, n in rows if c == "B"] == [
        ("B", "1", "GLY"),
        ("B", "2", "SER"),
        ("B", "3", "VAL"),
        ("B", "4", "THR"),
        ("B", "5", "LEU"),
    ]


@requires_chain_mapping
def test_nef_restraint_chains_are_all_declared(tmp_path: Path) -> None:
    """No restraint may name a chain the molecular system does not declare."""
    structure = make_structure(sequence="AEAAAKEAAA:GSVTLIFWYP", conformation="alpha", seed=0)
    nef = write_nef_restraints(structure, tmp_path / "decl.nef").read_text()

    declared = {chain for chain, _, _ in _sequence_rows(nef)}
    used = set()
    for line in nef.splitlines():
        parts = line.split()
        # A restraint row: index, id, then two chain/seq/res/atom groups and 4 numbers.
        if len(parts) == 14 and parts[0].isdigit() and parts[1].isdigit():
            used.update({parts[2], parts[6]})

    assert used, "expected at least one restraint"
    assert used <= declared


def test_multi_chain_falls_back_to_one_chain_when_unsupported(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Without synth-nmr support, extra chains are dropped loudly, never written wrong.

    Handing an older synth-nmr a mapping made it iterate the dict's keys and write
    them as residues, so two chains became "ALA" and "UNK".
    """
    import synth_pdb.nef_io as nef_io

    monkeypatch.setattr(nef_io, "supports_chain_mapping", lambda: False)
    structure = make_structure(
        sequence="ALA-GLU-ALA-ALA-ALA:GLY-SER-VAL-THR-LEU", conformation="alpha", seed=0
    )

    with caplog.at_level("WARNING"):
        nef = write_nef_restraints(structure, tmp_path / "fallback.nef").read_text()

    rows = _sequence_rows(nef)
    assert [name for _, _, name in rows] == ["ALA", "GLU", "ALA", "ALA", "ALA"]
    assert {chain for chain, _, _ in rows} == {"A"}
    assert "UNK" not in nef
    assert "cannot write more than one chain" in caplog.text
