"""The synth_pdb pytest plugin: fixtures for reproducible synthetic structures."""

from pathlib import Path

import pytest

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
