"""The PDB header must follow the format closely enough for Biopython to read it."""

import io
import re

import pytest

from synth_pdb.generator import generate_pdb_content
from synth_pdb.pdb_utils import create_pdb_header


@pytest.mark.parametrize("record", ["COMPND", "SOURCE"])
def test_one_token_per_numbered_line(record: str) -> None:
    lines = [x for x in create_pdb_header(10).splitlines() if x.startswith(record)]
    assert lines[0] == f"{record}    MOL_ID: 1;"
    for number, line in enumerate(lines[1:], start=2):
        assert re.fullmatch(rf"{record} {number:3d} [A-Z_]+: [^:;]+;", line)
        assert len(line) <= 80


@pytest.mark.parametrize(("sequence", "chains"), [("ACDEF", "A"), ("ACDEF:GIKLM", "AB")])
def test_biopython_default_parser_reads_the_file(sequence: str, chains: str) -> None:
    bio_pdb = pytest.importorskip("Bio.PDB")
    content = generate_pdb_content(sequence_str=sequence, seed=0)
    structure = bio_pdb.PDBParser(QUIET=True).get_structure("x", io.StringIO(content))
    assert "".join(chain.id for chain in structure[0]) == chains
    assert len(list(structure.get_residues())) == len(sequence.replace(":", ""))
    assert structure.header["compound"]["1"]["molecule"] == "linear peptide"
    assert structure.header["source"]["1"]["synthetic"] == "yes"
