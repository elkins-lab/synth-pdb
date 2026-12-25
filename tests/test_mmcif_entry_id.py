"""mmCIF and BinaryCIF output has the _entry.id that the mmCIF dictionary requires."""

import io

import pytest
from biotite.structure.io.pdbx import BinaryCIFFile, CIFFile, get_structure

from synth_pdb.generator import PeptideResult, generate_pdb_content


def _read(content):
    if isinstance(content, bytes):
        return BinaryCIFFile.read(io.BytesIO(content))
    return CIFFile.read(io.StringIO(content))


def _check(content):
    file = _read(content)
    assert list(file) == ["structure"]
    assert file.block["entry"]["id"].as_item() == "structure"
    assert set(get_structure(file, model=1).res_name) == {"ALA", "GLY"}


@pytest.mark.parametrize("output_format", ["cif", "bcif"])
def test_generated_file_has_an_entry_id(output_format):
    _check(generate_pdb_content(sequence_str="AGA", seed=1, output_format=output_format))


@pytest.mark.parametrize("output_format", ["cif", "bcif"])
def test_converted_file_has_an_entry_id(output_format):
    result = PeptideResult(generate_pdb_content(sequence_str="AGA", seed=1))
    _check(result.get_content(output_format))
