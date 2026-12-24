"""D-amino acids must be written with their PDB Chemical Component Dictionary codes (#98).

synth-pdb 2.6.0 and earlier wrote D-Asn, D-Met, D-Phe and D-Ser as DAN, DME, DPH and
DSE, which the CCD assigns to other compounds. Other software then read a different
molecule, and the validator took bonds from the wrong templates and reported bonded
atoms as close contacts.
"""

import re

import biotite.structure as struc
import pytest

from synth_pdb.data import D_TO_L_MAPPING, L_TO_D_MAPPING, LEGACY_D_AMINO_ACID_CODES
from synth_pdb.generator import generate_pdb_content
from synth_pdb.validator import PDBValidator

ALL_D_SEQUENCE = "-".join(f"D-{l_name}" for l_name in L_TO_D_MAPPING)


def _heavy_atom_names(res_name: str) -> set[str]:
    template = struc.info.residue(res_name)
    return {
        str(name)
        for name, element in zip(template.atom_name, template.element, strict=True)
        if element != "H"
    }


@pytest.mark.parametrize(("l_name", "d_name"), sorted(L_TO_D_MAPPING.items()))
def test_d_code_is_the_ccd_mirror_of_its_l_parent(l_name, d_name):
    """Each D-code must name a CCD component with the same heavy atoms as its L-parent."""
    assert _heavy_atom_names(d_name) == _heavy_atom_names(l_name)


@pytest.mark.parametrize(
    ("legacy", "correct"), [("DAN", "DSG"), ("DME", "MED"), ("DPH", "DPN"), ("DSE", "DSN")]
)
def test_the_four_corrected_codes(legacy, correct):
    assert legacy in LEGACY_D_AMINO_ACID_CODES
    assert L_TO_D_MAPPING[LEGACY_D_AMINO_ACID_CODES[legacy]] == correct
    assert legacy not in L_TO_D_MAPPING.values()


def test_reading_accepts_correct_and_legacy_codes():
    """D_TO_L_MAPPING is used when reading, so files from earlier versions still load."""
    for l_name, d_name in L_TO_D_MAPPING.items():
        assert D_TO_L_MAPPING[d_name] == l_name
    for legacy, l_name in LEGACY_D_AMINO_ACID_CODES.items():
        assert D_TO_L_MAPPING[legacy] == l_name


def _residue_names(pdb: str) -> list[str]:
    names = []
    for line in pdb.splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
            names.append(line[17:20].strip())
    return names


def test_generated_d_residues_use_ccd_codes():
    pdb = generate_pdb_content(sequence_str=ALL_D_SEQUENCE, conformation="beta", seed=1)
    assert _residue_names(pdb) == list(L_TO_D_MAPPING.values())


def test_legacy_codes_in_a_sequence_are_written_with_the_correct_code():
    pdb = generate_pdb_content(sequence_str="DAN-DME-DPH-DSE", conformation="beta", seed=1)
    assert _residue_names(pdb) == ["DSG", "MED", "DPN", "DSN"]


def test_validator_reports_no_close_contacts_within_a_d_residue():
    """With the right bond templates, no atom pair inside a residue is a 'close contact'.

    With the wrong codes, bonded atoms such as N and CA of D-Phe were reported.
    """
    pdb = generate_pdb_content(sequence_str=ALL_D_SEQUENCE, conformation="beta", seed=1)
    validator = PDBValidator(pdb)
    validator.validate_all()
    pattern = re.compile(r"Close contact: Atoms \S+?-(\d+)-\w+ and \S+?-(\d+)-\w+ are")
    within_residue = [
        warning
        for warning in validator.get_warnings()
        if (match := pattern.search(warning)) and match.group(1) == match.group(2)
    ]
    assert within_residue == []
