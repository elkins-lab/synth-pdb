"""The C-terminal carboxyl oxygens must sit on opposite sides of the CA-C bond.

The walk places O, but OXT and HXT came from the residue template in its own
orientation, so in every generated structure OXT landed 0.6 A from O (O-C-OXT
about 26 degrees), just above the validator's 0.5 A clash limit. See
``synth_pdb.generator._place_c_terminal_carboxyl``.
"""

import io

import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import numpy as np
import pytest

from synth_pdb.generator import generate_pdb_content


def _last_residues(text: str) -> list[struc.AtomArray]:
    atoms = pdb.PDBFile.read(io.StringIO(text)).get_structure(model=1)
    out = []
    for chain in np.unique(atoms.chain_id):
        c = atoms[(atoms.chain_id == chain) & ~atoms.hetero]
        out.append(c[c.res_id == c.res_id.max()])
    return out


@pytest.mark.parametrize(
    ("sequence", "conformation"),
    [
        ("ACDEFGHIKLMNPQRSTVWY", "alpha"),
        ("AAAAAAAA", "beta"),
        ("AAAAAAAAG", "random"),
        ("AAAAAP", "ppii"),
        ("ACDE:FGHK", "alpha"),
    ],
)
def test_carboxyl_oxygens_are_apart(sequence: str, conformation: str) -> None:
    for seed in range(3):
        for res in _last_residues(
            generate_pdb_content(sequence_str=sequence, conformation=conformation, seed=seed)
        ):
            g = {name: res[res.atom_name == name][0].coord for name in ("C", "O", "OXT", "HXT")}
            angle = np.degrees(struc.angle(g["O"], g["C"], g["OXT"]))
            assert 115.0 <= angle <= 130.0
            assert np.linalg.norm(g["O"] - g["OXT"]) > 2.1
            # HXT syn to O, as in the residue template (O-HXT about 2.4 A).
            assert np.linalg.norm(g["O"] - g["HXT"]) > 2.2


def test_capped_c_terminus_has_no_carboxyl() -> None:
    (res,) = _last_residues(generate_pdb_content(sequence_str="AAAAAA", seed=1, cap_termini=True))
    assert "OXT" not in set(res.atom_name)
