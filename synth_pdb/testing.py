"""pytest fixtures for synthetic, reproducible protein structures.

EDUCATIONAL NOTE - Why synthetic test inputs:
Code that reads, transforms or analyses protein structures needs test inputs.
Real PDB entries are large, can change when the PDB remediates them, and rarely
have exactly the property a test needs (a proline after a helix's first turn, a
cis-peptide, a specific chain count). synth-pdb builds small structures to
order, and the same arguments and seed always give the same coordinates, so a
test can state exactly what it needs and get the same file on every machine.

The plugin is registered automatically when synth-pdb is installed (disable it
with ``pytest -p no:synth_pdb``). Every fixture name starts with ``synth_``:

- ``synth_pdb_factory``: a function building any structure,
  ``make(sequence=..., conformation=..., seed=..., **kwargs)``, with the keyword
  arguments of :func:`synth_pdb.generator.generate_pdb_content`.
- ``synth_pdb_structure``: a small default structure; change it per test with
  ``@pytest.mark.synth_pdb(sequence="...", conformation="beta", seed=3)``.
- ``synth_pdb_file``: that structure written to a temporary ``.pdb`` file.
- ``synth_nef_file``: a NEF file of synthetic NOE distance restraints for it.

Structures are cached for the whole test session, keyed by their arguments.
Outside pytest, :func:`make_structure` builds the same objects.

Example::

    def test_my_parser(synth_pdb_file):
        model = my_parser.read(synth_pdb_file)
        assert model.residue_count == 10

    @pytest.mark.synth_pdb(sequence="ACDEFGHIKLMNPQRSTVWY", conformation="beta")
    def test_strand(synth_pdb_structure):
        assert synth_pdb_structure.atoms.res_id.max() == 20
"""

from __future__ import annotations

import io
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any

import pytest

if TYPE_CHECKING:
    import biotite.structure as struc

DEFAULT_SEQUENCE = "ACDEFGHIKL"
DEFAULT_CONFORMATION = "alpha"
DEFAULT_SEED = 0
MARKER = "synth_pdb"


@dataclass(frozen=True)
class SyntheticStructure:
    """A generated structure and the arguments that produced it.

    Attributes:
        pdb: The structure as PDB text.
        sequence: The requested sequence.
        conformation: The requested conformation.
        seed: The random seed; the same arguments and seed give the same text.
        options: Any other keyword arguments passed to the generator.

    """

    pdb: str
    sequence: str
    conformation: str
    seed: int
    options: dict[str, Any] = field(default_factory=dict)

    @property
    def atoms(self) -> struc.AtomArray:
        """The structure as a Biotite AtomArray (a new copy on every access)."""
        import biotite.structure.io.pdb as pdb

        atoms: struc.AtomArray = pdb.PDBFile.read(io.StringIO(self.pdb)).get_structure(model=1)
        return atoms

    def write(self, path: str | Path) -> Path:
        """Write the PDB text to ``path`` and return it as a Path."""
        target = Path(path)
        target.write_text(self.pdb)
        return target


def _cache_key(sequence: str, conformation: str, seed: int, options: dict[str, Any]) -> str:
    return repr((sequence, conformation, seed, sorted(options.items(), key=lambda kv: kv[0])))


_CACHE: dict[str, SyntheticStructure] = {}


def make_structure(
    sequence: str = DEFAULT_SEQUENCE,
    conformation: str = DEFAULT_CONFORMATION,
    seed: int = DEFAULT_SEED,
    **options: Any,
) -> SyntheticStructure:
    """Build (or reuse) a synthetic structure.

    Args:
        sequence: One-letter sequence (``:`` separates chains).
        conformation: Secondary structure preset, e.g. ``"alpha"``, ``"beta"``,
            ``"ppii"`` or ``"random"``.
        seed: Random seed. Always pass one in tests: unseeded structures differ
            between runs.
        **options: Other keyword arguments of
            :func:`synth_pdb.generator.generate_pdb_content`, e.g.
            ``structure="1-5:alpha,6-10:beta"`` or ``cap_termini=True``.

    Returns:
        The structure; identical arguments return the same cached object.

    """
    key = _cache_key(sequence, conformation, seed, options)
    if key not in _CACHE:
        from .generator import generate_pdb_content

        text = generate_pdb_content(
            sequence_str=sequence, conformation=conformation, seed=seed, **options
        )
        if not isinstance(text, str):
            raise TypeError(
                "synth_pdb.testing builds PDB text; binary output formats are not supported"
            )
        _CACHE[key] = SyntheticStructure(
            pdb=text, sequence=sequence, conformation=conformation, seed=seed, options=dict(options)
        )
    return _CACHE[key]


def _chain_sequences(structure: SyntheticStructure) -> dict[str, str]:
    """Return each chain's one-letter sequence, read from the built structure.

    ``structure.sequence`` is the caller's own argument echoed back, so it may be
    a dashed three-letter sequence, and it joins chains with ":". The NEF writers
    want one-letter codes per chain, and the restraints carry the chain codes the
    structure actually uses, so read both from the atoms instead of the string.
    """
    from .data import D_TO_L_MAPPING, ONE_TO_THREE_LETTER_CODE

    three_to_one = {v: k for k, v in ONE_TO_THREE_LETTER_CODE.items()}
    # A D-residue takes the one-letter code of the L form it mirrors.
    for d_code, l_code in D_TO_L_MAPPING.items():
        if l_code in three_to_one:
            three_to_one.setdefault(d_code, three_to_one[l_code])

    atoms = structure.atoms
    sequences: dict[str, str] = {}
    for chain_id in sorted({str(c) for c in atoms.chain_id}):
        chain = atoms[atoms.chain_id == chain_id]
        names = [chain[chain.res_id == i][0].res_name for i in sorted(set(chain.res_id))]
        sequences[chain_id] = "".join(three_to_one.get(str(n), "X") for n in names)
    return sequences


def write_nef_restraints(
    structure: SyntheticStructure, path: str | Path, cutoff: float = 5.0
) -> Path:
    """Write synthetic NOE distance restraints for ``structure`` as a NEF file.

    Restraints are proton pairs closer than ``cutoff`` angstroms. The NEF header
    records the creation time, so the file is not byte-identical between runs;
    the restraints are.

    Returns:
        ``path`` as a Path.

    """
    from .nef_io import write_nef_file
    from .nmr import calculate_synthetic_noes

    restraints = calculate_synthetic_noes(structure.atoms, cutoff=cutoff)
    target = Path(path)
    chain_sequences = _chain_sequences(structure)
    sequence: str | dict[str, str] = (
        chain_sequences if len(chain_sequences) > 1 else next(iter(chain_sequences.values()))
    )
    write_nef_file(str(target), sequence, restraints)
    return target


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line(
        "markers",
        f"{MARKER}(sequence=..., conformation=..., seed=..., **options): "
        "arguments for the synth_pdb_structure, synth_pdb_file and synth_nef_file fixtures",
    )


@pytest.fixture
def synth_pdb_factory() -> Callable[..., SyntheticStructure]:
    """Return :func:`make_structure`, to build structures inside a test."""
    return make_structure


@pytest.fixture
def synth_pdb_structure(request: pytest.FixtureRequest) -> SyntheticStructure:
    """A small synthetic structure (a 10-residue helix unless marked otherwise)."""
    marker = request.node.get_closest_marker(MARKER)
    kwargs: dict[str, Any] = dict(marker.kwargs) if marker else {}
    return make_structure(**kwargs)


@pytest.fixture
def synth_pdb_file(synth_pdb_structure: SyntheticStructure, tmp_path: Path) -> Iterator[Path]:
    """``synth_pdb_structure`` written to a temporary ``.pdb`` file."""
    yield synth_pdb_structure.write(tmp_path / "synthetic.pdb")


@pytest.fixture
def synth_nef_file(synth_pdb_structure: SyntheticStructure, tmp_path: Path) -> Iterator[Path]:
    """A NEF file of synthetic NOE restraints for ``synth_pdb_structure``."""
    yield write_nef_restraints(synth_pdb_structure, tmp_path / "synthetic.nef")
