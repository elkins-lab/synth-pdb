"""NEF (NMR Exchange Format) I/O for synth-pdb.

This module now provides compatibility shims that re-export from the synth-nmr package.
For direct usage of NMR functionality, consider using synth-nmr directly:
    pip install synth-nmr
    from synth_nmr import write_nef_file, read_nef_restraints

See: https://github.com/elkins/synth-nmr
"""

# Re-export from synth-nmr for backward compatibility
import logging

import synth_nmr.nef_io as _nef

_logger = logging.getLogger(__name__)

read_nef_restraints = _nef.read_nef_restraints
write_nef_chemical_shifts = _nef.write_nef_chemical_shifts
write_nef_file = _nef.write_nef_file
write_nef_relaxation = _nef.write_nef_relaxation


def supports_chain_mapping() -> bool:
    """Whether the installed synth-nmr accepts a {chain_code: sequence} mapping.

    Older versions type the ``sequence`` argument as a plain string and iterate it
    one character at a time. Handing such a version a mapping iterates its *keys*,
    so a two-chain structure is written as the two residues "ALA" and "UNK" --
    silently, and more wrongly than passing one chain's sequence would. Callers
    must therefore ask before passing a mapping.

    The check is for a private helper because the support arrived with it and no
    public marker was added; a version check would have to track releases instead.
    """
    return hasattr(_nef, "_as_chain_sequences")


def chain_sequence_arg(chain_sequences: dict[str, str]) -> str | dict[str, str]:
    """Return the best ``sequence`` argument for the installed synth-nmr.

    One chain is passed as a string, which every version handles. Several chains
    need a mapping, and if synth-nmr cannot take one the extra chains are dropped
    with a warning, which is what the older versions did anyway -- only quietly.
    """
    if len(chain_sequences) == 1:
        return next(iter(chain_sequences.values()))
    if supports_chain_mapping():
        return chain_sequences
    first, *rest = sorted(chain_sequences)
    _logger.warning(
        "The installed synth-nmr cannot write more than one chain to NEF, so only "
        "chain %s is written and chains %s are left out. Upgrade synth-nmr for "
        "multi-chain NEF output.",
        first,
        ", ".join(rest),
    )
    return chain_sequences[first]


__all__ = [
    "read_nef_restraints",
    "write_nef_file",
    "write_nef_relaxation",
    "write_nef_chemical_shifts",
    "supports_chain_mapping",
    "chain_sequence_arg",
]
