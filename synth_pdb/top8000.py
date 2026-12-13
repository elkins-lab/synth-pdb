"""Ramachandran and rotamer classification from MolProbity's Top8000 reference data.

EDUCATIONAL NOTE - Validating against real proteins:
A conformation is unusual only relative to what real, well-determined protein
structures do. The Richardson Lab's Top8000 dataset (about 8,000 high-quality,
non-redundant protein chains) records how often each backbone (phi, psi) and
side-chain (chi1, chi2, ...) conformation occurs. Smoothed into percentile grids,
it lets any conformation be scored by how much of the real data is at least as
unusual. MolProbity, the most widely used structure-validation service, uses
exactly these grids:

- Ramachandran: favored if at least 2% of the reference data is less common;
  allowed down to 0.05% (general residues) or 0.1% (glycine, proline, pre-proline,
  Ile/Val); otherwise an outlier.
- Rotamers: favored at 2% or more, allowed above 0.3%, otherwise an outlier.

Residues are scored against the grid for their kind: glycine, trans- and
cis-proline, the residue before a proline, isoleucine/valine (beta-branched) and
everything else have different allowed regions.

Data: Richardson Lab, Duke University, https://github.com/rlabduke/reference_data,
licensed CC BY 4.0. Cite:
- Williams CJ et al. (2018) MolProbity: More and better reference data for
  improved all-atom structure validation. Protein Science 27:293-315.
- Hintze BJ et al. (2016) MolProbity's ultimate rotamer-library distributions
  for model validation. Proteins 84:1177-1189.

The packaged grids are built by ``scripts/build_top8000_grids.py``.
"""

from __future__ import annotations

import itertools
from functools import lru_cache
from importlib import resources

import numpy as np

RAMA_FAVORED = 0.02
RAMA_ALLOWED_GENERAL = 0.0005
RAMA_ALLOWED_OTHER = 0.001
ROTAMER_FAVORED = 0.02
ROTAMER_ALLOWED = 0.003  # values at or below this are outliers

# Human-readable names for the Ramachandran categories, used in messages.
RAMA_CATEGORY_LABELS = {
    "general": "General",
    "gly": "Glycine",
    "ileval": "Ile/Val",
    "prepro": "Pre-Pro",
    "transpro": "trans-Pro",
    "cispro": "cis-Pro",
}

# Which rotamer grid each residue uses (Phe and Tyr share one).
ROTAMER_GRID = {
    "ARG": "arg", "ASN": "asn", "ASP": "asp", "CYS": "cys", "GLN": "gln",
    "GLU": "glu", "HIS": "his", "ILE": "ile", "LEU": "leu", "LYS": "lys",
    "MET": "met", "PHE": "phetyr", "TYR": "phetyr", "PRO": "pro", "SER": "ser",
    "THR": "thr", "TRP": "trp", "VAL": "val",
}  # fmt: skip

# Residue names that use a standard residue's reference data.
RESIDUE_ALIASES = {"HIE": "HIS", "HID": "HIS", "HIP": "HIS", "CYX": "CYS", "MSE": "MET"}

# Proline chi1, which AMINO_ACID_CHI_DEFINITIONS does not list.
PROLINE_CHI = [["N", "CA", "CB", "CG"]]


@lru_cache(maxsize=1)
def _grids() -> dict[str, np.ndarray]:
    path = resources.files("synth_pdb") / "reference_data" / "top8000.npz"
    with resources.as_file(path) as file, np.load(file) as data:
        return {key: np.asarray(data[key]) for key in data.files}


def _interpolate(name: str, point: list[float]) -> float:
    """Value of grid ``name`` at ``point``, by multilinear interpolation.

    Bin centres sit half a bin in from each bound; every axis wraps around, as in
    MolProbity (the Phe/Tyr chi2, Asp chi2 and Glu chi3 axes span only 0-180
    degrees, which folds the symmetric ring or carboxylate onto itself).
    """
    grids = _grids()
    values = grids[name]
    axes = grids[f"{name}_axes"]
    lower: list[int] = []
    fractions: list[float] = []
    for x, (lo, hi, _wraps), n in zip(point, axes, values.shape):
        span = hi - lo
        x = (x - lo) % span + lo
        t = (x - lo) / (span / n) - 0.5
        i0 = int(np.floor(t))
        lower.append(i0)
        fractions.append(t - i0)
    total = 0.0
    for corner in itertools.product((0, 1), repeat=len(point)):
        weight = 1.0
        index = []
        for c, i0, f, n in zip(corner, lower, fractions, values.shape):
            weight *= f if c else 1.0 - f
            index.append((i0 + c) % n)
        total += weight * float(values[tuple(index)])
    return total


def ramachandran_category(
    res_name: str, next_res_name: str | None, preceding_omega: float | None
) -> str:
    """Top8000 Ramachandran category for a residue.

    Args:
        res_name: Three-letter residue name.
        next_res_name: Name of the following residue in the chain, if any.
        preceding_omega: Omega of the peptide bond before this residue, in
            degrees, used to tell cis- from trans-proline.

    """
    name = RESIDUE_ALIASES.get(res_name, res_name)
    following = RESIDUE_ALIASES.get(next_res_name or "", next_res_name)
    if name == "GLY":
        return "gly"
    if name == "PRO":
        cis = preceding_omega is not None and abs(preceding_omega) < 30.0
        return "cispro" if cis else "transpro"
    if following == "PRO":
        return "prepro"
    if name in ("ILE", "VAL"):
        return "ileval"
    return "general"


def ramachandran_status(category: str, phi: float, psi: float) -> tuple[str, float]:
    """Classify (phi, psi) in degrees as "Favored", "Allowed" or "Outlier".

    Returns:
        The status and the grid value (fraction of reference data at most as common).

    """
    value = _interpolate(f"rama_{category}", [phi, psi])
    allowed = RAMA_ALLOWED_GENERAL if category == "general" else RAMA_ALLOWED_OTHER
    if value >= RAMA_FAVORED:
        return "Favored", value
    if value >= allowed:
        return "Allowed", value
    return "Outlier", value


def rotamer_status(res_name: str, chis: list[float]) -> tuple[str, float] | None:
    """Classify side-chain chi angles (degrees) as "Favored", "Allowed" or "Outlier".

    Returns:
        The status and grid value, or ``None`` for residues without a rotamer grid
        (Gly, Ala) or when the number of chi angles does not match the grid.

    """
    grid = ROTAMER_GRID.get(RESIDUE_ALIASES.get(res_name, res_name))
    if grid is None:
        return None
    if len(chis) != _grids()[f"rota_{grid}"].ndim:
        return None
    value = _interpolate(f"rota_{grid}", [c % 360.0 for c in chis])
    if value >= ROTAMER_FAVORED:
        return "Favored", value
    if value > ROTAMER_ALLOWED:
        return "Allowed", value
    return "Outlier", value
