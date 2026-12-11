"""Train the Random Forest structure-quality filter used by ``--quality-filter``.

Usage::

    python scripts/train_quality_filter.py                    # writes the bundled model
    python scripts/train_quality_filter.py --n-samples 200 --output /tmp/model.npz

Training needs scikit-learn (``pip install synth-pdb[ai]``). The model is saved as
plain NumPy arrays (``.npz``, see ``synth_pdb/quality/forest.py``), so using it
needs neither scikit-learn nor pickle, and no scikit-learn upgrade can break it.

Dataset (labels: 1 = good, 0 = bad), half good and half bad:

Good
    alpha, beta, PPII and random-coil structures of 10-40 residues that pass the
    built-in validator (``PDBValidator.validate_all`` reports no violations).
    Random coils are sampled from favored Ramachandran regions, so they are
    valid structures, not negative examples.

Bad, in four equal parts, each a distinct defect:
    noise      Gaussian coordinate noise (sigma 0.2-1.0 A) on a good structure:
               broken bond lengths, angles and peptide planes.
    clash      1-3 C-alpha atoms moved onto C-alpha atoms of residues at least
               three positions away: steric clashes with otherwise ideal geometry.
    scrambled  phi/psi drawn uniformly from the whole torsion circle: ideal
               covalent geometry but many Ramachandran outliers.
    drift      alpha/beta backbones with large uniform torsion drift (90-180 deg):
               a second, structured route to Ramachandran outliers.

Coordinates are perturbed in place in the PDB text, so B-factors and every
other column are kept; re-writing through a structure library would reset
B-factors to zero and let the model separate classes by that artefact.
"""

from __future__ import annotations

import argparse
import logging
import os
from collections.abc import Callable

import numpy as np

from synth_pdb.generator import generate_pdb_content
from synth_pdb.quality.features import extract_quality_features, get_feature_names
from synth_pdb.validator import PDBValidator

logger = logging.getLogger(__name__)

GOOD_CONFORMATIONS = ("alpha", "beta", "ppii", "random")
BAD_KINDS = ("noise", "clash", "scrambled", "drift")
MIN_LENGTH, MAX_LENGTH = 10, 40
DEFAULT_OUTPUT = "synth_pdb/quality/models/quality_filter_v2.npz"


# ---------------------------------------------------------------------------
# Sample generators
# ---------------------------------------------------------------------------


def perturb_coordinates(
    pdb_text: str, fn: Callable[[np.ndarray, list[str], list[int]], np.ndarray]
) -> str:
    """Return ``pdb_text`` with ATOM/HETATM coordinates replaced by ``fn(xyz, names, resnums)``.

    Only columns 31-54 change, so B-factors and all other fields are preserved.
    """
    lines = pdb_text.splitlines()
    idx = [i for i, ln in enumerate(lines) if ln.startswith(("ATOM  ", "HETATM"))]
    xyz = np.array(
        [[float(lines[i][30:38]), float(lines[i][38:46]), float(lines[i][46:54])] for i in idx]
    )
    names = [lines[i][12:16].strip() for i in idx]
    resnums = [int(lines[i][22:26]) for i in idx]
    new_xyz = fn(xyz, names, resnums)
    for k, i in enumerate(idx):
        x, y, z = new_xyz[k]
        lines[i] = f"{lines[i][:30]}{x:8.3f}{y:8.3f}{z:8.3f}{lines[i][54:]}"
    return "\n".join(lines) + "\n"


def make_good(rng: np.random.Generator, conformation: str, max_tries: int = 10) -> str:
    """A generated structure that passes the built-in validator."""
    for _ in range(max_tries):
        pdb_text = generate_pdb_content(
            length=int(rng.integers(MIN_LENGTH, MAX_LENGTH + 1)),
            conformation=conformation,
            seed=int(rng.integers(2**31)),
        )
        validator = PDBValidator(pdb_text)
        validator.validate_all()
        if not validator.get_violations():
            return pdb_text
    raise RuntimeError(f"No valid {conformation} structure in {max_tries} attempts")


def make_noise(rng: np.random.Generator) -> str:
    sigma = float(rng.uniform(0.2, 1.0))
    base = make_good(rng, str(rng.choice(GOOD_CONFORMATIONS)))
    return perturb_coordinates(base, lambda xyz, _n, _r: xyz + rng.normal(0.0, sigma, xyz.shape))


def make_clash(rng: np.random.Generator) -> str:
    base = make_good(rng, str(rng.choice(GOOD_CONFORMATIONS)))

    def overlap_ca(xyz: np.ndarray, names: list[str], resnums: list[int]) -> np.ndarray:
        xyz = xyz.copy()
        ca = [k for k, name in enumerate(names) if name == "CA"]
        for _ in range(int(rng.integers(1, 4))):
            a, b = rng.choice(len(ca), 2, replace=False)
            if abs(resnums[ca[a]] - resnums[ca[b]]) < 3:
                continue  # neighbours: the clash check deliberately skips them
            xyz[ca[a]] = xyz[ca[b]] + rng.normal(0.0, 0.3, 3)
        return xyz

    for _ in range(10):
        pdb_text = perturb_coordinates(base, overlap_ca)
        if pdb_text != base:
            return pdb_text
    raise RuntimeError("Could not place a non-adjacent clash")


def make_scrambled(rng: np.random.Generator) -> str:
    length = int(rng.integers(MIN_LENGTH, MAX_LENGTH + 1))
    return generate_pdb_content(
        length=length,
        phi_list=[float(v) for v in rng.uniform(-180.0, 180.0, length)],
        psi_list=[float(v) for v in rng.uniform(-180.0, 180.0, length)],
        seed=int(rng.integers(2**31)),
    )


def make_drift(rng: np.random.Generator) -> str:
    return generate_pdb_content(
        length=int(rng.integers(MIN_LENGTH, MAX_LENGTH + 1)),
        conformation=str(rng.choice(["alpha", "beta"])),
        drift=float(rng.uniform(90.0, 180.0)),
        seed=int(rng.integers(2**31)),
    )


BAD_MAKERS: dict[str, Callable[[np.random.Generator], str]] = {
    "noise": make_noise,
    "clash": make_clash,
    "scrambled": make_scrambled,
    "drift": make_drift,
}


# ---------------------------------------------------------------------------
# Dataset
# ---------------------------------------------------------------------------


def generate_dataset(
    n_samples: int = 1000, random_state: int = 42
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generate a balanced, reproducible dataset.

    Returns:
        X: feature matrix, shape (n, 8).
        y: labels, 1 = good, 0 = bad.
        kinds: sample kind per row ("good:alpha", ..., "bad:noise", ...).

    Raises:
        RuntimeError: if fewer than half of the requested samples were produced.

    """
    rng = np.random.default_rng(random_state)
    n_good = n_samples // 2
    plan: list[tuple[str, str]] = [
        ("good", GOOD_CONFORMATIONS[i % len(GOOD_CONFORMATIONS)]) for i in range(n_good)
    ]
    plan += [("bad", BAD_KINDS[i % len(BAD_KINDS)]) for i in range(n_samples - n_good)]

    logger.info("Generating %d samples (%d good, %d bad)...", n_samples, n_good, len(plan) - n_good)
    X, y, kinds = [], [], []
    failures: dict[str, int] = {}
    for i, (label, kind) in enumerate(plan):
        if i % 100 == 0:
            logger.info("  %d/%d", i, n_samples)
        try:
            if label == "good":
                pdb_text = make_good(rng, kind)
            else:
                pdb_text = BAD_MAKERS[kind](rng)
            X.append(extract_quality_features(pdb_text))
            y.append(1 if label == "good" else 0)
            kinds.append(f"{label}:{kind}")
        except Exception as e:
            failures[kind] = failures.get(kind, 0) + 1
            logger.warning("Sample %d (%s:%s) failed: %s", i, label, kind, e, exc_info=True)

    if failures:
        logger.warning("Generation failures by kind: %s", failures)

    min_required = n_samples // 2
    if len(X) < min_required:
        raise RuntimeError(
            f"Only {len(X)} of {n_samples} samples generated (minimum {min_required}). "
            f"Failures: {failures}. Inspect the warnings above."
        )

    X_arr, y_arr, kinds_arr = np.array(X), np.array(y), np.array(kinds)
    _log_feature_means(X_arr, kinds_arr)
    return X_arr, y_arr, kinds_arr


def _log_feature_means(X: np.ndarray, kinds: np.ndarray) -> None:
    names = get_feature_names()
    groups = sorted(set(kinds.tolist()))
    logger.info("\nFeature means by sample kind:")
    logger.info("%-16s" + "%14s" * len(names), "kind", *[n[:13] for n in names])
    for g in groups:
        logger.info("%-16s" + "%14.2f" * len(names), g, *X[kinds == g].mean(axis=0))


# ---------------------------------------------------------------------------
# Training
# ---------------------------------------------------------------------------


def train_model(output_path: str, n_samples: int = 1000, random_state: int = 42) -> None:
    import sklearn
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.metrics import classification_report
    from sklearn.model_selection import train_test_split

    import synth_pdb
    from synth_pdb.quality.forest import TreeEnsemble

    X, y, kinds = generate_dataset(n_samples=n_samples, random_state=random_state)

    X_train, X_test, y_train, y_test, _, kinds_test = train_test_split(
        X, y, kinds, test_size=0.2, random_state=random_state, stratify=kinds
    )

    logger.info("\nTraining RandomForest classifier...")
    clf = RandomForestClassifier(
        n_estimators=100,
        max_depth=None,
        min_samples_leaf=2,
        max_features="sqrt",  # sklearn default for classifiers; explicit for clarity
        random_state=random_state,
    )
    clf.fit(X_train, y_train)

    # Held-out evaluation, overall and per kind (a single weak kind is easy to
    # hide behind a good overall accuracy).
    y_pred = clf.predict(X_test)
    logger.info(
        "\n%s",
        classification_report(y_test, y_pred, target_names=["Bad", "Good"], labels=[0, 1]),
    )
    per_kind = {}
    for kind in sorted(set(kinds_test.tolist())):
        mask = kinds_test == kind
        per_kind[kind] = float(np.mean(y_pred[mask] == y_test[mask]))
        logger.info("  %-16s accuracy %.3f  (n=%d)", kind, per_kind[kind], int(mask.sum()))

    names = get_feature_names()
    logger.info("\nFeature importance:")
    for name, imp in sorted(
        zip(names, clf.feature_importances_, strict=True), key=lambda t: t[1], reverse=True
    ):
        logger.info("  %-30s %.4f", name, imp)

    ensemble = TreeEnsemble.from_sklearn(
        clf,
        feature_names=names,
        metadata={
            "trained_with": {
                "synth_pdb": synth_pdb.__version__,
                "scikit_learn": sklearn.__version__,
            },
            "n_samples": int(len(X)),
            "random_state": random_state,
            "test_accuracy": float(np.mean(y_pred == y_test)),
            "test_accuracy_by_kind": per_kind,
        },
    )
    # The exported model must score exactly like the scikit-learn one.
    np.testing.assert_allclose(
        ensemble.predict_proba(X_test), clf.predict_proba(X_test), rtol=0, atol=1e-12
    )

    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    ensemble.save(output_path)
    logger.info("\nSaved model to %s", output_path)


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%H:%M:%S",
    )
    parser = argparse.ArgumentParser(
        description="Train the structure quality filter (Random Forest classifier)"
    )
    parser.add_argument("--output", default=DEFAULT_OUTPUT, help="Output path (.npz)")
    parser.add_argument("--n-samples", type=int, default=1000, help="Number of samples")
    parser.add_argument("--random-state", type=int, default=42, help="Seed for the whole run")
    args = parser.parse_args()
    if not args.output.endswith(".npz"):
        parser.error("--output must end in .npz")
    train_model(args.output, n_samples=args.n_samples, random_state=args.random_state)
