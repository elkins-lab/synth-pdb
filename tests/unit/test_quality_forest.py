"""Tests for the version-independent quality-filter model (synth_pdb/quality/forest.py).

The bundled model is a scikit-learn Random Forest exported to plain NumPy arrays,
so it must (a) score exactly like the scikit-learn original, (b) load without
scikit-learn, joblib or pickle, and (c) behave sensibly on real structures.
"""

import importlib.util
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

from synth_pdb.generator import generate_pdb_content
from synth_pdb.quality.classifier import DEFAULT_MODEL_FILENAME, ProteinQualityClassifier
from synth_pdb.quality.features import get_feature_names
from synth_pdb.quality.forest import TreeEnsemble

BUNDLED_MODEL = (
    Path(__file__).parents[2] / "synth_pdb" / "quality" / "models" / DEFAULT_MODEL_FILENAME
)
SCRIPT_PATH = Path(__file__).parents[2] / "scripts" / "train_quality_filter.py"


def _training_script():
    spec = importlib.util.spec_from_file_location("train_quality_filter", str(SCRIPT_PATH))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# Export fidelity and file format
# ---------------------------------------------------------------------------


class TestTreeEnsembleFormat:
    def test_matches_sklearn_predict_proba_exactly(self, tmp_path):
        sklearn_ensemble = pytest.importorskip("sklearn.ensemble")
        rng = np.random.default_rng(0)
        X = rng.normal(size=(300, 8))
        y = (X[:, 0] + X[:, 3] ** 2 > 0.5).astype(int)
        clf = sklearn_ensemble.RandomForestClassifier(n_estimators=25, random_state=0).fit(X, y)

        path = tmp_path / "model.npz"
        TreeEnsemble.from_sklearn(clf, feature_names=get_feature_names()).save(path)
        loaded = TreeEnsemble.load(path)

        X_new = rng.normal(size=(200, 8))
        np.testing.assert_allclose(
            loaded.predict_proba(X_new), clf.predict_proba(X_new), rtol=0, atol=1e-12
        )

    def test_load_never_unpickles(self, tmp_path):
        """A file holding a pickled object array must be refused, not executed."""
        path = tmp_path / "evil.npz"
        data = dict(np.load(BUNDLED_MODEL))
        data["metadata"] = np.array([object()], dtype=object)  # stored via pickle
        np.savez(path, **data)
        with pytest.raises(ValueError, match="pickle"):
            TreeEnsemble.load(path)

    def test_rejects_unknown_format_version(self, tmp_path):
        model = TreeEnsemble.load(BUNDLED_MODEL)
        path = tmp_path / "future.npz"
        model.save(path)
        data = dict(np.load(path))
        data["format_version"] = np.array(99)
        np.savez(path, **data)
        with pytest.raises(ValueError, match="format version 99"):
            TreeEnsemble.load(path)

    def test_rejects_wrong_feature_count(self):
        model = TreeEnsemble.load(BUNDLED_MODEL)
        with pytest.raises(ValueError, match="shape"):
            model.predict_proba(np.zeros((1, 3)))


# ---------------------------------------------------------------------------
# The bundled model
# ---------------------------------------------------------------------------


class TestBundledModel:
    def test_loads_without_sklearn_or_joblib(self):
        blocked = {"sklearn": None, "joblib": None}
        with patch.dict("sys.modules", blocked):
            clf = ProteinQualityClassifier()
        assert clf.model is not None
        assert clf.model.feature_names == get_feature_names()
        assert "scikit_learn" in clf.model.metadata["trained_with"]

    def test_feature_mismatch_is_refused(self, tmp_path):
        model = TreeEnsemble.load(BUNDLED_MODEL)
        model.feature_names = [f"other_{i}" for i in range(8)]
        path = tmp_path / "mismatch.npz"
        model.save(path)
        assert ProteinQualityClassifier(model_path=str(path)).model is None

    @pytest.mark.parametrize("conformation", ["alpha", "beta", "ppii"])
    def test_valid_structures_score_good(self, conformation):
        clf = ProteinQualityClassifier()
        for seed in range(3):
            pdb = generate_pdb_content(length=15, conformation=conformation, seed=seed)
            is_good, prob, _ = clf.predict(pdb)
            assert is_good, f"{conformation} seed={seed} scored {prob:.2f}"

    @pytest.mark.parametrize("kind", ["noise", "scrambled", "drift"])
    def test_defective_structures_score_bad(self, kind):
        mod = _training_script()
        rng = np.random.default_rng(123)
        clf = ProteinQualityClassifier()
        probs = [clf.predict(mod.BAD_MAKERS[kind](rng))[1] for _ in range(3)]
        assert max(probs) < 0.5, f"{kind}: {probs}"

    def test_atom_array_validator_gets_same_ml_score(self):
        """Validators built from an AtomArray have no PDB text; the ML score must
        still be computed (from regenerated text) and match the text input."""
        import io

        import biotite.structure.io.pdb as pdb_io

        from synth_pdb.validator import PDBValidator

        text = generate_pdb_content(length=12, conformation="alpha", seed=1)
        array = pdb_io.PDBFile.read(io.StringIO(text)).get_structure(
            model=1, extra_fields=["b_factor", "occupancy"]
        )
        clf = ProteinQualityClassifier()
        from_text = clf.predict(text)[1]
        from_array = clf.predict(PDBValidator(array).get_pdb_content())[1]
        assert from_array == pytest.approx(from_text)

    def test_perturbation_keeps_b_factors(self):
        """Coordinates change, every other column (including B-factors) does not."""
        mod = _training_script()
        pdb = generate_pdb_content(length=8, conformation="alpha", seed=0)
        out = mod.perturb_coordinates(pdb, lambda xyz, _n, _r: xyz + 1.0)
        for before, after in zip(pdb.splitlines(), out.splitlines(), strict=True):
            if before.startswith("ATOM"):
                assert before[:30] == after[:30] and before[54:] == after[54:]
                assert before[30:54] != after[30:54]
            else:
                assert before == after
