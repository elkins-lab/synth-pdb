"""Version-independent storage and inference for tree-ensemble classifiers.

The quality filter is a scikit-learn ``RandomForestClassifier``. Saving it with
pickle/joblib ties the file to the scikit-learn version that wrote it: a newer
scikit-learn may refuse to load it, and unpickling a file can execute arbitrary
code. Instead, each tree is exported as plain NumPy arrays (``.npz``) and
evaluated here with NumPy alone, so loading the bundled model needs neither
scikit-learn nor pickle.

Inference reproduces ``RandomForestClassifier.predict_proba``: every tree routes
a sample left when ``x[feature] <= threshold`` (with ``x`` cast to float32, as
scikit-learn does), and the forest's probability is the mean of the leaves'
normalised class distributions.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

FORMAT_VERSION = 1
_LEAF = -1


class TreeEnsemble:
    """A forest of binary decision trees, stored as flat NumPy arrays.

    Node arrays hold the nodes of all trees back to back; ``tree_offsets[t]`` is
    the index of tree ``t``'s root. Child indices are absolute (already offset)
    and are ``-1`` at leaves.
    """

    def __init__(
        self,
        children_left: np.ndarray,
        children_right: np.ndarray,
        feature: np.ndarray,
        threshold: np.ndarray,
        value: np.ndarray,
        tree_offsets: np.ndarray,
        classes: np.ndarray,
        feature_names: Sequence[str],
        metadata: dict[str, Any] | None = None,
    ) -> None:
        self.children_left = np.asarray(children_left, dtype=np.int64)
        self.children_right = np.asarray(children_right, dtype=np.int64)
        self.feature = np.asarray(feature, dtype=np.int64)
        self.threshold = np.asarray(threshold, dtype=np.float64)
        value = np.asarray(value, dtype=np.float64)
        totals = value.sum(axis=1, keepdims=True)
        totals[totals == 0] = 1.0
        self.leaf_proba = value / totals
        self.tree_offsets = np.asarray(tree_offsets, dtype=np.int64)
        self.classes = np.asarray(classes)
        self.feature_names = list(feature_names)
        self.metadata = dict(metadata or {})

    @property
    def n_features(self) -> int:
        return len(self.feature_names)

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        """Return class probabilities, shape ``(n_samples, n_classes)``."""
        X = np.asarray(X, dtype=np.float64)
        if X.ndim != 2 or X.shape[1] != self.n_features:
            raise ValueError(
                f"Expected input of shape (n_samples, {self.n_features}); got {X.shape}"
            )
        # Match scikit-learn, which compares float32-cast features with thresholds.
        X = X.astype(np.float32).astype(np.float64)
        rows = np.arange(X.shape[0])
        proba = np.zeros((X.shape[0], self.leaf_proba.shape[1]))
        for root in self.tree_offsets:
            node = np.full(X.shape[0], root, dtype=np.int64)
            while True:
                active = self.children_left[node] != _LEAF
                if not active.any():
                    break
                n = node[active]
                go_left = X[rows[active], self.feature[n]] <= self.threshold[n]
                node[active] = np.where(go_left, self.children_left[n], self.children_right[n])
            proba += self.leaf_proba[node]
        return proba / len(self.tree_offsets)

    def save(self, path: str | Path) -> None:
        """Write the ensemble to an ``.npz`` file (no pickled objects)."""
        np.savez_compressed(
            path,
            format_version=np.array(FORMAT_VERSION),
            children_left=self.children_left.astype(np.int32),
            children_right=self.children_right.astype(np.int32),
            feature=self.feature.astype(np.int32),
            threshold=self.threshold,
            value=self.leaf_proba,
            tree_offsets=self.tree_offsets.astype(np.int32),
            classes=self.classes,
            feature_names=np.array(self.feature_names, dtype=str),
            metadata=np.array(json.dumps(self.metadata, sort_keys=True)),
        )

    @classmethod
    def load(cls, path: str | Path) -> TreeEnsemble:
        """Load an ensemble written by :meth:`save`. Never unpickles."""
        with np.load(path, allow_pickle=False) as data:
            version = int(data["format_version"])
            if version != FORMAT_VERSION:
                raise ValueError(
                    f"Unsupported tree-ensemble format version {version} in {path}; "
                    f"this synth-pdb reads version {FORMAT_VERSION}."
                )
            return cls(
                children_left=data["children_left"],
                children_right=data["children_right"],
                feature=data["feature"],
                threshold=data["threshold"],
                value=data["value"],
                tree_offsets=data["tree_offsets"],
                classes=data["classes"],
                feature_names=[str(n) for n in data["feature_names"]],
                metadata=json.loads(str(data["metadata"])),
            )

    @classmethod
    def from_sklearn(
        cls,
        forest: Any,
        feature_names: Sequence[str],
        metadata: dict[str, Any] | None = None,
    ) -> TreeEnsemble:
        """Convert a fitted scikit-learn ``RandomForestClassifier`` (single output)."""
        if getattr(forest, "n_outputs_", 1) != 1:
            raise ValueError("Only single-output classifiers are supported.")
        if forest.n_features_in_ != len(feature_names):
            raise ValueError(
                f"Forest expects {forest.n_features_in_} features; got {len(feature_names)} names."
            )
        left, right, feat, thr, val, offsets = [], [], [], [], [], []
        offset = 0
        for est in forest.estimators_:
            tree = est.tree_
            offsets.append(offset)
            cl = tree.children_left.astype(np.int64)
            cr = tree.children_right.astype(np.int64)
            left.append(np.where(cl == _LEAF, _LEAF, cl + offset))
            right.append(np.where(cr == _LEAF, _LEAF, cr + offset))
            feat.append(tree.feature)
            thr.append(tree.threshold)
            val.append(tree.value[:, 0, :])
            offset += tree.node_count
        return cls(
            children_left=np.concatenate(left),
            children_right=np.concatenate(right),
            feature=np.concatenate(feat),
            threshold=np.concatenate(thr),
            value=np.concatenate(val),
            tree_offsets=np.array(offsets),
            classes=forest.classes_,
            feature_names=feature_names,
            metadata=metadata,
        )
