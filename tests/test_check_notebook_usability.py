"""Tests for the viewer-never-shown check in scripts/check_notebook_usability.py."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "check_notebook_usability.py"
_spec = importlib.util.spec_from_file_location("check_notebook_usability", SCRIPT)
assert _spec is not None and _spec.loader is not None
usability = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(usability)

BUILD = (
    "view = py3Dmol.view(width=400, height=300)\n"
    "view.addModel(pdb_string, 'pdb')\n"
    "view.setStyle({'cartoon': {}})\n"
    "view.zoomTo()\n"
)


def _notebook(tmp_path: Path, *cells: tuple[str, str]) -> Path:
    path = tmp_path / "nb.ipynb"
    path.write_text(
        json.dumps(
            {
                "cells": [
                    {"cell_type": kind, "source": src, "metadata": {}, "outputs": []}
                    if kind == "code"
                    else {"cell_type": kind, "source": src, "metadata": {}}
                    for kind, src in cells
                ],
                "metadata": {},
                "nbformat": 4,
                "nbformat_minor": 5,
            }
        ),
        encoding="utf-8",
    )
    return path


def _never_shown(path: Path) -> list[str]:
    return [msg for _, code, msg in usability.check_notebook(path) if code == "viewer-never-shown"]


def test_viewer_shown_in_same_cell(tmp_path: Path) -> None:
    assert _never_shown(_notebook(tmp_path, ("code", BUILD + "view.show()\n"))) == []


def test_viewer_shown_in_later_cell(tmp_path: Path) -> None:
    """Build, caption, then show: the layout idp_ensemble_validation uses."""
    path = _notebook(
        tmp_path,
        ("code", BUILD),
        ("markdown", "**Left:** single model. **Right:** ensemble."),
        ("code", "view.show()\n"),
    )
    assert _never_shown(path) == []


def test_viewer_shown_by_bare_name_in_later_cell(tmp_path: Path) -> None:
    path = _notebook(tmp_path, ("code", BUILD.replace("view", "viewer")), ("code", "viewer\n"))
    assert _never_shown(path) == []


def test_viewer_never_shown(tmp_path: Path) -> None:
    path = _notebook(tmp_path, ("code", BUILD), ("code", "print('done')\n"))
    assert _never_shown(path) == ["cell 0: py3Dmol view is built but never shown"]


def test_show_before_build_does_not_count(tmp_path: Path) -> None:
    """Only cells after the one that builds the viewer can show it."""
    path = _notebook(tmp_path, ("code", "view.show()\n"), ("code", BUILD))
    assert _never_shown(path) == ["cell 1: py3Dmol view is built but never shown"]


def test_other_viewer_shown_later_does_not_count(tmp_path: Path) -> None:
    path = _notebook(tmp_path, ("code", BUILD), ("code", "other_view.show()\n"))
    assert _never_shown(path) == ["cell 0: py3Dmol view is built but never shown"]
