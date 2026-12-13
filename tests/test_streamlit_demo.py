"""Tests for the web demo, demo/streamlit_app.py.

Driven headlessly with Streamlit's AppTest. Skipped when Streamlit isn't
installed; CI's `demo` job installs demo/requirements.txt and runs this file.
"""

from __future__ import annotations

import shlex
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = Path(__file__).resolve().parent.parent / "demo" / "streamlit_app.py"
TIMEOUT = 600  # seconds per script run; generation is a few seconds


def _atom_lines(pdb: str) -> list[str]:
    return [line for line in pdb.splitlines() if line.startswith(("ATOM", "HETATM"))]


def _metrics(tab) -> dict[str, str]:
    return {metric.label: metric.value for metric in tab.metric}


@pytest.fixture
def app() -> AppTest:
    at = AppTest.from_file(str(APP), default_timeout=TIMEOUT).run()
    assert not at.exception
    return at


def _generate(app: AppTest) -> AppTest:
    next(b for b in app.button if b.label == "Generate").click().run()
    assert not app.exception
    return app


def test_page_loads_with_three_tabs(app: AppTest) -> None:
    assert [tab.label for tab in app.tabs] == ["Generate", "NMR data", "Stress tests"]
    assert not app.error


def test_generate_validates_default_sequence(app: AppTest) -> None:
    _generate(app)
    generate_tab = app.tabs[0]
    metrics = _metrics(generate_tab)
    assert metrics["Violations"] == "0"
    assert metrics["Ramachandran favored"].endswith("%")
    assert [s.value for s in generate_tab.success] == ["No validation violations."]


def test_shown_command_reproduces_the_structure(app: AppTest, tmp_path: Path) -> None:
    """The command the page shows must rebuild the same coordinates."""
    _generate(app)
    command = app.tabs[0].code[0].value
    args = shlex.split(command)
    assert args[0] == "synth-pdb"
    args[args.index("--output") + 1] = str(tmp_path / "cli.pdb")
    subprocess.run(
        [sys.executable, "-m", "synth_pdb.main", *args[1:]],
        check=True,
        capture_output=True,
    )
    from_cli = (tmp_path / "cli.pdb").read_text()
    from_app = app.session_state["result"]["pdb"]
    assert _atom_lines(from_cli) == _atom_lines(from_app)


def test_nmr_tab_builds_shifts_and_restraints(app: AppTest) -> None:
    _generate(app)
    nmr_tab = app.tabs[1]
    assert len(nmr_tab.dataframe) == 1
    restraints_at_5 = int(_metrics(nmr_tab)["Restraints"])
    assert restraints_at_5 > 0

    next(s for s in app.slider if s.label.startswith("Proton-pair cutoff")).set_value(4.0).run()
    assert not app.exception
    assert 0 < int(_metrics(app.tabs[1])["Restraints"]) < restraints_at_5


def test_stress_test_updates_every_tab(app: AppTest) -> None:
    """A stress-test result must show in the Generate tab too, not a stale one."""
    _generate(app)
    next(s for s in app.selectbox if s.label == "Stress test").set_value(
        "Tryptophan helix with 180° drift"
    ).run()
    next(b for b in app.button if b.label == "Run stress test").click().run()
    assert not app.exception

    generate_tab, _, stress_tab = app.tabs
    assert _metrics(stress_tab)
    assert _metrics(generate_tab) == _metrics(stress_tab)
    assert "WWWWWWWWWWWWWWWWWWWW" in generate_tab.code[0].value


def test_invalid_sequence_shows_an_error(app: AppTest) -> None:
    next(t for t in app.text_area if t.label == "Sequence").set_value("ACDZZZ").run()
    _generate(app)
    assert any("Generation failed" in e.value for e in app.error)
