"""Keep the Colab setup cells from reintroducing a forced kernel restart.

Nine notebooks used to end their Colab install cell with::

    print("🔄 Installation complete. KERNEL RESTARTING AUTOMATICALLY...")
    print("⚠️ Please wait 10 seconds, then Run All Cells again.")
    os.kill(os.getpid(), 9)

SIGKILL on the kernel is not a restart. In Colab it surfaces as a crashed
session: the output of every cell is wiped, including the message explaining
what to do, and the reader has to work out for themselves that they must run
the whole notebook a second time before any structure appears.

Nothing in CI could catch it, because the kill sits inside ``if IN_COLAB:`` --
the branch no local or CI run ever takes. These tests check the source text
instead, which is the only place the problem is visible outside Colab.
"""

from __future__ import annotations

import ast
import json
import re
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
NOTEBOOKS = sorted(REPO_ROOT.glob("examples/*/*.ipynb"))

# os.kill(os.getpid(), ...), however it is spelled or spaced.
SELF_KILL = re.compile(r"os\.kill\s*\(\s*os\.getpid\s*\(\s*\)")

# A NumPy upper bound, in a pip argument or a constraints file. synth-pdb
# requires only numpy>=1.26.4 and runs on NumPy 2.x; Colab ships NumPy 2.x, so
# pinning below it downgrades the runtime under packages already built against
# it -- which is what made a kernel restart seem necessary in the first place.
NUMPY_CEILING = re.compile(r"numpy\s*[<!]=?\s*2")

# A Colab badge URL, split into the part that identifies the repository and
# branch and the part that identifies the file.
COLAB_URL = re.compile(
    r"colab\.research\.google\.com/github/"
    r"(?P<repo>[^/\s]+/[^/\s]+/blob/[^/\s]+)/"
    r"(?P<path>[^\s\"'\\)]+\.ipynb)"
)

# Code that needs OpenMM. It is an optional dependency of synth-pdb, and Colab
# does not have it. Without it, synth-pdb skips minimization and reports an
# energy of 0.0 instead of failing, so the reader sees a wrong result, not an error.
NEEDS_OPENMM = re.compile(
    r"import openmm|from openmm|EnergyMinimizer\(|minimize_energy=True|simulate_trajectory\("
)
INSTALLS_OPENMM = re.compile(r"[!%]pip install[^\n]*(openmm|synth-pdb\[(physics|full)\])")

# Any pip install line, and whether it names synth-pdb at all. Notebooks that
# import synth_pdb but never install it work in a repo checkout, where the
# package is importable from the working directory, and fail on Colab at the
# first import.
PIP_INSTALL = re.compile(r"[!%]pip install[^\n]*")

# A placeholder that asks the reader to operate a widget before a graphic
# appears. Harmless in a live notebook, meaningless on a published page.
DEAD_CONTROL_PROMPT = re.compile(
    r"[Mm]ove (?:the|a) (?:slider|control)[^\n\"']*?to load", re.IGNORECASE
)

# A call to Figure.show(), which is the path that needs a configured renderer.
FIGURE_SHOW = re.compile(r"\bfig\w*\.show\s*\(")
# Cells that are not plain Python: IPython magics and shell escapes.
MAGIC_OR_SHELL = re.compile(r"^\s*[!%]", re.MULTILINE)
# An Output widget cleared by its own method rather than by the function.
OUTPUT_METHOD_CLEAR = re.compile(r"\b\w*(?:out|output)\w*\.clear_output\s*\(")

# pio.renderers.default = "<name>", however it is quoted.
PLOTLY_RENDERER = re.compile(r"""pio\.renderers\.default\s*=\s*['\"]([^'\"]+)['\"]""")


# An install that upgrades ipywidgets. Colab pins ipywidgets to match its own
# widget manager; replacing it mid-session, with no kernel restart to follow,
# leaves "Error displaying widget: model not found" where the controls should
# be. Without --upgrade the install is a no-op in Colab, which is harmless.
UPGRADES_IPYWIDGETS = re.compile(
    r"[!%]pip install(?=[^\n]*(?:--upgrade|\s-U\b))[^\n]*\bipywidgets\b"
)

# A slider constructor, and the argument that makes it fire on release rather
# than at every step of a drag.
SLIDER_CTOR = re.compile(r"\b\w*(?:Int|Float|Selection|SelectionRange)?Slider\s*\(")
SETTLED_UPDATE = re.compile(r"continuous_update\s*=\s*False")

# A pip requirement given as a VCS URL. pip always reinstalls one of these, so
# unlike a plain "synth-pdb" it does not defer to a version already present.
# Two notebooks installed git+.../synth-pdb.git, which hands Colab readers the
# tip of master rather than a release, and would replace the editable checkout
# if the notebook were ever executed in CI.
VCS_INSTALL = re.compile(r"[!%]pip install[^\n]*git\+[^\s]*synth-pdb")
INSTALLS_SYNTH_PDB = re.compile(r"[!%]pip install[^\n]*synth-pdb")

# Optional feature sets of synth-pdb, each with the code that needs it and the
# pip arguments that provide it. Colab installs only what the pip line asks
# for, so a notebook that uses one of these without the extra raises
# ImportError several cells after the setup cell the reader would think to
# check. Installing the underlying package directly counts: saxs_shape_decoder
# asks for synth-saxs and imports it under its own name, which works.
EXTRAS = {
    "saxs": (
        re.compile(r"synth_pdb\.saxs|calculate_saxs_profile"),
        re.compile(r"[!%]pip install[^\n]*(synth-pdb\[[a-z,]*(saxs|full)[a-z,]*\]|synth-saxs)"),
    ),
    # score_structure() and score_batch() load the GNN scorer, which needs
    # torch and torch_geometric. A notebook may instead guard the import and
    # skip the section, as virtual_nmr_spectrometer does; that is not a gap.
    "gnn": (
        re.compile(r"from synth_pdb\.score import|score_structure\(|score_batch\(|to_pyg_data\("),
        re.compile(r"[!%]pip install[^\n]*(synth-pdb\[[a-z,]*(gnn|full)[a-z,]*\]|torch_geometric)"),
    ),
}

# README.md is the reference: it is the most visible copy of the badge and the
# one a rename would be noticed in first. Deriving the expected owner and
# branch from it, rather than hard-coding "elkins-lab" and "master", means a
# future rename needs one edit there and the notebooks are then held to it.
README = REPO_ROOT / "README.md"


def expected_repo_prefix() -> str:
    """The owner/repo/blob/branch that README.md's Colab badges use."""
    found = {m.group("repo") for m in COLAB_URL.finditer(README.read_text(encoding="utf-8"))}
    if len(found) != 1:
        raise AssertionError(
            f"README.md should settle on one Colab repo and branch, found: {sorted(found)}"
        )
    return found.pop()


def _in_colab_body_lines(source: str) -> set[int]:
    """Line numbers inside the body of an ``if IN_COLAB:`` in ``source``.

    Returns an empty set for a cell Python cannot parse, which is any cell
    holding a bare ``!pip`` or ``%pip`` line.
    """
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return set()
    lines: set[int] = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.If):
            continue
        if not (isinstance(node.test, ast.Name) and node.test.id == "IN_COLAB"):
            continue
        for stmt in node.body:
            lines.update(range(stmt.lineno, (stmt.end_lineno or stmt.lineno) + 1))
    return lines


def _prompts_only_under_in_colab(source: str) -> bool:
    """Whether every prompt to move a control sits in an ``if IN_COLAB:`` body."""
    guarded = _in_colab_body_lines(source)
    if not guarded:
        return False
    starts = {source.count("\n", 0, m.start()) + 1 for m in DEAD_CONTROL_PROMPT.finditer(source)}
    return starts <= guarded


def iter_code(path: Path):
    """Yield (index, source) for each code cell of a notebook."""
    notebook = json.loads(path.read_text(encoding="utf-8"))
    for index, cell in enumerate(notebook.get("cells", [])):
        if cell.get("cell_type") == "code":
            yield index, "".join(cell.get("source", []))


class TestColabSetupHygiene(unittest.TestCase):
    """Setup cells must not kill the kernel or hold NumPy below 2."""

    def test_notebooks_were_found(self) -> None:
        """A glob that matches nothing would make every test below vacuous."""
        self.assertGreater(len(NOTEBOOKS), 0, "No notebooks found under examples/")

    def test_no_notebook_kills_its_own_kernel(self) -> None:
        """SIGKILL wipes the output that explains what the reader should do next.

        If a future install genuinely needs a fresh interpreter, ask for it
        rather than forcing it: print the instruction and let the reader use
        Runtime > Restart session, so the message is still on screen when they
        read it.
        """
        offenders = [
            f"{path.relative_to(REPO_ROOT)} cell {index}"
            for path in NOTEBOOKS
            for index, source in iter_code(path)
            if SELF_KILL.search(source)
        ]
        self.assertEqual(
            [],
            offenders,
            "These cells kill the Colab kernel, which looks to the reader like a "
            f"crash rather than a restart: {offenders}",
        )

    def test_no_notebook_pins_numpy_below_2(self) -> None:
        """The numpy<2.0 pin is obsolete and actively harmful on Colab.

        Verified on 2026-12-16 in a clean Python 3.12 environment installing
        from PyPI with no constraint: numpy 2.5.5, biotite 2.0.0, OpenMM 8.6.1,
        synth-pdb 2.5.0 and synth-nmr 0.11.6 resolve together, and generation,
        validation, biotite interop and OpenMM minimization all work.
        """
        offenders = [
            f"{path.relative_to(REPO_ROOT)} cell {index}"
            for path in NOTEBOOKS
            for index, source in iter_code(path)
            if NUMPY_CEILING.search(source) and "used to pin" not in source
        ]
        self.assertEqual(
            [],
            offenders,
            "These cells cap NumPy below 2, which downgrades Colab's runtime "
            f"under packages already built against NumPy 2: {offenders}",
        )

    def test_notebooks_that_need_openmm_install_it(self) -> None:
        """Nine notebooks used OpenMM on Colab without installing it.

        The Ramachandran explorer then called every pair of angles relaxed,
        clashes included, because the energy was always 0.0.
        """
        offenders = []
        for path in NOTEBOOKS:
            code = "\n".join(source for _, source in iter_code(path))
            if NEEDS_OPENMM.search(code) and not INSTALLS_OPENMM.search(code):
                offenders.append(str(path.relative_to(REPO_ROOT)))
        self.assertEqual(
            [],
            offenders,
            "These notebooks use OpenMM but do not install it. Install "
            f"'synth-pdb[physics]' in the setup cell: {offenders}",
        )

    def test_notebooks_that_import_synth_pdb_install_it(self) -> None:
        """The three framework handovers never installed the library itself.

        Their only pip line was commented out and named the framework alone, so
        on Colab all three stopped at ``import synth_pdb`` in the second cell.
        A repo checkout hid it: there, synth_pdb is importable from the
        working directory whether it was installed or not.
        """
        offenders = []
        for path in NOTEBOOKS:
            code = "\n".join(source for _, source in iter_code(path))
            if "synth_pdb" not in code:
                continue
            if PIP_INSTALL.search(code) and not INSTALLS_SYNTH_PDB.search(code):
                offenders.append(str(path.relative_to(REPO_ROOT)))
        self.assertEqual(
            [],
            offenders,
            "These notebooks import synth_pdb but their pip lines never install "
            f"it, so they fail on Colab at the first import: {offenders}",
        )

    def test_no_notebook_installs_synth_pdb_from_a_branch(self) -> None:
        """A release is what the tutorial text and the docs describe.

        ph_titration_lab and virtual_cd_lab installed the tip of master, so a
        change merged minutes earlier could break the notebook for a reader,
        and what they saw need not match any released behaviour.
        """
        offenders = [
            f"{path.relative_to(REPO_ROOT)} cell {index}"
            for path in NOTEBOOKS
            for index, source in iter_code(path)
            if VCS_INSTALL.search(source)
        ]
        self.assertEqual(
            [],
            offenders,
            f"These cells install synth-pdb from a git branch instead of a release: {offenders}",
        )

    def test_notebooks_that_need_an_extra_install_it(self) -> None:
        """Three notebooks used an optional feature set without asking for it.

        The SAXS labs raised "calculate_saxs_profile requires synth-saxs" and
        the GNN explorer "torch and torch_geometric are required" -- the latter
        while its own prose told the reader to install synth-pdb[gnn].
        """
        offenders = []
        for path in NOTEBOOKS:
            code = "\n".join(source for _, source in iter_code(path))
            for name, (uses, installs) in EXTRAS.items():
                if uses.search(code) and not installs.search(code):
                    offenders.append(f"{path.relative_to(REPO_ROOT)} needs [{name}]")
        self.assertEqual(
            [],
            sorted(offenders),
            "These notebooks use an optional feature set without installing the "
            f"extra that provides it: {sorted(offenders)}",
        )


class TestColabBadgeUrls(unittest.TestCase):
    """Badge URLs must name a repository, branch and file that exist.

    29 badges once pointed at ``elkins/synth-pdb/blob/main``. There is no
    ``main`` branch, so Colab had nothing to open and the reader got "Notebook
    not found" -- on the one path through these notebooks that CI never takes.
    """

    def test_readme_settles_the_repo_and_branch(self) -> None:
        """The other tests are measured against README.md, so it must be clear."""
        self.assertRegex(expected_repo_prefix(), r"^[^/]+/[^/]+/blob/\S+$")

    def test_badges_use_the_repo_and_branch_readme_does(self) -> None:
        """A badge naming another owner or branch is a link to nowhere.

        Checked against README.md rather than a literal, so that renaming the
        repository or the default branch does not mean editing this test.
        """
        expected = expected_repo_prefix()
        offenders = sorted(
            f"{path.relative_to(REPO_ROOT)} -> {match.group('repo')}"
            for path in NOTEBOOKS
            for match in COLAB_URL.finditer(path.read_text(encoding="utf-8"))
            if match.group("repo") != expected
        )
        self.assertEqual(
            [],
            offenders,
            f"These badges do not point at {expected}, so Colab cannot open them: {offenders}",
        )

    def test_badges_point_at_a_file_that_exists(self) -> None:
        """A badge copied between notebooks can keep the path it was copied from.

        It must also be the real file. ``docs/tutorials`` holds symlinks, and
        GitHub's raw view of a symlink is its target path, not a notebook.
        """
        offenders = sorted(
            f"{path.relative_to(REPO_ROOT)} -> {match.group('path')}"
            for path in NOTEBOOKS
            for match in COLAB_URL.finditer(path.read_text(encoding="utf-8"))
            if not (REPO_ROOT / match.group("path")).is_file()
            or (REPO_ROOT / match.group("path")).is_symlink()
        )
        self.assertEqual(
            [],
            offenders,
            f"These badges name a missing file or a symlink: {offenders}",
        )


class TestColabWidgetHygiene(unittest.TestCase):
    """Keep Colab's widget manager working and its WebGL contexts affordable."""

    def test_no_notebook_upgrades_colabs_ipywidgets(self) -> None:
        """Install synth-pdb with --upgrade if you like, but not ipywidgets.

        Split the line in two rather than dropping the flag: the upgrade is
        wanted for synth-pdb, so a stale copy in the runtime is replaced.
        """
        offenders = sorted(
            f"{path.relative_to(REPO_ROOT)} cell {index}"
            for path in NOTEBOOKS
            for index, source in iter_code(path)
            if UPGRADES_IPYWIDGETS.search(source)
        )
        self.assertEqual(
            [],
            offenders,
            "These cells upgrade ipywidgets inside Colab, which can stop every "
            f"widget in the notebook from rendering: {offenders}",
        )

    def test_sliders_driving_a_viewer_fire_on_release(self) -> None:
        """A viewer rebuilt at every step of a drag spends WebGL contexts fast.

        py3Dmol's ``show()`` says it "will orphan any previously instantiated
        viewer windows"; each orphan keeps its context until the browser
        collects it, and a browser allows only so many at once. The 1.39.0
        release notes record fixing exactly this in Colab. Firing on release
        turns one full-width drag from one rebuild per step into one rebuild.
        """
        offenders = []
        for path in NOTEBOOKS:
            for index, source in iter_code(path):
                if "py3Dmol.view(" not in source:
                    continue
                sliders = len(SLIDER_CTOR.findall(source))
                if sliders and len(SETTLED_UPDATE.findall(source)) < sliders:
                    offenders.append(f"{path.relative_to(REPO_ROOT)} cell {index}")
        self.assertEqual(
            [],
            sorted(offenders),
            "These cells rebuild a 3D viewer from a slider without "
            f"continuous_update=False: {sorted(offenders)}",
        )


class TestStaticRendering(unittest.TestCase):
    """What a reader sees on the documentation site, where there is no kernel.

    The docs workflow executes the notebooks in .github/rendered-notebooks.txt
    and publishes their outputs. Two kinds of graphic do not survive that:

    * A py3Dmol viewer written inside an ``ipywidgets.Output``. py3Dmol emits a
      ``<script>`` that loads 3Dmol.js; inside an Output widget it is replayed
      from saved widget state rather than executed, so the viewer stays on
      py3Dmol's own "3Dmol.js failed to load" message.
    * An ``ipywidgets.Image``. Its PNG travels as a binary buffer, and
      nbconvert's embedded widget state carries no buffers at all, so the
      widget publishes as an empty box.

    Six tutorials once papered over the first case with a placeholder telling
    the reader to move a slider -- on a static page, a slider with nothing
    behind it. These tests keep that phrasing from coming back and keep a
    Plotly renderer configured off Colab.
    """

    def test_a_prompt_to_move_a_control_is_guarded_by_in_colab(self) -> None:
        """Such a prompt is helpful with a kernel and useless without one.

        In Colab the slider works, so asking for the first move is right: it
        avoids leaving a frozen duplicate of the first frame on the page. On
        the published docs there is no kernel, so the same text asks the reader
        to operate a control that cannot respond. The prompt therefore belongs
        inside ``if IN_COLAB:``, with the ``else`` branch drawing the first
        frame at cell level where nbconvert will keep it.
        """
        offenders = []
        for path in NOTEBOOKS:
            for index, source in iter_code(path):
                if not DEAD_CONTROL_PROMPT.search(source):
                    continue
                if not _prompts_only_under_in_colab(source):
                    offenders.append(f"{path.relative_to(REPO_ROOT)} cell {index}")
        self.assertEqual(
            [],
            sorted(offenders),
            "These cells ask the reader to move a control outside an IN_COLAB "
            f"guard, so the prompt reaches the kernel-less docs page: {sorted(offenders)}",
        )

    def test_plotly_notebooks_set_a_renderer_off_colab(self) -> None:
        """Setting a renderer only for Colab leaves the docs build with none.

        ``fig.show()`` then falls back to Plotly's auto-detected default, which
        under nbconvert produces no output, so the figure publishes as nothing.

        Only ``show()`` is asked about, because only ``show()`` has a renderer
        to get wrong. ``display(fig)`` emits Plotly's mimetype bundle
        regardless of the renderer, and nbconvert does not render that bundle
        at all, so such a figure never reaches the docs site whatever is
        configured -- measured on nerf_geometry_lab.ipynb, whose published page
        carries no Plotly markup. That is a separate gap, not an exemption:
        setting a renderer would not fix it. Switching the call to ``show()``
        would, and would then bring the notebook under this test.
        """
        offenders = []
        for path in NOTEBOOKS:
            full = "\n".join(source for _, source in iter_code(path))
            if not FIGURE_SHOW.search(full):
                continue
            renderers = set(PLOTLY_RENDERER.findall(full))
            if renderers and renderers <= {"colab"}:
                offenders.append(str(path.relative_to(REPO_ROOT)))
        self.assertEqual(
            [],
            sorted(offenders),
            "These notebooks set a Plotly renderer for Colab only, so their "
            f"figures do not render on the documentation site: {sorted(offenders)}",
        )


class TestOutputWidgetClearing(unittest.TestCase):
    """An Output widget redrawn from a callback must be cleared by the function."""

    def test_no_notebook_clears_an_output_widget_by_its_method(self):
        """``clear_output(...)``, never ``some_output.clear_output(...)``.

        The two are not equivalent inside a ``with some_output:`` block.
        ``IPython.display.clear_output`` publishes a clear on the iopub channel,
        which the block captures in sequence with the display data that follows
        it; the Output widget's own method acts on the widget out of band from
        that captured stream. With ``wait=True`` the deferred clear then lands
        after the replacement has rendered and wipes it.

        Measured in Colab on ph_titration_lab.ipynb: dragging the slider gave a
        brief flash of the new structure and then a blank box, with no WebGL or
        loader errors in the console -- the viewer was drawn and then deleted.
        gfp_molecular_forge.ipynb, which calls the function, redraws correctly.

        The method is not wrong everywhere, but no notebook here needs it, and
        telling the safe uses from the broken ones costs more than banning it.
        """
        offenders = []
        for path in NOTEBOOKS:
            for index, source in iter_code(path):
                for match in OUTPUT_METHOD_CLEAR.finditer(source):
                    offenders.append(
                        f"{path.relative_to(REPO_ROOT)} cell {index}: {match.group(0)}"
                    )
        self.assertEqual(
            [],
            sorted(offenders),
            "These call an Output widget's own clear_output method; use "
            f"IPython.display.clear_output instead: {sorted(offenders)}",
        )


class TestNotebookSyntax(unittest.TestCase):
    """Every code cell must be valid Python."""

    def test_every_code_cell_parses(self):
        """A broken cell is invisible to the rest of this suite.

        Added after an edit to two notebooks left a comment block and a call at
        the wrong indentation: the regex tests still passed, and
        scripts/check_notebook_usability.py still reported 0 errors, because
        neither parses the code. Only executing the notebook would have caught
        it, and most of these are never executed by CI.

        Cells carrying IPython magics or shell escapes are skipped -- they are
        not plain Python and ast cannot read them.
        """
        offenders = []
        for path in NOTEBOOKS:
            for index, source in iter_code(path):
                if MAGIC_OR_SHELL.search(source):
                    continue
                try:
                    ast.parse(source)
                except SyntaxError as error:
                    offenders.append(
                        f"{path.relative_to(REPO_ROOT)} cell {index}: "
                        f"line {error.lineno}: {error.msg}"
                    )
        self.assertEqual([], sorted(offenders), f"These cells do not parse: {sorted(offenders)}")


if __name__ == "__main__":
    unittest.main()
