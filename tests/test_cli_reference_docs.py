"""Keep the CLI documentation consistent with the real command-line parser.

Two guarantees:

1. ``docs/guides/cli-reference.md`` contains a generated table of *every* flag,
   and that table matches ``synth_pdb.main.build_parser()``.
2. No README or docs page shows a ``synth-pdb`` command, or documents an option,
   using a flag that the CLI does not accept.

If (1) fails, regenerate the table with ``python scripts/generate_cli_reference.py``.
"""

from __future__ import annotations

import importlib.util
import re
from pathlib import Path

import pytest

from synth_pdb.main import build_parser

REPO_ROOT = Path(__file__).resolve().parents[1]
CLI_REFERENCE = REPO_ROOT / "docs" / "guides" / "cli-reference.md"

FLAG = re.compile(r"(?<![\w-])--[a-zA-Z][\w-]*")
# A line that invokes the CLI: `synth-pdb ...`, `python -m synth_pdb.main ...`,
# or the legacy `python main.py ...` form.
INVOKE = re.compile(r"(^|[\s`$(])(synth-pdb|python3? -m synth_pdb\.main|python3? main\.py)(\s|$)")
# Pages whose bullet lists / tables document CLI options as "- `--flag ...`".
OPTION_LIST_PAGES = {"README.md", "cli-reference.md", "cli-options-explained.md", "usage.md"}
# Sections documenting repository scripts (with their own flags), not the CLI.
SCRIPT_SECTIONS = re.compile(r"## AI Training & Benchmarking.*?(?=\n## )", re.S)


def _load_generator_script():
    path = REPO_ROOT / "scripts" / "generate_cli_reference.py"
    spec = importlib.util.spec_from_file_location("generate_cli_reference", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _valid_flags() -> set[str]:
    return {opt for action in build_parser()._actions for opt in action.option_strings}


def _documentation_files() -> list[Path]:
    return [REPO_ROOT / "README.md", *sorted((REPO_ROOT / "docs").rglob("*.md"))]


def test_generated_cli_table_is_up_to_date() -> None:
    generator = _load_generator_script()
    current = CLI_REFERENCE.read_text(encoding="utf-8")
    assert generator.BEGIN_MARKER in current, "Generated CLI table markers are missing."
    assert generator.updated_document(current) == current, (
        "docs/guides/cli-reference.md is out of date with the CLI parser. "
        "Run: python scripts/generate_cli_reference.py"
    )


def test_every_cli_flag_is_in_the_reference() -> None:
    text = CLI_REFERENCE.read_text(encoding="utf-8")
    missing = sorted(flag for flag in _valid_flags() if f"`{flag}`" not in text)
    assert not missing, f"Flags missing from cli-reference.md: {missing}"


@pytest.mark.parametrize("doc", _documentation_files(), ids=lambda p: str(p.relative_to(REPO_ROOT)))
def test_documented_flags_exist(doc: Path) -> None:
    valid = _valid_flags()
    text = doc.read_text(encoding="utf-8")
    if doc.name == "cli-reference.md":
        text = SCRIPT_SECTIONS.sub("", text)

    unknown = []
    for number, line in enumerate(text.splitlines(), start=1):
        invocation = INVOKE.search(line)
        if invocation:
            candidates = FLAG.findall(line[invocation.start() :])
        elif doc.name in OPTION_LIST_PAGES and re.match(r"\s*([-*]|\|)\s*`--", line):
            candidates = FLAG.findall(line.split("`")[1])
        else:
            continue
        unknown.extend(f"line {number}: {flag}" for flag in candidates if flag not in valid)
    assert not unknown, f"{doc.name} documents flags the CLI does not accept: {unknown}"
