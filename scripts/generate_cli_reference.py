#!/usr/bin/env python3
"""Regenerate the complete option table in docs/guides/cli-reference.md.

The table is built from ``synth_pdb.main.build_parser()`` so it always lists
every flag the installed CLI accepts. ``tests/test_cli_reference_docs.py``
fails when the committed table is out of date.

Usage:
    python scripts/generate_cli_reference.py          # rewrite the docs page
    python scripts/generate_cli_reference.py --check  # exit 1 if out of date
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
DOC_PATH = REPO_ROOT / "docs" / "guides" / "cli-reference.md"
BEGIN_MARKER = "<!-- BEGIN GENERATED CLI OPTIONS (scripts/generate_cli_reference.py) -->"
END_MARKER = "<!-- END GENERATED CLI OPTIONS -->"


def _cell(text: str) -> str:
    """Make text safe for a single Markdown table cell."""
    return " ".join(text.split()).replace("|", "\\|")


def render_options_table(parser: argparse.ArgumentParser) -> str:
    """Render every optional argument of ``parser`` as a Markdown table."""
    rows = [
        "| Option | Description | Default |",
        "| :--- | :--- | :--- |",
    ]
    for action in parser._actions:
        if not action.option_strings or action.help == argparse.SUPPRESS:
            continue
        flags = ", ".join(f"`{flag}`" for flag in action.option_strings)
        description = _cell(action.help or "")
        if action.choices:
            choices = ", ".join(f"`{choice}`" for choice in action.choices)
            description = f"{description} Choices: {choices}."
        default = action.default
        if default is None or default is False or default == argparse.SUPPRESS or action.nargs == 0:
            default_cell = "-"
        else:
            default_cell = f"`{default}`"
        rows.append(f"| {flags} | {description} | {default_cell} |")
    return "\n".join(rows)


def render_generated_block() -> str:
    """Return the full generated section, including markers."""
    sys.path.insert(0, str(REPO_ROOT))
    from synth_pdb.main import build_parser

    table = render_options_table(build_parser())
    return f"{BEGIN_MARKER}\n\n{table}\n\n{END_MARKER}"


def updated_document(current: str) -> str:
    """Return ``current`` with the generated block replaced (or appended)."""
    block = render_generated_block()
    if BEGIN_MARKER in current and END_MARKER in current:
        head, rest = current.split(BEGIN_MARKER, 1)
        _, tail = rest.split(END_MARKER, 1)
        return f"{head}{block}{tail}"
    return f"{current.rstrip()}\n\n## Complete Option Reference\n\n{block}\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--check", action="store_true", help="Only check; exit 1 if the page is out of date."
    )
    args = parser.parse_args()

    current = DOC_PATH.read_text(encoding="utf-8")
    new = updated_document(current)
    if args.check:
        if new != current:
            print(f"{DOC_PATH} is out of date. Run: python scripts/generate_cli_reference.py")
            return 1
        print(f"{DOC_PATH} is up to date.")
        return 0
    DOC_PATH.write_text(new, encoding="utf-8")
    print(f"Updated {DOC_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
