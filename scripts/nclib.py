"""Small shared helpers for the research scripts in this folder (standard library only).

The scripts read Markdown and JSON files that already exist in the repository.
None of them changes a research file; the only files they write are run
manifests (``run.py``) and reports a user asks for with ``--out``.
"""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
CLAIMS = DOCS / "manuscript" / "claims.md"
PLAN = DOCS / "plan.md"
STATE = ROOT / "research" / "STATE.md"
OWNERSHIP = ROOT / "research" / "ownership.json"

FENCE = re.compile(r"^(```|~~~)")


def git(*args: str, check: bool = False) -> str:
    """Output of a git command in the repository ('' if git fails and check is False)."""
    try:
        out = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=check)
    except (OSError, subprocess.CalledProcessError):
        if check:
            raise
        return ""
    return out.stdout.strip()


def split_row(line: str) -> list[str]:
    """Cells of a Markdown table row. A '|' inside $...$ or `...` is not a separator."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells, cur, in_math, in_code = [], [], False, False
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s) and s[i + 1] == "|":
            cur.append("|")
            i += 2
            continue
        if ch == "$" and not in_code:
            in_math = not in_math
        elif ch == "`" and not in_math:
            in_code = not in_code
        if ch == "|" and not in_math and not in_code:
            cells.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
        i += 1
    cells.append("".join(cur).strip())
    return cells


def tables(text: str):
    """Yield (section_heading, header_cells, rows) for every Markdown table in text."""
    heading, header, rows, in_fence = "", None, [], False
    lines = text.splitlines()
    for idx, line in enumerate(lines):
        if FENCE.match(line.strip()):
            in_fence = not in_fence
        if in_fence:
            continue
        if line.startswith("#"):
            heading = line.lstrip("#").strip()
        if line.lstrip().startswith("|"):
            if header is None:
                header = split_row(line)
                continue
            if re.match(r"^\s*\|?\s*:?-{2,}", line):
                continue
            rows.append((idx + 1, split_row(line)))
        else:
            if header is not None:
                yield heading, header, rows
            header, rows = None, []
    if header is not None:
        yield heading, header, rows


def sections(text: str, level: int | None = None):
    """Yield (heading, level, start_line, end_line) for Markdown headings (1-based, inclusive)."""
    heads, in_fence = [], False
    lines = text.splitlines()
    for i, line in enumerate(lines, 1):
        if FENCE.match(line.strip()):
            in_fence = not in_fence
        if in_fence:
            continue
        m = re.match(r"^(#{1,6})\s+(.*)$", line)
        if m:
            heads.append((m.group(2).strip(), len(m.group(1)), i))
    for k, (h, lv, start) in enumerate(heads):
        end = len(lines)
        for _h2, lv2, s2 in heads[k + 1 :]:
            if lv2 <= lv:
                end = s2 - 1
                break
        if level is None or lv == level:
            yield h, lv, start, end


def load_json(path: Path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)
