#!/usr/bin/env python3
"""Read only the part of a large file that a task needs, and print a bounded amount.

    python scripts/peek.py toc docs/theory/dropout-containment.md          # headings with line ranges and sizes
    python scripts/peek.py section docs/plan.md "W2."                      # one section (heading prefix match)
    python scripts/peek.py grep docs/theory "Theorem D1" [-C 3]            # matches with context, capped
    python scripts/peek.py json docs/results/track_topology_000044.json    # structure: keys, lengths, types
    python scripts/peek.py json FILE --path sessions.0.summary             # one subtree, truncated
    python scripts/peek.py log results/run-x/stdout.log                    # first/last lines, PASS/FAIL/error counts

Every command prints at most --max lines (default 80) and says when it cut
output. Use it instead of opening whole notes, results JSON or run logs.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path

from nclib import ROOT, sections


def emit(lines: list[str], limit: int) -> None:
    for line in lines[:limit]:
        print(line)
    if len(lines) > limit:
        print(f"... [{len(lines) - limit} more lines cut; narrow the query or raise --max]")


def cmd_toc(path: Path, limit: int) -> None:
    text = path.read_text(encoding="utf-8", errors="ignore")
    lines = text.splitlines()
    out = [f"{path} : {len(lines)} lines, {len(text):,} chars (~{len(text) // 4:,} tokens)"]
    for h, lv, s, e in sections(text):
        size = sum(len(x) + 1 for x in lines[s - 1 : e])
        out.append(f"{'  ' * (lv - 1)}{h}  [L{s}-{e}, ~{size // 4:,} tok]")
    emit(out, limit)


def cmd_section(path: Path, prefix: str, limit: int) -> None:
    text = path.read_text(encoding="utf-8", errors="ignore")
    lines = text.splitlines()
    hits = [(h, s, e) for h, _, s, e in sections(text) if h.lower().startswith(prefix.lower())]
    if not hits:
        hits = [(h, s, e) for h, _, s, e in sections(text) if prefix.lower() in h.lower()]
    if not hits:
        print(f"no heading matching {prefix!r}; try: python scripts/peek.py toc {path}")
        return
    h, s, e = hits[0]
    if len(hits) > 1:
        print(f"[{len(hits)} headings match; showing the first. Others: " + "; ".join(x[0] for x in hits[1:4]) + "]")
    emit([f"{path}:{s}-{e}"] + lines[s - 1 : e], limit)


def cmd_grep(target: Path, pattern: str, ctx: int, limit: int) -> None:
    rx = re.compile(pattern, re.I)
    files = (
        [target]
        if target.is_file()
        else sorted(p for p in target.rglob("*") if p.suffix in {".md", ".py", ".json", ".txt", ".log"})
    )
    out = []
    for f in files:
        try:
            lines = f.read_text(encoding="utf-8", errors="ignore").splitlines()
        except OSError:
            continue
        for i, line in enumerate(lines):
            if rx.search(line):
                lo, hi = max(0, i - ctx), min(len(lines), i + ctx + 1)
                out.append(f"--- {f.relative_to(ROOT) if f.is_relative_to(ROOT) else f}:{i + 1}")
                out += [x[:300] for x in lines[lo:hi]]
    emit(out or ["no matches"], limit)


def describe(obj, depth: int, max_depth: int, prefix: str = "") -> list[str]:
    pad = "  " * depth
    if isinstance(obj, dict):
        out = [f"{pad}{prefix}dict[{len(obj)}]"]
        if depth < max_depth:
            for k, v in list(obj.items())[:25]:
                out += describe(v, depth + 1, max_depth, f"{k}: ")
            if len(obj) > 25:
                out.append(f"{pad}  ... {len(obj) - 25} more keys")
        return out
    if isinstance(obj, list):
        kinds = Counter(type(x).__name__ for x in obj)
        out = [f"{pad}{prefix}list[{len(obj)}] of {dict(kinds)}"]
        if obj and depth < max_depth and isinstance(obj[0], (dict, list)):
            out += describe(obj[0], depth + 1, max_depth, "[0]: ")
        elif obj and not isinstance(obj[0], (dict, list)):
            out[-1] += f" e.g. {obj[:5]}"
        return out
    s = json.dumps(obj)
    return [f"{pad}{prefix}{s[:120]}"]


def cmd_json(path: Path, sub: str | None, depth: int, limit: int) -> None:
    obj = json.loads(path.read_text(encoding="utf-8"))
    if sub:
        for part in sub.split("."):
            obj = obj[int(part)] if isinstance(obj, list) else obj[part]
        text = json.dumps(obj, indent=1)
        emit(text.splitlines(), limit)
    else:
        emit(describe(obj, 0, depth), limit)


def cmd_log(path: Path, limit: int) -> None:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    tags = Counter()
    for line in lines:
        for t in ("PASS", "FAIL", "ERROR", "Error", "Traceback", "WARNING", "nan"):
            if t in line:
                tags[t] += 1
    head = max(5, limit // 4)
    tail = max(10, limit - head - 3)
    out = [f"{path}: {len(lines)} lines; markers {dict(tags)}"]
    if len(lines) <= head + tail:
        out += lines
    else:
        out += lines[:head] + [f"... [{len(lines) - head - tail} lines skipped]"] + lines[-tail:]
    if tags["Traceback"]:
        i = max(i for i, x in enumerate(lines) if "Traceback" in x)
        out += ["--- last traceback ---"] + lines[i : i + 25]
    emit(out, limit + 30)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["toc", "section", "grep", "json", "log"])
    ap.add_argument("path", type=Path)
    ap.add_argument("arg", nargs="?", help="heading prefix (section) or regex (grep)")
    ap.add_argument("-C", type=int, default=2, help="context lines for grep")
    ap.add_argument("--path", dest="sub", help="dotted path into JSON")
    ap.add_argument("--depth", type=int, default=3)
    ap.add_argument("--max", type=int, default=80)
    a = ap.parse_args(argv)
    p = a.path if a.path.is_absolute() else (Path.cwd() / a.path)
    if not p.exists():
        print(f"no such file: {a.path}")
        return 1
    if a.cmd == "toc":
        cmd_toc(p, a.max)
    elif a.cmd == "section":
        cmd_section(p, a.arg or "", a.max)
    elif a.cmd == "grep":
        cmd_grep(p, a.arg or ".", a.C, a.max)
    elif a.cmd == "json":
        cmd_json(p, a.sub, a.depth, a.max)
    else:
        cmd_log(p, a.max)
    return 0


if __name__ == "__main__":
    sys.exit(main())
