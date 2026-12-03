#!/usr/bin/env python3
"""Check that a branch edits only files its owner may edit (research/ownership.json).

    python scripts/ownership.py --as W2                    # changes vs origin/main (committed + working tree)
    python scripts/ownership.py --as MS --base main
    python scripts/ownership.py --who src/neurocodes/dropout.py

Rules, in order: a shared file with sections (docs/plan.md, research/STATE.md) may be
edited only inside the owner's own section or row; append-only files may only gain
lines; core files may be edited by anyone but must be named in the PR description;
any other owned file belongs to its owner alone. Exit code 1 when a rule is broken.
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import re
import sys

from nclib import OWNERSHIP, ROOT, git, sections


def load():
    return json.loads(OWNERSHIP.read_text(encoding="utf-8"))


def match(path: str, globs) -> bool:
    return any(fnmatch.fnmatch(path, g) for g in globs)


def owner_of(path: str, cfg) -> str | None:
    for ws, d in cfg["workstreams"].items():
        if match(path, d.get("owns", [])):
            return ws
    return None


def merge_base(base: str) -> str:
    return git("merge-base", base, "HEAD") or base


def changed_files(base: str) -> list[str]:
    files = set(git("diff", "--name-only", merge_base(base)).splitlines())
    files |= set(git("ls-files", "--others", "--exclude-standard").splitlines())
    return sorted(f for f in files if f)


def changed_lines(base: str, path: str) -> tuple[list[int], int]:
    """New-file line numbers touched, and number of deleted lines, for path (base...HEAD plus working tree)."""
    diff = git("diff", "-U0", merge_base(base), "--", path)
    touched, deleted = [], 0
    for m in re.finditer(r"^@@ -\d+(?:,(\d+))? \+(\d+)(?:,(\d+))? @@", diff, re.M):
        old_n = int(m.group(1)) if m.group(1) is not None else 1
        start, n = int(m.group(2)), int(m.group(3)) if m.group(3) is not None else 1
        deleted += old_n
        touched += list(range(start, start + max(n, 1)))
    return touched, deleted


def allowed_ranges(path: str, marker: str) -> list[tuple[int, int]]:
    text = (ROOT / path).read_text(encoding="utf-8")
    if marker.startswith("##"):
        key = marker.lstrip("#").strip()
        return [(s, e) for h, lv, s, e in sections(text, level=2) if h.startswith(key)]
    rx = re.compile(r"^\|\s*" + re.escape(marker.strip("| ").strip()) + r"\s*\|")
    return [(i, i) for i, line in enumerate(text.splitlines(), 1) if rx.match(line)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--as", dest="who_am_i", help="owner id from research/ownership.json (W1..W10, VIZ, MS, ARCH)")
    ap.add_argument("--base", default="origin/main")
    ap.add_argument("--who", help="print the owner of one path")
    a = ap.parse_args(argv)
    cfg = load()
    if a.who:
        p = a.who
        kind = (
            "sectioned"
            if p in cfg["sections"]
            else "append-only"
            if match(p, cfg["append_only"])
            else "core"
            if match(p, cfg["core"])
            else owner_of(p, cfg) or "unowned"
        )
        print(f"{p}: {kind}")
        return 0
    if not a.who_am_i or a.who_am_i not in cfg["workstreams"]:
        ap.error("--as must be one of " + ", ".join(cfg["workstreams"]))
    me = a.who_am_i
    errors, notes = [], []
    for f in changed_files(a.base):
        if f in cfg["sections"]:
            marker = cfg["sections"][f].format(ws=me)
            if not (ROOT / f).exists():
                continue
            ranges = allowed_ranges(f, marker)
            touched, _ = changed_lines(a.base, f)
            if me == "ARCH" and f.startswith("research/"):
                continue
            outside = [n for n in touched if not any(s <= n <= e for s, e in ranges)]
            if outside:
                errors.append(f"{f}: lines {outside[:6]}{'…' if len(outside) > 6 else ''} are outside {marker!r}")
            continue
        if match(f, cfg["append_only"]):
            _, deleted = changed_lines(a.base, f)
            if deleted:
                errors.append(f"{f}: append-only, but {deleted} line(s) changed or removed (add a correction instead)")
            continue
        own = owner_of(f, cfg)
        if own == me:
            continue
        if match(f, cfg["core"]):
            notes.append(f"{f}: core file; name it in the PR description")
            continue
        if own is None:
            notes.append(f"{f}: no owner yet; add it to research/ownership.json in this PR")
        else:
            errors.append(f"{f}: owned by {own} ({cfg['workstreams'][own]['name']}); ask that thread instead")
    for e in errors:
        print("CONFLICT", e)
    for n in notes:
        print("NOTE    ", n)
    print(f"ownership check as {me} against {a.base}: {len(errors)} conflict(s), {len(notes)} note(s)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
