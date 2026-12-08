#!/usr/bin/env python3
"""Check that a branch edits only files its owner may edit (research/ownership.json).

    python scripts/ownership.py --as W2                    # changes vs origin/main (committed + working tree)
    python scripts/ownership.py --as MS --base main
    python scripts/ownership.py --who src/neurocodes/dropout.py
    python scripts/ownership.py --pr-body body.md          # owner from the "Workstream: W2" line
    python scripts/ownership.py --ci --pr-body body.md --base origin/main   # what CI runs

Rules, in order: a shared file with sections (docs/plan.md, research/STATE.md) may be
edited only inside the owner's own section or row (blank lines are free);
research/ownership.json may be edited by any owner, but only inside its own
"workstreams" entry (ARCH edits all of it); append-only files may only gain
lines; core files may be edited by anyone but must be named in the PR description
(checked when --pr-body is given); any other owned file belongs to its owner alone.
Exit code 1 when a rule is broken.

--ci reads "ci_mode" from research/ownership.json: "warn" prints GitHub warning
annotations and exits 0; "block" prints error annotations and exits 1 on a conflict.
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import re
import sys

from nclib import OWNERSHIP, ROOT, git, sections

OWNERSHIP_PATH = "research/ownership.json"
WS_LINE = re.compile(r"^\W*workstream\W*[:=]\W*([A-Za-z0-9]+)", re.I | re.M)


def load():
    return json.loads(OWNERSHIP.read_text(encoding="utf-8"))


def workstream_from_body(body: str) -> str | None:
    """The owner id declared in a PR description: a line such as 'Workstream: W2' (bold allowed)."""
    m = WS_LINE.search(body)
    return m.group(1).upper() if m else None


def ownership_map_conflicts(base: str, me: str) -> list[str]:
    """Changes to research/ownership.json outside the editor's own workstreams entry."""
    old_text = git("show", f"{merge_base(base)}:{OWNERSHIP_PATH}")
    try:
        old = json.loads(old_text) if old_text else {}
        new = json.loads((ROOT / OWNERSHIP_PATH).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as e:
        return [f"{OWNERSHIP_PATH}: cannot be read as JSON ({e})"]
    out = []
    for key in sorted(set(old) | set(new)):
        if key == "workstreams":
            continue
        if old.get(key) != new.get(key):
            out.append(f"{OWNERSHIP_PATH}: key {key!r} changed; only ARCH edits it (ask that thread)")
    ow, nw = old.get("workstreams", {}), new.get("workstreams", {})
    for ws in sorted(set(ow) | set(nw)):
        if ws != me and ow.get(ws) != nw.get(ws):
            out.append(f"{OWNERSHIP_PATH}: entry {ws!r} changed; each owner edits only its own entry")
    return out


def match(path: str, globs) -> bool:
    return any(fnmatch.fnmatch(path, g) for g in globs)


def owner_of(path: str, cfg) -> str | None:
    """The owner whose matching pattern is most specific (exact path beats glob; longer glob beats shorter)."""
    best, best_key = None, None
    for ws, d in cfg["workstreams"].items():
        for g in d.get("owns", []):
            if fnmatch.fnmatch(path, g):
                key = (not any(c in g for c in "*?["), len(g.replace("*", "")))
                if best_key is None or key > best_key:
                    best, best_key = ws, key
    return best


def infer_owner(base: str, cfg) -> str | None:
    """The one owner whose own files, plan section or STATE.md row the branch changes; else None."""
    owners = set()
    changed = changed_files(base)
    for f in changed:
        if f == OWNERSHIP_PATH or f in cfg["sections"] or match(f, cfg["append_only"]) or match(f, cfg["core"]):
            continue
        owners.add(owner_of(f, cfg))
    for f, marker in cfg["sections"].items():
        if f not in changed or not (ROOT / f).exists():
            continue
        touched = set(changed_lines(base, f)[0]) - blank_lines(f)
        for ws in cfg["workstreams"]:
            if any(s <= n <= e for s, e in allowed_ranges(f, marker.format(ws=ws)) for n in touched):
                owners.add(ws)
    owners.discard(None)
    return owners.pop() if len(owners) == 1 else None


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


def blank_lines(path: str) -> set[int]:
    text = (ROOT / path).read_text(encoding="utf-8")
    return {i for i, line in enumerate(text.splitlines(), 1) if not line.strip()}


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
    ap.add_argument("--pr-body", help="PR description file: owner from its 'Workstream:' line; core files named")
    ap.add_argument("--ci", action="store_true", help="GitHub annotations; warn or block per ci_mode in ownership.json")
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
    body = None
    if a.pr_body:
        with open(a.pr_body, encoding="utf-8") as fh:
            body = fh.read()
    mode = cfg.get("ci_mode", "warn") if a.ci else "block"
    who = a.who_am_i or (workstream_from_body(body) if body is not None else None)
    errors, notes = [], []
    if not changed_files(a.base):
        return report([], [], who or "-", a.base, mode, a.ci)
    if body is not None and not a.who_am_i and who is None:
        guess = infer_owner(a.base, cfg)
        if guess:
            who = guess
            notes.append(
                f"no 'Workstream: <id>' line in the PR description; checked as {guess}, "
                "the only owner of the files changed"
            )
    if not who or who not in cfg["workstreams"]:
        known = ", ".join(cfg["workstreams"])
        if body is not None and not a.who_am_i:
            msg = (
                f"PR description has no valid 'Workstream: <id>' line (found {who!r}) and the changed files "
                f"do not name a single owner; add one with one of: {known}"
            )
            return report([msg], [], "?", a.base, mode, a.ci)
        ap.error("--as must be one of " + known)
    me = who
    for f in changed_files(a.base):
        if f == OWNERSHIP_PATH and me != "ARCH":
            errors += ownership_map_conflicts(a.base, me)
            continue
        if f in cfg["sections"]:
            marker = cfg["sections"][f].format(ws=me)
            if not (ROOT / f).exists():
                continue
            ranges = allowed_ranges(f, marker)
            touched, _ = changed_lines(a.base, f)
            if me == "ARCH" and f.startswith("research/"):
                continue
            blank = blank_lines(f)
            outside = [n for n in touched if n not in blank and not any(s <= n <= e for s, e in ranges)]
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
            if body is None:
                notes.append(f"{f}: core file; name it in the PR description")
            elif f not in body:
                errors.append(f"{f}: core file not named in the PR description (add its path there)")
            continue
        if own is None:
            notes.append(f"{f}: no owner yet; add it to research/ownership.json in this PR")
        else:
            errors.append(f"{f}: owned by {own} ({cfg['workstreams'][own]['name']}); ask that thread instead")
    return report(errors, notes, me, a.base, mode, a.ci)


def report(errors: list[str], notes: list[str], me: str, base: str, mode: str, ci: bool) -> int:
    level = "error" if mode == "block" else "warning"
    for e in errors:
        print(f"::{level} title=ownership ({me})::{e}" if ci else f"CONFLICT {e}")
    for n in notes:
        print(f"::notice title=ownership ({me})::{n}" if ci else f"NOTE     {n}")
    print(f"ownership check as {me} against {base}: {len(errors)} conflict(s), {len(notes)} note(s)", end="")
    print(f" [ci_mode={mode}]" if ci else "")
    return 1 if (errors and mode == "block") else 0


if __name__ == "__main__":
    sys.exit(main())
