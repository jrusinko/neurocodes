#!/usr/bin/env python3
"""Check relative Markdown links and path-like `code spans` in the repository's Markdown files.

    python scripts/links.py                 # all tracked *.md files
    python scripts/links.py docs/manuscript # one folder
    python scripts/links.py --strict        # exit 1 on a broken relative link

A link to a heading anchor is checked against the target file's headings
(GitHub slug rules, approximately). Paths under results/ and cache*/ are
reported separately: those folders are git-ignored run outputs, so a page
that cites them points at a file nobody else can open (see research/REPRODUCIBILITY.md).
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

from nclib import FENCE, ROOT, git

LINK = re.compile(r"(?<!!)\[[^\]]*\]\(([^)\s]+)(?:\s+\"[^\"]*\")?\)|!\[[^\]]*\]\(([^)\s]+)\)")
SPAN = re.compile(r"`([A-Za-z0-9_./-]+\.(?:md|py|json|png|pdf|toml|yml|sh|csv|npz|pkl))`")
IGNORED_OUTPUT = ("results/", "cache/", "cache1958/")


def slug(h: str) -> str:
    h = re.sub(r"[`*_]", "", h.strip().lower())
    h = re.sub(r"[^\w\- ]", "", h)
    return h.replace(" ", "-")


def anchors(path: Path) -> set[str]:
    out, seen, fence = set(), {}, False
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if FENCE.match(line.strip()):
            fence = not fence
        m = None if fence else re.match(r"^#{1,6}\s+(.*)$", line)
        if m:
            s = slug(m.group(1))
            k = seen.get(s, 0)
            out.add(s if k == 0 else f"{s}-{k}")
            seen[s] = k + 1
    return out


def md_files(paths: list[str]) -> list[Path]:
    tracked = git("ls-files", "--cached", "--others", "--exclude-standard", "*.md").splitlines()
    files = [ROOT / f for f in tracked] or list(ROOT.rglob("*.md"))
    if paths:
        roots = [(ROOT / p).resolve() for p in paths]
        files = [f for f in files if any(str(f.resolve()).startswith(str(r)) for r in roots)]
    return [f for f in files if ".git" not in f.parts]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*")
    ap.add_argument("--strict", action="store_true")
    a = ap.parse_args(argv)
    broken, outputs, tentative, n = [], [], [], 0
    cache: dict[Path, set[str]] = {}
    for f in md_files(a.paths):
        fence = False
        for i, line in enumerate(f.read_text(encoding="utf-8", errors="ignore").splitlines(), 1):
            if FENCE.match(line.strip()):
                fence = not fence
            if fence:
                continue
            for m in LINK.finditer(line):
                target = m.group(1) or m.group(2)
                if re.match(r"^[a-z]+:", target) or target.startswith("#") and not target[1:]:
                    continue
                n += 1
                path_part, _, anchor = target.partition("#")
                tgt = (f.parent / path_part).resolve() if path_part else f
                where = f"{f.relative_to(ROOT)}:{i}"
                if path_part and not tgt.exists():
                    rel = str(Path(path_part))
                    (outputs if any(s in rel for s in IGNORED_OUTPUT) else broken).append(f"{where} -> {target}")
                    continue
                if anchor and tgt.suffix == ".md" and tgt.is_file():
                    cache.setdefault(tgt, anchors(tgt))
                    if anchor.lower() not in cache[tgt]:
                        tentative.append(f"{where} -> {target} (anchor not found)")
            for m in SPAN.finditer(line):
                span = m.group(1)
                if "/" not in span:
                    continue
                cands = [(f.parent / span), ROOT / span, ROOT / "docs" / span]
                if not any(c.exists() for c in cands):
                    if any(span.startswith(s) or f"/{s}" in span for s in IGNORED_OUTPUT):
                        outputs.append(f"{f.relative_to(ROOT)}:{i} `{span}`")
                    else:
                        tentative.append(f"{f.relative_to(ROOT)}:{i} `{span}` (path-like span, not found)")
    for b in broken:
        print("BROKEN", b)
    for t in tentative:
        print("CHECK ", t)
    for o in outputs:
        print("OUTPUT", o, "(git-ignored run output; not in the repository)")
    print(
        f"{n} relative links checked: {len(broken)} broken, {len(tentative)} to check by hand, "
        f"{len(outputs)} references to uncommitted outputs"
    )
    return 1 if (broken and a.strict) else 0


if __name__ == "__main__":
    sys.exit(main())
