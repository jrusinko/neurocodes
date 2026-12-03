#!/usr/bin/env python3
"""Query and check the claim register (docs/manuscript/claims.md) without reading it whole.

    python scripts/claims.py summary                 # counts by evidence tier and section
    python scripts/claims.py get W2.8 D7             # print rows by ID
    python scripts/claims.py list --tier conjecture  # rows in one tier (see research/EVIDENCE.md)
    python scripts/claims.py list --section "W3"     # rows of one section
    python scripts/claims.py check [--strict]        # IDs unique, labels known, sources exist
    python scripts/claims.py numbers [--id D7]       # numbers in a claim not found verbatim in its source

Read-only. The register stays the source of truth; this script never edits it.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from pathlib import Path

from nclib import CLAIMS, DOCS, ROOT, tables

# Evidence tiers (research/EVIDENCE.md). The register's labels map onto them;
# "proved" becomes "formal proof" only after an independent review is logged.
TIERS = ["formal", "proof-reviewed", "informal-proof", "cited", "computational", "conjecture", "open", "unlabelled"]

REVIEWS = ROOT / "research" / "EVIDENCE.md"


def reviewed_ids() -> dict[str, str]:
    """Claim IDs with a logged independent review (table 'Independent reviews' in EVIDENCE.md)."""
    out: dict[str, str] = {}
    if not REVIEWS.exists():
        return out
    for heading, header, rows in tables(REVIEWS.read_text(encoding="utf-8")):
        if not heading.lower().startswith("independent reviews"):
            continue
        cols = [h.lower() for h in header]
        for _, cells in rows:
            row = dict(zip(cols, cells))
            cid, verdict = row.get("claim", ""), row.get("verdict", "").lower()
            if cid and verdict:
                out[cid] = verdict
    return out


def tier(status: str, cid: str, reviews: dict[str, str]) -> str:
    s = status.lower()
    if s.startswith("proved") or s.startswith("proof"):
        v = reviews.get(cid, "")
        if v.startswith("formal"):
            return "formal"
        if v.startswith("confirmed"):
            return "proof-reviewed"
        return "informal-proof"
    if s.startswith("cited"):
        return "cited"
    if s.startswith("numerical") or s.startswith("plug-in"):
        return "computational"
    if s.startswith("conjectur"):
        return "conjecture"
    if s.startswith("open"):
        return "open"
    return "unlabelled"


def load():
    """List of dicts: id, claim, status, source, section, line, tier."""
    text = CLAIMS.read_text(encoding="utf-8")
    reviews = reviewed_ids()
    rows = []
    for heading, header, trs in tables(text):
        cols = [h.lower() for h in header]
        if "id" not in cols or "status" not in cols:
            continue
        prev_source = ""
        for line, cells in trs:
            r = dict(zip(cols, cells))
            src = r.get("source", "")
            if src.lower().startswith("same"):
                src = prev_source + " " + src
            else:
                prev_source = src
            rows.append(
                dict(
                    id=r.get("id", ""),
                    claim=r.get("claim", ""),
                    status=r.get("status", ""),
                    source=src,
                    section=heading,
                    line=line,
                    tier=tier(r.get("status", ""), r.get("id", ""), reviews),
                    ncells=len(cells),
                    ncols=len(cols),
                )
            )
    return rows


def source_paths(source: str) -> list[Path]:
    """Files named in a Source cell (backtick spans that look like paths, relative to docs/)."""
    out = []
    for span in re.findall(r"`([^`]+)`", source):
        span = span.strip()
        if "/" in span or span.endswith(".md") or span.endswith(".py"):
            p = (DOCS / span).resolve()
            if not p.exists():
                p = (ROOT / span).resolve()
            out.append(p)
    return out


NUM = re.compile(r"(?<![A-Za-z_#\d.])(\d{1,3}(?:,\d{3})+|\d+\.\d+|\d{2,})(?![\d])")


def numbers_in(text: str) -> list[str]:
    text = re.sub(r"\$[^$]*\$", " ", text)  # skip maths
    text = re.sub(r"\b(?:PRs?|PR)\s*#?\d+(?:[–-]#?\d+)?", " ", text)
    text = re.sub(r"#\d+", " ", text)
    return NUM.findall(text)


def found(num: str, haystack: str) -> bool:
    variants = {num, num.replace(",", ""), num.replace(",", " "), num.replace(",", " ")}
    if "." in num:
        variants.add(num.rstrip("0").rstrip("."))
    for v in variants:
        if re.search(r"(?<![\d.])" + re.escape(v) + r"(?![\d])", haystack):
            return True
    return False


def fmt(r) -> str:
    return f"{r['id']} [{r['tier']}; {r['status']}] {r['claim']}  <- {r['source']}  (claims.md:{r['line']})"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("summary")
    g = sub.add_parser("get")
    g.add_argument("ids", nargs="+")
    li = sub.add_parser("list")
    li.add_argument("--tier", choices=TIERS)
    li.add_argument("--section")
    ch = sub.add_parser("check")
    ch.add_argument("--strict", action="store_true", help="exit 1 on any problem")
    nu = sub.add_parser("numbers")
    nu.add_argument("--id", nargs="*")
    a = ap.parse_args(argv)

    rows = load()
    if a.cmd == "summary":
        by_tier = Counter(r["tier"] for r in rows)
        print(f"{len(rows)} claims in {CLAIMS.relative_to(ROOT)}")
        for t in TIERS:
            if by_tier[t]:
                print(f"  {t:16s} {by_tier[t]}")
        print("by section:")
        for sec, n in Counter(r["section"] for r in rows).items():
            print(f"  {sec}: {n}")
        return 0
    if a.cmd == "get":
        want = set(a.ids)
        hits = [r for r in rows if r["id"] in want]
        for r in hits:
            print(fmt(r))
        missing = want - {r["id"] for r in hits}
        if missing:
            print("not found:", ", ".join(sorted(missing)), file=sys.stderr)
        return 0 if not missing else 1
    if a.cmd == "list":
        for r in rows:
            if a.tier and r["tier"] != a.tier:
                continue
            if a.section and a.section.lower() not in r["section"].lower():
                continue
            print(fmt(r))
        return 0
    if a.cmd == "check":
        problems = []
        dup = [k for k, v in Counter(r["id"] for r in rows).items() if v > 1]
        problems += [f"duplicate ID {d}" for d in dup]
        for r in rows:
            if r["ncells"] != r["ncols"]:
                problems.append(f"{r['id']} (line {r['line']}): {r['ncells']} cells for {r['ncols']} columns")
            if r["tier"] == "unlabelled":
                problems.append(f"{r['id']} (line {r['line']}): status '{r['status']}' maps to no evidence tier")
            if not r["source"].strip():
                problems.append(f"{r['id']}: no source")
            for p in source_paths(r["source"]):
                if not p.exists():
                    problems.append(f"{r['id']}: source path missing: {p.relative_to(ROOT)}")
        for p in problems:
            print("PROBLEM", p)
        print(f"{len(rows)} claims checked, {len(problems)} problem(s)")
        return 1 if (problems and a.strict) else 0
    if a.cmd == "numbers":
        n_checked = n_missing = 0
        for r in rows:
            if a.id and r["id"] not in a.id:
                continue
            paths = [p for p in source_paths(r["source"]) if p.exists() and p.is_file()]
            if not paths:
                continue
            hay = "\n".join(p.read_text(encoding="utf-8", errors="ignore") for p in paths)
            miss = [x for x in numbers_in(r["claim"]) if not found(x, hay)]
            n_checked += 1
            if miss:
                n_missing += 1
                print(
                    f"{r['id']}: not found verbatim in {', '.join(str(p.relative_to(ROOT)) for p in paths)}: "
                    + ", ".join(miss)
                )
        print(
            f"{n_checked} claims with readable sources checked; {n_missing} with numbers to look at by hand "
            "(rounding or a different source file is common; this is a pointer, not a verdict)"
        )
        return 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
