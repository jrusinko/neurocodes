#!/usr/bin/env python3
"""Statistical audit helpers: a lint for known hazards in this code base, and a multiplicity check.

    python scripts/stat_audit.py lint [paths...]                 # default: examples/ docs/theory/ src/
    python scripts/stat_audit.py pvalues FILE.json --key p [--alpha 1e-3] [--where relations]

`lint` flags patterns that the theory notes show can mislead (it reports; it
never edits):
  P1  analyze_place_cells(...) without relation_test= and no later override in
      the file: the package default is the bin-level Poisson test, which is
      anti-conservative for autocorrelated bins (statistical-canonical-form T9;
      calibration.md §3: 0.242 false-disjoint share at 20-bin episodes).
  P2  significant_relations(...): same Poisson test; fine as a labelled
      comparison baseline, not as the reported test.
  R1  an unseeded random generator (default_rng() with no seed, np.random.*
      global functions, random.random without a seeded Random).
  M1  many tests at one alpha with no multiplicity statement in the file
      (no BH/FDR/Holm/Bonferroni/family-wise/fisher_combine mention) while the
      file loops over relations, cells or sessions. Heuristic; read the file.

`pvalues` reads a JSON results file, collects every value under --key (at any
depth, optionally only under objects whose path contains --where), and prints:
number of tests m, how many are <= alpha, the expected number under a global
null (m * alpha), and how many survive Bonferroni, Holm and Benjamini-Hochberg
at the same level. It changes no result; it tells you which claims depend on
the multiplicity choice.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

from nclib import ROOT

DEFAULT_PATHS = ["examples", "docs/theory", "src/neurocodes"]
MULTI = re.compile(r"\b(bh|fdr|benjamini|holm|bonferroni|family[- ]wise|fwer|fisher_combine|min-p|minp)\b", re.I)
LOOPY = re.compile(r"for .* in .*(relations|cells|sessions|pairs|assets|runs)\b")


def call_text(lines: list[str], i: int) -> str:
    """The text of a call starting at line i, up to its closing parenthesis (bounded)."""
    depth, out = 0, []
    for line in lines[i : i + 15]:
        out.append(line)
        depth += line.count("(") - line.count(")")
        if depth <= 0 and "(" in "".join(out):
            break
    return " ".join(out)


def lint(paths: list[str]) -> int:
    files = []
    for p in paths or DEFAULT_PATHS:
        q = ROOT / p
        files += [q] if q.is_file() else sorted(q.rglob("*.py"))
    n = 0
    for f in files:
        text = f.read_text(encoding="utf-8", errors="ignore")
        lines = text.splitlines()
        rel = f.relative_to(ROOT)
        override = 'params["relation_test"]' in text or "relation_test=" in text.replace(
            "relation_test=relation_test", ""
        )
        for i, line in enumerate(lines):
            s = line.strip()
            if s.startswith("#") or s.startswith("def "):
                continue
            if "analyze_place_cells(" in line and "import" not in line:
                if "relation_test" not in call_text(lines, i) and not override:
                    print(
                        f"P1 {rel}:{i + 1} analyze_place_cells without relation_test= (defaults to bin-level Poisson)"
                    )
                    n += 1
            if (
                re.search(r"\bsignificant_relations\(", line)
                and "import" not in line
                and str(rel).startswith("examples")
            ):
                print(f"P2 {rel}:{i + 1} significant_relations (Poisson baseline): label it as the baseline")
                n += 1
            if re.search(r"default_rng\(\s*\)", line) or re.search(
                r"\bnp\.random\.(rand|randn|randint|choice|seed|shuffle|permutation|normal|uniform|poisson|binomial)\(",
                line,
            ):
                print(f"R1 {rel}:{i + 1} unseeded or global random generator: {s[:90]}")
                n += 1
        if (
            "src/neurocodes" not in str(rel)
            and LOOPY.search(text)
            and re.search(r"alpha\s*=", text)
            and not MULTI.search(text)
        ):
            print(f"M1 {rel}: tests in a loop at a fixed alpha, no multiplicity statement found (check by hand)")
            n += 1
    print(f"{len(files)} files linted, {n} finding(s). Findings are prompts to check, not verdicts.")
    return 0


def collect(obj, key: str, where: str | None, path: str = ""):
    if isinstance(obj, dict):
        for k, v in obj.items():
            p = f"{path}.{k}" if path else str(k)
            if k == key and isinstance(v, (int, float)) and (where is None or where in path):
                yield float(v)
            else:
                yield from collect(v, key, where, p)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from collect(v, key, where, f"{path}[{i}]")


def pvalues(path: Path, key: str, alpha: float, where: str | None) -> int:
    ps = sorted(p for p in collect(json.loads(path.read_text(encoding="utf-8")), key, where) if p == p)
    m = len(ps)
    if not m:
        print(f"no numeric values under key {key!r}")
        return 1
    raw = sum(p <= alpha for p in ps)
    bonf = sum(p <= alpha / m for p in ps)
    holm = 0
    for i, p in enumerate(ps):
        if p <= alpha / (m - i):
            holm += 1
        else:
            break
    bh = 0
    for i in range(m, 0, -1):
        if ps[i - 1] <= alpha * i / m:
            bh = i
            break
    print(f"{path}: m = {m} p-values under '{key}'{' (paths containing ' + where + ')' if where else ''}")
    print(f"  p <= {alpha:g}: {raw}   expected under a global null: {m * alpha:.2f}")
    print(f"  survive Bonferroni: {bonf}   Holm: {holm}   Benjamini-Hochberg (FDR {alpha:g}): {bh}")
    print(f"  smallest p: {ps[0]:.3g}   median p: {ps[m // 2]:.3g}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    li = sub.add_parser("lint")
    li.add_argument("paths", nargs="*")
    pv = sub.add_parser("pvalues")
    pv.add_argument("file", type=Path)
    pv.add_argument("--key", default="p")
    pv.add_argument("--alpha", type=float, default=1e-3)
    pv.add_argument("--where")
    a = ap.parse_args(argv)
    if a.cmd == "lint":
        return lint(a.paths)
    return pvalues(a.file, a.key, a.alpha, a.where)


if __name__ == "__main__":
    sys.exit(main())
