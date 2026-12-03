"""Tests for the research scripts in scripts/ (logic only; they do not judge research content)."""

import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

import claims  # noqa: E402
import nclib  # noqa: E402


def run(*args):
    return subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True, cwd=ROOT, timeout=120)


def test_split_row_keeps_pipes_inside_math_and_code():
    assert nclib.split_row("| a | $|x|$ | `a|b` | d |") == ["a", "$|x|$", "`a|b`", "d"]
    assert nclib.split_row(r"| a | \|ρ\| 0.5 | c |") == ["a", "|ρ| 0.5", "c"]


def test_sections_ranges():
    text = "# A\nx\n## B\ny\n## C\nz\n"
    got = [(h, s, e) for h, _, s, e in nclib.sections(text)]
    assert got == [("A", 1, 6), ("B", 3, 4), ("C", 5, 6)]


def test_tier_mapping():
    assert claims.tier("proved", "X1", {}) == "informal-proof"
    assert claims.tier("proved", "X1", {"X1": "confirmed"}) == "proof-reviewed"
    assert claims.tier("numerical, data", "X1", {}) == "computational"
    assert claims.tier("conjectured (checked numerically)", "X1", {}) == "conjecture"
    assert claims.tier("cited + one-line reduction", "X1", {}) == "cited"


def test_numbers_extraction_skips_ids_and_maths():
    nums = claims.numbers_in("W2 recall 0.14 → 0.45 at 1,483 relations (PR #21), T15, $\\alpha=10^{-3}$")
    assert nums == ["0.14", "0.45", "1,483"]
    assert claims.found("1,483", "we found 1483 relations")


def test_claims_summary_runs():
    out = run(SCRIPTS / "claims.py", "summary")
    assert out.returncode == 0, out.stderr
    assert "claims in docs/manuscript/claims.md" in out.stdout


def test_enumerate_codes_exhaustive_n2():
    out = run(SCRIPTS / "enumerate_codes.py", "--n", "2", "--predicate", "builtin:cf_matches_bruteforce")
    assert out.returncode == 0, out.stdout + out.stderr
    assert "no counterexample among 8 codes" in out.stdout


def test_pvalue_multiplicity(tmp_path):
    f = tmp_path / "r.json"
    f.write_text(json.dumps({"rel": [{"p": 1e-5}, {"p": 4e-4}, {"p": 0.5}, {"p": 0.9}]}))
    out = run(SCRIPTS / "stat_audit.py", "pvalues", f, "--alpha", "1e-3")
    assert "m = 4" in out.stdout
    assert "survive Bonferroni: 1" in out.stdout
    assert "Benjamini-Hochberg (FDR 0.001): 2" in out.stdout


def test_peek_section(tmp_path):
    f = tmp_path / "n.md"
    f.write_text("# T\n## W1. a\none\n## W2. b\ntwo\n")
    out = run(SCRIPTS / "peek.py", "section", f, "W2.")
    assert "two" in out.stdout and "one" not in out.stdout


def test_ownership_map_is_consistent():
    cfg = json.loads((ROOT / "research" / "ownership.json").read_text())
    seen = {}
    for ws, d in cfg["workstreams"].items():
        for g in d["owns"]:
            assert g not in seen, f"{g} owned by {seen.get(g)} and {ws}"
            seen[g] = ws
    out = run(SCRIPTS / "ownership.py", "--who", "src/neurocodes/dropout.py")
    assert out.stdout.strip().endswith("W2")
