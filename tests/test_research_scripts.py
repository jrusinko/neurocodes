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


# --- ownership.py as CI runs it (.github/workflows/records.yml) ---------------------------------


def _owned_repo(tmp_path, mode="warn"):
    """A small git repository with this repository's ownership map, scripts and one owned file per owner."""
    import shutil

    repo = tmp_path / "repo"
    (repo / "research").mkdir(parents=True)
    shutil.copytree(SCRIPTS, repo / "scripts", ignore=shutil.ignore_patterns("__pycache__"))
    cfg = json.loads((ROOT / "research" / "ownership.json").read_text())
    cfg["ci_mode"] = mode
    (repo / "research" / "ownership.json").write_text(json.dumps(cfg, indent=2) + "\n")
    (repo / "research" / "STATE.md").write_text("| WS | x |\n|---|---|\n| W1 | a |\n| W2 | b |\n")
    (repo / "README.md").write_text("readme\n")
    (repo / ".gitignore").write_text("__pycache__/\n")
    subprocess.run(["git", "init", "-q", "-b", "main"], cwd=repo, check=True, capture_output=True)
    _commit(repo, "base")
    return repo


def _commit(repo, msg):
    subprocess.run(["git", "add", "-A"], cwd=repo, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", msg], cwd=repo, check=True)


def _own(repo, *args, body=None):
    cmd = [sys.executable, str(repo / "scripts" / "ownership.py"), "--base", "main", *args]
    if body is not None:
        (repo.parent / "body.md").write_text(body)
        cmd += ["--pr-body", str(repo.parent / "body.md")]
    return subprocess.run(cmd, capture_output=True, text=True, cwd=repo, timeout=60)


def test_workstream_line_parsing():
    import ownership

    assert ownership.workstream_from_body("Intro\n\n**Workstream:** w2\n") == "W2"
    assert ownership.workstream_from_body("Workstream: TOOL") == "TOOL"
    assert ownership.workstream_from_body("no line here") is None


def test_ownership_map_own_entry_only(tmp_path):
    repo = _owned_repo(tmp_path, mode="block")
    p = repo / "research" / "ownership.json"
    cfg = json.loads(p.read_text())
    cfg["workstreams"]["W2"]["owns"].append("docs/new-w2.md")
    p.write_text(json.dumps(cfg, indent=2) + "\n")
    assert _own(repo, "--as", "W2").returncode == 0  # own entry: allowed
    out = _own(repo, "--as", "W1")
    assert out.returncode == 1 and "entry 'W2' changed" in out.stdout  # someone else's entry: conflict
    cfg["ci_mode"] = "warn"
    p.write_text(json.dumps(cfg, indent=2) + "\n")
    out = _own(repo, "--as", "W2")
    assert out.returncode == 1 and "key 'ci_mode' changed" in out.stdout  # top-level keys belong to ARCH
    assert _own(repo, "--as", "ARCH").returncode == 0


def _cross_owner_change(repo):
    """W2's own file plus W1's STATE.md row: two owners touched."""
    (repo / "src" / "neurocodes").mkdir(parents=True)
    (repo / "src" / "neurocodes" / "dropout.py").write_text("x = 1\n")  # owned by W2
    state = repo / "research" / "STATE.md"
    state.write_text(state.read_text().replace("| W1 | a |", "| W1 | changed |"))
    return state


def test_ownership_ci_modes_and_inference(tmp_path):
    repo = _owned_repo(tmp_path / "warn", mode="warn")
    state = _cross_owner_change(repo)
    # No Workstream line and two owners touched: cannot infer; a warning, exit 0 in warn mode.
    warn = _own(repo, "--ci", body="Some PR\n")
    assert warn.returncode == 0 and "::warning" in warn.stdout and "checked as" not in warn.stdout, warn.stdout
    # Declared owner W2; W1's row is outside W2's: a warning in warn mode.
    warn = _own(repo, "--ci", body="Workstream: W2\n")
    assert warn.returncode == 0 and "::warning" in warn.stdout and "outside" in warn.stdout
    # Own row and own file only, no Workstream line: owner inferred, passes.
    state.write_text(state.read_text().replace("| W1 | changed |", "| W1 | a |").replace("| W2 | b |", "| W2 | new |"))
    ok = _own(repo, "--ci", body="Some PR\n")
    assert ok.returncode == 0 and "checked as W2" in ok.stdout and "::warning" not in ok.stdout, ok.stdout
    # The same conflict in block mode: an error and exit 1.
    blocked = _owned_repo(tmp_path / "block", mode="block")
    _cross_owner_change(blocked)
    out = _own(blocked, "--ci", body="Workstream: W2\n")
    assert out.returncode == 1 and "::error" in out.stdout
    assert _own(blocked, "--ci", body="Some PR\n").returncode == 1  # no owner declared or inferable


def test_core_file_must_be_named(tmp_path):
    repo = _owned_repo(tmp_path, mode="block")
    (repo / "README.md").write_text("readme changed\n")
    assert _own(repo, "--ci", body="Workstream: W2\n").returncode == 1
    assert _own(repo, "--ci", body="Workstream: W2\nCore files: README.md\n").returncode == 0
    assert _own(repo, "--as", "W2").returncode == 0  # without a description: a note only


def test_blank_line_before_new_section_is_free(tmp_path):
    repo = _owned_repo(tmp_path, mode="block")
    (repo / "docs").mkdir()
    plan = repo / "docs" / "plan.md"
    plan.write_text("# Plan\n\n## W1. one\n\ntext\n")
    _commit(repo, "plan")
    plan.write_text(plan.read_text() + "\n## W2. two\n\nmore\n")
    out = _own(repo, "--as", "W2")
    assert out.returncode == 0, out.stdout
