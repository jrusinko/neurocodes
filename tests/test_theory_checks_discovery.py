"""Run theory check scripts that tests/test_theory_checks.py does not list.

On 3 December 2026 calibration_checks.py (W1) and checks_taste.py (W7) printed
"ALL PASS" but were not run in CI. This test finds every docs/theory/*check*.py
that prints "ALL PASS" and is not already covered, so a new check script is run
in CI without anyone editing a shared list.
"""

import pathlib
import re
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
THEORY = ROOT / "docs" / "theory"
LISTED = set(re.findall(r'"([a-z_]+\.py)"', (ROOT / "tests" / "test_theory_checks.py").read_text()))
EXTRA = sorted(
    p.name
    for p in THEORY.glob("*check*.py")
    if p.name not in LISTED and "ALL PASS" in p.read_text(encoding="utf-8")
)


@pytest.mark.parametrize("script", EXTRA)
def test_unlisted_theory_check_passes(script):
    out = subprocess.run([sys.executable, str(THEORY / script)], capture_output=True, text=True, timeout=900)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "ALL PASS" in out.stdout, out.stdout[-2000:]
