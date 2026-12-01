"""Run the numerical checks behind the notes in docs/theory/."""
import pathlib
import subprocess
import sys

import pytest


@pytest.mark.parametrize("name", ["checks.py", "checks_dropout.py"])
def test_theory_checks_pass(name):
    script = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory" / name
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr
    assert "ALL PASS" in out.stdout, out.stdout
