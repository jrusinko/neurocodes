"""Run the numerical checks behind the notes in docs/theory/."""
import pathlib
import subprocess
import sys

import pytest

THEORY = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory"


@pytest.mark.parametrize("script", ["checks.py", "persistent_checks.py"])
def test_theory_checks_pass(script):
    out = subprocess.run([sys.executable, str(THEORY / script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr
    assert "ALL PASS" in out.stdout, out.stdout


def test_margin_checks_pass():
    script = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory" / "margin_checks.py"
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr
    assert "ALL PASS" in out.stdout, out.stdout


def test_calibration_checks_pass():
    script = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory" / "calibration_checks.py"
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stdout + out.stderr
    assert "ALL PASS" in out.stdout, out.stdout
