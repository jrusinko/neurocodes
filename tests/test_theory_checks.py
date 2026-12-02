"""Run the numerical checks behind docs/theory/statistical-canonical-form.md."""
import pathlib
import subprocess
import sys


def test_theory_checks_pass():
    script = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory" / "checks.py"
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr
    assert "ALL PASS" in out.stdout, out.stdout


def test_calibration_checks_pass():
    script = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory" / "calibration_checks.py"
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stdout + out.stderr
    assert "ALL PASS" in out.stdout, out.stdout
