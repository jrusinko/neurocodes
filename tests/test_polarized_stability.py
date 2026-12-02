"""Run the computations behind docs/theory/polarized-stability.md (n = 3, 4)."""
import pathlib
import subprocess
import sys


def test_polarized_stability_checks_pass():
    script = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory" / "polarized_stability.py"
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr
    assert "ALL CHECKS PASS" in out.stdout, out.stdout
