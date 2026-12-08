"""Run the computations behind docs/theory/polarized-stability.md (n = 3, 4)."""
import pathlib
import subprocess
import sys


def test_polarized_stability_checks_pass():
    script = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory" / "polarized_stability.py"
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stderr
    assert "ALL CHECKS PASS" in out.stdout, out.stdout


def test_restricted_table_worked_example():
    """Note §7.3: Pr = {00, 11}, Am = {10}; only beta_{0,{x2,y1}} = 1 is certified."""
    theory = pathlib.Path(__file__).resolve().parents[1] / "docs" / "theory"
    sys.path.insert(0, str(theory))
    try:
        import polarized_stability as ps
    finally:
        sys.path.remove(str(theory))
    # bit 0 = cell 1; vertex mask bits: x1, x2, y1, y2
    cert, sub, inv = ps.restricted_table(frozenset({0b00, 0b11}), frozenset({0b01}), 2)
    assert len(cert) == 11
    assert all((W & 0b1001) != 0b1001 for W in cert)  # nothing containing x1 and y2
    assert sub == {(0, 0b0110): 1}  # x2 y1
    assert inv == (0, 2)
