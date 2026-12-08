"""Both loop-count options of the report (``neurocodes.report.bands``) against the theory note's reference code.

The reference is ``docs/theory/barcode_band_checks.py`` (T4, ``docs/theory/barcode-band.md``); it is loaded from
its file, so these tests fail if the package and the note's checks drift apart.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

from neurocodes.report import ReportConfig, run_report
from neurocodes.report.bands import (
    CAP,
    FLOOR,
    Family,
    barcode,
    bootstrap_eta,
    counts_between,
    kl_box,
    kl_interval,
    loop_bands,
    phi,
    rank_between,
    unit_counts,
)
from neurocodes.report.render import loop_bands_lines, loop_bands_sentence

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def ref():
    spec = importlib.util.spec_from_file_location("barcode_band_checks", ROOT / "docs/theory/barcode_band_checks.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)  # the checks themselves run only under __main__
    return mod


def ring_code(n=6, T=3000, laps=12, eps=0.02, seed=1):
    """Binary code of n arcs covering a circle, a walk round it in laps, some false positives."""
    rng = np.random.default_rng(seed)
    x = np.cumsum(rng.normal(0.004, 0.01, T)) % 1.0
    centres = (np.arange(n) + 0.5) / n
    d = np.abs((x[:, None] - centres[None, :] + 0.5) % 1.0 - 0.5)
    A = (d < 0.6 / n) | (rng.random((T, n)) < eps)
    units = np.arange(T) * laps // T
    return A, units


def test_family_matches_reference(ref):
    rng = np.random.default_rng(0)
    for n in (4, 6):
        fam, rf = Family(n, 3), ref.Family(n, 3)
        assert fam.sets == rf.sets
        q = rng.uniform(0.01, 0.5, size=fam.N)
        nu, rnu = fam.nu(q), rf.nu(q)
        assert np.allclose(nu, rnu, equal_nan=True)
        assert np.allclose(fam.entry(nu), rf.entry(rnu))
        lo, hi = fam.nu_box(q * 0.8, np.minimum(q * 1.2, 1))
        rlo, rhi = ref.nu_box(rf, q * 0.8, np.minimum(q * 1.2, 1))
        assert np.allclose(lo, rlo, equal_nan=True) and np.allclose(hi, rhi, equal_nan=True)


def test_unit_counts_are_cofiring_counts(ref):
    A, units = ring_code()
    fam = Family(A.shape[1], 3)
    C, lens = unit_counts(A, units, fam)
    assert lens.sum() == len(A) and C.shape == (12, fam.N)
    assert np.allclose(C.sum(0), ref.word_counts(A, ref.Family(A.shape[1], 3)))


def test_kl_box_and_eta_match_reference(ref):
    A, units = ring_code()
    n, T = A.shape[1], len(A)
    fam, rf = Family(n, 3), ref.Family(n, 3)
    counts = unit_counts(A, units, fam)[0].sum(0)
    lo, hi = kl_interval(counts, T, 0.05 / fam.N)
    rlo, rhi = ref.kl_interval(counts, T, 0.05 / fam.N)
    assert np.allclose(lo, rlo) and np.allclose(hi, rhi)
    glo, ghi = kl_box(fam, counts, T, 0.05)
    eta, (rglo, rghi), gh = ref.kl_band(rf, counts, T, 0.05, FLOOR, CAP)
    assert np.allclose(glo, rglo) and np.allclose(ghi, rghi)
    mine = float(np.max(np.maximum(phi(ghi) - phi(gh), phi(gh) - phi(glo))[fam.size > 1]))
    assert math.isclose(mine, eta, rel_tol=1e-12)
    assert math.isclose(loop_bands(A, units).kl_eta, eta, rel_tol=1e-12)


def test_bootstrap_eta_matches_reference(ref):
    A, units = ring_code()
    fam, rf = Family(A.shape[1], 3), ref.Family(A.shape[1], 3)
    C, lens = unit_counts(A, units, fam)
    mine = bootstrap_eta(fam, C, lens, 0.05, 200, np.random.default_rng(3))
    theirs, _ = ref.bootstrap_band(rf, C, lens, 0.05, FLOOR, CAP, B=200, rng=np.random.default_rng(3))
    assert math.isclose(mine, theirs, rel_tol=1e-12)


def test_ranks_match_reference(ref):
    """Certified and possible counts on random boxes agree with the reference GF(2) ranks (Theorem B1)."""
    rng = np.random.default_rng(5)
    fam, rf = Family(5, 3), ref.Family(5, 3)
    checked = 0
    for _ in range(40):
        g = fam.entry(rng.uniform(0.1, 30, size=fam.N))
        w = rng.uniform(0, 0.6, size=fam.N)
        glo = fam.entry(np.exp(phi(g) - w))
        ghi = fam.entry(np.exp(np.minimum(phi(g) + w, np.log(CAP) + 1)))
        s, t = sorted(rng.uniform(np.log(0.3), np.log(15), 2))[::-1]
        cert, poss = counts_between(fam, phi(glo), phi(ghi), s, t)
        assert cert == ref.certified_rank(rf, glo, ghi, math.exp(s), math.exp(t), 1)
        assert poss == ref.possible_rank(rf, glo, ghi, math.exp(s), math.exp(t), 1)
        same = ref.persistent_rank_pair(rf, g, math.exp(s), g, math.exp(t), 1)
        assert rank_between(fam, phi(g), s, phi(g), t) == same
        checked += poss is not None
    assert checked > 0  # the possible count is defined in some cases, so that branch is tested too


def test_worked_example_three_arcs(ref):
    """The note's worked example 1 (and the user guide's): three 150-degree arcs centred 120 degrees apart.

    Each pair overlaps on 30 degrees, so q_i = 5/12, q_ij = 1/12, nu_ij = (1/12) / (5/12)^2 = 0.48; no point lies
    in all three, so nu_123 = 0. The pairs enter at 0.48 and form a hollow triangle: one H1 bar from 0.48 to the
    floor 0.2.
    """
    fam = Family(3, 3)
    q = np.array([5 / 12] * 3 + [1 / 12] * 3 + [0.0])
    nu = fam.nu(q)
    assert np.allclose(nu[3:6], 0.48) and nu[6] == 0
    bars = barcode(fam, fam.entry(nu))
    h1 = [(b, d) for k, b, d in bars if k == 1]
    assert len(h1) == 1 and math.isclose(math.exp(h1[0][0]), 0.48) and math.isclose(h1[0][1], math.log(FLOOR))
    rf = ref.Family(3, 3)
    rh1 = [(b, d) for k, b, d in ref.barcode(rf, rf.entry(nu), FLOOR, CAP) if k == 1]
    assert np.allclose(sorted(h1), sorted(rh1))
    # an exact box (no sampling error) certifies and caps the loop at the bar's inner third
    v = phi(fam.entry(nu))
    s = h1[0][0] - (h1[0][0] - h1[0][1]) / 3
    t = h1[0][1] + (h1[0][0] - h1[0][1]) / 3
    assert counts_between(fam, v, v, s, t) == (1, 1)


def test_loop_bands_on_a_ring_and_skips():
    A, units = ring_code(T=6000, laps=30)
    b = loop_bands(A, units, resamples=200)
    assert b.status == "ok" and b.h1_bars and b.intervals
    r = b.intervals[0]
    assert r["kl_certified"] >= r["boot_certified"]  # the KL box is the narrower one here
    assert r["s_ratio"] > r["t_ratio"]
    if r["boot_matched"]:
        assert r["boot_matched"][0] > r["boot_matched"][1]
    json.dumps(b.as_dict())  # JSON-able as stored in results.json
    assert loop_bands(A[:, :2], units).status == "skipped"
    assert loop_bands(A, units, max_cells=4).status == "skipped"
    assert loop_bands(A, np.zeros(len(A))).status == "skipped"
    assert "Not computed" in "\n".join(loop_bands_lines(loop_bands(A, units, max_cells=4).as_dict(), None))
    assert loop_bands_sentence(loop_bands(A, units, max_cells=4).as_dict()) is None


def test_report_shows_both_options(tmp_path):
    pytest.importorskip("matplotlib")
    cfg = ReportConfig(dataset="simulated", out=str(tmp_path / "r"), directions=("in",), sections=("map",), shuffles=1,
                       band_resamples=50)  # fmt: skip
    out, ok = run_report(cfg, [], progress=lambda *_: None)
    assert ok
    data = json.loads((out / "results.json").read_text())
    text = (out / "report.md").read_text()
    assert "Loops with confidence (provisional)" in text and "Loop counts (95%, provisional; two options)" in text
    assert "exact (independent bins)" in text and "lap bootstrap (approximate)" in text
    assert (out / "figures" / "loops_in.png").exists()
    found = json.dumps(data)
    assert '"loop_bands"' in found and '"boot_eta"' in found


def test_band_options_validated():
    with pytest.raises(ValueError):
        ReportConfig(band_level=0.3).validate()
    with pytest.raises(ValueError):
        ReportConfig(band_resamples=5).validate()
