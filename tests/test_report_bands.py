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
    lap_lift_box,
    lap_pair_sums,
    lift_bands,
    lift_bootstrap_eta,
    lift_from_sums,
    loop_bands,
    phi,
    rank_between,
    unit_counts,
)
from neurocodes.report.render import loop_bands_lines, loop_bands_sentence
from neurocodes.topology import lap_lift

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def ref():
    spec = importlib.util.spec_from_file_location("barcode_band_checks", ROOT / "docs/theory/barcode_band_checks.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)  # the checks themselves run only under __main__
    return mod


def ring_code(n=6, T=3000, laps=12, eps=0.02, seed=1, half_width=0.6):
    """Binary code of n arcs covering a circle, a walk round it in laps, some false positives."""
    rng = np.random.default_rng(seed)
    x = np.cumsum(rng.normal(0.004, 0.01, T)) % 1.0
    centres = (np.arange(n) + 0.5) / n
    d = np.abs((x[:, None] - centres[None, :] + 0.5) % 1.0 - 0.5)
    A = (d < half_width / n) | (rng.random((T, n)) < eps)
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
    assert (out / "figures" / "loops_in.png").exists() and (out / "figures" / "loops_lift_in.png").exists()
    found = json.dumps(data)
    assert '"loop_bands"' in found and '"boot_eta"' in found and '"lift_bands"' in found
    assert "Loops of the map's own barcode, with confidence (provisional)" in text
    assert "The floor." in text and "The flag complex." in text  # the two conditions of Theorem B4-F


def test_band_options_validated():
    with pytest.raises(ValueError):
        ReportConfig(band_level=0.3).validate()
    with pytest.raises(ValueError):
        ReportConfig(band_resamples=5).validate()


# --------------------------------------------------------------------------- the map's own barcode (note, Section 10)
def test_lift_sums_reproduce_the_reports_score():
    """The prior-free lift from the per-lap sums is the package's lap_lift with prior 0; the prior-1 score is within
    prior / min(N, E) of it on every pair that co-fires (Lemma of 10.4)."""
    A, units = ring_code(n=7, T=4000, laps=25)
    Y = lap_pair_sums(A, units)
    lam = lift_from_sums(Y)
    ii, jj = np.triu_indices(A.shape[1], 1)
    L0, _, _ = lap_lift(A, units, prior=0.0)
    L1, N, E = lap_lift(A, units, prior=1.0)
    co = lam > 0
    assert co.sum() > 5 and np.allclose(np.log(lam[co]), L0[ii, jj][co])
    gap = np.abs(L1[ii, jj][co] - np.log(lam[co]))
    assert np.all(gap <= 1.0 / np.minimum(N[ii, jj][co], E[ii, jj][co]) + 1e-12)


def test_flag_entry_is_min_over_pairs():
    fam = Family(5, 3)
    pv = np.random.default_rng(0).uniform(0.1, 5, size=10)
    g = fam.flag_entry(pv)
    pair = {s: v for s, v in zip([s for s in fam.sets if len(s) == 2], pv)}
    for j, s in enumerate(fam.sets):
        if len(s) == 3:
            assert g[j] == min(pair[(s[0], s[1])], pair[(s[0], s[2])], pair[(s[1], s[2])])


def test_flag_complex_fills_three_arcs():
    """Lemma F's example (worked example 1 of the note): three 150-degree arcs covering the circle. The ratio
    filtration keeps the loop; the flag filtration of the same pair values fills the triangle, so no H1 bar."""
    fam = Family(3, 3)
    q = np.array([5 / 12] * 3 + [1 / 12] * 3 + [0.0])
    nu = fam.nu(q)
    assert [k for k, _, _ in barcode(fam, fam.entry(nu))].count(1) == 1
    assert [k for k, _, _ in barcode(fam, fam.flag_entry(nu[3:6]))].count(1) == 0


@pytest.fixture(scope="module")
def ref10(ref):
    if not hasattr(ref, "lap_lift_box"):
        pytest.skip("the note's Section 10 reference code is not on this branch yet (math PR 94)")
    return ref


def test_lift_box_and_bootstrap_match_reference(ref10):
    A, units = ring_code(n=6, T=4000, laps=40)  # 40 laps of 100 bins
    Y = lap_pair_sums(A, units)
    R = ref10.lap_pair_sums(A.astype(float), 100)
    assert all(np.allclose(a, b) for a, b in zip(Y, R))
    lo, hi = lap_lift_box(Y, 100, 0.05)
    rlo, rhi = ref10.lap_lift_box(R, 100, 0.05)
    assert np.allclose(lo, rlo) and np.allclose(hi, rhi)
    mine = lift_bootstrap_eta(Y, 0.05, 200, np.random.default_rng(3))
    theirs, _ = ref10.lap_lift_bootstrap(R, 0.05, FLOOR, CAP, B=200, rng=np.random.default_rng(3))
    assert math.isclose(mine, theirs, rel_tol=1e-12)
    fam, rf = Family(6, 3), ref10.Family(6, 3)
    lam = lift_from_sums(Y)
    assert np.allclose(fam.flag_entry(lam), ref10.flag_entry(rf, lam))


def test_lift_bands_on_a_ring():
    # arcs of 1.8/n: neighbours overlap on 0.8/n (lift about 2, above the report's floor), others not at all
    A, units = ring_code(n=8, T=12000, laps=120, half_width=0.9)
    b = lift_bands(A, units, resamples=200)
    assert len(b.h1_bars) >= 1
    assert b.status == "ok" and b.score == "lift" and b.bar_floor == 1.0 and b.lap_max == 100
    assert all(d >= 0 for _, d in b.h1_bars)  # the barcode stops at log-lift 0
    assert b.boot_eta < b.kl_eta  # the exact lap box is much wider (Proposition L)
    for r in b.intervals:
        assert r["kl_certified"] <= r["boot_certified"] or r["kl_possible"] is not None
    line = "\n".join(loop_bands_lines(b.as_dict(), None))
    assert "Exact lap box" in line and "Theorem B4-F" in line
    assert loop_bands_sentence(b.as_dict()).startswith("For the map figure's own barcode")
    json.dumps(b.as_dict())


# --------------------------------------------------------------------------- the map's barcode below independence
def test_barcode_floor_option():
    """Joe, 8 Dec 2026: the map's barcode may go below co-firing ratio 1. The report's default floor is 0.2; the
    shuffle threshold and the counts at it do not depend on the floor."""
    import neurocodes.simulate as sim
    from neurocodes.topology import track_topology

    s = sim.simulate_linear_track(seed=0)
    kw = dict(n_shuffles=3, seed=0)
    edges = np.linspace(0, 1.6, 41)
    t0 = track_topology(s.spike_times, s.times, s.positions, s.laps, edges, **kw)
    t1 = track_topology(s.spike_times, s.times, s.positions, s.laps, edges, floor=math.log(0.2), **kw)
    assert t0.floor == 0.0 and t1.floor == math.log(0.2)
    assert all(b.death >= 0.0 for b in t0.spike_bars)
    assert any(b.essential and b.death == math.log(0.2) for b in t1.spike_bars)
    for key in ("null_threshold", "edges_beyond_chance", "components_beyond_chance", "loops_beyond_chance"):
        assert t0.stats[key] == t1.stats[key]
    with pytest.raises(ValueError):
        ReportConfig(barcode_floor=0.1).validate()
    with pytest.raises(ValueError):
        ReportConfig(barcode_floor=1.5).validate()
