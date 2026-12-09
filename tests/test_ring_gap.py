"""Tests for neurocodes.ring_gap (ring or horseshoe: Theorem G tools, gap simulations, virtual gaps, winding)."""

import numpy as np
import pytest

from neurocodes.ring import RING_DEFAULTS, RING_RATIOS, betti_curve, ring_code, tuning
from neurocodes.ring_gap import (
    field_straddles,
    gap_nerve,
    gap_sweep,
    in_gap,
    interval_curve,
    loop_detected,
    simulate_gap,
    straddlers,
    winding_analysis,
)


def test_gap_nerve_worked_example():
    # docs/theory/ring-or-arc.md section 7: four 120-degree arcs starting at 0, 90, 180, 270
    a = np.array([0, 90, 180, 270]) / 360
    L = np.full(4, 120 / 360)
    assert gap_nerve(a, L, 0.0, -1.0)["betti"] == [1, 1]
    assert gap_nerve(a, L, 20 / 360, 5 / 360)["betti"] == [1, 1]
    assert straddlers(a, L, 10 / 360, 90 / 360) == [0]
    assert gap_nerve(a, L, 10 / 360, 90 / 360)["betti"] == [1, 1]
    assert straddlers(a, L, 85 / 360, 90 / 360) == []
    assert gap_nerve(a, L, 85 / 360, 90 / 360)["betti"] == [1, 0]
    res = gap_nerve(a, L, 350 / 360, 140 / 360)
    assert res["betti"] == [1, 0] and 0 not in res["vertices"]


def test_in_gap_wraps():
    ang = np.radians([355, 5, 20, 180])
    assert in_gap(ang, 0.0, np.radians(20)).tolist() == [True, True, False, False]


def test_field_straddles_discrete():
    F = np.zeros((2, 36), bool)
    F[0, 0:12] = True  # 0-120 degrees
    F[1, 20:26] = True  # 200-260 degrees
    assert field_straddles(F, np.radians(60), np.radians(40)).tolist() == [True, False]
    assert field_straddles(F, np.radians(60), np.radians(130)).tolist() == [False, False]


def test_loop_detected_needs_two_neighbours():
    row = lambda b1: dict(b0=1, b1=b1)  # noqa: E731
    assert loop_detected([row(1), row(1), row(0)])
    assert not loop_detected([row(1), row(0), row(1)])


@pytest.mark.parametrize(
    "model,gap,expect",
    [("ring", 0, True), ("stimulus_gap", 20, True), ("stimulus_gap", 180, False), ("neural_arc", 30, False)],
)
def test_simulated_models(model, gap, expect):
    rec = simulate_gap(model, gap, n_cells=16, duration=600.0, seed=2)
    A = ring_code(rec, dict(RING_DEFAULTS)).active
    assert loop_detected(betti_curve(A[:, A.any(axis=0)], RING_RATIOS)) == expect


def test_stimulus_gap_is_never_visited():
    rec = simulate_gap("stimulus_gap", 60, n_cells=8, duration=60.0, seed=0)
    assert rec.angle.max() <= 2 * np.pi - np.radians(60) + 1e-9


def test_virtual_gap_sweep_and_margin():
    rec = simulate_gap("ring", 0, n_cells=16, duration=600.0, seed=4)
    p = dict(RING_DEFAULTS)
    code = ring_code(rec, p)
    tun = tuning(code, p)
    tc = code.bins.mean(axis=1)
    out = gap_sweep(code.active, code.angle, tun.fields, widths_deg=(0, 30, 200), n_centers=2, times=tc, margin=0.5)
    by = {(g["width_deg"], g["center_deg"]): g for g in out}
    assert by[(0.0, 0.0)]["loop"]
    assert not any(g["loop"] for g in out if g["width_deg"] == 200)
    assert all(not g["predicted_loop"] for g in out if g["width_deg"] == 200)
    # the margin removes more bins than the gap alone
    plain = gap_sweep(code.active, code.angle, tun.fields, widths_deg=(30,), n_centers=1)
    assert plain[0]["n_bins"] > by[(30.0, 0.0)]["n_bins"]


def test_winding_separates_ring_from_helix():
    p = dict(RING_DEFAULTS)
    res = {}
    for model in ("ring", "helix"):
        rec = simulate_gap(model, 0, n_cells=12, duration=900.0, seed=5)
        code = ring_code(rec, p)
        unw = np.interp(code.bins.mean(axis=1), rec.times, rec.meta["unwrapped"])
        res[model] = winding_analysis(code, np.arange(12), n_boot=30, unwrapped=unw)
    assert res["helix"]["dissimilarity_winding_median"] > res["ring"]["dissimilarity_winding_median"] + 0.3
    assert res["helix"]["difference_ci95"][0] > 0


def test_interval_curve_shapes():
    rec = simulate_gap("ring", 0, n_cells=12, duration=300.0, seed=6)
    A = ring_code(rec, dict(RING_DEFAULTS)).active
    out = interval_curve(A, n_shuffles=2)
    assert out["n_bins"] == len(A) and len(out["betti"]) == len(RING_RATIOS)
    assert out["loop_without_null"]
