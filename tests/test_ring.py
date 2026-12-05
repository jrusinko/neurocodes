"""Tests of neurocodes.ring: circular variables, arcs, the window, the Betti curve, decoding (simulated ring)."""

from __future__ import annotations

import numpy as np
import pytest

from neurocodes import ring


@pytest.fixture(scope="module")
def sim():
    rec = ring.simulate_head_direction(n_cells=14, duration=240.0, seed=3)
    p = dict(ring.RING_DEFAULTS)
    code = ring.ring_code(rec, p)
    return rec, p, code, ring.tuning(code, p)


def test_to_radians_detects_degrees():
    a, unit = ring.to_radians(np.array([0.0, 90.0, 359.0]))
    assert unit == "degrees"
    assert np.allclose(a, np.deg2rad([0, 90, 359]))
    b, unit = ring.to_radians(np.array([-0.5, 1.0, 6.0]))
    assert unit == "radians" and b.min() >= 0 and b.max() < 2 * np.pi


def test_angle_at_wraps():
    t = np.array([0.0, 1.0])
    a = np.array([2 * np.pi - 0.1, 0.1])  # crosses 0: the midpoint is 0, not π
    m = ring.angle_at(t, a, np.array([0.5]))[0]
    assert min(m, 2 * np.pi - m) < 1e-9


def test_main_arc_and_pieces():
    above = np.array([[1, 1, 0, 0, 1, 0, 1, 1]], dtype=bool)  # arcs {6,7,0,1} (wraps) and {4}
    curves = np.array([[5, 3, 0, 0, 2, 0, 3, 4]], dtype=float)
    assert ring.arc_pieces(above[0]) == 2
    arc = ring.main_arc(above, curves)[0]
    assert arc.tolist() == [True, True, False, False, False, False, True, True]


def test_tuning_recovers_preferred_directions(sim):
    rec, p, code, tun = sim
    true = np.array(rec.meta["preferred"])
    err = np.abs(np.angle(np.exp(1j * (tun.preferred - true))))
    assert np.degrees(err).max() < 15
    assert (tun.mvl > 0.6).all()


def test_field_nerve_of_arcs_is_a_circle():
    n, nb = 8, 72
    F = np.zeros((n, nb), dtype=bool)
    for i in range(n):  # arcs of 60 degrees every 45 degrees: consecutive arcs overlap, no three share a point
        F[i, (np.arange(12) + 9 * i) % nb] = True
    K = ring.field_nerve_faces(F, 3)
    assert ring.betti(K, 1) == [1, 1]
    assert not any(len(f) == 3 for f in K)


def test_window_is_open_for_bit_flip_arcs():
    """Bit-flip noise on arcs (the model of T1): the estimated window is open and the conditions hold."""
    rng = np.random.default_rng(0)
    n, nb, T = 8, 72, 60000
    F = np.zeros((n, nb), dtype=bool)
    for i in range(n):
        F[i, (np.arange(14) + 9 * i) % nb] = True
    b = rng.integers(nb, size=T)
    inside = F[:, b].T
    A = np.where(inside, rng.random((T, n)) > 0.2, rng.random((T, n)) < 0.005)
    w = ring.ring_window(A, F)
    assert w.nerve_betti == [1, 1]
    assert w.open
    c = ring.t1_conditions(A, b, F)
    assert c["holds_somewhere"]
    r = (max(w.nu_out, c["r_lo"]) + min(w.nu_in, c["r_hi"])) / 2
    row = ring.betti_curve(A, [r])[0]
    assert ring.is_ring(row)


def test_ratios_for_independent_cells_near_one():
    rng = np.random.default_rng(1)
    A = rng.random((40000, 3)) < 0.3
    nu = ring.ratios_for(A, [(0, 1), (0, 1, 2)])
    assert abs(nu[(0, 1)] - 1) < 0.1 and abs(nu[(0, 1, 2)] - 1) < 0.15


def test_circular_error_finds_reflection_and_offset():
    rng = np.random.default_rng(2)
    true = rng.uniform(0, 2 * np.pi, 500)
    est = np.mod(-true + 1.0, 2 * np.pi)
    err, s, _ = ring.circular_error(true, est)
    assert s == -1 and np.median(err) < 1e-9


def test_ring_analysis_on_simulated_ring(sim):
    rec, p, code, _ = sim
    res = ring.ring_analysis(rec, cells="sharp", n_shuffles=3, dimension=True, dimension_shuffles=1, code=code)
    d = res.data
    assert d["n_cells"] == 14
    assert d["good_cover_L1"]
    assert len(d["ring_ratios"]) >= 2  # β = (1, 1) at several thresholds
    assert all(v == 0.0 for v in d["betti_null_ring_fraction"].values())  # never in shuffled data
    assert d["manifold"]["median_error_deg"] < 30
    assert d["manifold"]["median_error_deg"] < min(d["manifold"]["null_median_error_deg"])
    assert d["dimension"]["plain_consensus"] >= 2  # a loop rules out intervals of a line


def test_select_cells_rules(sim):
    rec, p, _, tun = sim
    idx, why = ring.select_cells(rec, tun, "flagged", p)
    assert len(idx) == 14 and "is_head_direction" in why
    with pytest.raises(ring.RingError):
        ring.select_cells(rec, tun, "nonsense", p)


class _Table:
    """The parts of a pandas DataFrame that ``epochs_of`` reads (pandas is not a test dependency)."""

    columns = ("start_time", "stop_time", "tags")

    def __init__(self, rows):
        self.rows = [dict(zip(self.columns, r)) for r in rows]

    def iterrows(self):
        return enumerate(self.rows)


class _Session:
    """The parts of neurocodes.data.nwb.Session that recording_from_session reads."""

    def __init__(self, rec, epochs):
        self.spike_times = rec.spikes
        self.unit_ids = rec.labels
        self.unit_info = {"is_hd_cell": [True] * len(rec.spikes)}
        self.position = {"head_direction": (rec.times, np.degrees(rec.angle))}
        self.intervals = {"epochs": _Table(epochs)}


def test_recording_from_session_prefers_awake_epoch():
    rec = ring.simulate_head_direction(n_cells=4, duration=100.0, seed=1)
    s = _Session(rec, [(0.0, 60.0, ["sleep_pre"]), (60.0, 90.0, ["open_field"])])
    out = ring.recording_from_session(s, "x")
    assert out.meta["epoch_label"] == "open_field"
    assert out.meta["angle_unit"] == "degrees"
    assert out.times.min() >= 60.0
    assert ring.recording_from_session(s, "x", epoch="sleep").meta["epoch_label"] == "sleep_pre"
    with pytest.raises(ring.RingError):
        ring.recording_from_session(s, "x", epoch="maze")


def test_default_epoch_avoids_stimulation():
    rec = ring.simulate_head_direction(n_cells=4, duration=100.0, seed=1)
    s = _Session(rec, [(0.0, 30.0, ["wake_square"]), (30.0, 100.0, ["wake_opto"])])
    assert ring.recording_from_session(s, "x").meta["epoch_label"] == "wake_square"
