"""Tests for neurocodes.timepersist (time zigzag, learning filtration, relation runs, drift test)."""

from itertools import combinations

import numpy as np
import pytest

from neurocodes.threshold import persistence_diagram
from neurocodes.timepersist import (
    LapHistograms,
    ZigzagBar,
    betti,
    cumulative_persistence,
    drift_test,
    intersection_zigzag,
    presence_runs,
    union_zigzag,
    window_code,
    window_values,
    zigzag_barcode,
)


def closure(*facets):
    K = set()
    for f in facets:
        f = tuple(sorted(f))
        for k in range(1, len(f) + 1):
            K |= set(combinations(f, k))
    return K


CIRCLE = closure((0, 1), (1, 2), (0, 2))
DISK = closure((0, 1, 2))
POINTS = closure((0,), (1,), (2,))


def bars(bs, dim):
    return sorted((b.start, b.end) for b in bs if b.dim == dim)


def test_union_zigzag_loop_filled_then_reopened():
    b = union_zigzag([CIRCLE, DISK, CIRCLE])
    assert bars(b, 0) == [(0.0, 2.0)]
    assert bars(b, 1) == [(0.0, 0.0), (2.0, 2.0)]  # the two loops are different classes: the disk kills it


def test_union_zigzag_loop_through_a_gap():
    b = union_zigzag([CIRCLE, POINTS, CIRCLE])
    assert bars(b, 1) == [(0.0, 0.5), (1.5, 2.0)]
    assert bars(b, 0) == [(0.0, 2.0), (1.0, 1.0), (1.0, 1.0)]


def test_intersection_zigzag():
    b = intersection_zigzag([CIRCLE, POINTS, CIRCLE])
    assert bars(b, 0) == [(0.0, 2.0), (0.5, 1.5), (0.5, 1.5)]
    assert bars(b, 1) == [(0.0, 0.0), (2.0, 2.0)]


def test_forward_zigzag_equals_standard_persistence_random():
    rng = np.random.default_rng(1)
    for _ in range(25):
        n = 7
        vals = {}
        for k in (1, 2, 3):
            for s in combinations(range(n), k):
                if k == 1 or all(f in vals for f in combinations(s, k - 1)):
                    if rng.random() < (1.0 if k == 1 else 0.6 if k == 2 else 0.5):
                        lo = max([vals[f] for f in combinations(s, k - 1)]) if k > 1 else 0
                        vals[s] = int(lo + rng.integers(0, 3))
        T = max(vals.values()) + 1
        spaces = [{s for s, v in vals.items() if v <= t} for t in range(T)]
        zz = zigzag_barcode(spaces, "f" * (T - 1), max_dim=1)
        filt = {s: float(T - v) for s, v in vals.items()}
        std = persistence_diagram(filt, theta_min=0.0, max_dim=1)
        expect = sorted((p.dim, T - p.birth, (T - 1) if p.essential else T - p.death - 1) for p in std)
        got = sorted((b.dim, b.start, b.end) for b in zz)
        assert got == expect


def test_bars_cover_betti_numbers_and_forward_ranks():
    rng = np.random.default_rng(2)
    for _ in range(15):
        cxs = []
        for _t in range(4):
            facets = [tuple(sorted(rng.choice(6, size=rng.integers(1, 4), replace=False))) for _ in range(5)]
            cxs.append(closure(*facets))
        b = union_zigzag(cxs)
        for t, K in enumerate(cxs):
            for p in (0, 1):
                assert sum(1 for x in b if x.dim == p and x.start <= t <= x.end) == betti(K, p)


def test_reversal_reflects_bars():
    rng = np.random.default_rng(3)
    cxs = [closure(*[tuple(sorted(rng.choice(5, 2, replace=False))) for _ in range(4)]) for _ in range(4)]
    b = union_zigzag(cxs)
    r = union_zigzag(cxs[::-1])
    T = len(cxs) - 1
    assert sorted((x.dim, T - x.end, T - x.start) for x in b) == sorted((x.dim, x.start, x.end) for x in r)


def test_not_an_inclusion_raises():
    with pytest.raises(ValueError):
        zigzag_barcode([CIRCLE, POINTS], "f")


def test_presence_runs_are_the_set_zigzag():
    sets = [{1, 2}, {2}, {1, 2}, set(), {1}]
    runs = presence_runs(sets)
    assert runs[1] == [(0, 0), (2, 2), (4, 4)]
    assert runs[2] == [(0, 2)]
    # the union zigzag of discrete complexes (H0 only) gives the same runs, widened by half a window into unions
    cx = [{(x,) for x in S} for S in sets]
    b = bars(union_zigzag(cx, max_dim=0), 0)
    expect = sorted((max(a - 0.5, 0), min(e + 0.5, 4)) for r in runs.values() for a, e in r)
    assert b == expect


def test_cumulative_persistence():
    b = cumulative_persistence([POINTS, closure((0, 1), (2,)), CIRCLE, DISK])
    assert bars(b, 1) == [(2.0, 2.0)]
    assert bars(b, 0) == [(0.0, 0.0), (0.0, 1.0), (0.0, 3.0)]


def _sim(n_laps=40, drift=0.0, seed=0, n=8, B=32):
    rng = np.random.default_rng(seed)
    x = (np.arange(B) + 0.5) / B
    c0 = np.linspace(0.1, 0.9, n)
    occ = np.full((n_laps, B), 0.05)
    cnt = np.zeros((n_laps, B, n))
    for lap in range(n_laps):
        c = c0 - drift * lap / n_laps
        rate = 15 * np.exp(-((x[:, None] - c[None, :]) ** 2) / (2 * 0.06**2))
        cnt[lap] = rng.poisson(rate * occ[lap][:, None])
    return LapHistograms(occ, cnt, np.linspace(0, 1, B + 1))


def test_window_values_normalised_and_code():
    h = _sim()
    vs = window_values(h, window=5)
    assert len(vs) == 8
    assert np.allclose(np.nanmax(vs[0], axis=0), 1.0)
    C = window_code(vs[0], 0.3)
    assert frozenset() in C or any(len(w) >= 1 for w in C)


def test_drift_test_null_and_power():
    p_null = drift_test(_sim(seed=4), window=5, n_perm=49, seed=1).p_value
    p_drift = drift_test(_sim(drift=0.3, seed=4), window=5, n_perm=49, seed=1).p_value
    assert p_drift <= 0.04
    assert p_null > 0.04


def test_zigzagbar_length():
    assert ZigzagBar(1, 0.5, 2.0).length == 1.5


def test_centre_shift_and_fragmentation_tests():
    from neurocodes.timepersist import (
        centre_slopes,
        edge_fragmentation,
        field_centres,
        lap_permutation_test,
        window_complexes,
    )

    h = _sim(drift=0.3, seed=5)
    vs = window_values(h, window=5)
    sl = centre_slopes(field_centres(vs))
    assert np.nanmedian(sl) < 0  # fields move towards lower positions

    def mean_slope(v):
        return np.nanmean(centre_slopes(field_centres(v)))

    assert lap_permutation_test(h, mean_slope, n_perm=49, alternative="less").p_value <= 0.04
    frag = edge_fragmentation(window_complexes(vs, 0.3, 2))
    assert frag >= 1.0
