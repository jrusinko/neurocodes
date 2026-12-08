import numpy as np
import pytest

from neurocodes.dropout import (
    barrier,
    containment_test,
    corrected_ratio,
    estimate_dropout,
    sample_size,
    simulate_passes,
)
from neurocodes.pipeline import analyze_place_cells, dropout_containment, field_kappa, truth_containments
from neurocodes.simulate import simulate_linear_track

X = np.arange(100) / 100
FIELDS = np.array(
    [
        (X >= 0.10) & (X < 0.20),  # 0 inside 1
        (X >= 0.05) & (X < 0.30),
        (X >= 0.50) & (X < 0.60),  # 2 overlaps 3, not contained
        (X >= 0.55) & (X < 0.75),
    ]
)


def test_estimate_dropout_counts_off_reference_bins():
    active = np.array([[1, 0], [0, 0], [1, 1], [0, 1]], dtype=bool)
    ref = np.array([[1, 0], [1, 0], [1, 1], [0, 0]], dtype=bool)
    d = estimate_dropout(active, ref)
    assert d[0] == pytest.approx(1 / 3) and d[1] == 0.0


def test_containment_survives_heavy_dropout():
    active, ref, groups = simulate_passes(FIELDS, n_passes=80, eps=0.002, delta=0.1, lap_dropout=0.5, seed=0)
    tab = containment_test(active, ref, groups, max_ratio=0.3, alpha=1e-3, n_boot=200)
    assert tab.kappa_raw[0, 1] > 0.5  # the plain test cannot accept it
    assert tab.accepted[0, 1]
    assert not tab.accepted[2, 3] and not tab.accepted[1, 0]
    assert tab.relations()[0].describe() == "U_0 ⊆ U_1"


def test_conditional_dropout_handles_shared_dropout():
    active, ref, groups = simulate_passes(FIELDS, n_passes=400, delta=0.1, lap_dropout=0.2, shared_dropout=0.4, seed=1)
    marg = containment_test(active, ref, groups, conditional=False, n_boot=50)
    cond = containment_test(active, ref, groups, conditional=True, n_boot=50)
    k0 = 0.5 / (1 - 0.2)  # half of U_2 lies outside U_3, which covers 20% of the stimulus
    assert abs(cond.kappa[2, 3] - k0) < 0.08
    assert marg.kappa[2, 3] < k0 - 0.15  # biased towards accepting a false containment


def test_corrected_ratio_general_relation_and_errors():
    active, ref, _ = simulate_passes(FIELDS[[0, 1, 2]], n_passes=300, delta=[0.0, 0.5, 0.5], seed=2)
    d = estimate_dropout(active, ref)
    assert abs(corrected_ratio(active, [0], [1, 2], d)) < 0.05
    with pytest.raises(ValueError):
        corrected_ratio(active, [], [1], d)


def test_degenerate_pairs_are_not_accepted():
    active = np.zeros((40, 2), dtype=bool)
    active[:5, 0] = True
    ref = np.zeros_like(active)
    tab = containment_test(active, ref, block=5, n_boot=20)
    assert not tab.accepted.any()


def test_sample_size_and_barrier():
    lo, up = sample_size(0.4, 0.16, 1e-3)
    assert 40 < lo < up
    assert barrier(0.1, 0.3) == pytest.approx(0.27)
    with pytest.raises(ValueError):
        sample_size(0.9, 0.2, 1e-3)


def test_pipeline_recovers_containments_under_lap_dropout():
    s = simulate_linear_track(
        n_cells=4, n_laps=60, seed=0, lap_dropout=0.3, noise_rate=0.1,
        centers=[0.5, 0.5, 1.0, 1.15], widths=[0.05, 0.12, 0.08, 0.08],
    )
    laps = s.laps[0::2]
    edges = [np.linspace(0, 1.6, 33)]
    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, edges, cells=[0, 1, 2, 3])
    truth = truth_containments(r.fields, r.maps.visited)
    assert truth[0, 1]
    k0 = field_kappa(r.fields, r.maps.occupancy, r.maps.visited)
    assert k0[0, 1] == 0
    table, rep = dropout_containment(r, s.spike_times, s.times, s.positions, laps)
    assert table.accepted[0, 1]
    assert rep["dropout_recall"] >= rep["plain_recall"]


def _graded(c, w, lo, hi, x=X):
    return np.clip(hi - (hi - lo) * np.exp(-0.5 * ((x - c) / w) ** 2), 0, 1)


def test_robust_mode_rejects_heterogeneity_artefact():
    # cell 3 lies partly outside cell 4, whose dropout is high at its edges: the
    # marginal correction is fooled, the robust one is not
    from neurocodes.dropout import dropout_profile

    fields = np.array([(X >= 0.10) & (X < 0.20), (X >= 0.05) & (X < 0.30), (X >= 0.45) & (X < 0.60),
                       (X >= 0.52) & (X < 0.70)])
    d = np.full((4, 100), 0.1)
    d[3] = _graded(0.60, 0.03, 0.05, 0.95)
    active, ref, groups = simulate_passes(fields, n_passes=200, delta=d, lap_dropout=0.2, seed=0)
    zones = np.tile(np.arange(100), 200)
    plain = containment_test(active, ref, groups, n_boot=50)
    rob = containment_test(active, ref, groups, zones=zones, robust=True, n_boot=50)
    assert plain.kappa[2, 3] < rob.kappa[2, 3]
    assert not rob.accepted[2, 3]
    assert rob.accepted[0, 1]
    prof = dropout_profile(active, ref, groups, zones)
    assert prof["eta_max"][3] > 0.8 and prof["eta_min"][3] < 0.2
    assert abs(prof["skip"][0] - 0.2) < 0.08
    with pytest.raises(ValueError):
        containment_test(active, ref, groups, robust=True)


def test_edge_mode_keeps_central_containment_and_rejects_straddler():
    x = (np.arange(200) + 0.5) / 200
    spans = [(0.35, 0.45), (0.25, 0.65), (0.55, 0.67)]
    fields = np.array([(x >= a) & (x < b) for a, b in spans])
    d = np.array([np.clip(0.05 + 0.8 * (np.abs(x - (a + b) / 2) / ((b - a) / 2)) ** 2, 0, 0.95) for a, b in spans])
    active, ref, groups = simulate_passes(fields, n_passes=300, delta=d, lap_dropout=0.2, seed=1)
    zones = np.tile(np.arange(200), 300)
    edge = containment_test(active, ref, groups, zones=zones, robust="edge", n_boot=50)
    assert edge.accepted[0, 1]  # contained at the centre
    assert edge.kappa[2, 1] > 0.3  # sticks out of U_1: kappa0 = 0.28, edge ratio is an upper bound
    with pytest.raises(ValueError):
        containment_test(active, ref, groups, zones=zones, robust="other")


def test_profile_asymmetry_and_auto_mode():
    from neurocodes.dropout import profile_asymmetry

    z = np.arange(21)
    sym = 0.1 + 0.002 * (z - 10) ** 2
    skewed = np.where(z < 10, 0.1 + 0.001 * (10 - z) ** 2, 0.1 + 0.008 * (z - 10) ** 2)
    rows = np.vstack([sym, skewed, np.full(21, np.nan)])
    asym, skew = profile_asymmetry(rows)
    assert asym[0] < 1e-12 and asym[1] > 0.02 and np.isnan(asym[2])

    x = (np.arange(200) + 0.5) / 200
    spans = [(0.35, 0.45), (0.25, 0.65)]
    fields = np.array([(x >= a) & (x < b) for a, b in spans])
    d = np.array([np.clip(0.05 + 0.8 * (np.abs(x - (a + b) / 2) / ((b - a) / 2)) ** 2, 0, 0.95) for a, b in spans])
    active, ref, groups = simulate_passes(fields, n_passes=200, delta=d, seed=3)
    zones = np.tile(np.arange(200), 200)
    auto = containment_test(active, ref, groups, zones=zones, robust="auto", n_boot=30)
    edge = containment_test(active, ref, groups, zones=zones, robust="edge", n_boot=30)
    assert np.isclose(auto.kappa[0, 1], edge.kappa[0, 1])  # symmetric profile, a_0 <= a_1 / 2: edge used
    assert auto.accepted[0, 1]


def test_edge_mode_past_half_field_h6():
    """Theorem H6: rho = 2 a_i / a_j = 1.5, contained at j's unreliable end vs. sticking out by a quarter."""
    from neurocodes.dropout import simulate_passes as sim

    G, c0, L = 400, 200, 80
    xs = np.arange(G)
    u = np.abs(xs + 0.5 - c0)
    fj = u <= L
    m = int(1.5 * L)
    fi_in = (xs >= c0 + L - m) & (xs < c0 + L)
    lo = c0 + L - int(m * 0.75)
    fi_out = (xs >= lo) & (xs < lo + m)
    dl = np.zeros((3, G))
    dl[2] = np.where(fj, np.where(u < 0.6 * L, 0.05, np.where(u < 0.85 * L, 0.3, 0.85)), 0)
    act, ref, grp = sim(np.array([fi_in, fi_out, fj]), n_passes=300, delta=dl, seed=3)
    zones = np.tile(xs // 10, 300)
    edge = containment_test(act, ref, grp, zones=zones, robust="edge", n_boot=0)
    k0 = np.mean(~fj[fi_out]) / (1 - fj.mean())
    assert abs(edge.kappa[0, 2]) < 0.08
    assert edge.kappa[1, 2] >= k0


def test_paired_exact_test_containment_and_overlap():
    from neurocodes.dropout import paired_exact_test

    active, ref, groups = simulate_passes(FIELDS, n_passes=40, delta=0.2, lap_dropout=0.3, seed=1)
    tab = paired_exact_test(active, ref, groups, max_ratio=0.3, alpha=0.05)
    assert tab.p_violation[0, 1] > 0.05  # 0 ⊆ 1 is not rejected
    assert tab.violated()[2, 3] and tab.violated()[1, 0]
    assert tab.certified()[0, 1] and not tab.certified()[2, 3]
    assert np.isnan(tab.p_violation[0, 0])
    assert tab.n_on[0, 1] > 0 and tab.n_ref[0, 1] > 0


def test_union_violation_share_shared_dropout():
    from neurocodes.dropout import union_violation_share

    X2 = np.arange(200) / 200
    F = np.array([(X2 >= 0.20) & (X2 < 0.40), (X2 >= 0.10) & (X2 < 0.32), (X2 >= 0.28) & (X2 < 0.50)])
    active, ref, groups = simulate_passes(F, n_passes=300, delta=0.2, lap_dropout=0.2, shared_dropout=0.4, seed=2)
    out = union_violation_share(active, ref, groups, (0,), (1, 2))
    assert abs(out["share"]) < 0.03
    single = union_violation_share(active, ref, groups, (0,), (1,))
    assert abs(single["share"] - 0.4) < 0.03  # [0.32, 0.40) of [0.20, 0.40)


def test_paired_sample_size_below_unpaired():
    from neurocodes.dropout import paired_sample_size

    eta, up, aj, r = 0.37, 0.5, 0.1, 0.3
    delta = 1 - up * (1 - eta)
    paired = paired_sample_size(eta, up, r * (1 - eta) * (1 - aj), 1e-3)
    assert paired < sample_size(delta, r * (1 - delta) * (1 - aj), 1e-3)[0]
