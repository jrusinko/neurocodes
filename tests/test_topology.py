import numpy as np
import pytest

from neurocodes.interval import rank_correlation
from neurocodes.simulate import simulate_linear_track
from neurocodes.topology import (
    auc,
    betti_at,
    cell_layout,
    classical_mds,
    flag_filtration,
    geodesic_coordinate,
    hop_distances,
    isomap,
    jaccard,
    knn_graph,
    lap_lift,
    nerve_persistence,
    overlap_profile,
    to_track,
    track_topology,
)


def _independent_dropout(active, delta, rng):
    keep = rng.random(active.shape) >= np.asarray(delta)[None, :]
    return active & keep


def test_lift_is_unchanged_by_independent_dropout_but_jaccard_is_not():
    rng = np.random.default_rng(0)
    T = 200_000
    x = rng.random(T)
    Y = np.column_stack([(x > 0.1) & (x < 0.4), (x > 0.3) & (x < 0.6), (x > 0.7) & (x < 0.9)])
    seg = np.zeros(T, dtype=int)
    L0, _, _ = lap_lift(Y, seg, prior=0.0)
    X = _independent_dropout(Y, [0.6, 0.2, 0.5], rng)
    L1, _, _ = lap_lift(X, seg, prior=0.0)
    assert abs(L1[0, 1] - L0[0, 1]) < 0.05  # overlap: lift preserved
    assert L1[0, 2] < -3 and L0[0, 2] < -3  # disjoint stays disjoint
    J0, J1 = jaccard(Y), jaccard(X)
    assert J1[0, 1] < 0.6 * J0[0, 1]  # Jaccard shrinks under dropout


def test_present_laps_remove_shared_lap_dropout():
    rng = np.random.default_rng(1)
    laps, per = 400, 100
    x = np.tile(np.linspace(0, 1, per, endpoint=False), laps)
    seg = np.repeat(np.arange(laps), per)
    # two cells whose fields overlap at exactly the independence level: lift 1
    Y = np.column_stack([x < 0.5, (x > 0.25) & (x < 0.75)])
    off = rng.random(laps) < 0.5  # the whole map is silent on half of the laps
    X = Y & ~off[seg][:, None]
    L_all, _, _ = lap_lift(X, seg, present_only=False, prior=0.0)
    L_pres, _, _ = lap_lift(X, seg, present_only=True, prior=0.0)
    assert L_all[0, 1] > np.log(1.8)  # inflated by 1/(1-δ) = 2
    assert abs(L_pres[0, 1]) < 0.05


def test_flag_filtration_of_a_cycle_has_one_loop():
    n = 6
    S = np.zeros((n, n))
    for i in range(n):
        S[i, (i + 1) % n] = S[(i + 1) % n, i] = 2.0 + 0.1 * i
    bars = nerve_persistence(S, 0.0)
    assert betti_at(bars, 0.5, 0) == 1
    assert betti_at(bars, 0.5, 1) == 1
    S[0, 3] = S[3, 0] = S[1, 3] = S[3, 1] = S[0, 4] = S[4, 0] = S[3, 5] = S[5, 3] = 1.0  # triangulate the hexagon
    filt = flag_filtration(S, 0.0)
    assert (0, 1, 3) in filt and filt[(0, 1, 3)] == 1.0
    assert betti_at(nerve_persistence(S, 0.0), 0.5, 1) == 0


def test_isomap_unrolls_a_curve():
    t = np.linspace(0, 3 * np.pi / 2, 300)
    X = np.column_stack([np.cos(t), np.sin(t)])
    S = -((X[:, None, :] - X[None, :, :]) ** 2).sum(axis=2)
    lay = isomap(knn_graph(S, 6))
    assert lay.kept.all()
    assert abs(rank_correlation(geodesic_coordinate(lay), t)) > 0.99
    D = hop_distances(knn_graph(S, 6))
    Y, w = classical_mds(D, 1)
    assert w[0] > 5 * max(w[1], 1e-9)


def test_to_track_uses_only_ranks_and_orientation():
    pos = np.linspace(0, 1.6, 100)
    out = to_track(-np.exp(pos), pos)
    assert np.allclose(out, pos)


def test_auc_simple():
    assert auc(np.array([3, 2, 1, 0]), np.array([1, 1, 0, 0], bool)) == 1.0
    assert auc(np.array([1, 1]), np.array([1, 0], bool)) == 0.5


def test_overlap_profile_counts_cover_and_dropout():
    edges = np.linspace(0, 1, 5)
    fields = np.array([[1, 1, 0, 0], [0, 1, 1, 0]], bool)
    pos = np.repeat([0.1, 0.3, 0.6, 0.9], 10)
    seg = np.zeros(40, int)
    active = np.zeros((40, 2), bool)
    active[:10, 0] = True  # cell 0 fires in bin 0 only: silent in bin 1 of its field
    pr = overlap_profile(fields, edges, active, pos, seg)
    assert pr.cover.tolist() == [1, 2, 1, 0]
    assert pr.cell_bin_dropout[0] == pytest.approx(0.5)
    assert pr.cell_bin_dropout[1] == pytest.approx(1.0)
    assert pr.cell_pass_dropout[1] == 1.0


def test_track_topology_recovers_the_line_from_simulated_spikes():
    sim = simulate_linear_track(n_cells=25, n_laps=40, lap_dropout=0.3, noise_rate=0.2, seed=3)
    edges = np.linspace(0, 1.6, 33)
    tt = track_topology(sim.spike_times, sim.times, sim.positions, sim.laps, edges, n_shuffles=5, n_points=800)
    s = tt.stats
    assert s["n_cells"] >= 15
    assert s["layout_rho"] > 0.8 and s["layout_rho_null_mean"] < 0.5
    assert s["manifold_rho"] > 0.8
    assert s["edge_precision"] > 0.8
    assert s["field_components_at_0_3"] == 1
    lay = cell_layout(tt.lift)
    assert lay.kept.sum() >= 0.8 * s["n_cells"]
