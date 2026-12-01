import numpy as np
import pytest

from neurocodes.binarize import binarize_rates, count_spikes, interval_bins, sample_at, smoothed_rates
from neurocodes.code import NeuralCode
from neurocodes.noise import significant_relations
from neurocodes.pipeline import analyze_place_cells, shuffle_test
from neurocodes.simulate import simulate_linear_track, simulate_open_field


def test_code_basics():
    c = NeuralCode({"110": 5, "100": 1, "000": 10})
    assert c.n == 3 and c.total == 16 and len(c) == 3
    assert c.maximal_codewords() == {frozenset({0, 1})}
    assert c.filter(min_count=2).codewords == {frozenset({0, 1}), frozenset()}
    assert c.is_simplicial() is False
    assert NeuralCode(["110", "100", "010", "000"]).is_simplicial()
    assert c.restrict([1, 2]).codewords == {frozenset({0}), frozenset()}
    with pytest.raises(ValueError):
        NeuralCode(["10", "1"])


def test_binning_stays_inside_intervals():
    bins, seg = interval_bins([(0, 1), (5, 5.55)], 0.25, return_index=True)
    assert len(bins) == 4 + 2 and seg.tolist() == [0, 0, 0, 0, 1, 1]
    counts = count_spikes([np.array([0.1, 0.2, 3.0, 5.3])], bins)
    assert counts[:, 0].tolist() == [2, 0, 0, 0, 0, 1]


def test_smoothing_handles_segments_shorter_than_kernel():
    counts = np.ones((3, 2))
    r = smoothed_rates(counts, 0.05, 0.2, np.zeros(3, dtype=int))
    assert r.shape == (3, 2) and np.allclose(r, 20.0)


def test_isolated_spike_is_not_activity():
    counts = np.zeros((200, 1))
    counts[50:70] = 2  # a burst: real activity
    counts[150] = 1  # one stray spike
    act = binarize_rates(smoothed_rates(counts, 0.05, 0.1), 0.3)[:, 0]
    assert act[60] and not act[150]


def test_sample_at_respects_gaps():
    t = np.array([0.0, 1.0, 2.0, 3.0])
    x = np.array([0.0, 1.0, np.nan, 3.0])
    y = sample_at(t, x, np.array([0.5, 1.5, 5.0]))
    assert y[0] == 0.5 and np.isnan(y[1]) and np.isnan(y[2])


def test_significant_relations_finds_disjoint_pair_despite_noise():
    rng = np.random.default_rng(0)
    T = 4000
    a = rng.random(T) < 0.3
    b = ~a & (rng.random(T) < 0.5)  # b never overlaps a ...
    noise = rng.random(T) < 0.005
    b |= noise  # ... except for rare noise
    code = NeuralCode.from_binary_matrix(np.column_stack([a, b]))
    rel = {r.pm.describe() for r in significant_relations(code, max_degree=2)}
    assert "U_0 ∩ U_1 = ∅" in rel


def test_linear_track_recovers_place_field_relations():
    s = simulate_linear_track(n_cells=10, noise_rate=0.5, seed=3)
    laps = s.laps[::2]
    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, [np.linspace(0, 1.6, 33)], min_info=0.3)
    assert len(r.labels) >= 8
    assert r.comparison.precision >= 0.8
    assert r.comparison.recall >= 0.6
    null = shuffle_test(r, s.spike_times, s.times, s.positions, laps, n_shuffles=20)
    assert r.comparison.recall > np.max(null["recall"])


def test_open_field_runs_in_two_dimensions():
    s = simulate_open_field(n_cells=6, duration=600, seed=2)
    edges = [np.linspace(0, 1, 21)] * 2
    r = analyze_place_cells(s.spike_times, s.times, s.positions, s.laps, edges, min_info=0.2)
    assert r.fields.shape[1:] == (20, 20)
    assert r.comparison.precision >= 0.7


def test_no_place_cells_is_handled():
    s = simulate_linear_track(n_cells=3, peak_rate=0.0, noise_rate=0.5, seed=0)
    r = analyze_place_cells(s.spike_times, s.times, s.positions, s.laps[::2], [np.linspace(0, 1.6, 33)])
    assert r.labels == [] and r.code.n == 0
