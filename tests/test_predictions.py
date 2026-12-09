import numpy as np
import pytest

from neurocodes.algebra import PseudoMonomial
from neurocodes.pipeline import analyze_place_cells
from neurocodes.predictions import (
    TrackData,
    bitflip_rates,
    crossfit_kappa,
    lap_subsample_recall,
    noise_rates,
    observed_kappa,
    predicted_kappa,
    relation_table,
    summarize_predictions,
    track_data,
    tuning_rates,
)
from neurocodes.simulate import simulate_linear_track

# three cells on 10 positions: fields 0 = {0,1,2}, 1 = {5,6}, 2 = {0,...,4} (U_0 ⊆ U_2, U_0 ∩ U_1 = ∅)
FIELDS = np.zeros((3, 10), dtype=bool)
FIELDS[0, :3] = FIELDS[1, 5:7] = FIELDS[2, :5] = True
EPS = np.array([0.02, 0.05, 0.03])
DELTA = np.array([0.3, 0.1, 0.2])


def bitflip_sample(T=200_000, n_laps=200, eps=EPS, delta=DELTA, seed=0):
    rng = np.random.default_rng(seed)
    xbin = rng.integers(0, 10, T)
    S = bitflip_rates(FIELDS, eps, delta)
    active = rng.random((T, 3)) < S[:, xbin].T
    lap = np.sort(rng.integers(0, n_laps, T))
    return TrackData(active, xbin, lap, FIELDS, xbin[:, None] + 0.5)


def test_bitflip_kappa_matches_theorem_3():
    w = np.full(10, 0.1)
    S = bitflip_rates(FIELDS, EPS, DELTA)
    a = FIELDS.mean(axis=1)
    # (a) disjoint pair
    q = a[0] * (1 - DELTA[0]) * EPS[1] + a[1] * (1 - DELTA[1]) * EPS[0] + (1 - a[0] - a[1]) * EPS[0] * EPS[1]
    p = S @ w
    assert predicted_kappa(PseudoMonomial([0, 1], []), S, w) == pytest.approx(q / (p[0] * p[1]))
    # (c) containment with dropout only: kappa = delta_j / (1 - p_j)
    S0 = bitflip_rates(FIELDS, np.zeros(3), DELTA)
    p0 = S0 @ w
    assert predicted_kappa(PseudoMonomial([0], [2]), S0, w) == pytest.approx(DELTA[2] / (1 - p0[2]))


def test_noise_rates_recover_bitflip_parameters():
    d = bitflip_sample()
    r = noise_rates(d)
    assert np.allclose(r.eps, EPS, atol=0.005)
    assert np.allclose(r.delta, DELTA, atol=0.01)
    assert np.allclose(r.a, FIELDS.mean(axis=1), atol=0.01)


def test_observed_kappa_and_crossfit_agree_with_model():
    d = bitflip_sample()
    S, w = tuning_rates(d, n_folds=4)
    for pm in (PseudoMonomial([0, 1], []), PseudoMonomial([0], [2]), PseudoMonomial([1], [0, 2])):
        model = predicted_kappa(pm, bitflip_rates(FIELDS, EPS, DELTA), np.full(10, 0.1))
        obs = observed_kappa(d, pm, n_boot=200)
        assert obs["kappa_hat"] == pytest.approx(obs["observed"] / obs["expected"])
        assert obs["kappa_lo"] <= obs["kappa_hat"] <= obs["kappa_hi"]
        assert obs["kappa_hat"] == pytest.approx(model, rel=0.1)
        assert crossfit_kappa(pm, S, w) == pytest.approx(model, rel=0.1)
    with pytest.raises(ValueError):
        crossfit_kappa(PseudoMonomial([1], [0, 2]), S[:2], w)


def test_lap_dropout_counts_passes_without_activity():
    active = np.array([[1], [0], [0], [0]], dtype=bool)
    d = TrackData(active, np.array([0, 1, 0, 1]), np.array([0, 0, 1, 1]), np.array([[True, False]]))
    r = noise_rates(d)
    assert r.lap_dropout[0] == pytest.approx(0.5)  # lap 1 passes the field silently
    assert r.delta[0] == pytest.approx(0.5) and r.eps[0] == 0


def test_end_to_end_on_simulated_track():
    s = simulate_linear_track(n_cells=8, n_laps=30, noise_rate=0.3, seed=1)
    laps = s.laps[::2]
    edges = [np.linspace(0, 1.6, 33)]
    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, edges, min_info=0.3)
    d = track_data(r, s.spike_times, s.times, s.positions, laps)
    assert d.active.shape[0] == r.code.total
    assert d.n_laps == len(laps)
    rows, rates = relation_table(r, d, n_boot=50)
    assert len(rows) == len(r.cf_truth)
    assert all(row["recovered"] >= row["recovered_strict"] for row in rows)
    summ = summarize_predictions(rows, r.params["max_ratio"])
    full = r.comparison.by_type
    for t, v in summ.items():
        assert v["recall"] == pytest.approx(full[t][0] / full[t][1])
    curve = lap_subsample_recall(r, s.spike_times, s.times, s.positions, laps, [5, len(laps)], n_draws=2)
    assert curve[-1]["n_draws"] == 1
    assert curve[-1]["type1_got"] == full[1][0]


def test_activity_by_distance_is_flat_under_bitflip():
    from neurocodes.predictions import activity_by_distance

    d = bitflip_sample(eps=np.full(3, 0.05), delta=np.full(3, 0.2))
    prof = activity_by_distance(d, max_dist=4)
    assert prof[0] == pytest.approx(0.8, abs=0.01)
    assert np.allclose(prof[1:], 0.05, atol=0.01)


def test_lap_subsample_containment_counts():
    from neurocodes.predictions import lap_subsample_containment

    s = simulate_linear_track(n_cells=8, n_laps=30, noise_rate=0.3, seed=2)
    laps = s.laps[::2]
    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, [np.linspace(0, 1.6, 33)], min_info=0.3)
    curve = lap_subsample_containment(r, s.spike_times, s.times, s.positions, laps, [8, len(laps)], n_draws=2)
    assert [c["n_draws"] for c in curve] == [2, 1]
    for c in curve:
        assert 0 <= c["certified"] <= c["recovered"] <= min(c["n_true"], c["n_accepted"])


def test_threshold_free_comparison_on_simulated_track():
    from neurocodes.predictions import _auc, threshold_free_comparison

    assert _auc([3, 2, 1], [True, False, False]) == 1.0
    s = simulate_linear_track(n_cells=8, n_laps=30, noise_rate=0.3, seed=3)
    laps = s.laps[::2]
    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, [np.linspace(0, 1.6, 33)], min_info=0.3)
    o = threshold_free_comparison(r, s.spike_times, s.times, s.positions, laps, thetas=(0.2, 0.4), n_boot=10)
    n = len(r.labels)
    assert o["type1"]["n_pairs"] == n * (n - 1) // 2 and o["type2"]["n_pairs"] == n * (n - 1)
    assert len(o["pairs"]["theta_star"]) == o["type1"]["n_pairs"]
    assert 0 <= o["eps"] <= 1
    # well-separated simulated fields: accepted disjoint pairs have low critical thresholds
    assert o["type1"]["n_accepted_any"] > 0 and o["type1"]["auc_theta_star"] > 0.5


def test_threshold_free_comparison_scale_correction():
    from neurocodes.predictions import threshold_free_comparison

    s = simulate_linear_track(n_cells=6, n_laps=20, noise_rate=0.3, seed=4)
    r = analyze_place_cells(s.spike_times, s.times, s.positions, s.laps, [np.linspace(0, 1.6, 33)], min_info=0.3)
    a = threshold_free_comparison(r, s.spike_times, s.times, s.positions, s.laps, thetas=(0.3,), n_boot=5)
    b = threshold_free_comparison(
        r, s.spike_times, s.times, s.positions, s.laps, thetas=(0.3,), n_boot=5, scale_correction=True
    )
    assert np.isnan(a["tau"]).all() and np.isfinite(b["tau"]).any()
    # raising normalised maps to powers 1/kappa <= 1 can only raise each pair's critical threshold
    assert np.all(np.asarray(b["pairs"]["theta_star"]) >= np.asarray(a["pairs"]["theta_star"]) - 1e-12)


def _band_track(laps: int, seed: int = 0):
    length, v, b = 1.6, 0.4, 0.05
    edges = [np.linspace(0, length, 33)]
    tt = np.arange(0, length / v, b) + b / 2
    pos = np.concatenate([v * tt if k % 2 == 0 else length - v * tt for k in range(laps)])
    seg = np.repeat(np.arange(laps), len(tt))
    cc, ww, pk = np.array([0.3, 0.8, 1.3]), np.array([0.08, 0.1, 0.09]), np.array([20.0, 3.0, 10.0])
    lam = pk * np.exp(-0.5 * ((pos[:, None] - cc) / ww) ** 2) + 0.3
    lam[:, 2] += 10.0 * np.exp(-0.5 * ((pos - 0.5) / 0.08) ** 2)  # cell 2: two fields of equal height
    counts = np.random.default_rng(seed).poisson(lam * b)
    return counts, pos, b, edges, seg


def test_cell_bands_per_cell_widths():
    from neurocodes.predictions import cell_bands
    from neurocodes.threshold import bootstrap_band

    args = _band_track(60)
    rel = cell_bands(*args, n_boot=60, seed=1)
    glob = bootstrap_band(*args, n_boot=60, seed=1, method="relative")
    assert rel.eps.shape == (3,) and np.isfinite(rel.eps).all()
    assert rel.eps[0] < rel.eps[1]  # the 20 Hz cell is pinned down better than the 3 Hz cell
    assert rel.eps[0] < glob.eps  # and better than the common band, set by the noisiest cell
    hyb = cell_bands(*args, n_boot=60, seed=1, method="hybrid")
    assert hyb.single_peak[0] and not hyb.single_peak[2]  # the tied cell is caught by the peak check
    assert hyb.use_normalized[0] and not hyb.use_normalized[2]
    assert hyb.eps[0] < rel.eps[0]
    pm = PseudoMonomial((0, 1), ())
    assert rel.relation_eps(pm) == max(rel.eps[0], rel.eps[1])


def test_certify_relation_three_way():
    from neurocodes.predictions import certify_relation

    x = np.linspace(0, 1, 200)
    V = np.stack([np.exp(-0.5 * ((x - c) / 0.05) ** 2) for c in (0.2, 0.8, 0.21)], axis=1)
    thetas = np.arange(0.05, 0.951, 0.025)
    assert certify_relation(V, PseudoMonomial((0, 1), ()), 0.1, thetas)[0] == "in"  # far apart: disjoint
    assert certify_relation(V, PseudoMonomial((0, 1), ()), 0.6, thetas)[0] == "undetermined"
    assert certify_relation(V, PseudoMonomial((0, 2), ()), 0.02, thetas)[0] == "out"  # same field


def test_relation_bands_narrower_than_cell_bands():
    from neurocodes.predictions import cell_bands, relation_bands

    args = _band_track(60)
    rb = relation_bands(*args, n_boot=40, seed=1)
    cb = cell_bands(*args, n_boot=40, seed=1)
    assert rb.pairs.shape == (3, 2) and rb.ordered.shape == (6, 2)
    assert rb.c1.shape == (3, len(rb.thetas)) and (rb.c1 >= 0).all() and (rb.eps1 >= 0.025 * rb.crit - 1e-12).all()
    k = [tuple(p) for p in rb.pairs].index((0, 1))  # fields 0.5 m apart: theta* near the background level
    assert rb.eps1[k] < max(cb.eps[0], cb.eps[1])
    assert rb.certified1()[k].any()
    # Type-1 margins are min(theta - theta*, 1 - theta), clipped at zero
    th = rb.thetas
    assert np.allclose(rb.c1[k], np.maximum(np.minimum(th - rb.theta_star[k], 1 - th), 0))
