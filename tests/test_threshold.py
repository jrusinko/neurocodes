from itertools import combinations

import numpy as np
import pytest

from neurocodes.algebra import PseudoMonomial, in_neural_ideal
from neurocodes.binarize import count_spikes, interval_bins, smoothed_rates
from neurocodes.code import NeuralCode
from neurocodes.simulate import simulate_linear_track
from neurocodes.threshold import (
    PersistencePair,
    bottleneck_distance,
    canonical_margin,
    complement,
    contains,
    intersect,
    merge_intervals,
    normalize_rates,
    spike_threshold_sweep,
    threshold_sweep,
    type1_persistence,
    violation_margin,
)


def gaussians(centers, widths, x=None):
    x = np.linspace(0, 1, 400) if x is None else x
    V = np.exp(-0.5 * ((x[:, None] - np.asarray(centers)) / np.asarray(widths)) ** 2)
    return V / V.max(axis=0)


def is_subset(a, b, tol=1e-9):
    """Every interval of a lies inside some interval of b."""
    return all(any(c - tol <= lo and hi <= d + tol for c, d in b) for lo, hi in a)


def test_interval_algebra():
    assert merge_intervals([(0.5, 0.7), (0.1, 0.3), (0.25, 0.4), (0.9, 0.9)]) == [(0.1, 0.4), (0.5, 0.7)]
    assert complement([(0.1, 0.4), (0.5, 0.7)], 0.0, 1.0) == [(0.0, 0.1), (0.4, 0.5), (0.7, 1.0)]
    assert complement([], 0.2, 0.3) == [(0.2, 0.3)]
    assert intersect([(0.0, 0.5), (0.6, 1.0)], [(0.4, 0.7)]) == [(0.4, 0.5), (0.6, 0.7)]
    assert contains([(0.1, 0.2)], 0.15) and not contains([(0.1, 0.2)], 0.25)


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_sweep_matches_canonical_form_at_each_threshold(seed):
    rng = np.random.default_rng(seed)
    n = 5
    V = gaussians(rng.uniform(0.1, 0.9, n), rng.uniform(0.04, 0.2, n))
    sw = threshold_sweep(V, max_degree=3, theta_min=0.05)
    # brute force: minimal elements of J_C(theta) among pseudo-monomials with sigma nonempty, degree <= 3
    candidates = [
        PseudoMonomial(s, t)
        for d in range(1, 4)
        for k in range(1, d + 1)
        for s in combinations(range(n), k)
        for t in combinations([j for j in range(n) if j not in s], d - k)
    ]
    for th in rng.uniform(0.05, 1.0, 40):
        code = NeuralCode.from_binary_matrix(V >= th)
        in_J = {q for q in candidates if in_neural_ideal(q, code)}
        truth = {q for q in in_J if not any(d != q and d.divides(q) for d in in_J)}
        assert sw.canonical_form_at(th) == truth


def test_type1_bars_are_minimal_nonface_lifetimes():
    rng = np.random.default_rng(3)
    V = gaussians(rng.uniform(0.1, 0.9, 5), rng.uniform(0.05, 0.15, 5))
    sw = threshold_sweep(V, max_degree=3, theta_min=0.0)
    crit = sw.type1_critical()
    for b in sw.bars:
        if b.relation_type == 1:
            s = b.pm.sigma
            death = min(crit[s - {i}] for i in s)
            assert b.canonical == [(pytest.approx(crit[s]), pytest.approx(death))]
    # every set with theta*_sigma below all its facets' values has a bar
    for s, t in crit.items():
        if len(s) >= 2 and t < min(crit[s - {i}] for i in s):
            assert sw.relation(PseudoMonomial(s, ())) is not None


def test_gaussian_containment_interval_theorem_8c():
    ci, cj, wi, wj = 0.5, 0.53, 0.05, 0.1
    V = gaussians([ci, cj], [wi, wj], np.linspace(0, 1, 20001))
    sw = threshold_sweep(V, max_degree=2, theta_min=0.01)
    bars = sw.relation(PseudoMonomial({0}, {1}))
    crit = np.exp(-((ci - cj) ** 2) / (2 * (wj - wi) ** 2))
    assert len(bars.holds) == 1
    lo, hi = bars.holds[0]
    assert lo == pytest.approx(0.01) and hi == pytest.approx(crit, abs=2e-3)
    assert sw.relation(PseudoMonomial({1}, {0})) is None  # wider field is never inside the narrower one


def test_margins_signs_and_stability():
    rng = np.random.default_rng(4)
    V = gaussians(rng.uniform(0.1, 0.9, 4), rng.uniform(0.05, 0.2, 4))
    W = normalize_rates(np.clip(V + rng.uniform(-0.02, 0.02, V.shape), 0, None))
    eps = float(np.abs(W - V).max())
    sw, sw2 = threshold_sweep(V, 3, 0.05), threshold_sweep(W, 3, 0.05)
    thetas = np.linspace(0.05, 1, 300)[1:-1]
    pms = {b.pm for b in sw.bars} | {b.pm for b in sw2.bars}
    for pm in pms:
        g1, g2 = violation_margin(V, pm, thetas), violation_margin(W, pm, thetas)
        assert np.max(np.abs(g1 - g2)) <= eps + 1e-12
        c1, c2 = canonical_margin(V, pm, thetas), canonical_margin(W, pm, thetas)
        assert np.max(np.abs(c1 - c2)) <= eps + 1e-12
        # c_f > 0 inside the canonical-form set, < 0 outside it
        bars = sw.relation(pm)
        inside = np.array([contains(bars.canonical, t) if bars else False for t in thetas])
        assert np.all(c1[inside] >= -1e-12) and np.all(c1[~inside] <= 1e-12)
        assert np.all(np.abs(np.diff(c1)) <= np.diff(thetas) + 1e-12)  # 1-Lipschitz in theta
        # Theorem 1: robust part of the original is kept, and nothing appears outside the eps-envelope
        new = sw2.relation(pm).canonical if sw2.relation(pm) else []
        assert is_subset(sw.robust(pm, eps), new, tol=1e-9)
        assert is_subset(new, sw.robust(pm, -eps), tol=1e-9)


def test_persistence_on_a_circle_has_one_loop():
    # 8 cells with periodic (von Mises) tuning on a circle: the cover's nerve is a circle
    phi = np.linspace(0, 2 * np.pi, 720, endpoint=False)
    centers = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    V = np.exp(4 * (np.cos(phi[:, None] - centers) - 1))
    V /= V.max(axis=0)
    pd = type1_persistence(V, max_dim=1, theta_min=0.05)
    h1 = [p for p in pd if p.dim == 1]
    h0_ess = [p for p in pd if p.dim == 0 and p.essential]
    assert len(h0_ess) == 1
    assert len(h1) == 1 and h1[0].persistence > 0.3
    # a track (interval) has no loops
    assert not [p for p in type1_persistence(gaussians(np.linspace(0.1, 0.9, 6), [0.1] * 6), 1) if p.dim == 1]


def test_bottleneck_distance():
    a = [PersistencePair(0, 1.0, 0.5), PersistencePair(0, 1.0, 0.1, essential=True)]
    b = [PersistencePair(0, 0.9, 0.55), PersistencePair(0, 0.95, 0.1, essential=True)]
    assert bottleneck_distance(a, a) == 0
    assert bottleneck_distance(a, b) == pytest.approx(0.1)
    # unmatched small point goes to the diagonal
    c = a + [PersistencePair(0, 0.6, 0.5)]
    assert bottleneck_distance(a, c) == pytest.approx(0.05)
    assert bottleneck_distance(a, [PersistencePair(0, 1.0, 0.5)], truncated=False) == float("inf")
    assert bottleneck_distance(a, [PersistencePair(0, 1.0, 0.5)]) == pytest.approx(0.4)


def test_type1_persistence_stability():
    rng = np.random.default_rng(5)
    V = gaussians(rng.uniform(0.1, 0.9, 7), rng.uniform(0.05, 0.15, 7))
    for _ in range(5):
        W = normalize_rates(np.clip(V + rng.uniform(-0.05, 0.05, V.shape), 0, None))
        eps = float(np.abs(W - V).max())
        d = bottleneck_distance(type1_persistence(V, 1, 0.05), type1_persistence(W, 1, 0.05))
        assert d <= eps + 1e-12


def test_spike_sweep_finds_disjoint_pairs():
    sim = simulate_linear_track(n_cells=6, n_laps=30, seed=1)
    bins, seg = interval_bins(sim.laps, 0.05, return_index=True)
    rates = smoothed_rates(count_spikes(sim.spike_times, bins), 0.05, 0.2, seg)
    thetas = np.arange(0.2, 0.75, 0.1)
    ss = spike_threshold_sweep(rates, thetas, max_degree=2)
    far = [
        (i, j)
        for i in range(6)
        for j in range(i + 1, 6)
        if abs(sim.centers[i] - sim.centers[j]) > 4 * max(sim.widths[i], sim.widths[j])
    ]
    assert far
    for i, j in far:
        onset = ss.type1_onset({i, j})
        assert np.isfinite(onset) and onset <= 0.4
        assert ss.intervals(PseudoMonomial({i, j}, ()))


def test_mass_margins():
    from neurocodes.threshold import mass_canonical_margin, mass_violation_margin, type1_critical_mass

    V = gaussians([0.3, 0.5, 0.7], [0.1, 0.1, 0.1])
    w = np.ones(len(V)) / len(V)
    th = np.linspace(0.05, 1, 60)
    pm = PseudoMonomial({0, 1}, ())
    # tiny mass recovers the exact margin; Type-1 identity; monotone in m
    assert np.allclose(mass_violation_margin(V, w, pm, th, 1e-9), violation_margin(V, pm, th))
    for m in (0.02, 0.1):
        assert np.allclose(mass_violation_margin(V, w, pm, th, m), type1_critical_mass(V, w, {0, 1}, m) - th)
    assert np.all(mass_violation_margin(V, w, pm, th, 0.1) <= mass_violation_margin(V, w, pm, th, 0.02))
    # sign meaning: c^(m) > 0 means violations of f have mass < m and each divisor's have mass >= m
    for m in (0.02, 0.1):
        c = mass_canonical_margin(V, w, pm, th, m)
        for t, ci in zip(th, c):
            if ci > 1e-9:
                assert w[(V[:, 0] >= t) & (V[:, 1] >= t)].sum() < m
                assert w[V[:, 0] >= t].sum() >= m and w[V[:, 1] >= t].sum() >= m


def test_bootstrap_band_shrinks_with_laps():
    from neurocodes.threshold import bootstrap_band

    rng = np.random.default_rng(0)
    v, length, b = 0.4, 1.6, 0.05
    tt = np.arange(0, length / v, b) + b / 2
    edges = [np.linspace(0, length, 33)]
    bands = []
    for laps in (10, 40):
        pos = np.concatenate([v * tt if k % 2 == 0 else length - v * tt for k in range(laps)])
        seg = np.repeat(np.arange(laps), len(tt))
        lam = 15 * np.exp(-0.5 * ((pos[:, None] - np.array([0.4, 0.8, 1.2])) / 0.1) ** 2) + 0.3
        band = bootstrap_band(rng.poisson(lam * b), pos, b, edges, seg, n_boot=40)
        assert band.values.shape[1] == 3 and band.weights.sum() == pytest.approx(1)
        bands.append(band)
    assert bands[1].eps < bands[0].eps
    sweep = threshold_sweep(bands[1].values, 2)
    cert = bands[1].certified(sweep)
    assert PseudoMonomial({0, 2}, ()) in {pm for pm, _ in cert}  # far-apart fields are certified disjoint


def test_containment_sweep_removes_dropout_barrier():
    from neurocodes.binarize import bin_centers, sample_at
    from neurocodes.place import rate_maps
    from neurocodes.threshold import containment_sweep, field_reference_at

    sim = simulate_linear_track(
        n_cells=3, n_laps=60, seed=4, lap_dropout=0.35, centers=[0.78, 0.8, 1.3], widths=[0.05, 0.11, 0.08]
    )
    bins, seg = interval_bins(sim.laps, 0.05, return_index=True)
    counts = count_spikes(sim.spike_times, bins)
    pos = sample_at(sim.times, sim.positions, bin_centers(bins))
    maps = rate_maps(counts, pos, 0.05, [np.linspace(0, 1.6, 33)])
    rates = smoothed_rates(counts, 0.05, 0.1, seg)
    thetas = np.arange(0.2, 0.75, 0.1)
    cs = containment_sweep(rates, thetas, field_reference_at(maps, pos, 0.1), seg, n_boot=100)
    # U_0 ⊆ U_1 is true at every threshold here; 35% lap dropout defeats the plain ratio everywhere
    assert cs.accepted[0, 1].all()
    assert not cs.plain_ok()[0, 1].any()
    assert cs.intervals(0, 1) == [(pytest.approx(thetas[0]), pytest.approx(thetas[-1]))]
    # the wide field is never inside the narrow one, and far-apart fields are never nested
    assert not cs.accepted[1, 0].any() and not cs.accepted[0, 2].any()


def test_relative_bootstrap_band_is_wider_and_valid_shape():
    from neurocodes.threshold import bootstrap_band

    rng = np.random.default_rng(1)
    v, length, b = 0.4, 1.6, 0.05
    tt = np.arange(0, length / v, b) + b / 2
    pos = np.concatenate([v * tt if k % 2 == 0 else length - v * tt for k in range(30)])
    seg = np.repeat(np.arange(30), len(tt))
    lam = 15 * np.exp(-0.5 * ((pos[:, None] - np.array([0.4, 1.2])) / 0.1) ** 2) + 0.3
    counts = rng.poisson(lam * b)
    edges = [np.linspace(0, length, 33)]
    norm = bootstrap_band(counts, pos, b, edges, seg, n_boot=40, seed=0)
    rel = bootstrap_band(counts, pos, b, edges, seg, n_boot=40, seed=0, method="relative")
    assert rel.method == "relative" and norm.method == "normalized"
    assert np.allclose(rel.values, norm.values)
    assert rel.eps > norm.eps > 0
    with pytest.raises(ValueError):
        bootstrap_band(counts, pos, b, edges, seg, n_boot=2, method="bogus")


def test_containment_sweep_with_shared_dropout():
    from neurocodes.binarize import bin_centers, sample_at
    from neurocodes.place import rate_maps
    from neurocodes.threshold import containment_sweep, field_reference_at

    sim = simulate_linear_track(
        n_cells=3,
        n_laps=60,
        seed=1,
        lap_dropout=0.1,
        shared_dropout=0.3,
        centers=[0.78, 0.8, 1.3],
        widths=[0.05, 0.11, 0.08],
    )
    bins, seg = interval_bins(sim.laps, 0.05, return_index=True)
    counts = count_spikes(sim.spike_times, bins)
    pos = sample_at(sim.times, sim.positions, bin_centers(bins))
    maps = rate_maps(counts, pos, 0.05, [np.linspace(0, 1.6, 33)])
    rates = smoothed_rates(counts, 0.05, 0.1, seg)
    cs = containment_sweep(rates, [0.3, 0.5], field_reference_at(maps, pos, 0.1), seg, n_boot=60)
    assert cs.params["conditional"]  # groups given: dropout estimated on i's up laps (Proposition 8')
    assert cs.accepted[0, 1].all()
    assert not cs.accepted[0, 2].any() and not cs.accepted[2, 0].any()


# ------------------------------------------------ threshold x time scale (C3)
def test_scale_profile_gaussian_loglog_shift_and_bifiltration():
    from neurocodes.threshold import scale_profile

    x = np.linspace(-0.5, 1.5, 2001)
    c = np.array([0.3, 0.42, 0.55, 0.7])
    scales = [0.0, 0.1, 0.2]

    def vals(w):
        return [np.exp(-0.5 * ((x[:, None] - c) / np.sqrt(w**2 + (0.4 * s) ** 2)) ** 2) for s in scales]

    eq = scale_profile(vals(np.full(4, 0.08)), scales)
    assert eq.is_bifiltration()
    assert eq.profile_distance(0, 2) > 0.1  # raw thresholds move a lot
    assert eq.profile_distance(0, 2, "loglog", align=True) < 1e-9  # a pure shift in log-log coordinates
    w = np.array([0.05, 0.08, 0.1, 0.06])
    un = scale_profile(vals(w), scales)
    rho = 1 + (0.4 * 0.2 / w) ** 2
    assert un.profile_distance(0, 2, "loglog", align=True) <= 0.5 * np.log(rho.max() / rho.min()) + 1e-9
    assert len(un.vineyard_steps()) == 2


def test_scale_profile_not_bifiltration_with_narrow_bump():
    from neurocodes.threshold import scale_profile

    x = np.linspace(-1, 2, 3001)
    F = np.stack(
        [
            np.exp(-0.5 * (x / 0.08) ** 2) + 0.8 * np.exp(-0.5 * ((x - 0.6) / 0.01) ** 2),
            np.exp(-0.5 * ((x - 0.6) / 0.05) ** 2),
        ],
        1,
    )
    vals = []
    for sd in (0.0, 0.04):
        k = np.exp(-0.5 * (np.arange(-200, 201) * 0.001 / sd) ** 2) if sd else np.array([1.0])
        S = np.stack([np.convolve(F[:, j], k / k.sum(), mode="same") for j in range(2)], 1)
        vals.append(S / S.max(0))
    P = scale_profile(vals, [0.0, 0.1], max_size=2)
    assert not P.is_bifiltration()
    assert P.profile((0, 1))[1] < P.profile((0, 1))[0] - 0.3


def test_pass_time_scales_and_correction():
    from neurocodes.threshold import pass_time_scales, rescale_values, scale_exponents

    rng = np.random.default_rng(3)
    v, T, w, c = 0.4, 2.5, np.array([0.06, 0.1]), np.array([0.4, 0.6])
    st = []
    for i in range(2):
        ts = []
        for L in range(40):
            t = rng.uniform(0, T, rng.poisson(20 * T))
            ts.append(3 * L + np.sort(t[rng.uniform(size=len(t)) < np.exp(-0.5 * ((v * t - c[i]) / w[i]) ** 2)]))
        st.append(np.concatenate(ts))
    tau = pass_time_scales(st, [(3 * L, 3 * L + T) for L in range(40)])
    assert np.allclose(tau, w / v, rtol=0.1)
    # exact on noise-free Gaussian curves: rescaling scale-s curves recovers the s=0 curves
    x = np.linspace(0, 1, 501)[:, None]
    s = 0.2
    Vs = np.exp(-0.5 * (x - c) ** 2 / (w**2 + (v * s) ** 2))
    V0 = np.exp(-0.5 * (x - c) ** 2 / w**2)
    assert np.allclose(rescale_values(Vs, scale_exponents(w / v, s)), V0, atol=1e-12)


def test_gaussian_pass_model_recovers_fields_and_thresholds():
    from neurocodes.threshold import gaussian_pass_model, threshold_sweep

    rng = np.random.default_rng(5)
    c, w = np.array([0.3, 0.4, 0.43, 0.7]), np.array([0.05, 0.07, 0.12, 0.06])
    st, iv, t0 = [[] for _ in c], [], 0.0
    for _ in range(60):
        v = rng.uniform(0.3, 0.5)
        for i in range(len(c)):
            t = rng.uniform(0, 1 / v, rng.poisson(20 / v))
            st[i].append(t0 + np.sort(t[rng.uniform(size=len(t)) < np.exp(-0.5 * ((v * t - c[i]) / w[i]) ** 2)]))
        iv.append((t0, t0 + 1 / v))
        t0 += 1 / v + 1
    G = gaussian_pass_model([np.concatenate(z) for z in st], iv)
    x = np.linspace(0, 1, 4001)[:, None]
    lam = np.exp(-0.5 * ((x - c) / w) ** 2)
    for p in [(0, 1), (0, 2), (1, 2), (0, 1, 2)]:
        assert abs(G.type1_critical(p) - lam[:, list(p)].min(1).max()) < 0.06
    assert G.type1_critical((0, 3)) < 0.01
    # cell 1 (7 cm) sits 3 cm from cell 2 (12 cm): contained below exp(-0.03^2 / 2 (0.05)^2) = 0.835
    assert abs(G.containment_threshold(1, 2) - np.exp(-0.18)) < 0.12  # depends on tau_j - tau_i: noisier
    assert G.containment_threshold(2, 1) == 0.0
    # the model curves feed the exact sweep at the rate-map scale
    sweep = threshold_sweep(G.values())
    assert sweep.type1_critical()[frozenset((0, 1))] == pytest.approx(G.type1_critical((0, 1)), abs=0.01)


def test_robust_pass_time_scales_resist_stray_spikes():
    from neurocodes.threshold import pass_time_scales

    rng = np.random.default_rng(11)
    clean, dirty, iv = [], [], []
    for L in range(60):
        t = 10 * L + rng.normal(5, 0.3, rng.poisson(8))
        clean.append(t)
        dirty.append(np.concatenate([t, 10 * L + rng.uniform(0, 10, rng.poisson(2))]))
        iv.append((10 * L, 10 * L + 10))
    clean, dirty = [np.concatenate(clean)], [np.concatenate(dirty)]
    assert pass_time_scales(clean, iv)[0] == pytest.approx(0.3, rel=0.1)
    assert pass_time_scales(clean, iv, robust=True)[0] == pytest.approx(0.3, rel=0.1)
    assert pass_time_scales(dirty, iv)[0] > 0.6
    assert pass_time_scales(dirty, iv, robust=True)[0] == pytest.approx(0.3, rel=0.15)


def _laps(rng, laps, c, w, bg=0.0, second=None, peak=15.0, skew=False):
    """Laps at 0.4 m/s on a 1 m track; Gaussian (or skewed) fields, optional second field and background."""
    st, iv, t0 = [[] for _ in c], [], 0.0
    T = 2.5
    for _ in range(laps):
        for i in range(len(c)):
            t = rng.uniform(0, T, rng.poisson(peak * T))
            d = 0.4 * t - c[i]
            lam = np.exp(-0.5 * (d / (np.where(d < 0, 1.5, 0.75) * w[i] if skew else w[i])) ** 2)
            if second is not None and second[i] is not None:
                dc, ww, h = second[i]
                lam = np.maximum(lam, h * np.exp(-0.5 * ((d - dc) / ww) ** 2))
            stray = rng.uniform(0, T, rng.poisson(bg * T))
            st[i].append(t0 + np.sort(np.concatenate([t[rng.uniform(size=len(t)) < lam], stray])))
        iv.append((t0, t0 + T))
        t0 += T + 1
    return [np.concatenate(z) for z in st], iv


def test_mixture_pass_model_resists_background():
    from neurocodes.threshold import gaussian_pass_model, pass_mixture_fit, pass_time_scales

    c, w = np.array([0.3, 0.4, 0.6]), np.array([0.06, 0.08, 0.07])
    st, iv = _laps(np.random.default_rng(1), 60, c, w, bg=1.0, peak=30.0)
    F = pass_mixture_fit(st, iv)
    assert np.allclose([f.tau[0] for f in F], w / 0.4, rtol=0.1)
    assert np.allclose([f.b for f in F], 1.0, rtol=0.3)
    G = gaussian_pass_model(st, iv, robust="mixture")
    x = np.linspace(0, 1, 4001)[:, None]
    lam = np.exp(-0.5 * ((x - c) / w) ** 2)
    assert abs(G.type1_critical((0, 1)) - lam[:, [0, 1]].min(1).max()) < 0.06
    assert pass_time_scales(st, iv)[0] > 1.5 * 0.06 / 0.4  # the plain estimate is far off


def test_two_field_cell_is_detected_and_used():
    from neurocodes.threshold import gaussian_pass_model, pass_mixture_fit

    c, w = np.array([0.3, 0.55]), np.array([0.07, 0.06])
    second = [(0.25, 0.06, 0.8), None]  # cell 0 has a second field at 0.55 m, on top of cell 1
    st, iv = _laps(np.random.default_rng(2), 60, c, w, second=second)
    F = pass_mixture_fit(st, iv, max_fields=2)
    assert F[0].n_fields == 2 and F[1].n_fields == 1
    assert F[0].delta[1] == pytest.approx(0.25 / 0.4, rel=0.1)
    G1 = gaussian_pass_model(st, iv, robust="mixture")
    G2 = gaussian_pass_model(st, iv, robust="mixture", max_fields=2)
    assert 0 in G2.extra and G2.type1_critical((0, 1)) > 0.7  # true value 0.8 (the second field's peak)
    assert G1.tau[0] > 1.5 * 0.07 / 0.4  # one Gaussian stretches over both fields
    with pytest.raises(ValueError):
        gaussian_pass_model(st, iv, max_fields=2)


def test_pass_model_check_flags_skewed_fields_only():
    from neurocodes.threshold import pass_model_check

    c, w = np.array([0.3, 0.6]), np.array([0.07, 0.07])
    st, iv = _laps(np.random.default_rng(3), 100, c, w)
    ok = pass_model_check(st, iv, n_boot=49)
    assert not ok.flagged().any() and np.all(np.abs(ok.skewness) < 0.15)
    st, iv = _laps(np.random.default_rng(4), 100, c, w, skew=True)
    bad = pass_model_check(st, iv, n_boot=49)
    assert bad.flagged().all() and np.all(bad.skewness < -0.15)


def test_rescale_passes_removes_speed_changes():
    from neurocodes.threshold import gaussian_pass_model, rescale_passes

    # exact: the same track point crossed at two speeds lands at the same stretched time
    st, iv = rescale_passes([np.array([2.5, 10 + 0.5 / 0.6])], [(0.0, 5.0), (10.0, 10 + 1 / 0.6)])
    assert np.allclose(st[0] - [iv[0][0], iv[1][0]], 0.5 * (5.0 + 1 / 0.6) / 2)
    assert iv[0][1] - iv[0][0] == pytest.approx(iv[1][1] - iv[1][0])
    # a two-field cell at speeds 0.2-0.6 m/s: the stretched fit recovers the overlap the second field makes
    rng = np.random.default_rng(6)
    c, w = np.array([0.3, 0.55]), np.array([0.07, 0.06])
    spikes, passes, t0 = [[], []], [], 0.0
    for _ in range(60):
        v = rng.uniform(0.2, 0.6)
        for i in range(2):
            t = rng.uniform(0, 1 / v, rng.poisson(15 / v))
            d = v * t - c[i]
            lam = np.exp(-0.5 * (d / w[i]) ** 2)
            if i == 0:
                lam = np.maximum(lam, 0.8 * np.exp(-0.5 * ((d - 0.25) / 0.06) ** 2))
            spikes[i].append(t0 + np.sort(t[rng.uniform(size=len(t)) < lam]))
        passes.append((t0, t0 + 1 / v))
        t0 += 1 / v + 1
    spikes = [np.concatenate(z) for z in spikes]
    G = gaussian_pass_model(spikes, passes, robust="mixture", max_fields=2, rescale=True)
    assert 0 in G.extra and G.type1_critical((0, 1)) == pytest.approx(0.8, abs=0.08)
