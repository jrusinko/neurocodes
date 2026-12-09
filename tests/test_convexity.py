import itertools
from collections import Counter

import numpy as np
import pytest

from neurocodes import NeuralCode, PseudoMonomial, canonical_form, significant_relations
from neurocodes.convexity import (
    binomial_lower,
    binomial_upper,
    certification_failure_bound,
    certify_convexity,
    certify_obstruction,
    convexity_report,
    cross_fitted_reference,
    denoised_code,
    facet_intersections,
    facets,
    link_status,
    local_obstructions,
    noise_rate_bounds,
    reduced_betti_gf2,
    required_bins,
    resolution_length,
    resolution_mass,
    size_weighted_levels,
    split_bins,
    supported_words,
)

F = frozenset


def code_from(active, n):
    return NeuralCode(Counter(F(np.flatnonzero(r).tolist()) for r in active), n=n)


# ------------------------------------------------------------------ homology


def test_betti_numbers_of_standard_complexes():
    assert reduced_betti_gf2([F({0, 1, 2})]) == (0, 0, 0, 0)  # simplex
    assert reduced_betti_gf2([F({0}), F({1})]) == (0, 1)  # two points
    assert reduced_betti_gf2([F({0, 1}), F({1, 2}), F({0, 2})]) == (0, 0, 1)  # circle
    octahedron = [F(c) for c in itertools.product([0, 1], [2, 3], [4, 5])]
    assert reduced_betti_gf2(octahedron) == (0, 0, 0, 1)  # 2-sphere
    assert reduced_betti_gf2([F()]) == (1,)  # {∅} is the (-1)-sphere


def test_link_status():
    assert link_status([F({0, 1}), F({1, 2})])[0] == "contractible"  # cone on 1
    assert link_status([F({0, 1}), F({1, 2}), F({2, 3})])[0] == "contractible"  # path: collapsible, no cone point
    assert link_status([F({0}), F({1})]) == ("non-contractible", (0, 1))
    assert link_status([F()])[0] == "non-contractible"


def test_facets_and_intersections():
    fac = facets([F({0, 1}), F({0}), F({0, 2}), F()])
    assert set(fac) == {F({0, 1}), F({0, 2})}
    assert facet_intersections(fac) == {F({0, 1}), F({0, 2}), F({0})}


# -------------------------------------------------------- local obstructions


def test_textbook_obstruction():
    # U1 ∩ U2 and U1 ∩ U3 nonempty, U2 ∩ U3 empty, U1 ⊆ U2 ∪ U3: not convex
    obs = local_obstructions([F({0, 1}), F({0, 2}), F({1}), F({2})])
    assert [o.word for o in obs] == [F({0})]
    assert obs[0].status == "non-contractible"
    assert local_obstructions([F({0, 1}), F({0, 2}), F({0}), F({1}), F({2})]) == []


def test_simplex_minus_vertices_is_unobstructed():
    assert local_obstructions([F({0, 1, 2}), F({0, 1}), F({0, 2}), F({1, 2})]) == []


def _cell_midpoints(lo, hi):
    """Midpoints of the cells cut out by all interval endpoints (one point per atom, so the code is exact)."""
    cuts = np.unique(np.concatenate([lo, hi, [lo.min() - 1, hi.max() + 1]]))
    return (cuts[:-1] + cuts[1:]) / 2


@pytest.mark.parametrize("seed", range(20))
def test_interval_codes_have_no_obstructions(seed):
    rng = np.random.default_rng(seed)
    n = 7
    a = rng.uniform(0, 1, n)
    b = a + rng.uniform(0.05, 0.5, n)
    xs = _cell_midpoints(a, b)
    act = (xs[:, None] > a) & (xs[:, None] < b)
    assert local_obstructions({F(np.flatnonzero(r).tolist()) for r in act}) == []


@pytest.mark.parametrize("seed", range(20))
def test_box_codes_have_no_obstructions(seed):
    rng = np.random.default_rng(100 + seed)
    n = 6
    lo = rng.uniform(0, 1, (n, 2))
    hi = lo + rng.uniform(0.1, 0.6, (n, 2))
    gx, gy = _cell_midpoints(lo[:, 0], hi[:, 0]), _cell_midpoints(lo[:, 1], hi[:, 1])
    pts = np.array([(x, y) for x in gx for y in gy])
    act = np.all((pts[:, None, :] > lo) & (pts[:, None, :] < hi), axis=2)
    assert local_obstructions({F(np.flatnonzero(r).tolist()) for r in act}) == []


# ------------------------------------------------------------- denoised code


def test_denoised_code_equals_code_for_exact_canonical_form():
    rng = np.random.default_rng(3)
    for _ in range(10):
        words = {F(np.flatnonzero(r).tolist()) for r in rng.random((6, 5)) < 0.4} | {F()}
        code = NeuralCode(words, n=5)
        assert denoised_code(canonical_form(code), 5) == words


def test_denoised_code_observed_and_cap():
    rel = [PseudoMonomial({0, 1}, ())]
    obs = NeuralCode({F({0, 1}): 3, F({0}): 5}, n=3)
    assert denoised_code(rel, 3, observed=obs) == {F(), F({0})}
    with pytest.raises(ValueError):
        denoised_code([], 20, max_words=1000)


# ------------------------------------------------------------ bounds and certificates


def test_binomial_bounds_bracket_and_shrink():
    for k, T in [(0, 100), (5, 100), (50, 100), (100, 100)]:
        lo, up = binomial_lower(k, T, 0.05), binomial_upper(k, T, 0.05)
        assert 0 <= lo <= k / T <= up <= 1
    assert binomial_upper(0, 10_000, 0.05) == pytest.approx(1 - 0.05 ** (1 / 10_000), rel=1e-6)
    assert binomial_upper(10, 1000, 0.05, block=5) > binomial_upper(10, 1000, 0.05)


def test_binomial_upper_coverage():
    rng = np.random.default_rng(0)
    p, T = 0.03, 400
    k = rng.binomial(T, p, size=4000)
    miss = np.mean([binomial_upper(int(x), T, 0.1) < p for x in k])
    assert miss <= 0.1


def _gap_code(h, T, rng, eps=0.0, dlt=0.0):
    # Proposition 7: a convex 1-D code whose gap atom {0} has mass h/3
    xs = rng.uniform(-1, 2, T)
    ind = np.column_stack([(0 < xs) & (xs < 1), (-0.5 < xs) & (xs < 0.5 - h / 2), (0.5 + h / 2 < xs) & (xs < 1.5)])
    act = np.where(ind, rng.random(ind.shape) >= dlt, rng.random(ind.shape) < eps)
    return code_from(act, 3)


def _split_code(T, rng, eps=0.0, dlt=0.0):
    # a genuinely non-convex code: U0 disconnected, covered by U1 and U2 which are disjoint
    xs = rng.uniform(-1, 4, T)
    ind = np.column_stack(
        [((0 < xs) & (xs < 1)) | ((2 < xs) & (xs < 3)), (-0.5 < xs) & (xs < 1), (2 < xs) & (xs < 3.5)]
    )
    act = np.where(ind, rng.random(ind.shape) >= dlt, rng.random(ind.shape) < eps)
    return code_from(act, 3)


def test_spurious_obstruction_is_refuted():
    code = _gap_code(0.1, 100_000, np.random.default_rng(1))
    rel = significant_relations(code, 3, 0.3, 1e-3)
    rep = convexity_report(code, rel, max_ratio=0.3)
    assert [o.word for o in rep.obstructions] == [F({0})]
    cert = rep.certificates[0]
    assert cert.verdict == "refuted"
    assert cert.word_lower > 0
    assert [r.relation.pm for r in cert.removed_by] == [PseudoMonomial({0}, {1, 2})]
    assert cert.removed_by[0].fragile


def test_real_obstruction_is_certified():
    code = _split_code(100_000, np.random.default_rng(2))
    rel = significant_relations(code, 3, 0.3, 1e-3)
    rep = convexity_report(code, rel, max_ratio=0.3)
    cert = rep.certificates[0]
    assert cert.word == F({0}) and cert.verdict == "certified"
    assert cert.word_count == 0 and cert.m_bar < 1e-3 < 0.1 < cert.gamma_lower
    assert "certified" in rep.summary()


def test_noise_bounds_make_certificate_conservative():
    rng = np.random.default_rng(4)
    code = _split_code(100_000, rng, eps=0.01, dlt=0.1)
    rel = significant_relations(code, 3, 0.3, 1e-3)
    den = denoised_code(rel, 3)
    loose = certify_obstruction(code, den, F({0}), rel)
    honest = certify_obstruction(code, den, F({0}), rel, false_positive=0.01, dropout=0.1)
    assert loose.verdict == "refuted"  # pretending there is no noise: dropouts look like a real atom
    assert honest.verdict != "refuted" and honest.m_bar > loose.m_bar


def test_certificate_rejects_non_face():
    code = _split_code(10_000, np.random.default_rng(5))
    with pytest.raises(ValueError):
        certify_obstruction(code, {F({0, 1}), F({0, 2})}, F({1, 2}))


def test_sharp_lower_bound_refutes_under_dropout():
    # crude bound C(d) alone cannot refute here; C(e) can, and stays below the true atom h/3
    h = 0.05
    code = _gap_code(h, 200_000, np.random.default_rng(6), eps=0.005, dlt=0.05)
    den = {F(), F({1}), F({0, 1}), F({0, 2}), F({2})}
    cert = certify_obstruction(code, den, F({0}), false_positive=0.005, dropout=0.05)
    assert cert.verdict == "refuted"
    assert 0 < cert.word_lower <= h / 3


def test_split_bins_and_holdout():
    rng = np.random.default_rng(8)
    xs = rng.uniform(-1, 4, 200_000)
    ind = np.column_stack(
        [((0 < xs) & (xs < 1)) | ((2 < xs) & (xs < 3)), (-0.5 < xs) & (xs < 1), (2 < xs) & (xs < 3.5)]
    )
    sel, hold = split_bins(ind, 0.5, gap=10)
    assert sel.total == 100_000 and hold.total == 100_000 - 10
    rep = convexity_report(sel, significant_relations(sel, 3, 0.3, 1e-3), holdout=hold)
    assert rep.certificates[0].T == hold.total
    assert rep.certificates[0].verdict == "certified"
    with pytest.raises(ValueError):
        split_bins(ind[:5], 0.5, gap=10)


def test_noise_rate_bounds():
    rng = np.random.default_rng(9)
    T, n = 20_000, 3
    ind = rng.random((T, n)) < 0.3
    act = np.where(ind, rng.random((T, n)) >= 0.2, rng.random((T, n)) < 0.01)
    eps, dlt = noise_rate_bounds(act, reference=ind, outside=~ind, alpha=0.05)
    assert np.all(dlt >= 0.2) and np.all(dlt < 0.23)
    assert np.all(eps >= 0.01) and np.all(eps < 0.015)
    eps0, dlt0 = noise_rate_bounds(act, reference=ind, default_false_positive=0.02)
    assert np.all(eps0 == 0.02)
    with pytest.raises(ValueError):
        noise_rate_bounds(act, reference=ind[:10])


def test_resolution_mass_and_length():
    rng = np.random.default_rng(10)
    pos = rng.uniform(0, 2.0, 100_000)  # a 2 m track
    assert resolution_mass(pos, 0.02) == pytest.approx(0.01, rel=0.15)
    assert resolution_mass(pos, 5.0) == 1.0
    t = np.arange(0, 100, 0.05)
    lap = 0.2 * t % 2.0  # 0.2 m/s
    assert resolution_length(lap, bin_size=0.05, smoothing=0.2) == pytest.approx(0.2 * 0.4, rel=0.05)


def test_power_bound_and_required_bins():
    # all patterns absent: m_bar <= ln(k/alpha)/T, so T just above ln(k/alpha)/(-ln(1-m0)) suffices
    T = required_bins([0.0, 0.0], [1.0, 1.0], 0.01, 0.05, 0.1, k=10)
    assert 520 <= T <= 545
    assert certification_failure_bound([0.0], [1.0], 0.01, T, 0.05, 10) == 0.0
    # a pattern more frequent than m0 * keep can never be certified
    assert certification_failure_bound([0.05], [1.0], 0.01, 10**7, 0.05, 10) == 1.0
    with pytest.raises(ValueError):
        required_bins([0.05], [1.0], 0.01, 0.05, 0.1, k=10, max_T=10**6)


def test_familywise_alpha_split():
    rng = np.random.default_rng(11)
    xs, ys = rng.uniform(-1, 4, 100_000), rng.uniform(-1, 4, 100_000)

    def fields(x):
        return np.column_stack([((0 < x) & (x < 1)) | ((2 < x) & (x < 3)), (-0.5 < x) & (x < 1), (2 < x) & (x < 3.5)])

    code = code_from(np.column_stack([fields(xs), fields(ys)]), 6)
    rel = significant_relations(code, 3, 0.3, 1e-3)
    fam = convexity_report(code, rel, alpha=0.05)
    each = convexity_report(code, rel, alpha=0.05, familywise=False)
    J = len(fam.certificates)
    assert J >= 2
    assert all(c.alpha == pytest.approx(0.05 / J) for c in fam.certificates)
    assert all(c.alpha == 0.05 for c in each.certificates)


def test_per_cell_block_and_resolution_verdict():
    code = _split_code(100_000, np.random.default_rng(12))
    den = {F(), F({1}), F({0, 1}), F({0, 2}), F({2})}
    one = certify_obstruction(code, den, F({0}), block=1)
    per = certify_obstruction(code, den, F({0}), block=np.array([1, 10, 1]))
    assert per.m_bar > one.m_bar  # the star's longest episode (10) sets the block
    with pytest.raises(ValueError):
        certify_obstruction(code, den, F({0}), block=np.array([1, 0, 1]))
    assert certify_obstruction(code, den, F({0}), resolution=1e-6).verdict == "inconclusive"
    assert certify_obstruction(code, den, F({0}), resolution=0.01).verdict == "certified"


def test_calibrated_relations_are_reported():
    from neurocodes.calibrated import relation_tests

    rng = np.random.default_rng(13)
    xs = rng.uniform(-1, 4, 60_000)
    ind = np.column_stack(
        [((0 < xs) & (xs < 1)) | ((2 < xs) & (xs < 3)), (-0.5 < xs) & (xs < 1), (2 < xs) & (xs < 3.5)]
    )
    rel = relation_tests(ind, max_degree=3, method="thinned", spacing=1)
    code = NeuralCode.from_binary_matrix(ind)
    rep = convexity_report(code, rel, max_ratio=0.3)
    cert = rep.certificates[0]
    assert cert.word == F({0})
    assert [r.relation.pm for r in cert.removed_by] == [PseudoMonomial({0}, {1, 2})]
    assert cert.removed_by[0].kappa_hat == 0


def test_cross_fitted_reference_masks_only_other_bins():
    pos = np.tile(np.linspace(0, 1, 100), 4)
    act = np.zeros((400, 1), dtype=bool)
    act[:, 0] = (pos > 0.4) & (pos < 0.6)
    train = np.arange(400) < 200
    ref, away = cross_fitted_reference(act, pos, [np.linspace(0, 1, 21)], train)
    assert not ref[train].any() and not away[train].any()
    inside = (pos > 0.42) & (pos < 0.58) & ~train
    assert ref[inside, 0].all()
    assert not (ref[:, 0] & away[:, 0]).any()
    with pytest.raises(ValueError):
        cross_fitted_reference(act, pos, [np.linspace(0, 1, 21)], train[:10])


def test_certify_convexity_end_to_end():
    step = 0.25 * 0.05
    pos = np.concatenate([np.arange(0, 2, step) if k % 2 == 0 else np.arange(2, 0, -step) for k in range(300)])
    fields = [[(0.4, 0.6), (1.4, 1.6)], [(0.3, 0.65)], [(1.35, 1.7)]]
    act = np.column_stack([np.any([(a < pos) & (pos < b) for a, b in f], axis=0) for f in fields])
    rep = certify_convexity(act, pos, [np.linspace(0, 2, 81)])
    assert rep.block is not None and rep.dropout is not None
    cert = [c for c in rep.certificates if c.word == F({0})][0]
    assert cert.verdict == "certified" and cert.resolution == pytest.approx(0.047, abs=0.01)
    with pytest.raises(ValueError):
        certify_convexity(act[:50], fraction=0.5, gap=100)


def _interval_words(T, rng, eps=0.0, dlt=0.0):
    # two overlapping intervals on [0, 1): true words {}, {0}, {0,1}, {1}
    x = rng.uniform(0, 1, T)
    ind = np.column_stack([(0.1 < x) & (x < 0.5), (0.4 < x) & (x < 0.8)])
    noisy = np.where(ind, rng.random(ind.shape) >= dlt, rng.random(ind.shape) < eps)
    return NeuralCode.from_binary_matrix(noisy)


def test_supported_words_noise_free_keeps_every_common_word():
    code = _interval_words(5000, np.random.default_rng(1))
    assert supported_words(code) == {F(), F({0}), F({1}), F({0, 1})}


def test_supported_words_drops_false_positive_words():
    base = _interval_words(5000, np.random.default_rng(2))
    counts = Counter(base.counts)
    for w in (F({0, 3}), F({2})):  # rare co-firing from false positives
        counts[w] = 3
    code = NeuralCode(counts, n=4)
    kept = supported_words(code, false_positive=0.002, dropout=0.0)
    assert F({0, 3}) not in kept and F({2}) not in kept
    assert {F({0}), F({1}), F({0, 1})} <= kept
    # with zero noise rates any observed word is a true codeword
    assert F({0, 3}) in supported_words(code)


def test_supported_words_neighbour_contamination():
    # a word seen only about as often as dropout from a frequent neighbour predicts is not supported
    code = NeuralCode({F({0, 1}): 4000, F({0}): 200, F(): 5800}, n=3)
    assert F({0}) not in supported_words(code, dropout=0.06)
    assert F({0}) in supported_words(code, dropout=0.0)


def test_report_records_pruned_words():
    rng = np.random.default_rng(3)
    x = rng.uniform(0, 1, 4000)
    ind = np.column_stack([(0.1 < x) & (x < 0.5), (0.4 < x) & (x < 0.8), (0.85 < x) & (x < 0.95)])
    raw = NeuralCode.from_binary_matrix(ind ^ (rng.random(ind.shape) < 0.003))
    truth = {F(), F({0}), F({1}), F({0, 1}), F({2})}
    # no relations certified: only pruning can drop the co-firing words {1,2}, {0,2}, {0,1,2}
    rep = convexity_report(raw, [], 0.003, 0.003, prune=True)
    assert rep.pruned and not (rep.pruned & rep.denoised)
    assert "pruned" in rep.summary()
    assert rep.denoised <= truth


def test_minimal_nonfaces_large_link():
    from neurocodes.convexity import _minimal_nonfaces

    # 30 isolated vertices: every pair is a minimal non-face (no 20-vertex limit any more)
    link = [F({i}) for i in range(30)]
    assert len(_minimal_nonfaces(link)) == 30 * 29 // 2
    # boundary of a triangle: the only minimal non-face is the triangle
    assert _minimal_nonfaces([F({0, 1}), F({1, 2}), F({0, 2})]) == [F({0, 1, 2})]


def test_noise_floor_flags_uncertifiable_obstructions():
    # the two-interval code with a word region that is pure dropout contamination
    rng = np.random.default_rng(5)
    x = rng.uniform(0, 3.5, 40000)
    ind = np.column_stack([((0 < x) & (x < 1)) | ((2 < x) & (x < 3)), (-0.5 < x) & (x < 1), (2 < x) & (x < 3.5)])
    for dlt, certifiable in ((0.02, True), (0.6, False)):
        act = np.where(ind, rng.random(ind.shape) >= dlt, False)
        raw = NeuralCode.from_binary_matrix(act)
        den = {F({0, 1}), F({0, 2}), F({1}), F({2})}
        c = certify_obstruction(raw, den, F({0}), dropout=dlt, resolution=0.05)
        assert c.certifiable is certifiable, c.noise_floor
        assert 0 <= c.noise_floor <= c.m_bar
    assert "more data cannot certify" in c.summary()


def test_summary_flags_vacuous_pruning():
    rng = np.random.default_rng(6)
    x = rng.uniform(0, 1, 300)
    ind = np.column_stack([(0.1 < x) & (x < 0.5), (0.4 < x) & (x < 0.8)])
    raw = NeuralCode.from_binary_matrix(ind & (rng.random(ind.shape) > 0.8))
    rep = convexity_report(raw, [], 0.1, 0.8, prune=True)
    assert rep.denoised == {F()} and rep.pruned
    assert "no conclusion about convexity" in rep.summary()


# ----------------------------------------------- Proposition J' (size-weighted family)


@pytest.mark.parametrize("max_size", [None, 2])
def test_size_weighted_levels_total_at_most_alpha(max_size):
    from math import comb, exp

    n, alpha = 7, 0.05
    lo, up = size_weighted_levels(n, alpha, max_size)
    total = sum(comb(n, s) * exp(-lo(s)) for s in range(1, n + 1)) + sum(comb(n, s) * exp(-up(s)) for s in range(n + 1))
    assert total <= alpha * (1 + 1e-9)
    assert total >= 0.99 * alpha  # the default weights use the whole level
    if max_size is not None:
        assert lo(3) == float("inf") and up(3) < float("inf") and up(4) == float("inf")


def test_size_weights_must_sum_to_at_most_one():
    with pytest.raises(ValueError):
        size_weighted_levels(3, 0.05, weights=([0, 0.6, 0, 0], [0.5, 0, 0, 0]))


def _track_code(n, T, eps, dlt, seed):
    def fields(x):
        c = np.linspace(0.1, 1.9, n)
        return np.abs(x[:, None] - c[None, :]) < 0.125 + 0.02 * np.sin(np.arange(n))[None, :]

    rng = np.random.default_rng(seed)
    ind = fields(rng.uniform(0, 2, T))
    noisy = np.where(ind, rng.random(ind.shape) >= dlt, rng.random(ind.shape) < eps)
    code = NeuralCode.from_binary_matrix(noisy)
    code.n = n
    truth = {F(np.flatnonzero(r).tolist()) for r in fields(np.linspace(0, 2, 400_001))}
    return code, truth


def test_depth_two_keeps_more_true_words_and_no_false_ones():
    code, truth = _track_code(20, 20_000, 0.005, 0.1, seed=3)
    k2 = supported_words(code, 0.005, 0.1, sharp=False) - {F()}
    k1 = supported_words(code, 0.005, 0.1, depth=1, sharp=False) - {F()}
    assert k2 <= truth and k1 <= truth
    assert k1 <= k2 and len(k2) >= len(k1) + 5


def test_understated_rates_keep_false_words():
    # the guarantee needs valid rate bounds: with the dropout bound far below the truth, false words survive
    code, truth = _track_code(20, 20_000, 0.005, 0.1, seed=3)
    assert supported_words(code, 0.005, 0.0) - {F()} - truth


def test_candidate_family_keeps_only_listed_words():
    code = _interval_words(5000, np.random.default_rng(1))
    assert supported_words(code, family="candidates", candidates=[{0}, {0, 1}]) == {F(), F({0}), F({0, 1})}
    with pytest.raises(ValueError):
        supported_words(code, family="candidates")


def test_max_size_drops_larger_words():
    code = _interval_words(5000, np.random.default_rng(1))
    assert supported_words(code, max_size=1) == {F(), F({0}), F({1})}
    assert supported_words(code, max_size=2) == {F(), F({0}), F({1}), F({0, 1})}


# ----------------------------------------------- Proposition J'' (flip-class bounds)


def test_class_levels_total_at_most_alpha():
    from math import comb, exp

    n, alpha = 9, 0.05
    lo, cl = size_weighted_levels(n, alpha, classes=True)
    total = sum(comb(n, s) * (exp(-lo(s)) + ((s + 1) * (n - s + 1) - 1) * exp(-cl(s))) for s in range(1, n + 1))
    assert 0.99 * alpha <= total <= alpha * (1 + 1e-9)


def test_sharp_keeps_true_words_at_high_dropout():
    code, truth = _track_code(20, 20_000, 0.01, 0.3, seed=4)
    sharp = supported_words(code, 0.01, 0.3) - {F()}
    flat = supported_words(code, 0.01, 0.3, sharp=False) - {F()}
    assert sharp <= truth and flat <= truth
    assert len(sharp) >= 10 and len(flat) <= 2


def test_sharp_with_understated_dropout_keeps_false_words():
    code, truth = _track_code(20, 20_000, 0.01, 0.3, seed=4)
    assert supported_words(code, 0.01, 0.05) - {F()} - truth


def test_sharp_needs_size_family():
    code = _interval_words(2000, np.random.default_rng(1))
    with pytest.raises(ValueError):
        supported_words(code, family="observed", sharp=True)
    assert supported_words(code, family="observed") == supported_words(code, family="observed", sharp=False)
