"""Tests for neurocodes.calibrated (docs/theory/calibration.md)."""

import numpy as np
import pytest

from neurocodes.calibrated import (
    _circ_corr,
    autocorrelation_times,
    episode_counts,
    relation_tests,
    shift_p,
    thinned_p,
)


def markov(rng, T, n, p_on, dwell):
    a_off = 1 / dwell
    a_on = a_off * p_on / (1 - p_on)
    st = rng.random(n) < p_on
    out = np.empty((T, n), dtype=bool)
    for t in range(T):
        out[t] = st
        u = rng.random(n)
        st = np.where(st, u >= a_off, u < a_on)
    return out


def alternating(T=6000, run=20, gap=10):
    """Cells 0 and 1 take turns, with `gap` silent bins between; cell 2 is on whenever 0 is."""
    A = np.zeros((T, 3), dtype=bool)
    period = 2 * (run + gap)
    t = np.arange(T) % period
    A[:, 0] = t < run
    A[:, 1] = (t >= run + gap) & (t < 2 * run + gap)
    A[:, 2] = A[:, 0]
    return A


def test_circ_corr_matches_direct():
    rng = np.random.default_rng(0)
    a, b = rng.random(50) < 0.3, rng.random(50) < 0.4
    c = _circ_corr(a.astype(float), b.astype(float))
    for k in (0, 1, 7, 49):
        assert c[k] == int(np.sum(a & np.roll(b, -k)))


def test_episode_counts_respect_segments():
    A = np.zeros((10, 2), dtype=bool)
    A[2:6, 0] = A[2:6, 1] = True
    cont = np.ones(10, dtype=bool)
    cont[0] = False
    assert episode_counts(A, (0, 1), (), cont)[0] == 1
    cont[4] = False  # a segment boundary inside the run splits it
    assert episode_counts(A, (0, 1), (), cont)[0] == 2


def test_autocorrelation_time_grows_with_dwell():
    rng = np.random.default_rng(1)
    short = autocorrelation_times(markov(rng, 4000, 1, 0.2, 1))[0]
    long = autocorrelation_times(markov(rng, 4000, 1, 0.2, 20))[0]
    assert short <= 2 < 10 < long


@pytest.mark.parametrize("method", ["thinned", "episodes", "shift"])
def test_no_false_disjointness_with_clumped_independent_cells(method):
    rng = np.random.default_rng(2)
    false = 0
    for _ in range(3):
        act = markov(rng, 4000, 8, 0.05, 20)
        false += sum(1 for r in relation_tests(act, 2, 0.3, 1e-3, method=method) if r.pm.relation_type == 1)
    assert false == 0


def test_poisson_method_reproduces_the_known_problem():
    rng = np.random.default_rng(2)
    false = 0
    for _ in range(3):
        act = markov(rng, 4000, 8, 0.05, 20)
        false += sum(1 for r in relation_tests(act, 2, 0.3, 1e-3, method="poisson") if r.pm.relation_type == 1)
    assert false >= 3


@pytest.mark.parametrize("method", ["thinned", "episodes"])
def test_finds_true_relations_and_reports_fields(method):
    A = alternating()
    rel = relation_tests(A, max_degree=2, method=method, segments=np.arange(len(A)) // 600)
    desc = {r.describe() for r in rel}
    assert "U_0 ∩ U_1 = ∅" in desc
    r = next(r for r in rel if r.describe() == "U_0 ∩ U_1 = ∅")
    assert r.kappa == 0 and r.p_value <= 1e-3 and r.spacing > 1
    assert r.expected_episodes > 0 and r.n_eff == pytest.approx(len(A) / r.spacing)
    assert not r.fragile
    d = r.as_dict()
    assert set(d) >= {"kappa", "p_value", "expected_episodes", "n_eff", "fragile"}


def test_shift_p_is_bounded_below_by_gap():
    # Proposition 13: with g silent bins between the cells, p >= (2g+1)/T.
    A = alternating(T=6000, run=20, gap=10)
    p = shift_p(A, (0, 1), ())
    assert p >= 21 / 6000


def test_shift_p_three_factors_runs():
    rng = np.random.default_rng(3)
    A = rng.random((500, 3)) < 0.3
    p = shift_p(A, (0, 1, 2), (), n_cosets=5, rng=0)
    assert 0 < p <= 1


def test_thinned_p_uses_every_sth_bin():
    A = alternating(T=600)
    p, k, E = thinned_p(A, (0, 1), (), spacing=10, exact=False)
    assert k == 0 and E > 0 and p == pytest.approx(np.exp(-E))


def test_bad_method():
    with pytest.raises(ValueError):
        relation_tests(np.zeros((10, 2), dtype=bool), method="nope")


def test_leave_one_out_baseline_finds_triple_with_false_positives():
    # Three cells overlap pairwise but never all together; false positives at rate 0.001.
    rng = np.random.default_rng(5)
    atoms = [((0, 1), 0.015), ((0,), 0.01), ((1,), 0.01), ((0, 2), 0.0025), ((1, 2), 0.0025), ((2,), 0.01)]
    pr = [a[1] for a in atoms] + [1 - sum(a[1] for a in atoms)]
    T = 1_000_000
    x = rng.choice(len(pr), size=T, p=pr)
    U = np.zeros((len(pr), 3), dtype=bool)
    for k, (w, _) in enumerate(atoms):
        U[k, list(w)] = True
    S = U[x]
    A = np.where(S, rng.random((T, 3)) > 0.1, rng.random((T, 3)) < 0.001)
    triple = "U_0 ∩ U_1 ∩ U_2 = ∅"
    facets = relation_tests(A, 3, method="thinned", spacing=1, baseline="facets")
    indep = relation_tests(A, 3, method="thinned", spacing=1, baseline="independent")
    assert triple in {r.describe() for r in facets}
    assert triple not in {r.describe() for r in indep}
    r = next(r for r in facets if r.describe() == triple)
    assert r.kappa < 0.3  # reported ratio is nu, on the leave-one-out scale


def test_leave_one_out_equals_independence_for_pairs():
    from neurocodes.calibrated import loo_expected

    rng = np.random.default_rng(6)
    A = rng.random((300, 2)) < 0.3
    mean, lams = loo_expected(A, (0, 1), ())
    assert lams[0] == pytest.approx(lams[1]) == pytest.approx(300 * A[:, 0].mean() * A[:, 1].mean())


def test_intersection_cdf_matches_brute_force():
    from itertools import combinations

    from neurocodes.calibrated import hyper_cdf, intersection_cdf

    T, sizes = 7, (3, 4, 2)
    counts = {}
    for a in combinations(range(T), sizes[0]):
        for b in combinations(range(T), sizes[1]):
            for c in combinations(range(T), sizes[2]):
                k = len(set(a) & set(b) & set(c))
                counts[k] = counts.get(k, 0) + 1
    total = sum(counts.values())
    for k in range(3):
        brute = sum(v for kk, v in counts.items() if kk <= k) / total
        assert intersection_cdf(k, T, sizes) == pytest.approx(brute)
    assert hyper_cdf(0, 10, 3, 4) == pytest.approx(35 / 210)
    assert intersection_cdf(0, 10, (3, 4)) == pytest.approx(35 / 210)


def test_exact_thinned_is_at_least_as_powerful_as_poisson():
    A = alternating(T=3000)
    p_exact = thinned_p(A, (0, 1), (), spacing=10)[0]
    p_pois = thinned_p(A, (0, 1), (), spacing=10, exact=False)[0]
    assert p_exact <= p_pois
