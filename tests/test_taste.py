"""Tests for taste fields, the truth code, single-trial codes and Boolean-matrix structure."""

from itertools import permutations

import numpy as np
import pytest

from neurocodes.algebra import PseudoMonomial, canonical_form
from neurocodes.boolean import (
    best_factorization,
    boolean_rank,
    column_orders,
    interval_cost,
    is_interval,
    join_irreducible_count,
    noninterval_probability,
    order_score,
    random_same_sizes,
    rank_orders,
    violation_null_pvalue,
)
from neurocodes.code import NeuralCode
from neurocodes.data.taste import TasteSession
from neurocodes.taste import (
    benjamini_hochberg,
    binarize_trials,
    field_noise,
    sign_flip_pvalues,
    single_trial_code,
    taste_fields,
    truth_code,
    truth_relations,
)

TASTES = ["sucrose", "NaCl", "citric acid", "quinine"]


def fake_session(M, n_trials=12, amp=3.0, noise=1.0, seed=0, stim_M=None):
    """Synthetic session: neuron i responds to taste t (step of size ``amp`` from 0.5 s) when M[i, t]."""
    rng = np.random.default_rng(seed)
    M = np.asarray(M, dtype=bool)
    n, m = M.shape
    times = np.arange(151) / 10 - 5
    tastant, stim = [], []
    for t in TASTES[:m]:
        tastant += [t] * (2 * n_trials)
        stim += [False] * n_trials + [True] * n_trials
    tastant, stim = np.array(tastant), np.array(stim)
    act = rng.normal(0, noise, size=(times.size, tastant.size, n))
    resp = (times >= 0.5)[:, None, None]
    for k, t in enumerate(TASTES[:m]):
        for s_ in (False, True):
            Muse = stim_M if (s_ and stim_M is not None) else M
            sel = (tastant == t) & (stim == s_)
            act[:, sel, :] += amp * resp * Muse[:, k][None, None, :]
    return TasteSession(act, times, tastant, stim, TASTES[:m])


# ------------------------------------------------------------------ statistics
def test_sign_flip_exact_and_uniform_under_null():
    d = np.array([1.0, 2.0, 3.0])
    # only the all-plus pattern reaches the observed sum: p = 1/8
    assert sign_flip_pvalues(d)[0] == pytest.approx(1 / 8)
    rng = np.random.default_rng(1)
    p = sign_flip_pvalues(rng.normal(size=(10, 4000)))
    assert abs((p <= 0.05).mean() - 0.05) < 0.015


def test_benjamini_hochberg():
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.6])
    assert benjamini_hochberg(p, 0.05).tolist() == [True, True, False, False, False]
    assert benjamini_hochberg(np.array([]), 0.05).size == 0


# ---------------------------------------------------------------- taste fields
def test_taste_fields_recover_matrix():
    M = np.array([[1, 0, 0, 0], [1, 1, 0, 0], [0, 0, 1, 1], [1, 1, 1, 1], [0, 0, 0, 0]], dtype=bool)
    s = fake_session(M)
    tf = taste_fields(s, (0.5, 2.5), stim=False)
    assert (tf.matrix >= M).all()  # every true response found
    assert (tf.matrix & ~M).sum() <= 1  # BH at q = 0.05 allows the odd false discovery
    tf = taste_fields(fake_session(M, seed=1), (0.5, 2.5), stim=False)
    assert (tf.matrix == M).all()
    assert tf.responsive.tolist() == [0, 1, 2, 3]
    assert tf.breadth().tolist() == [1, 2, 0, 1]
    assert tf.field_counts()[frozenset({"sucrose"})] == 1


def test_stimulation_condition_is_separate():
    M = np.array([[1, 0, 0, 0], [0, 1, 0, 0]], dtype=bool)
    M2 = np.array([[1, 1, 0, 0], [0, 1, 0, 0]], dtype=bool)
    s = fake_session(M, stim_M=M2)
    assert (taste_fields(s, (0.5, 2.5), stim=True).matrix == M2).all()
    assert (taste_fields(s, (0.5, 2.5), stim=False).matrix == M).all()


# ------------------------------------------------------------------ truth code
def test_truth_relations_match_canonical_form():
    rng = np.random.default_rng(3)
    for _ in range(20):
        M = rng.random((7, 4)) < 0.45
        cf = {p for p in canonical_form(truth_code(M)) if p.degree <= 2}
        assert truth_relations(M) == cf


def test_truth_relation_meaning():
    M = np.array([[1, 0, 0, 0], [1, 1, 0, 0], [0, 0, 1, 0]], dtype=bool)
    rel = truth_relations(M)
    assert PseudoMonomial({0}, {1}) in rel  # U_0 ⊆ U_1
    assert PseudoMonomial({0, 2}, ()) in rel  # U_0 ∩ U_2 = ∅
    assert PseudoMonomial({1}, {0}) not in rel


def test_single_trial_code_and_noise():
    M = np.array([[1, 0, 0, 0], [1, 1, 0, 0], [0, 0, 1, 1]], dtype=bool)
    s = fake_session(M, amp=4.0)
    B = binarize_trials(s, (0.5, 2.5))
    ctl = s.trials(stim=False)
    code = single_trial_code(B, trials=ctl)
    assert isinstance(code, NeuralCode) and code.total == ctl.sum()
    drop, fp = field_noise(B, M, s.taste_index, ctl)
    assert np.all(drop < 0.1) and np.all(fp < 0.2)


# ------------------------------------------------------------------- intervals
def brute_interval_cost(row, w):
    m = len(row)
    best = sum(w[t] for t in range(m) if row[t])  # empty interval
    for a in range(m):
        for b in range(a + 1, m + 1):
            c = sum(w[t] for t in range(m) if row[t] != (a <= t < b))
            best = min(best, c)
    return best


def test_interval_cost_matches_brute_force():
    rng = np.random.default_rng(0)
    for _ in range(300):
        m = rng.integers(1, 8)
        row = rng.random(m) < 0.5
        w = rng.random(m) + 0.01
        assert interval_cost(row, w)[0] == pytest.approx(brute_interval_cost(row, w))
        assert interval_cost(row)[0] == brute_interval_cost(row, np.ones(m))
        assert (interval_cost(row)[0] == 0) == is_interval(row)


def test_orders_and_null_probability():
    assert len(list(column_orders(4))) == 12
    # Proposition 4: the fraction of orders in which a k-set is an interval is (m-k+1)/C(m,k)
    for m in range(2, 7):
        for k in range(m + 1):
            row = np.zeros(m, dtype=bool)
            row[:k] = True
            frac = np.mean([is_interval(row[list(p)]) for p in permutations(range(m))])
            assert frac == pytest.approx(1 - noninterval_probability(k, m))


def test_violation_null_is_exact():
    rng = np.random.default_rng(5)
    M = rng.random((40, 4)) < 0.5
    v, e, p = violation_null_pvalue(M, (0, 1, 2, 3))
    sims = [order_score(random_same_sizes(M, rng), (0, 1, 2, 3)).violations for _ in range(3000)]
    assert np.mean(sims) == pytest.approx(e, abs=0.4)
    assert np.mean(np.array(sims) <= v) == pytest.approx(p, abs=0.03)


def test_rank_orders_finds_planted_order():
    # interval fields along the order (2, 0, 3, 1) plus one noisy row
    order = [2, 0, 3, 1]
    rows = []
    for a in range(4):
        for b in range(a + 1, 5):
            r = np.zeros(4, dtype=bool)
            r[[order[t] for t in range(a, b)]] = True
            rows.append(r)
    M = np.array(rows)
    best = rank_orders(M)[0]
    assert best.violations == 0 and best.order in {(2, 0, 3, 1), (1, 3, 0, 2)}
    assert sum(o.violations == 0 for o in rank_orders(M)) == 1


# --------------------------------------------------------------- Boolean rank
def brute_boolean_rank(M):
    M = np.asarray(M, dtype=bool)
    m = M.shape[1]
    rows = {sum(1 << j for j in np.flatnonzero(r)) for r in M} - {0}
    if not rows:
        return 0
    from itertools import combinations

    for k in range(1, m + 1):
        for gens in combinations(range(1, 1 << m), k):
            ok = True
            for r in rows:
                u = 0
                for g in gens:
                    if g & ~r == 0:
                        u |= g
                ok &= u == r
            if ok:
                return k
    return m


def test_boolean_rank_matches_brute_force():
    rng = np.random.default_rng(2)
    for _ in range(60):
        M = rng.random((rng.integers(1, 7), 4)) < 0.5
        assert boolean_rank(M)[0] == brute_boolean_rank(M)
        assert boolean_rank(M)[0] <= join_irreducible_count(M)


def test_boolean_rank_examples():
    J_minus_I = ~np.eye(4, dtype=bool)
    assert boolean_rank(J_minus_I)[0] == 4
    two_channels = np.array([[1, 0, 0, 0], [0, 1, 1, 1], [1, 1, 1, 1], [0, 1, 1, 1]], dtype=bool)
    r, gens = boolean_rank(two_channels)
    assert r == 2 and sorted(gens) == [0b0001, 0b1110]
    c, g, A = best_factorization(two_channels, 2)
    assert c == 0 and (A == two_channels).all()
    c1, _, _ = best_factorization(two_channels, 1)
    assert c1 == 2  # one generator {all}: rows {0} and... cost two flips at best


def test_containment_recovery_split():
    from neurocodes.taste import containment_recovery

    M = np.array([[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [0, 0, 0, 1]], dtype=bool)
    s = fake_session(M, n_trials=12, amp=4.0)
    for split in (False, True):
        r = containment_recovery(s, (0.5, 2.5), split=split, min_units=3, n_boot=100)
        assert r["n_true"] == 3  # U0 ⊆ U1, U0 ⊆ U2, U1 ⊆ U2
        assert r["recovered"] == r["accepted"]  # nothing spurious on clean data


def test_exact_corrected_containments_level_and_power():
    from neurocodes.taste import exact_corrected_containments

    rng = np.random.default_rng(7)
    # independent neurons: false acceptance at most alpha (here alpha = 0.05 for a visible rate)
    T, n = 60, 12
    acc = 0
    pairs = 0
    for _ in range(40):
        A = rng.random((T, n)) < rng.uniform(0.2, 0.6, n)
        R = rng.random((T, n)) < 0.5
        res = exact_corrected_containments(A, R, alpha=0.05, max_ratio=1.0)
        acc += res.accepted.sum()
        pairs += n * (n - 1)
    assert acc / pairs <= 0.05
    # true containment U_0 ⊆ U_1 with heavy dropout of neuron 1 (delta = 0.5)
    stim = rng.random(200) < 0.5  # trials in field of both
    inner = stim & (rng.random(200) < 0.6)
    A = np.zeros((200, 2), dtype=bool)
    A[:, 0] = inner
    A[:, 1] = stim & (rng.random(200) < 0.5)
    R = np.column_stack([stim, stim])
    res = exact_corrected_containments(A, R, alpha=1e-3, max_ratio=0.3)
    assert res.accepted[0, 1]
    assert res.kappa_raw[0, 1] > 0.3  # the uncorrected ratio would reject it


def test_composite_null_reduces_to_fisher_and_is_nested():
    from neurocodes.calibrated import hyper_cdf
    from neurocodes.taste import boundary_odds, composite_containments, exact_corrected_containments

    rng = np.random.default_rng(3)
    T = 60
    Li = rng.random(T) < 0.3
    Lj = Li | (rng.random(T) < 0.3)
    A = np.c_[Li, Lj & (rng.random(T) > 0.2), rng.random(T) < 0.5]
    R = np.c_[np.ones(T, bool), Lj, np.ones(T, bool)]
    # r = 1 with no dropout: the boundary is independence and the p-value is Fisher's tail
    assert boundary_odds(0.3, 0.5, 0.0, 1.0) == pytest.approx(1.0)
    c1 = composite_containments(A, np.zeros_like(R), r=1.0, min_ref=0, delta_bound="plugin")
    # with an empty reference δ is undefined: the pair is skipped
    assert not c1.accepted.any()
    # boundary odds increase with r and with δ
    w = [boundary_odds(0.3, 0.5, 0.1, r) for r in (0.1, 0.3, 0.6, 0.9)]
    assert all(a < b for a, b in zip(w, w[1:]))
    # nesting: composite acceptances (r < 1) are acceptances of the exact independence test
    comp = composite_containments(A, R, r=0.3, alpha=0.05)
    exact = exact_corrected_containments(A, R, alpha=0.05, max_ratio=1e9)
    assert not (comp.accepted & ~(exact.p_value <= 0.05)).any()
    # at r = 1, δ = 0 the composite p-value equals Fisher's exact tail
    on, off = A.sum(0), T - A.sum(0)
    V = int((A[:, 0] & ~A[:, 2]).sum())
    c = composite_containments(A, np.c_[R[:, :2], A[:, 2]], r=1.0, alpha=0.05)  # reference = on-trials: δ = 0
    assert c.delta[2] == 0
    assert c.p_value[0, 2] == pytest.approx(hyper_cdf(V, T, off[2], on[0]))


def test_order_permutation_null_exact_and_keeps_rows():
    from neurocodes.boolean import best_common_order_null, column_orders, order_permutation_null, order_score

    rng = np.random.default_rng(5)
    Ms = [rng.random((int(rng.integers(3, 9)), 4)) < 0.5 for _ in range(3)]
    res = order_permutation_null(Ms, [[0, 1, 2, 3]] * 3)
    # brute force: all 12^3 combinations of orders are equally likely under the null
    vs = [[order_score(M, o).violations for o in column_orders(4)] for M in Ms]
    tot = np.add.outer(np.add.outer(vs[0], vs[1]), vs[2]).ravel()
    assert res["violations"] == sum(order_score(M, [0, 1, 2, 3]).violations for M in Ms)
    assert res["p_value"] == pytest.approx((tot <= res["violations"]).mean())
    assert res["expected"] == pytest.approx(tot.mean())
    # an exact interval structure in the given order is detected by the best-common-order test
    band = np.array([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [1, 1, 1, 0], [0, 1, 1, 1]] * 4, dtype=bool)
    bc = best_common_order_null([band] * 4, n_sim=200)
    assert bc["violations"] == 0 and bc["p_value"] < 0.05
