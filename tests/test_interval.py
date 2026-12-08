import itertools

import numpy as np
import pytest

from neurocodes import NeuralCode
from neurocodes.interval import (
    PQTree,
    consecutive_ones_order,
    decode_positions,
    fit_intervals,
    greedy_interval_subcode,
    has_c1p_bruteforce,
    incompatibility_bipartite,
    interval_order,
    is_interval_code,
    max_subarray,
)


def random_instance(rng, k, m, p):
    items = list(range(k))
    subsets = [set(np.flatnonzero(rng.random(k) < p).tolist()) for _ in range(m)]
    return items, subsets


@pytest.mark.parametrize("seed", range(4))
def test_pq_tree_frontiers_equal_bruteforce(seed):
    """The PQ-tree represents exactly the orders in which every subset is consecutive."""
    rng = np.random.default_rng(seed)
    for _ in range(150):
        k = int(rng.integers(1, 7))
        items, subsets = random_instance(rng, k, int(rng.integers(1, 5)), float(rng.uniform(0.2, 0.7)))
        brute = has_c1p_bruteforce(items, subsets)
        t = consecutive_ones_order(items, subsets)
        if not brute:
            assert t is None, (subsets, t.root)
        else:
            assert t is not None, subsets
            assert t.all_frontiers() == brute, (subsets, t.root)


def test_pq_tree_planted_orders():
    """Subsets that are intervals of a hidden order are always accepted, and the hidden order is admissible."""
    rng = np.random.default_rng(1)
    for _ in range(100):
        k = int(rng.integers(5, 40))
        hidden = list(rng.permutation(k))
        subsets = []
        for _ in range(int(rng.integers(1, 30))):
            a, b = sorted(rng.integers(0, k + 1, 2))
            subsets.append(hidden[a:b])
        t = consecutive_ones_order(list(range(k)), subsets)
        assert t is not None
        order = t.frontier()
        pos = {x: i for i, x in enumerate(order)}
        for s in subsets:
            if s:
                assert max(pos[x] for x in s) - min(pos[x] for x in s) + 1 == len(s)
        r = t.random_frontier(rng)
        assert sorted(r) == list(range(k))


def test_reduce_failure_leaves_tree_usable():
    t = PQTree("abc")
    assert t.reduce("ab") and t.reduce("bc")
    assert not t.reduce("ac")
    assert t.all_frontiers() == {tuple("abc"), tuple("cba")}


def test_track_code_is_interval_code():
    # Figure 1 of Rosen-Zhang
    code = NeuralCode(["1000", "1100", "0100", "0110", "0111", "0011", "0001", "0000"])
    assert is_interval_code(code)
    assert is_interval_code(code, dense=True)
    order = interval_order(code)
    assert order is not None and len(order) == 7


def test_non_interval_codes():
    # three pairwise-overlapping fields with no triple overlap, closing a cycle
    code = NeuralCode(["100", "010", "001", "110", "011", "101", "000"])
    assert not is_interval_code(code)
    # Rosen-Zhang Example 3.5 (columns a,b,c,d as codewords on 4 neurons)
    code2 = NeuralCode(["1100", "1010", "0101", "1111"])
    assert not is_interval_code(code2)


def test_sparse_but_not_dense():
    # U1 = U2 ∪ U3 with U2, U3 disjoint: fine on a discretised line, impossible with open intervals on R
    code = NeuralCode(["000", "110", "101"])
    assert is_interval_code(code)
    assert not is_interval_code(code, dense=True)
    assert is_interval_code(NeuralCode(["000", "110", "100", "101"]), dense=True)


def test_mcconnell_certificate_agrees():
    rng = np.random.default_rng(2)
    for _ in range(200):
        n = int(rng.integers(2, 6))
        words = {frozenset(np.flatnonzero(rng.random(n) < 0.4).tolist()) for _ in range(int(rng.integers(2, 8)))}
        assert is_interval_code(words, n=n) == incompatibility_bipartite(words, n=n)


def _dense_codes(n, k=6):
    """Every code of n open intervals of R (empty, bounded, rays, or R) with endpoints in {0..k-1}, read everywhere."""
    inf = float("inf")
    opts = [None, (-inf, inf)] + [(a, b) for a in [-inf, *range(k)] for b in [*range(k), inf] if a < b]
    pts = [x / 2 for x in range(-2, 2 * k + 1)]
    codes = set()
    for arr in itertools.product(opts, repeat=n):
        words = set()
        for x in pts:
            words.add(frozenset(i for i, u in enumerate(arr) if u is not None and u[0] < x < u[1]))
        codes.add(frozenset(words))
    return codes


def test_dense_against_geometric_enumeration():
    """Dense regime: compare with every arrangement of open intervals on a small grid (independent of Rosen-Zhang)."""
    for n in (2, 3):
        realizable = _dense_codes(n)
        all_words = [frozenset(c) for r in range(n + 1) for c in itertools.combinations(range(n), r)]
        for r in range(1, len(all_words) + 1):
            for code in itertools.combinations(all_words, r):
                code = frozenset(code)
                assert is_interval_code(code, n=n, dense=True) == (code in realizable), sorted(map(sorted, code))


def test_max_subarray_and_fit():
    assert max_subarray(np.array([-1, 2, 3, -10, 4])) == (1, 3, 5.0)
    assert max_subarray(np.array([-1.0, -2.0])) == (0, 0, 0.0)
    B = np.array([[0, 1], [1, 1], [1, 0], [0, 0], [1, 0], [0, 0]], dtype=bool)
    f = fit_intervals(B)
    assert f.intervals.tolist() == [[1, 3], [0, 2]]
    assert f.flips == 1.0  # the lone 1 at row 4


def test_greedy_keeps_frequent_interval_words():
    # true track code with big counts, plus rare noise words, one of which breaks C1P
    counts = {
        "1000": 50,
        "1100": 40,
        "0100": 50,
        "0110": 30,
        "0010": 50,
        "0011": 30,
        "0001": 50,
        "0000": 80,
        "1001": 3,
        "1010": 2,
    }
    code = NeuralCode(counts)
    fit = greedy_interval_subcode(code)
    true_words = {frozenset(i for i, c in enumerate(s) if c == "1") for s, k in counts.items() if k >= 30} - {
        frozenset()
    }
    assert true_words <= set(fit.kept)
    assert frozenset({0, 3}) in fit.rejected
    assert fit.first_rejected_count == 3
    blocks = fit.neuron_blocks(4)
    centers = blocks.mean(axis=1)
    assert list(np.argsort(centers)) in ([0, 1, 2, 3], [3, 2, 1, 0])


def test_decode_positions():
    order = [frozenset({0}), frozenset({0, 1}), frozenset({1})]
    rows = np.array([[1, 0], [1, 1], [0, 1], [0, 0]], dtype=bool)
    assert decode_positions(rows, order, 2).tolist() == [0, 1, 2, -1]


def _circular_brute(words, n):
    words = list(words)
    for perm in itertools.permutations(words):
        ok = True
        for i in range(n):
            pos = [k for k, w in enumerate(perm) if i in w]
            if not pos:
                continue
            # consecutive on a circle: some rotation makes them consecutive
            m = len(perm)
            if not any(sorted((p - r) % m for p in pos) == list(range(len(pos))) for r in range(m)):
                ok = False
                break
        if ok:
            return True
    return False


def test_circular_against_bruteforce():
    from neurocodes.interval import is_circular_interval_code

    rng = np.random.default_rng(5)
    for _ in range(300):
        n = int(rng.integers(2, 5))
        words = {frozenset(np.flatnonzero(rng.random(n) < 0.5).tolist()) for _ in range(int(rng.integers(1, 7)))}
        assert is_circular_interval_code(words, n=n) == _circular_brute(words, n), words
    # three arcs covering a circle pairwise overlapping: circular but not linear
    code = NeuralCode(["100", "110", "010", "011", "001", "101"])
    assert is_circular_interval_code(code) and not is_interval_code(code)


def test_cyclic_triple_agreement():
    from neurocodes.interval import cyclic_triple_agreement

    x = np.arange(6.0)
    assert cyclic_triple_agreement(x, x) == 1.0
    assert cyclic_triple_agreement(x, x[::-1]) == 1.0  # reflection
    assert cyclic_triple_agreement(x, (x + 2) % 6) == 1.0  # rotation


def test_helly_lemma_triple_equals_a_pair():
    """Lemma 11: for any three intervals of a path, the triple overlap equals some pairwise overlap."""
    rng = np.random.default_rng(7)
    for _ in range(500):
        ivs = []
        for _ in range(3):
            a, b = sorted(rng.integers(0, 12, 2))
            ivs.append(set(range(a, b)))
        triple = ivs[0] & ivs[1] & ivs[2]
        assert any(triple == ivs[p] & ivs[q] for p, q in [(0, 1), (0, 2), (1, 2)])


def test_helly_test_rejects_circle_not_line():
    from neurocodes.interval import helly_test

    rng = np.random.default_rng(8)
    x = np.arange(60)

    def code(cfg, d=0.3, N=5000):
        W = np.array([[(a <= v < b) if a < b else (v >= a or v < b) for (a, b) in cfg] for v in x])
        T = W[rng.integers(0, 60, N)]
        B = np.where(T, rng.random(T.shape) >= d, rng.random(T.shape) < 0.02)
        return NeuralCode.from_binary_matrix(B)

    line = helly_test(code([(0, 30), (20, 45), (25, 60)]), false_positive=0.02, dropout=0.3)
    circle = helly_test(code([(0, 25), (20, 45), (40, 5)]), false_positive=0.02, dropout=0.3)
    assert not any(t.rejects for t in line)
    assert all(t.rejects for t in circle) and circle[0].pairs_intersect
    assert circle[0].helly_ratio < 0.1 < line[0].helly_ratio


def test_helly_thinned_runs_and_keeps_power_on_independent_bins():
    from neurocodes.interval import helly_test_thinned

    rng = np.random.default_rng(9)
    x = np.arange(60)
    W = np.array([[(a <= v < b) if a < b else (v >= a or v < b) for (a, b) in [(0, 25), (20, 45), (40, 5)]] for v in x])
    T = W[rng.integers(0, 60, 20000)]
    B = np.where(T, rng.random(T.shape) >= 0.3, rng.random(T.shape) < 0.02)
    h = helly_test_thinned(B, false_positive=0.02, dropout=0.3)
    assert len(h) == 1 and h[0].rejects


def _brute_k(sc, k):
    best = 0.0
    for mask in itertools.product([0, 1], repeat=len(sc)):
        nb = sum(1 for t in range(len(sc)) if mask[t] and (t == 0 or not mask[t - 1]))
        if nb <= k:
            best = max(best, float(sum(v for v, c in zip(sc, mask) if c)))
    return best


@pytest.mark.parametrize("seed", range(3))
def test_max_k_subarrays_matches_bruteforce(seed):
    from neurocodes.interval import max_k_subarrays

    rng = np.random.default_rng(seed)
    for _ in range(150):
        m, k = int(rng.integers(1, 10)), int(rng.integers(1, 4))
        sc = rng.integers(-3, 4, m).astype(float)
        blocks, v = max_k_subarrays(sc, k)
        assert v == pytest.approx(_brute_k(sc, k))
        assert len(blocks) <= k
        assert sum(sc[a:b].sum() for a, b in blocks) == pytest.approx(v)
        assert all(blocks[i][1] < blocks[i + 1][0] for i in range(len(blocks) - 1))
        if k == 1:
            assert v == pytest.approx(max_subarray(sc)[2])


def test_fit_k_intervals_two_fields():
    from neurocodes.interval import fit_k_intervals, fit_piecewise_rate

    B = np.zeros((20, 2), dtype=bool)
    B[2:6, 0] = B[12:16, 0] = True
    B[5:9, 1] = True
    f2 = fit_k_intervals(B, 2)
    assert f2.blocks == [[(2, 6), (12, 16)], [(5, 9)]]
    assert f2.flips == 0 and f2.n_components.tolist() == [2, 1]
    assert (f2.masks(20) == B).all()
    f1 = fit_k_intervals(B, 1)
    assert f1.flips == 4 and fit_intervals(B).flips == 4
    on = B[:, 0].astype(float) * 8 + 1
    blocks, p_in, p_out = fit_piecewise_rate(on, np.full(20, 10.0), 2)
    assert blocks == [(2, 6), (12, 16)] and p_in == pytest.approx(0.9) and p_out == pytest.approx(0.1)
