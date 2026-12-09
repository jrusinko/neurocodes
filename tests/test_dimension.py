import itertools
import random

import numpy as np
import pytest

from neurocodes import NeuralCode
from neurocodes.dimension import (
    Witness,
    classify_set,
    closure,
    dimension_lower_bound,
    estimate_complex,
    helly_bound,
    leray_number,
    leray_number_bruteforce,
    minimal_nonfaces,
    reduced_betti,
    split_code,
    verify_witness,
    witness_tests,
)

F = frozenset


def test_reduced_betti_basic():
    assert reduced_betti({F()}) == {-1: 1}
    assert reduced_betti(closure([{0, 1, 2}])) == {}
    assert reduced_betti(closure([{0, 1}, {1, 2}, {0, 2}])) == {1: 1}
    octa = closure([set(c) for c in itertools.product([0, 1], [2, 3], [4, 5])])
    assert reduced_betti(octa) == {2: 1}
    assert reduced_betti(closure([{0}, {1}])) == {0: 1}


@pytest.mark.parametrize(
    "gens,leray,helly",
    [
        ([{0, 1, 2}], 0, 0),
        ([{0, 1}, {1, 2}, {0, 2}], 2, 2),
        ([{0, 1}, {1, 2}, {2, 3}, {3, 0}], 2, 1),
        ([{0, 1}, {1, 2}, {2, 3}], 1, 1),
        ([set(c) for c in itertools.combinations(range(4), 3)], 3, 3),
    ],
)
def test_leray_and_helly(gens, leray, helly):
    cx = closure(gens)
    assert leray_number(cx).leray == leray
    assert leray_number_bruteforce(cx) == leray
    assert helly_bound(cx) == helly


def test_leray_links_matches_bruteforce_and_restrictions_are_lower_bounds():
    rnd = random.Random(3)
    for _ in range(150):
        n = rnd.randint(3, 6)
        cx = closure([set(rnd.sample(range(n), rnd.randint(1, min(n, 4)))) for _ in range(rnd.randint(1, 7))])
        true = leray_number_bruteforce(cx)
        assert leray_number(cx).leray == true
        assert leray_number(cx, cap=2, max_link_of=1).leray <= min(true, 2)


def test_minimal_nonfaces():
    cx = closure([{0, 1}, {1, 2}, {0, 2}, {2, 3}])
    assert minimal_nonfaces(cx) == {F({0, 1, 2}), F({0, 3}), F({1, 3})}


def _sample(fields_fn, n_points, T, eps, dlt, seed):
    """Bit-flip observations (model M1) of fields given as a (points x cells) indicator matrix."""
    rng = np.random.default_rng(seed)
    ind = fields_fn
    x = rng.integers(0, ind.shape[0], T)
    s = ind[x] * (1 - dlt) + (1 - ind[x]) * eps
    return NeuralCode.from_binary_matrix(rng.random(s.shape) < s)


def _ring_of_intervals():
    """Four arcs covering a circle, each overlapping its neighbours: the nerve is a 4-cycle."""
    t = (np.arange(400) + 0.5) / 400
    arcs = [((t - c) % 1.0 < 0.3) for c in (0.0, 0.25, 0.5, 0.75)]
    return np.column_stack(arcs).astype(float)


def test_estimate_complex_recovers_cycle_and_bound_two():
    code = _sample(_ring_of_intervals(), 400, 20000, 0.01, 0.1, 0)
    est = estimate_complex(code, 0.3, max_size=4)
    edges = sorted(tuple(sorted(f)) for f in est.faces if len(f) == 2)
    assert edges == [(0, 1), (0, 3), (1, 2), (2, 3)]
    assert F({0, 2}) in est.nonfaces and F({1, 3}) in est.nonfaces
    wit = est.witnesses()
    assert any(w.kind == "chordless cycle" and set(w.vertices) == {0, 1, 2, 3} for w in wit)
    rep = dimension_lower_bound(code, (0.2, 0.3))
    assert [r.bound for r in rep] == [2, 2]


def test_interval_code_gives_bound_one():
    x = (np.arange(500) + 0.5) / 500
    ind = np.column_stack([(x > a) & (x < a + 0.25) for a in np.linspace(0, 0.75, 7)]).astype(float)
    code = _sample(ind, 500, 20000, 0.01, 0.1, 1)
    assert [r.bound for r in dimension_lower_bound(code, (0.2, 0.3, 0.5))] == [1, 1, 1]


def test_independent_cells_give_no_witness():
    rng = np.random.default_rng(2)
    code = NeuralCode.from_binary_matrix(rng.random((20000, 6)) < 0.2)
    est = estimate_complex(code, 0.3, max_size=4)
    assert not est.nonfaces
    assert dimension_lower_bound(code, (0.3,))[0].bound == 0


def test_holdout_confirms_real_witness():
    ind = _ring_of_intervals()
    rng = np.random.default_rng(4)
    x = rng.integers(0, ind.shape[0], 40000)
    s = ind[x] * 0.9 + (1 - ind[x]) * 0.01
    B = rng.random(s.shape) < s
    search, hold = split_code(B, 0.5, gap=10)
    rep = dimension_lower_bound(search, (0.3,), holdout=hold)[0]
    assert rep.bound == 2 and rep.n_chordless_cycles >= 1
    w = Witness("chordless cycle", (0, 1, 2, 3), 2)
    assert verify_witness(w, hold, 0.3, 1e-3)
    assert not verify_witness(Witness("chordless cycle", (0, 2, 1, 3), 2), hold, 0.3, 1e-3)


def test_witness_tests_shapes():
    assert len(witness_tests(Witness("empty simplex", (0, 1, 2), 2))) == 4
    assert len(witness_tests(Witness("chordless cycle", (0, 1, 2, 3, 4), 2))) == 10
    tests = witness_tests(Witness("octahedron", (0, 1, 2, 3, 4, 5), 3))
    assert len(tests) == 3 + 12 + 8


def test_classify_set_verdicts():
    rng = np.random.default_rng(5)
    a = rng.random(10000) < 0.3
    b = rng.random(10000) < 0.3
    code = NeuralCode.from_binary_matrix(np.column_stack([a, a, b & ~a]))
    assert classify_set(code, {0, 1}) == "face"
    assert classify_set(code, {0, 2}) == "nonface"


def test_baseline_validation():
    code = NeuralCode.from_binary_matrix(np.eye(3, dtype=bool))
    with pytest.raises(ValueError):
        estimate_complex(code, baseline="nope")


def test_calibrated_holdout_confirms_cycle_and_rejects_independent_cells():
    ind = _ring_of_intervals()
    rng = np.random.default_rng(4)
    x = rng.integers(0, ind.shape[0], 40000)
    s = ind[x] * 0.9 + (1 - ind[x]) * 0.01
    B = rng.random(s.shape) < s
    search, hold = split_code(B, 0.5, gap=10, holdout_matrix=True)
    assert isinstance(hold, np.ndarray)
    assert dimension_lower_bound(search, (0.3,), holdout=hold, holdout_alpha=0.05)[0].bound == 2
    # independent cells: nothing to confirm
    C = rng.random((20000, 5)) < 0.2
    search, hold = split_code(C, 0.5, holdout_matrix=True)
    assert dimension_lower_bound(search, (0.3,), holdout=hold, holdout_alpha=0.05)[0].bound == 0


def test_fisher_combine():
    from neurocodes.dimension import fisher_combine

    assert abs(fisher_combine([0.5]) - 0.5) < 1e-12
    assert abs(fisher_combine([0.05, 0.05]) - 0.0175) < 1e-3
    assert fisher_combine([1.0, 1.0, 1.0]) == pytest.approx(1.0)


def test_session_evidence_cycle_vs_independent():
    from neurocodes.dimension import session_evidence

    ind = _ring_of_intervals()
    rng = np.random.default_rng(7)
    x = rng.integers(0, ind.shape[0], 40000)
    s = ind[x] * 0.9 + (1 - ind[x]) * 0.01
    B = rng.random(s.shape) < s
    ev = session_evidence(B, bound=2, max_ratio=0.3, block=600, gap=10, spacing=1)
    assert ev.n_tested >= 1 and ev.p_value < 0.01
    C = rng.random((20000, 5)) < 0.2
    assert session_evidence(C, bound=2, max_ratio=0.3, spacing=1).p_value == 1.0


def test_bootstrap_face_test():
    from neurocodes.dimension import _face_p_bootstrap

    rng = np.random.default_rng(9)
    a = rng.random(20000) < 0.2
    B = np.column_stack([a, a | (rng.random(20000) < 0.05), rng.random(20000) < 0.2])
    assert _face_p_bootstrap(B, F({0, 1}), 0.3, 20, n_boot=999) < 0.01  # strongly co-active
    assert _face_p_bootstrap(B, F({0, 2}), 1.5, 20, n_boot=999) > 0.5  # independent: nu ~ 1 < 1.5


def test_evalue_face_test():
    from neurocodes.dimension import _face_e_value, lagged_independence_ratio

    rng = np.random.default_rng(11)
    a = rng.random(20000) < 0.2
    B = np.column_stack([a, a | (rng.random(20000) < 0.05), rng.random(20000) < 0.2])
    assert _face_e_value(B, F({0, 1}), 0.3, 5) < 1e-6  # strongly co-active
    assert _face_e_value(B, F({0, 2}), 1.5, 5) > 0.5  # independent: nu ~ 1 < 1.5
    assert _face_e_value(B, F({0}), 0.3, 5) == 1.0  # a single cell is never tested
    assert _face_e_value(B[:20], F({0, 1}), 0.3, 5) == 1.0  # too few bins
    assert lagged_independence_ratio(B, F({0, 2}), 5) == pytest.approx(1.0, abs=0.1)
    # independent bins exactly at the null boundary nu = r: a valid p-value rejects at most ~alpha
    p, r = 0.1, 0.3
    p11 = r * p * p
    rej = 0
    for _ in range(200):
        u = rng.random(5000)
        C = np.column_stack([u < p, (u < p11) | ((u >= p) & (u < 2 * p - p11))])
        rej += _face_e_value(C, F({0, 1}), r, 1) <= 0.05
    assert rej <= 20


def test_witness_p_value_face_tests():
    from neurocodes.dimension import witness_p_value

    ind = _ring_of_intervals()
    rng = np.random.default_rng(3)
    x = rng.integers(0, ind.shape[0], 20000)
    s = ind[x] * 0.9 + (1 - ind[x]) * 0.01
    B = rng.random(s.shape) < s
    est = estimate_complex(NeuralCode.from_binary_matrix(B), 0.3, 1e-3, max_size=4)
    w = [w for w in est.witnesses() if w.bound == 2][0]
    pe = witness_p_value(w, B, 0.3, 1, face_test="evalue")
    pk = witness_p_value(w, B, 0.3, 1, face_test="kl")
    assert pe < 0.01 and pe <= pk
    with pytest.raises(ValueError):
        witness_p_value(w, B, 0.3, 1, face_test="nope")


def _two_runs(n_pass=300, seed=0):
    """Cells 1-4 tile [0, 4], cells 5-8 tile [6, 10]; cell 0 fires on [0.5, 3.5] and on [6.5, 9.5] (two fields)."""
    rng = np.random.default_rng(seed)
    x = np.tile(np.linspace(0, 10, 200), n_pass)
    fields = (
        [[(0.5, 3.5), (6.5, 9.5)]]
        + [[(a, a + 1.6)] for a in (0, 0.8, 1.6, 2.4)]
        + [[(a, a + 1.6)] for a in (6, 6.8, 7.6, 8.4)]
    )
    B = np.column_stack([np.any([(lo <= x) & (x <= hi) for lo, hi in f], axis=0) for f in fields])
    return B & (rng.random(B.shape) > 0.1)


def test_link_split_flags_two_field_cell():
    from neurocodes.dimension import link_components, link_conductance, multi_field_cells

    B = _two_runs()
    est = estimate_complex(NeuralCode.from_binary_matrix(B), 0.3, 1e-3, max_size=3)
    comps = link_components(est, 0)
    assert sorted(sorted(c) for c in comps) == [[1, 2, 3, 4], [5, 6, 7, 8]]
    flagged = multi_field_cells(est, min_component=3, max_cut=0)
    assert set(flagged) == {0}
    assert sorted(len(g) for g in flagged[0].groups) == [4, 4]
    score, sides = link_conductance(B, 0)
    assert score < 0.05 and sorted(len(s) for s in sides) == [4, 4]
    single, _ = link_conductance(B, 2)
    assert single == 1.0  # fewer than six partners: no score


def test_link_split_ignores_single_field_cells():
    from neurocodes.dimension import multi_field_cells

    ind = _ring_of_intervals()
    rng = np.random.default_rng(5)
    x = rng.integers(0, ind.shape[0], 20000)
    s = ind[x] * 0.9 + (1 - ind[x]) * 0.01
    B = rng.random(s.shape) < s
    assert multi_field_cells(NeuralCode.from_binary_matrix(B)) == {}
