"""Tests for neurocodes.varieties (persistent varieties; docs/theory/persistent-varieties.md)."""

from itertools import product

import numpy as np
import pytest

from neurocodes.algebra import variety
from neurocodes.code import NeuralCode
from neurocodes.varieties import (
    Pattern,
    code_at,
    codeword_lifetime,
    components_via_complement,
    in_variety,
    maximal_patterns,
    persistent_variety,
    stanley_reisner_barcode,
)

EX = np.array([[1.0, 0.2, 0.0], [0.8, 0.6, 0.1], [0.4, 1.0, 0.5], [0.1, 0.6, 0.9], [0.0, 0.2, 1.0]])


def W(*ws):
    return {frozenset(w) for w in ws}


def test_pattern_basics():
    q = Pattern({0}, {2}, {1})
    assert q.dim == 1 and q.n == 3 and q.symbol() == "1*0"
    assert set(q.words()) == W({0}, {0, 1})
    assert q.top == frozenset({0, 1})
    assert {e.symbol() for e in q.extensions()} == {"**0", "1**"}
    assert q.contains_point([1.0, 0.37, 0.0]) and not q.contains_point([1.0, 0.37, 0.5])
    with pytest.raises(ValueError):
        Pattern({0}, {0}, set())


def test_full_square_is_one_plane():
    comps = maximal_patterns(W((), (0,), (1,), (0, 1)), 2)
    assert comps == {Pattern(set(), set(), {0, 1})}


def test_maximal_patterns_agree_with_complement_route():
    rng = np.random.default_rng(0)
    for _ in range(200):
        n = int(rng.integers(1, 6))
        allw = [frozenset(i for i, b in enumerate(bits) if b) for bits in product((0, 1), repeat=n)]
        words = {w for w in allw if rng.random() < 0.6} or {allw[0]}
        a = maximal_patterns(words, n)
        assert a == components_via_complement(words, n)
        assert set().union(*[set(q.words()) for q in a]) == words


def test_neuralcode_input_and_f2_variety():
    code = NeuralCode([(), (0,), (0, 1), (1, 2)], n=3)
    comps = maximal_patterns(code)
    # union of cubes is the code, which is the F_2 variety of its canonical form
    from neurocodes.algebra import canonical_form

    assert set().union(*[set(q.words()) for q in comps]) == variety(canonical_form(code), 3)


def test_in_variety_matches_components():
    words = W((), (0,), (0, 1))
    comps = maximal_patterns(words, 2)  # '*0' and '1*'
    assert {q.symbol() for q in comps} == {"*0", "1*"}
    assert in_variety([0.3, 0.0], words, 2)  # on *0
    assert in_variety([1.0, 0.7], words, 2)  # on 1*
    assert not in_variety([0.3, 0.7], words, 2)  # needs the whole square


def test_codeword_lifetime():
    # {1} (index 0 only) is in C(theta) for theta in (0.2, 0.4] and (0.7, 0.9]
    two = np.array([[0.4, 0.2], [0.9, 0.7], [1.0, 1.0]])
    iv = codeword_lifetime(two, {0}, 0.05, 1.0)
    assert len(iv) == 2 and np.allclose(iv, [(0.2, 0.4), (0.7, 0.9)])


def test_persistent_variety_worked_example():
    pv = persistent_variety(EX, 0.05, 1.0)
    assert {q.symbol() for q in pv.at(0.9)} == {"*00", "0*0", "00*"}
    assert {q.symbol() for q in pv.at(0.7)} == {"100", "010", "001"}
    assert pv.dimension_at(0.7) == 0 and pv.dimension_at(0.3) == 1
    for t in (0.9, 0.7, 0.55, 0.45, 0.3, 0.1):
        assert pv.at(t) == maximal_patterns(code_at(EX, t), 3)
        assert pv.code_at(t) == code_at(EX, t)
    q = Pattern({0}, {2}, {1})
    assert pv.margin(q, np.array([0.4]))[0] == pytest.approx(0.2)
    assert np.allclose(pv.robust(q, 0.1), [(0.3, 0.5)])
    assert pv.summary()[0]["dim"] == 1


def test_two_bar_component():
    two = np.array([[0.4, 0.2], [0.9, 0.7], [1.0, 1.0]])
    pv = persistent_variety(two, 0.05, 1.0)
    bar = pv.bar(Pattern({0}, set(), {1}))
    assert bar is not None and bar.n_bars == 2


def test_margin_stability():
    rng = np.random.default_rng(1)
    eps = 0.05
    grid = np.linspace(0.06, 0.99, 94)
    V = rng.uniform(0, 1, (8, 4))
    Vp = V + rng.uniform(-eps, eps, V.shape)
    pv, pvp = persistent_variety(V), persistent_variety(Vp)
    for b in pv.bars:
        assert np.max(np.abs(pv.margin(b.pattern, grid) - pvp.margin(b.pattern, grid))) <= eps + 1e-12


def test_stanley_reisner_barcode():
    bars = stanley_reisner_barcode(EX, 0.05, max_size=3)
    got = {(tuple(sorted(f.face)), round(f.death, 3), round(f.birth, 3)) for f in bars}
    assert ((0, 1, 2), 0.05, 0.4) in got and ((0, 1), 0.4, 0.6) in got and ((0,), 0.6, 1.0) in got


def test_unimodal_track_dimension_at_most_two():
    rng = np.random.default_rng(2)
    xs = np.arange(25)
    for _ in range(20):
        V = np.stack([np.exp(-((xs - rng.uniform(0, 25)) / rng.uniform(1, 8)) ** 2) for _ in range(5)], axis=1)
        V = V / V.max(axis=0)
        pv = persistent_variety(V, 0.05, 1.0)
        assert max(b.dim for b in pv.bars) <= 2
