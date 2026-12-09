"""Tests for neurocodes.notions (exact notions of dimension; docs/theory/dimension-notions.md)."""

from itertools import combinations

from neurocodes import NeuralCode
from neurocodes.notions import (
    dimension_notions,
    hamming_components,
    maximal_subcubes,
    subcube_dimension,
    union_components,
    vc_dimension,
)


def full_code(n):
    return NeuralCode([frozenset(t) for k in range(n + 1) for t in combinations(range(n), k)], n=n)


def test_full_code_is_whole_space():
    nc = full_code(4)
    assert maximal_subcubes(nc) == [(0, 0b1111)]
    assert subcube_dimension(nc) == 4
    assert vc_dimension(nc) == 4


def test_ring_of_three_arcs():
    ring = NeuralCode([{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}], n=3)
    d = dimension_notions(ring)
    assert d["DN5 variety dimension over R or C"] == 1
    assert d["DN6 irreducible components over R or C"] == 6
    assert d["DN7 connected components over R or C"] == 1
    assert d["DN8 VC dimension (Boolean independence)"] == 2
    assert d["DN14 Leray number L(Δ)"] == 2
    assert d["DN19 local dimension dim_loc(Δ)"] == 1


def test_components():
    two = NeuralCode([frozenset({0}), frozenset({1})], n=2)
    assert hamming_components(two) == 2
    assert union_components([{0}, {1}, {2, 3}]) == 3
    assert union_components([{0, 1}, {1, 2}]) == 1


def test_simplicial_code():
    tri = NeuralCode([set(), {0}, {1}, {2}, {0, 1}, {1, 2}], n=3)  # a path: facets {0,1}, {1,2}
    assert subcube_dimension(tri) == 2
    assert len(maximal_subcubes(tri)) == 2
    assert hamming_components(tri) == 1


def test_deprecated_dimension_aliases():
    import warnings

    import numpy as np
    import pytest

    from neurocodes.dimension import estimate_complex
    from neurocodes.report.sources import KNOWN
    from neurocodes.ring import ring_dimension, ring_witness_bound

    A = (np.random.default_rng(0).random((400, 4)) < 0.3).astype(np.uint8)
    est = estimate_complex(NeuralCode.from_binary_matrix(A), max_ratio=0.3)
    with pytest.warns(DeprecationWarning):
        assert est.dimension == est.simplicial_dimension
    spec = KNOWN["000939"]
    assert (spec.convex_dimension, spec.intrinsic_dimension) == (2, 1)
    with pytest.warns(DeprecationWarning):
        assert spec.dimension == 2
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = ring_dimension(A, (0.3,), 3, 0, np.random.default_rng(1))
    b = ring_witness_bound(A, (0.3,), 3, 0, np.random.default_rng(1))
    assert a == b
