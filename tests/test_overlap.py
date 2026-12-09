"""Tests for neurocodes.overlap (overlap pictures) and its figure and command."""

from __future__ import annotations

import itertools
import json

import numpy as np
import pytest

from neurocodes import NeuralCode
from neurocodes.overlap import obstructions, realize_code, word_string

# Figure 14 of Boucher's 2022 honors thesis: five whisker-responsive neurons (DANDI 000005), neuron 0 first.
THESIS_FIG14 = (
    "00000 00010 00011 00110 00111 10111 01011 01010 01110 01000 00100 10110 11111 01111 01100 01101 11110 "
    "11100 10100 10000"
).split()


def _words(strings):
    n = len(strings[0])
    return {frozenset(i for i in range(n) if s[i] == "1") for s in strings}


def _code_of_intervals(ivs: dict) -> frozenset:
    """Code of open intervals, every point counted (endpoints included)."""
    ends = sorted({x for iv in ivs.values() for x in iv})
    pts = [-1.0] + [(a + b) / 2 for a, b in zip(ends, ends[1:])] + ends
    return frozenset(frozenset(i for i, (lo, hi) in ivs.items() if lo < x < hi) for x in pts)


def _interval_codes(n: int) -> set:
    """Every code of open intervals on n neurons (endpoint orders with ties), by brute force."""
    out = set()
    for mask in range(1 << n):
        used = [i for i in range(n) if mask >> i & 1]
        k = len(used)
        for ends in itertools.product(range(2 * k), repeat=2 * k):
            if all(ends[2 * j] < ends[2 * j + 1] for j in range(k)):
                out.add(_code_of_intervals({i: (ends[2 * j], ends[2 * j + 1]) for j, i in enumerate(used)}))
    return out


def _check_sets(R, rng, k=20000):
    """Independent check of a 1-D/2-D realization: random points of the box only show target words."""
    lo, hi = R.box
    X = lo + (hi - lo) * rng.random((k, R.dim))
    used = [i for i, s in enumerate(R.sets) if s is not None]
    M = {frozenset(i for i in used if R.sets[i].contains(x[None])[0]) for x in X}
    assert M <= R.target


def test_thesis_figure_14_in_the_plane():
    R = realize_code(THESIS_FIG14, 2, seed=0)
    assert R.status == "realized" and R.found and R.check == "exact"
    assert R.realized == frozenset(_words(THESIS_FIG14))
    assert not R.reasons
    _check_sets(R, np.random.default_rng(1))
    assert "at most 2" in R.summary()


def test_thesis_figure_14_not_on_a_line():
    R = realize_code(THESIS_FIG14, 1, seed=0, tries=1, steps=200, polish=0)
    assert R.status == "impossible"
    assert any("Rosen and Zhang" in r for r in R.reasons)
    assert not R.found  # the best sets drawn are not a realization, and say which words they miss
    assert R.missing or R.extra


def test_all_codes_on_three_neurons_in_one_dimension_match_brute_force():
    interval_codes = _interval_codes(3)
    nonempty = [frozenset(s) for k in (1, 2, 3) for s in itertools.combinations(range(3), k)]
    for k in range(len(nonempty) + 1):
        for C in itertools.combinations(nonempty, k):
            target = frozenset(C) | {frozenset()}
            R = realize_code([set(w) for w in C], 1, n=3, tries=3, steps=600, polish=0)
            assert R.status == ("realized" if target in interval_codes else "impossible"), C


@pytest.mark.parametrize("dim", [2, 3])
def test_realized_and_impossible_never_both(dim):
    """A proof of impossibility and a found realization never co-occur (small codes, quick search)."""
    rng = np.random.default_rng(3)
    nonempty = [frozenset(s) for k in (1, 2, 3) for s in itertools.combinations(range(3), k)]
    for _ in range(12):
        C = [w for w in nonempty if rng.random() < 0.5]
        R = realize_code([set(w) for w in C], dim, n=3, tries=2, steps=300, polish=0, prisms=False)
        assert not (R.status == "realized" and R.reasons)
        if R.status == "realized":
            assert R.found


def test_local_obstruction_is_reported_as_proof():
    # {01, 02}: U_0 = U_1 ∪ U_2 with U_1, U_2 disjoint, impossible for open convex sets in any dimension
    for dim in (1, 2, 3):
        reasons = obstructions([{0, 1}, {0, 2}], dim, n=3)
        assert reasons and "local obstruction" in reasons[0]


def test_leray_bound_in_the_plane():
    # the boundary of a tetrahedron (all words of size <= 3 on 4 neurons, not 0123) has a 2-sphere link at ∅:
    # its nerve is not 2-Leray, so no open convex sets in the plane, while R^3 is not ruled out this way
    C = [set(s) for k in (1, 2, 3) for s in itertools.combinations(range(4), k)]
    assert any("Leray" in r for r in obstructions(C, 2, n=4))
    assert not any("Leray" in r for r in obstructions(C, 3, n=4))


def test_three_dimensions_sampled_check():
    # needs R^3 (not 2-Leray); the sets are thin slabs near the faces of a tetrahedron
    C = [set(s) for k in (1, 2, 3) for s in itertools.combinations(range(4), k)]
    R = realize_code(C, 3, n=4, seed=0)
    assert R.check == "sampled" and R.samples > 100_000 and R.lifted_from is None
    assert R.status == "realized" and "sample points" in R.summary()
    rng = np.random.default_rng(2)
    lo, hi = R.box
    X = lo + (hi - lo) * rng.random((50_000, 3))
    inside = np.stack([s.contains(X) for s in R.sets], axis=1)
    assert not inside.all(axis=1).any()  # independent check: the four sets have no common point


def test_prisms_over_a_planar_realization():
    R = realize_code(THESIS_FIG14, 3, seed=0, polish=0)
    assert R.status == "realized" and R.lifted_from == 2 and R.check == "exact"
    assert "at most 2" in R.summary()
    rng = np.random.default_rng(4)
    lo, hi = R.box
    X = lo + (hi - lo) * rng.random((30_000, 3))
    words = {frozenset(i for i, s in enumerate(R.sets) if s.contains(x[None])[0]) for x in X}
    assert words <= R.target


def test_not_found_is_not_a_proof():
    R = realize_code(THESIS_FIG14, 2, seed=0, tries=1, steps=1)
    if R.status == "not found":
        assert "not a proof" in R.summary()


def test_inputs_and_json():
    code = NeuralCode(["000", "100", "110", "010"], labels=["a", "b", "c"])
    R = realize_code(code, 1)
    assert R.status == "realized" and R.labels == ["a", "b", "c"]
    d = R.as_dict()
    json.dumps(d)
    assert d["status"] == "realized" and set(d["target"]) == {"000", "100", "110", "010"}
    assert word_string({0, 2}, 3) == "101"
    with pytest.raises(ValueError):
        realize_code(code, 4)
    with pytest.raises(ValueError):
        realize_code(["1" * 13], 2)


def test_silent_neurons_and_empty_code():
    R = realize_code(["000", "100"], 2)
    assert R.status == "realized" and R.sets[1] is None and R.sets[2] is None
    R = realize_code(["00"], 2)
    assert R.status == "realized" and R.realized == {frozenset()}


def test_plot_realization_all_dims(tmp_path):
    pytest.importorskip("matplotlib")
    import matplotlib.pyplot as plt

    from neurocodes import viz

    for dim in (1, 2, 3):
        R = realize_code(["0000", "1000", "1100", "0100", "0110", "0010", "0011"], dim, tries=2)
        ax = viz.plot_realization(R)
        ax.figure.savefig(tmp_path / f"o{dim}.png")
        plt.close(ax.figure)
        assert (tmp_path / f"o{dim}.png").stat().st_size > 1000


def test_command(tmp_path, capsys):
    pytest.importorskip("matplotlib")
    from neurocodes.cli import main

    f = tmp_path / "code.txt"
    f.write_text("# a code with counts\n000 50\n100 9\n110 4\n010 7\n011 1\n")
    rc = main(["overlap", "--file", str(f), "--min-count", "2", "--dims", "1,2", "--out", str(tmp_path / "o")])
    assert rc == 0
    doc = json.loads((tmp_path / "o" / "overlap.json").read_text())
    assert doc["results"]["1"]["status"] == "realized"
    assert "011" not in doc["results"]["1"]["target"]  # dropped by --min-count
    assert (tmp_path / "o" / "overlap_2d.png").exists()
    assert main(["overlap", "012"]) == 2
    assert main(["overlap", "01", "--dims", "4"]) == 2
