import random

import pytest

from neurocodes.algebra import (
    PseudoMonomial,
    approximate_canonical_form,
    canonical_form,
    canonical_form_bruteforce,
    in_neural_ideal,
    neural_ideal_generators,
    rf_relations,
    variety,
)
from neurocodes.code import NeuralCode


def pm(sigma=(), tau=()):
    return PseudoMonomial(frozenset(sigma), frozenset(tau))


def random_codes(n_codes=300, max_n=5, seed=0):
    rng = random.Random(seed)
    for _ in range(n_codes):
        n = rng.randint(1, max_n)
        k = rng.randint(1, 2**n)
        yield NeuralCode(["".join(rng.choice("01") for _ in range(n)) for _ in range(k)])


def test_sage_package_docstring_example():
    # NeuralIdeals in SageMath: NeuralCode(['001','010','110']).canonical()
    # = (x1*x2, x0*x1 + x0, x1*x2 + x1 + x2 + 1, x0*x2)
    cf = canonical_form(NeuralCode(["001", "010", "110"]))
    assert cf == {pm({1, 2}), pm({0}, {1}), pm((), {1, 2}), pm({0, 2})}


def test_sage_rf_structure_example():
    # ['110','100','000','010']: only "U_2 is empty"
    assert canonical_form(NeuralCode(["110", "100", "000", "010"])) == {pm({2})}


def test_full_code_has_empty_canonical_form():
    code = NeuralCode([format(i, "03b") for i in range(8)])
    assert canonical_form(code) == set()


def test_thesis_example_4():
    # Boucher (2022) thesis, Example 4: CF = {x1 x2 x3, (1-x1)(1-x2)(1-x3)}
    # for the code {100, 010, 001, 110, 101, 011} (0-indexed neurons here).
    code = NeuralCode(["100", "010", "001", "110", "101", "011"])
    assert canonical_form(code) == {pm({0, 1, 2}), pm((), {0, 1, 2})}


@pytest.mark.parametrize("code", list(random_codes()))
def test_iterative_matches_definition_and_variety(code):
    cf = canonical_form(code)
    assert cf == canonical_form_bruteforce(code)
    assert variety(cf, code.n) == code.codewords
    assert all(in_neural_ideal(g, code) for g in cf)


def test_duplicates_do_not_change_the_answer():
    a = NeuralCode(["010", "011", "100"])
    b = NeuralCode(["010"] * 1000 + ["011", "100", "100"])
    assert canonical_form(a) == canonical_form(b)


def test_neural_ideal_generators_cut_out_the_code():
    code = NeuralCode(["000", "011", "101"])
    gens = neural_ideal_generators(code)
    assert len(gens) == 8 - 3
    assert variety(gens, 3) == code.codewords


def test_approximate_form_is_exact_at_zero_tolerance():
    for code in random_codes(150, 4, seed=1):
        assert approximate_canonical_form(code, 0.0, code.n) == canonical_form(code)


def test_rf_relations_report_violations():
    raw = NeuralCode({"10": 50, "01": 50, "00": 100, "11": 1})
    clean = raw.filter(min_count=2)
    rel = rf_relations(clean, data=raw)
    disjoint = [r for r in rel if r.pm == pm({0, 1})]
    assert disjoint and disjoint[0].violations == 1 and disjoint[0].support == 1
    assert disjoint[0].confidence == 0.0


def test_descriptions():
    assert pm({0, 1}).describe() == "U_0 ∩ U_1 = ∅"
    assert pm({0}, {1, 2}).describe() == "U_0 ⊆ U_1 ∪ U_2"
    assert pm((), {3}).describe() == "X ⊆ U_3"
    assert pm({0}, {1}).to_polynomial() == "x0*(1 + x1)"
