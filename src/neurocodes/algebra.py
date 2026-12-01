r"""Neural ideals, canonical forms and receptive-field relations.

Notation follows Curto, Itskov, Veliz-Cuba and Youngs, *The neural ring*
(Bull. Math. Biol. 2013).  For disjoint sets of neurons ``sigma`` and ``tau``
the *pseudo-monomial*

.. math::  x_\sigma \prod_{j \in \tau} (1 - x_j)  \in \mathbb{F}_2[x_1, \dots, x_n]

evaluates to 1 at a codeword ``c`` exactly when every neuron of ``sigma`` is
active and no neuron of ``tau`` is.  It lies in the neural ideal
:math:`J_C` iff it vanishes on every codeword of ``C``, which is the
receptive-field (RF) relation

.. math::  \bigcap_{i \in \sigma} U_i \subseteq \bigcup_{j \in \tau} U_j .

The *canonical form* :math:`CF(J_C)` is the set of minimal pseudo-monomials in
:math:`J_C` (minimal with respect to divisibility, i.e. ``sigma`` and ``tau``
both minimal).  It generates :math:`J_C` and lists the minimal RF relations.

Everything here is pure Python on sets, so no computer-algebra system is
needed.  SageMath (Petersen et al., *Neural Ideals in SageMath*, ICMS 2018) or
Macaulay2 can be used to cross-check results but are not required.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product

from .code import NeuralCode


@dataclass(frozen=True, order=True)
class PseudoMonomial:
    """The pseudo-monomial ``x_sigma * prod_{j in tau} (1 - x_j)``."""

    sigma: frozenset
    tau: frozenset

    def __post_init__(self):
        object.__setattr__(self, "sigma", frozenset(self.sigma))
        object.__setattr__(self, "tau", frozenset(self.tau))
        if self.sigma & self.tau:
            raise ValueError("sigma and tau must be disjoint (otherwise the product is 0)")

    def __call__(self, codeword) -> int:
        """Value (0 or 1) of the pseudo-monomial at a codeword (a set of active neurons)."""
        c = frozenset(codeword)
        return int(self.sigma <= c and not (self.tau & c))

    def divides(self, other: PseudoMonomial) -> bool:
        return self.sigma <= other.sigma and self.tau <= other.tau

    @property
    def degree(self) -> int:
        return len(self.sigma) + len(self.tau)

    @property
    def relation_type(self) -> int:
        """1: an intersection is empty, 2: intersection inside a union, 3: X covered by a union."""
        if not self.tau:
            return 1
        if self.sigma:
            return 2
        return 3

    # ------------------------------------------------------------- printing
    def to_polynomial(self, var: str = "x", one_based: bool = False) -> str:
        off = 1 if one_based else 0
        parts = [f"{var}{i + off}" for i in sorted(self.sigma)]
        parts += [f"(1 + {var}{j + off})" for j in sorted(self.tau)]  # 1 - x = 1 + x over F_2
        return "*".join(parts) if parts else "1"

    def describe(self, labels=None) -> str:
        """Human-readable RF relation, e.g. ``U_1 ∩ U_2 ⊆ U_3``."""
        name = (lambda i: f"U_{labels[i]}") if labels is not None else (lambda i: f"U_{i}")
        inter = " ∩ ".join(name(i) for i in sorted(self.sigma)) or "X"
        union = " ∪ ".join(name(j) for j in sorted(self.tau))
        if not self.tau:
            return f"{inter} = ∅"
        return f"{inter} ⊆ {union}"


# ------------------------------------------------------------------ helpers
def _minimal(pms) -> set[PseudoMonomial]:
    """Keep only the pseudo-monomials not divisible by another one in the set."""
    pms = sorted(set(pms), key=lambda p: p.degree)
    kept: list[PseudoMonomial] = []
    for p in pms:
        if not any(q.divides(p) for q in kept):
            kept.append(p)
    return set(kept)


def in_neural_ideal(pm: PseudoMonomial, code: NeuralCode | set) -> bool:
    """True when ``pm`` vanishes on every codeword, i.e. the RF relation holds."""
    words = code.codewords if isinstance(code, NeuralCode) else code
    return not any(pm(c) for c in words)


def neural_ideal_generators(code: NeuralCode) -> list[PseudoMonomial]:
    r"""The defining generators :math:`\rho_v` of :math:`J_C`, one per non-codeword.

    There are ``2**n - |C|`` of them, so this is only practical for small ``n``;
    use :func:`canonical_form` for real data.
    """
    if code.n > 20:
        raise ValueError("neural_ideal_generators enumerates 2**n words; use canonical_form instead")
    full = frozenset(range(code.n))
    gens = []
    for bits in product((0, 1), repeat=code.n):
        v = frozenset(i for i, b in enumerate(bits) if b)
        if v not in code.counts:
            gens.append(PseudoMonomial(v, full - v))
    return gens


# --------------------------------------------------------- canonical form
def canonical_form(code: NeuralCode) -> set[PseudoMonomial]:
    r"""Canonical form :math:`CF(J_C)` by the iterative algorithm.

    This is the algorithm of Petersen, Youngs, Kruse, Miyata, Garcia and
    García Puente (2018), written on (sigma, tau) pairs.  Start from the
    canonical form of a single codeword and add codewords one at a time:
    generators that vanish on the new codeword are kept (``M``), and each
    generator that does not (``N``) is multiplied by every linear factor
    :math:`x_i - c_i` that vanishes there; products that are zero or are
    multiples of something in ``M`` are dropped.

    Codewords are de-duplicated first, so passing a code with millions of
    observations costs only as much as its number of distinct codewords.
    """
    words = sorted(code.codewords, key=lambda w: (len(w), sorted(w)))
    n = code.n
    if not words:
        return {PseudoMonomial(frozenset(), frozenset())}  # J_C = whole ring
    c0 = words[0]
    cf = {PseudoMonomial({i}, ()) for i in range(n) if i not in c0}
    cf |= {PseudoMonomial((), {i}) for i in c0}
    for c in words[1:]:
        M = [g for g in cf if g(c) == 0]
        N = [g for g in cf if g(c) == 1]
        L = set()
        for g in N:
            for i in range(n):
                if i in c:  # factor (1 - x_i) vanishes at c; product is 0 if i in sigma
                    if i in g.sigma:
                        continue
                    h = PseudoMonomial(g.sigma, g.tau | {i})
                else:  # factor x_i vanishes at c; product is 0 if i in tau
                    if i in g.tau:
                        continue
                    h = PseudoMonomial(g.sigma | {i}, g.tau)
                if any(m.divides(h) for m in M):
                    continue
                L.add(h)
        cf = _minimal(set(M) | L)
    return cf


def canonical_form_bruteforce(code: NeuralCode) -> set[PseudoMonomial]:
    """Canonical form straight from the definition (3**n pairs); for testing, n <= 10."""
    if code.n > 10:
        raise ValueError("brute force is exponential; use canonical_form")
    words = code.codewords
    found = []
    for assign in product((0, 1, 2), repeat=code.n):  # 0: absent, 1: in sigma, 2: in tau
        pm = PseudoMonomial(
            frozenset(i for i, a in enumerate(assign) if a == 1),
            frozenset(i for i, a in enumerate(assign) if a == 2),
        )
        if in_neural_ideal(pm, words):
            found.append(pm)
    return _minimal(found)


def variety(cf, n: int) -> set[frozenset]:
    """Points of F_2^n where every generator vanishes (should equal the code). n <= 20."""
    if n > 20:
        raise ValueError("variety enumerates 2**n points")
    pts = set()
    for bits in product((0, 1), repeat=n):
        v = frozenset(i for i, b in enumerate(bits) if b)
        if not any(g(v) for g in cf):
            pts.add(v)
    return pts


# ------------------------------------------------------------ RF relations
@dataclass(frozen=True)
class RFRelation:
    """An RF relation with its support in data.

    ``support`` is the number of observations in which every neuron of
    ``sigma`` was active (how often the relation was tested), and
    ``violations`` how many of those also had no neuron of ``tau`` active.
    """

    pm: PseudoMonomial
    support: int
    violations: int

    @property
    def confidence(self) -> float:
        """Fraction of tests the relation passed (1.0 when it holds exactly)."""
        return 1.0 - self.violations / self.support if self.support else float("nan")

    def describe(self, labels=None) -> str:
        return self.pm.describe(labels)


def rf_relations(code: NeuralCode, cf=None, data: NeuralCode | None = None) -> list[RFRelation]:
    """RF relations of the canonical form, scored against observed data.

    ``code`` is usually a noise-filtered code and ``data`` the unfiltered code
    it came from; each relation then reports how often the raw data violates it.
    """
    cf = canonical_form(code) if cf is None else cf
    data = code if data is None else data
    out = []
    for pm in sorted(cf, key=lambda p: (p.relation_type, p.degree, sorted(p.sigma), sorted(p.tau))):
        support = sum(k for w, k in data.counts.items() if pm.sigma <= w)
        violations = sum(k for w, k in data.counts.items() if pm(w))
        out.append(RFRelation(pm, support, violations))
    return out


def pairwise_type1(code: NeuralCode) -> set[tuple[int, int]]:
    """Pairs of neurons that are never co-active (disjoint receptive fields)."""
    co = set()
    for w in code.codewords:
        co.update(combinations(sorted(w), 2))
    return {(i, j) for i, j in combinations(range(code.n), 2) if (i, j) not in co}


# ----------------------------------------------- noise-tolerant canonical form
def approximate_canonical_form(
    code: NeuralCode,
    tolerance: float = 0.01,
    max_degree: int = 3,
    min_support: int = 0,
) -> set[PseudoMonomial]:
    r"""Minimal pseudo-monomials that *almost* vanish on the observed data.

    Real recordings contain stray spikes, so a relation that holds for the
    underlying receptive fields is usually violated by a few time bins, and
    the exact canonical form of the raw code is close to empty.  Here a
    pseudo-monomial is accepted when the fraction of observations at which it
    equals 1 is at most ``tolerance``, and among accepted ones only the
    minimal ones are kept (if ``p`` is accepted, every multiple of ``p`` is
    too, so this is again a canonical-form-like generating set).

    With ``tolerance=0`` and ``max_degree=n`` this is exactly
    :func:`canonical_form`.  ``max_degree`` bounds ``|sigma| + |tau|``;
    relations of low degree are the interpretable ones (pairwise disjoint
    fields, a field inside the union of two others, ...).  ``min_support``
    requires each sigma to be observed active in at least that many
    observations, so relations about neurons that almost never fire together
    are not accepted only for lack of data (ignored for Type 3, ``sigma = ∅``).
    """
    import numpy as np

    words = list(code.counts)
    if not words:
        return set()
    W = np.zeros((len(words), code.n), dtype=bool)
    for r, w in enumerate(words):
        W[r, list(w)] = True
    weights = np.array([code.counts[w] for w in words], dtype=float)
    total = weights.sum()
    limit = tolerance * total
    accepted: list[PseudoMonomial] = []
    neurons = range(code.n)
    for deg in range(1, max_degree + 1):
        for s in range(deg + 1):
            for sigma in combinations(neurons, s):
                on = W[:, list(sigma)].all(axis=1) if sigma else np.ones(len(words), dtype=bool)
                support = weights[on].sum()
                if sigma and support < min_support:
                    continue
                rest = [i for i in neurons if i not in sigma]
                for tau in combinations(rest, deg - s):
                    pm = PseudoMonomial(sigma, tau)
                    if any(q.divides(pm) for q in accepted):
                        continue
                    viol = on & ~W[:, list(tau)].any(axis=1) if tau else on
                    if weights[viol].sum() <= limit:
                        accepted.append(pm)
    return set(accepted)


def implied_by(pm: PseudoMonomial, generators) -> bool:
    """True when some generator divides ``pm`` (so ``pm`` lies in the ideal they generate)."""
    return any(g.divides(pm) for g in generators)
