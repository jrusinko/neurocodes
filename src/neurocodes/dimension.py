r"""Lower bounds on embedding dimension from (noisy) codes: Leray number and Helly.

If the receptive fields ``U_1, ..., U_n`` are convex open sets in ``R^d``, the
simplicial complex of the code, ``Δ = {σ : U_σ ≠ ∅}``, is their nerve.  By the
nerve lemma every induced subcomplex ``Δ[W]`` is homotopy equivalent to the
union ``∪_{i∈W} U_i``, an open subset of ``R^d``, so its homology vanishes in
degrees ``≥ d`` (Wegner 1975).  Hence

    d ≥ L(Δ)  (the Leray number)  ≥  h(Δ) - 1,

where ``h(Δ)`` is the size of the largest minimal non-face ("empty simplex",
the Helly bound).  See ``docs/theory/embedding-dimension.md``.

With noise the raw code's complex is the full simplex, so it says nothing.
:func:`estimate_complex` builds the complex from co-activity *ratios*
``ν̂_σ = O_σ / Ê_σ``, where ``Ê_σ`` is the count expected if one neuron of σ
fired independently of the rest (averaged over the choice of that neuron),
with a three-way verdict per set: certified face, certified non-face, or
undetermined (too little data).  For pairs ``ν̂`` is the ratio ``κ̂`` that
:func:`significant_relations` uses; for larger sets the independence baseline
``T ∏ p̂_i`` of ``κ̂`` is the wrong scale (Remark E3 of the note).
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from .code import NeuralCode
from .noise import _poisson_cdf

Face = frozenset


# --------------------------------------------------------------------- homology
def _rank_gf2(rows: list[int]) -> int:
    """Rank over GF(2) of a matrix whose rows are Python ints used as bitsets."""
    pivots: dict[int, int] = {}  # leading bit -> row
    rank = 0
    for r in rows:
        while r:
            lead = r.bit_length() - 1
            if lead in pivots:
                r ^= pivots[lead]
            else:
                pivots[lead] = r
                rank += 1
                break
    return rank


def closure(faces) -> set[Face]:
    """All subsets of the given sets (the simplicial complex they generate), with ∅."""
    out: set[Face] = {frozenset()}
    for f in faces:
        f = frozenset(f)
        if f in out:
            continue
        s = sorted(f)
        for k in range(1, len(s) + 1):
            out.update(frozenset(c) for c in combinations(s, k))
    return out


def reduced_betti(faces, max_degree: int | None = None) -> dict[int, int]:
    """Reduced Betti numbers over GF(2) of a simplicial complex (a set of faces closed under subsets).

    Returns ``{i: b̃_i}`` for the degrees ``i <= max_degree`` with ``b̃_i > 0``
    (all degrees when ``max_degree`` is None; only faces of size ``<= max_degree + 2``
    are used).  The void complex ``{∅}`` has ``b̃_{-1} = 1``.
    """
    faces = set(faces) | {frozenset()}
    if max_degree is not None:
        faces = {f for f in faces if len(f) <= max_degree + 2}
    by_dim: dict[int, list[Face]] = {}
    for f in faces:
        by_dim.setdefault(len(f) - 1, []).append(f)
    top = max(by_dim)
    index = {d: {f: k for k, f in enumerate(fs)} for d, fs in by_dim.items()}
    # rank of boundary map ∂_d : C_d -> C_{d-1}, for d >= 0 (∂_0 is the augmentation)
    ranks = {}
    for d in range(0, top + 1):
        lower = index.get(d - 1, {})
        rows = []
        for f in by_dim.get(d, []):
            r = 0
            for v in f:
                r |= 1 << lower[f - {v}]
            rows.append(r)
        ranks[d] = _rank_gf2(rows)
    last = top if max_degree is None else min(top, max_degree)
    out = {}
    for d in range(-1, last + 1):
        b = len(by_dim.get(d, [])) - ranks.get(d, 0) - ranks.get(d + 1, 0)
        if b:
            out[d] = b
    return out


def link(faces: set[Face], sigma) -> set[Face]:
    """``lk(σ) = {τ : τ ∩ σ = ∅, τ ∪ σ ∈ Δ}``."""
    sigma = frozenset(sigma)
    return {f - sigma for f in faces if sigma <= f}


def induced(faces: set[Face], vertices) -> set[Face]:
    w = frozenset(vertices)
    return {f for f in faces if f <= w}


@dataclass
class LerayResult:
    leray: int  # Leray number found (a lower bound when capped or when links were restricted)
    witness_face: Face  # a face σ whose link has H̃_{leray-1} ≠ 0
    witness_betti: dict  # reduced Betti numbers of that link (degrees <= cap - 1)
    capped: bool = False  # True when leray == cap: the true value may be larger
    exact: bool = True  # False when only links of small faces were examined

    def __int__(self) -> int:
        return self.leray


def leray_number(faces, cap: int | None = None, max_link_of: int | None = None) -> LerayResult:
    r"""Leray number over GF(2), computed from links.

    Uses the criterion that ``Δ`` is d-Leray iff ``H̃_i(lk σ) = 0`` for every
    face ``σ`` (including ``∅``) and every ``i ≥ d`` (Kalai–Meshulam 2008,
    Prop. 3.1; checked against the definition by brute force in
    ``docs/theory/dimension_checks.py``).

    Every face with ``H̃_i(lk σ) ≠ 0`` is a certificate that ``L(Δ) ≥ i + 1``, so
    examining only some faces still gives a valid lower bound:

    * ``cap``: compute homology only in degrees ``< cap`` (needs only faces of
      size ``<= cap + 1``), returning ``min(L, cap)``;
    * ``max_link_of``: examine only links of faces with at most this many
      vertices (``exact`` is then False).

    Both keep large place-cell complexes (10^5 faces) tractable.
    """
    faces = set(faces) | {frozenset()}
    if cap is not None:
        faces = {f for f in faces if len(f) <= cap + 1 + (max_link_of or 0)} if max_link_of is not None else faces
    # links of the faces we examine, restricted to the skeleton we need
    links: dict[Face, set[Face]] = {}
    centers = [f for f in faces if max_link_of is None or len(f) <= max_link_of]
    if max_link_of is None and cap is None:
        for sigma in centers:
            links[sigma] = link(faces, sigma)
    else:
        links = {sigma: set() for sigma in centers}
        for f in faces:
            fl = sorted(f)
            for k in range(0, len(fl) + 1):
                if max_link_of is not None and k > max_link_of:
                    break
                for sub in combinations(fl, k):
                    sg = frozenset(sub)
                    rest = len(f) - k
                    if sg in links and (cap is None or rest <= cap + 1):
                        links[sg].add(f - sg)
    best = LerayResult(0, frozenset(), {}, exact=max_link_of is None)
    if faces == {frozenset()}:
        return best
    for sigma in sorted(links, key=len):
        lk = links[sigma]
        # H̃_i(lk) ≠ 0 needs an i-face (i+1 vertices), so skip links too small to beat the current best.
        if max(len(f) for f in lk) <= best.leray:
            continue
        b = reduced_betti(lk, None if cap is None else cap - 1)
        if not b:
            continue
        top = max(b)
        if top + 1 > best.leray:
            best = LerayResult(top + 1, sigma, b, exact=max_link_of is None)
        if cap is not None and best.leray >= cap:
            best.capped = True
            break
    return best


def leray_number_bruteforce(faces) -> int:
    """Leray number from the definition: max over vertex sets W of 1 + top degree of H̃(Δ[W]).  Exponential."""
    faces = set(faces) | {frozenset()}
    verts = sorted(set().union(*faces))
    best = 0
    for k in range(1, len(verts) + 1):
        for w in combinations(verts, k):
            b = reduced_betti(induced(faces, w))
            if b:
                best = max(best, max(b) + 1)
    return best


def minimal_nonfaces(faces) -> set[Face]:
    """Minimal sets (on the complex's vertices) that are not faces: σ ∉ Δ with every facet σ - {i} ∈ Δ."""
    faces = set(faces)
    verts = sorted(set().union(*faces)) if faces else []
    out = set()
    for f in faces:
        for v in verts:
            if v in f:
                continue
            g = f | {v}
            if g not in faces and all(g - {u} in faces for u in g):
                out.add(g)
    return out


def helly_bound(faces) -> int:
    """``max |σ| - 1`` over minimal non-faces σ (0 if the complex is a simplex)."""
    m = minimal_nonfaces(faces)
    return max((len(s) - 1 for s in m), default=0)


# ------------------------------------------------------------- estimation
@dataclass
class EstimatedComplex:
    """Co-activity complex estimated from a code with counts.

    ``faces`` is a simplicial complex: certified faces, plus (when
    ``undetermined_as_face``) undetermined candidates.
    """

    faces: set[Face]
    nonfaces: set[Face]  # certified minimal non-faces (ratio < r, significant)
    undetermined: set[Face]  # candidates the data cannot decide
    stats: dict = field(default_factory=dict)  # σ -> (observed, expected)
    params: dict = field(default_factory=dict)

    @property
    def dimension(self) -> int:
        return max(len(f) for f in self.faces) - 1

    def leray(self, cap: int | None = 4, max_link_of: int | None = 3) -> LerayResult:
        return leray_number(self.faces, cap, max_link_of)

    def helly(self) -> int:
        """Helly bound from certified non-faces whose facets are all faces."""
        return max((len(s) - 1 for s in self.nonfaces if all(s - {i} in self.faces for i in s)), default=0)

    def f_vector(self) -> list[int]:
        c = Counter(len(f) for f in self.faces if f)
        return [c[k] for k in range(1, max(c, default=0) + 1)]


def _upper_tail(k: int, mu: float) -> float:
    """P(Poisson(mu) >= k)."""
    if k <= 0:
        return 1.0
    return max(0.0, 1.0 - _poisson_cdf(k - 1, mu))


def estimate_complex(
    code: NeuralCode,
    max_ratio: float = 0.2,
    alpha: float = 1e-3,
    max_size: int | None = None,
    undetermined_as_face: bool = True,
    min_rate: float = 0.0,
    baseline: str = "facets",
) -> EstimatedComplex:
    r"""Estimate the simplicial complex of the receptive fields from a noisy code.

    For a set σ of neurons let ``O_σ`` be the number of observations in which
    all of σ is active, and ``Ê_σ`` a baseline count:

    * ``baseline="facets"`` (default): ``Ê_σ = (1/|σ|) Σ_{i∈σ} p̂_i O_{σ-i}``,
      the count expected if neuron i were independent of the others in σ,
      averaged over i.  The ratio is ``ν̂_σ = O_σ / Ê_σ``.
    * ``baseline="independent"``: ``Ê_σ = T ∏_{i∈σ} p̂_i`` (the ratio ``κ̂`` of
      :func:`significant_relations`).  Same as "facets" for pairs, but for larger
      sets every true face has a huge ratio and so do the non-faces next to it.

    Sets are visited level by level (as in Apriori); a set is a
    candidate when all its facets are faces, and then it is

    * a **certified non-face** if ``O_σ <= r Ê_σ`` and ``P(Pois(Ê_σ) <= O_σ) <= α``
      (for pairs, exactly the acceptance rule of :func:`significant_relations`
      for the relation ``x_i x_j``);
    * a **certified face** if ``O_σ > r Ê_σ`` and ``P(Pois(r Ê_σ) >= O_σ) <= α``;
    * **undetermined** otherwise.

    Singletons are faces when the neuron is ever active (``κ_i = 1``).
    ``min_rate`` drops neurons active in fewer than that fraction of observations.
    Consistency (Theorem E1 of the note): under the observation model M1 the
    output converges to the population complex ``Δ_r = {σ : ν_ρ > r ∀ ρ ⊆ σ}``.
    
    """
    T = code.total
    if T == 0:
        raise ValueError("code has no observations")
    r = max_ratio
    words = [(sorted(w), k) for w, k in code.counts.items() if w]
    p = np.zeros(code.n)
    for w, k in words:
        p[w] += k
    p /= T
    verts = [i for i in range(code.n) if p[i] > 0 and p[i] >= min_rate]
    vset = set(verts)
    words = [([i for i in w if i in vset], k) for w, k in words]

    if baseline not in ("facets", "independent"):
        raise ValueError("baseline must be 'facets' or 'independent'")
    faces: set[Face] = {frozenset()} | {frozenset([i]) for i in verts}
    nonfaces: set[Face] = set()
    undetermined: set[Face] = set()
    stats: dict = {}
    count = {frozenset([i]): p[i] * T for i in verts}  # O_σ for every face seen so far
    level = [frozenset([i]) for i in verts]
    size = 1
    while level and (max_size is None or size < max_size):
        size += 1
        # candidates of this size: unions of two current-level faces sharing size-2 elements, all facets faces
        cur = sorted(tuple(sorted(f)) for f in level)
        cands = set()
        by_prefix: dict = {}
        for f in cur:
            by_prefix.setdefault(f[:-1], []).append(f[-1])
        for pre, lasts in by_prefix.items():
            for a, b in combinations(sorted(lasts), 2):
                c = frozenset((*pre, a, b))
                if all(c - {i} in faces for i in c):
                    cands.add(c)
        if not cands:
            break
        obs: Counter = Counter()
        for w, k in words:
            if len(w) < size:
                continue
            if math.comb(len(w), size) <= 4 * len(cands):
                for c in combinations(w, size):
                    fc = frozenset(c)
                    if fc in cands:
                        obs[fc] += k
            else:
                ws = set(w)
                for c in cands:
                    if c <= ws:
                        obs[c] += k
        new_level = []
        for c in cands:
            o = obs.get(c, 0)
            if baseline == "facets":
                e = sum(p[i] * count[c - {i}] for i in c) / len(c)
            else:
                e = T * float(np.prod(p[list(c)]))
            stats[c] = (o, e)
            count[c] = o
            if e > 0 and o <= r * e and _poisson_cdf(o, e) <= alpha:
                nonfaces.add(c)
            elif o > r * e and _upper_tail(o, r * e) <= alpha:
                faces.add(c)
                new_level.append(c)
            else:
                undetermined.add(c)
                if undetermined_as_face:
                    faces.add(c)
                    new_level.append(c)
        level = new_level
    params = dict(
        max_ratio=max_ratio, alpha=alpha, max_size=max_size, undetermined_as_face=undetermined_as_face, baseline=baseline
    )
    return EstimatedComplex(faces, nonfaces, undetermined, stats, params)


@dataclass
class DimensionReport:
    max_ratio: float
    leray: int
    helly: int
    n_faces: int
    n_undetermined: int
    leray_if_undetermined_dropped: int
    witness: list

    def as_dict(self) -> dict:
        return dict(self.__dict__)


def dimension_lower_bound(
    code: NeuralCode,
    max_ratios=(0.1, 0.2, 0.3, 0.5),
    alpha: float = 1e-3,
    max_size: int | None = None,
    min_rate: float = 0.0,
    baseline: str = "facets",
    cap: int | None = 4,
    max_link_of: int | None = 3,
) -> list[DimensionReport]:
    """Leray and Helly lower bounds on the embedding dimension, for several thresholds ``r``.

    A bound that holds across the grid of ``r`` is the one to report: small
    atoms (tiny overlaps of several fields) can push a single ``r`` above the
    true dimension (Proposition E4 of the note).  ``leray_if_undetermined_dropped``
    recomputes the Leray number treating undetermined sets as non-faces; when
    it differs from ``leray`` the data cannot settle the bound.
    """
    out = []
    for r in max_ratios:
        est = estimate_complex(code, r, alpha, max_size, True, min_rate, baseline)
        lr = est.leray(cap, max_link_of)
        if est.undetermined:
            est2 = estimate_complex(code, r, alpha, max_size, False, min_rate, baseline)
            l2 = est2.leray(cap, max_link_of).leray
        else:
            l2 = lr.leray
        wit = [code.labels[i] for i in sorted(lr.witness_face)]
        out.append(DimensionReport(r, lr.leray, est.helly(), len(est.faces) - 1, len(est.undetermined), l2, wit))
    return out
