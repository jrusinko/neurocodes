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
import warnings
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
class Witness:
    """An induced subcomplex ``Δ[W]`` with known homology, every set of which was decided by a test."""

    kind: str  # "empty simplex", "chordless cycle" or "octahedron"
    vertices: tuple
    bound: int  # the witness shows L(Δ) >= bound, hence embedding dimension >= bound

    def describe(self, labels=None) -> str:
        names = [labels[i] if labels is not None else i for i in self.vertices]
        return f"{self.kind} on {names}: dimension >= {self.bound}"


@dataclass
class EstimatedComplex:
    """Co-activity complex estimated from a code with counts.

    ``faces`` is a simplicial complex: certified faces, plus (when
    ``undetermined_as_face``) undetermined candidates.  ``certified`` holds the
    faces that passed the face test (and the vertices).
    """

    faces: set[Face]
    nonfaces: set[Face]  # certified minimal non-faces (ratio < r, significant)
    undetermined: set[Face]  # candidates the data cannot decide
    stats: dict = field(default_factory=dict)  # σ -> (observed, expected)
    params: dict = field(default_factory=dict)
    certified: set[Face] = field(default_factory=set)

    @property
    def simplicial_dimension(self) -> int:
        """Largest face size minus one (the *simplicial dimension*, DN3 of ``docs/theory/dimension-notions.md``).

        Not an embedding dimension: for that, use :func:`dimension_lower_bound`.
        """
        return max(len(f) for f in self.faces) - 1

    @property
    def dimension(self) -> int:
        """Deprecated alias of :attr:`simplicial_dimension` (removed in 0.4)."""
        warnings.warn(
            "EstimatedComplex.dimension is deprecated; use simplicial_dimension (it is not an embedding dimension)",
            DeprecationWarning,
            stacklevel=2,
        )
        return self.simplicial_dimension

    def leray(self, cap: int | None = 4, max_link_of: int | None = 3) -> LerayResult:
        """Leray number of ``faces`` (fragile: one misjudged set can create a high-dimensional sphere)."""
        return leray_number(self.faces, cap, max_link_of)

    def helly(self) -> int:
        """Helly bound from certified non-faces whose facets are all certified faces."""
        return max((w.bound for w in self.witnesses(max_cycle=0, octahedra=False)), default=0)

    def f_vector(self) -> list[int]:
        c = Counter(len(f) for f in self.faces if f)
        return [c[k] for k in range(1, max(c, default=0) + 1)]

    def witnesses(self, max_cycle: int = 6, octahedra: bool = True, limit: int = 1000) -> list[Witness]:
        r"""Small induced subcomplexes, decided entirely by tests, that bound the dimension from below.

        * **empty simplex**: a certified non-face σ all of whose facets are
          certified faces; ``Δ[σ]`` is a (|σ|-2)-sphere, so ``L >= |σ| - 1``
          (the Helly bound).
        * **chordless cycle** ``v_1 … v_k`` (4 <= k <= ``max_cycle``): consecutive
          pairs certified faces, all other pairs certified non-faces.  ``Δ[W]``
          is a circle, so ``L >= 2``.  Impossible for intervals on a line.
        * **octahedron**: six vertices in three certified non-face pairs, all
          other pairs and all eight triangles certified faces.  ``Δ[W]`` is a
          2-sphere, so ``L >= 3``.

        Unlike :meth:`leray`, a witness only uses sets that were decided, so
        undetermined sets cannot create it.
        """
        cert = self.certified
        out: list[Witness] = []
        for sg in self.nonfaces:
            if len(sg) >= 3 and all(sg - {i} in cert for i in sg):
                out.append(Witness("empty simplex", tuple(sorted(sg)), len(sg) - 1))
        nonedge = {f for f in self.nonfaces if len(f) == 2}
        adj: dict[int, set[int]] = {}
        for f in cert:
            if len(f) == 2:
                u, v = tuple(f)
                adj.setdefault(u, set()).add(v)
                adj.setdefault(v, set()).add(u)

        def nonadj(u, v):
            return frozenset((u, v)) in nonedge

        n_cycles = 0
        if max_cycle >= 4:
            seen = set()
            for start in sorted(adj):
                # induced paths start < ... with all internal vertices > start, closed back to start
                stack = [(start, [start])]
                while stack and n_cycles < limit:
                    v, path = stack.pop()
                    for w in adj[v]:
                        if w <= start or w in path:
                            continue
                        # w must be non-adjacent (certified) to every path vertex except v (and possibly start)
                        inner = path[1:-1]
                        if not all(nonadj(w, u) for u in inner):
                            continue
                        newp = path + [w]
                        k = len(newp)
                        if k >= 4 and start in adj[w]:
                            key = frozenset(newp)
                            if key not in seen:
                                seen.add(key)
                                out.append(Witness("chordless cycle", tuple(newp), 2))
                                n_cycles += 1
                            continue
                        if k < max_cycle and (k < 3 or nonadj(w, start)):
                            stack.append((w, newp))
        if octahedra:
            pairs = sorted(tuple(sorted(f)) for f in nonedge)
            pair_set = set(pairs)
            found = 0
            for a, b in pairs:
                common = adj.get(a, set()) & adj.get(b, set())
                for c, d in pairs:
                    if (c, d) <= (a, b) or c not in common or d not in common:
                        continue
                    common2 = common & adj.get(c, set()) & adj.get(d, set())
                    for e in common2:
                        for f in common2:
                            if e < f and (e, f) in pair_set and (e, f) > (c, d):
                                tris = [frozenset((x, y, z)) for x in (a, b) for y in (c, d) for z in (e, f)]
                                if all(t in cert for t in tris):
                                    out.append(Witness("octahedron", (a, b, c, d, e, f), 3))
                                    found += 1
                    if found >= limit:
                        break
        return out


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
    certified: set[Face] = {frozenset()} | {frozenset([i]) for i in verts}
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
                certified.add(c)
                new_level.append(c)
            else:
                undetermined.add(c)
                if undetermined_as_face:
                    faces.add(c)
                    new_level.append(c)
        level = new_level
    params = dict(
        max_ratio=max_ratio,
        alpha=alpha,
        max_size=max_size,
        undetermined_as_face=undetermined_as_face,
        baseline=baseline,
    )
    return EstimatedComplex(faces, nonfaces, undetermined, stats, params, certified)


def _count(code: NeuralCode, sigma: frozenset) -> int:
    return sum(k for w, k in code.counts.items() if sigma <= w)


def classify_set(code: NeuralCode, sigma, max_ratio: float = 0.2, alpha: float = 1e-3, baseline: str = "facets") -> str:
    """Verdict of the tests of :func:`estimate_complex` for one set: "face", "nonface" or "undetermined"."""
    sigma = frozenset(sigma)
    T = code.total
    if len(sigma) < 2:
        return "face" if _count(code, sigma) > 0 else "undetermined"
    o = _count(code, sigma)
    p = {i: _count(code, frozenset([i])) / T for i in sigma}
    if baseline == "facets":
        e = sum(p[i] * _count(code, sigma - {i}) for i in sigma) / len(sigma)
    else:
        e = T * float(np.prod(list(p.values())))
    if e > 0 and o <= max_ratio * e and _poisson_cdf(o, e) <= alpha:
        return "nonface"
    if o > max_ratio * e and _upper_tail(o, max_ratio * e) <= alpha:
        return "face"
    return "undetermined"


def witness_tests(w: Witness) -> list[tuple[frozenset, str]]:
    """The sets a witness relies on, with the verdict each must get."""
    v = w.vertices
    if w.kind == "empty simplex":
        sg = frozenset(v)
        return [(sg, "nonface")] + [(sg - {i}, "face") for i in sg]
    if w.kind == "chordless cycle":
        k = len(v)
        out = []
        for a in range(k):
            for b in range(a + 1, k):
                adj = b == a + 1 or (a == 0 and b == k - 1)
                out.append((frozenset((v[a], v[b])), "face" if adj else "nonface"))
        return out
    if w.kind == "octahedron":
        pairs = [(v[0], v[1]), (v[2], v[3]), (v[4], v[5])]
        out = [(frozenset(pr), "nonface") for pr in pairs]
        for a, b in combinations(pairs, 2):
            out += [(frozenset((x, y)), "face") for x in a for y in b]
        out += [(frozenset((x, y, z)), "face") for x in pairs[0] for y in pairs[1] for z in pairs[2]]
        return out
    raise ValueError(w.kind)


def _evidence(est: EstimatedComplex, w: Witness, r: float) -> float:
    """Strength of a witness on the search data: the smallest -log p-value among its tests."""
    worst = math.inf
    for sg, want in witness_tests(w):
        o, e = est.stats.get(sg, (None, None))
        if o is None:
            return 0.0
        pv = _poisson_cdf(o, e) if want == "nonface" else _upper_tail(o, r * e)
        worst = min(worst, -math.log(max(pv, 1e-300)))
    return worst


def verify_witness(w: Witness, holdout: NeuralCode, max_ratio: float, alpha: float, baseline: str = "facets") -> bool:
    """True if every set of the witness gets the required verdict on held-out data."""
    return all(classify_set(holdout, s, max_ratio, alpha, baseline) == want for s, want in witness_tests(w))


def verify_witness_calibrated(
    w: Witness, B: np.ndarray, max_ratio: float, alpha: float, spacing: int, rng=None
) -> bool:
    """Held-out confirmation whose tests stay valid for autocorrelated, stationary activity.

    ``B`` is the held-out (bins x neurons) 0/1 matrix; ``alpha`` is the level of
    each set's test.

    * **Non-faces** need ``O <= r Ê`` on all bins, and either W1's thinned
      exact conditional p-value (every ``spacing``-th bin, Fisher's exact test
      for pairs; calibration note Theorems 11 and 15) or its circular-shift
      p-value (Theorem 12) at most ``alpha/2``.  The null is "the cells fire
      independently", as in W1's acceptance rule.
    * **Faces** need a lower confidence bound on ``q_σ`` above ``r`` times an
      upper confidence bound on ``e_σ = mean_i p_i q_{σ-i}`` (KL bounds valid for
      ``(spacing-1)``-dependent bins, margin note Lemma B, via
      :func:`neurocodes.convexity.binomial_lower`), the levels split by a union
      bound.  This certifies ``ν_σ > r`` without thinning away the data.
    """
    from .calibrated import shift_p, thinned_p
    from .convexity import binomial_lower, binomial_upper

    B = np.asarray(B).astype(bool)
    T = len(B)
    full = NeuralCode.from_binary_matrix(B)
    for sg, want in witness_tests(w):
        sg = frozenset(sg)
        o = _count(full, sg)
        if want == "face":
            k = len(sg)
            a = alpha / (1 + 2 * k)  # one lower bound and 2k upper bounds
            q_lo = binomial_lower(o, T, a, block=spacing)
            e_up = (
                sum(
                    binomial_upper(_count(full, frozenset([i])), T, a, block=spacing)
                    * binomial_upper(_count(full, sg - {i}), T, a, block=spacing)
                    for i in sg
                )
                / k
            )
            if not q_lo > max_ratio * e_up:
                return False
        else:
            p = {i: _count(full, frozenset([i])) / T for i in sg}
            e = sum(p[i] * _count(full, sg - {i}) for i in sg) / len(sg)
            if not (e > 0 and o <= max_ratio * e):
                return False
            pt = thinned_p(B, sorted(sg), [], spacing)[0]
            if pt > alpha / 2 and shift_p(B, sorted(sg), [], rng=rng) > alpha / 2:
                return False
    return True


@dataclass
class DimensionReport:
    max_ratio: float
    bound: int  # max over decided witnesses: the reported lower bound
    helly: int
    n_chordless_cycles: int
    n_octahedra: int
    leray: int  # Leray number of the estimated complex (undetermined filled in), capped
    leray_if_undetermined_dropped: int
    n_faces: int
    n_undetermined: int
    examples: list

    def as_dict(self) -> dict:
        return dict(self.__dict__)


def _link_graph(est: EstimatedComplex, i: int) -> dict[int, set[int]]:
    nb = sorted(j for f in est.certified if len(f) == 2 and i in f for j in f if j != i)
    adj: dict[int, set[int]] = {j: set() for j in nb}
    for a, j in enumerate(nb):
        for k in nb[a + 1 :]:
            if frozenset((i, j, k)) in est.certified:
                adj[j].add(k)
                adj[k].add(j)
    return adj


def _components(adj: dict[int, set[int]], removed=frozenset()) -> list[frozenset]:
    comps, seen = [], set(removed)
    for j in adj:
        if j in seen:
            continue
        stack, comp = [j], {j}
        seen.add(j)
        while stack:
            for k in adj[stack.pop()]:
                if k not in seen:
                    seen.add(k)
                    comp.add(k)
                    stack.append(k)
        comps.append(frozenset(comp))
    return sorted(comps, key=lambda c: (-len(c), sorted(c)))


def link_components(est: EstimatedComplex, i: int, removed=frozenset()) -> list[frozenset]:
    """Connected components of the link graph of vertex ``i`` (Lemma E7), largest first.

    The vertices are the certified neighbours of ``i`` (``{i, j}`` a certified
    face), minus ``removed``; ``j`` and ``k`` are joined when ``{i, j, k}`` is
    a certified face, so ``est`` must have been estimated with ``max_size`` of
    at least 3.  This is the 1-skeleton of the link of ``i``.  If ``U_i`` is
    one convex field and the part of it that the other fields cover is
    connected, the population version of this graph is connected.
    """
    return _components(_link_graph(est, i), frozenset(removed))


@dataclass
class LinkSplit:
    """Evidence that a cell's link falls apart: the groups left after removing ``cut``."""

    cell: int
    cut: frozenset  # neighbours removed (cells that bridge the groups; often multi-field cells themselves)
    groups: list[frozenset]  # components with at least ``min_component`` neighbours, largest first


def multi_field_cells(
    code: NeuralCode | EstimatedComplex,
    max_ratio: float = 0.3,
    alpha: float = 1e-3,
    min_component: int = 3,
    max_cut: int = 1,
    min_rate: float = 0.0,
    rounds: int = 1,
) -> dict[int, LinkSplit]:
    """Spikes-only screen for cells with several fields: the link splits after removing <= ``max_cut`` neighbours.

    Lemma E7 of the theory note: one convex field that the other fields
    cover has a connected link, while a cell with two separated fields has one
    neighbour group per field, and the groups do not co-fire.  Other cells with
    two fields can bridge the groups, so the screen removes up to ``max_cut``
    neighbours (every subset of that size is tried) and flags the cell when two
    or more components of at least ``min_component`` neighbours remain.  A
    flag means "several fields, or a thin spot in how the recorded cells cover
    this field".  Removing a flagged cell from the code can only remove
    witnesses that pass through it.  With ``rounds > 1`` the cells flagged so
    far are removed from every link and the screen is repeated, since flagged
    cells are often the bridges that kept other links connected.  Returns
    ``{cell: LinkSplit}`` with column indices of the code.
    """
    from itertools import combinations

    est = code if isinstance(code, EstimatedComplex) else estimate_complex(code, max_ratio, alpha, 3, True, min_rate)
    verts = sorted({v for f in est.faces if len(f) == 1 for v in f})
    graphs = {i: _link_graph(est, i) for i in verts}
    out: dict[int, LinkSplit] = {}
    for _ in range(max(1, rounds)):
        gone = frozenset(out)
        new = {}
        for i in verts:
            if i in out:
                continue
            adj = {j: nb - gone for j, nb in graphs[i].items() if j not in gone}
            if len(adj) < 2 * min_component:
                continue
            found = None
            for c in range(max_cut + 1):
                for cut in combinations(sorted(adj), c):
                    big = [g for g in _components(adj, frozenset(cut)) if len(g) >= min_component]
                    if len(big) >= 2:
                        found = LinkSplit(i, frozenset(cut), big)
                        break
                if found:
                    break
            if found:
                new[i] = found
        if not new:
            break
        out.update(new)
    return out


def link_conductance(B: np.ndarray, i: int, min_partner: float = 0.05) -> tuple[float, list[frozenset]]:
    """A graded version of the link test: how cleanly cell ``i``'s co-active partners split in two.

    Among the bins where ``i`` is active, the partners are the cells active in
    at least ``min_partner`` of them.  Partners ``j`` and ``k`` are joined with
    weight ``O_ijk / sqrt(O_ij O_ik)`` (how often they fire together while
    ``i`` fires, normalized).  The score is the smallest conductance (cut weight
    over the smaller side's volume) among the sweep cuts of the second
    eigenvector of the normalized Laplacian, with at least two partners on each
    side, so it lies in ``[0, 1]``; 0 means the partners form two groups that
    never fire together while ``i`` fires (a disconnected weighted link,
    Lemma E7).  Returns ``(score, [side, other side])`` with column indices;
    ``(1.0, [])`` when ``i`` has fewer than six partners.

    Heuristic: unlike :func:`multi_field_cells` it has no threshold that a
    proof backs.  On DANDI 000552 it ranks cells with several fields on the
    rate map lower than single-field cells (results page), but not cleanly.
    """
    B = np.asarray(B).astype(bool)
    Ai = B[B[:, i]]
    if len(Ai) == 0:
        return 1.0, []
    part = Ai.mean(0)
    part[i] = 0.0
    nb = np.flatnonzero(part >= min_partner)
    if len(nb) < 6:
        return 1.0, []
    X = Ai[:, nb].astype(float)
    C = X.T @ X
    W = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
    np.fill_diagonal(W, 0.0)
    deg = W.sum(1)
    if np.any(deg <= 0):  # an isolated partner: the link is disconnected
        iso = frozenset(int(nb[k]) for k in np.flatnonzero(deg <= 0))
        return 0.0, [frozenset(int(j) for j in nb) - iso, iso]
    Lap = np.eye(len(nb)) - W / np.sqrt(np.outer(deg, deg))
    try:
        _, vecs = np.linalg.eigh(Lap)
    except np.linalg.LinAlgError:
        return 1.0, []
    order = np.argsort(vecs[:, 1] / np.sqrt(deg))
    best, side = 1.0, None
    for m in range(2, len(nb) - 1):
        S = np.zeros(len(nb), dtype=bool)
        S[order[:m]] = True
        vol = min(deg[S].sum(), deg[~S].sum())
        phi = W[S][:, ~S].sum() / vol if vol > 0 else 1.0
        if phi < best:
            best, side = float(phi), S.copy()
    if side is None:
        return 1.0, []
    return best, [frozenset(int(j) for j in nb[side]), frozenset(int(j) for j in nb[~side])]


def dimension_lower_bound(
    code: NeuralCode,
    max_ratios=(0.1, 0.2, 0.3, 0.5),
    alpha: float = 1e-3,
    max_size: int | None = 4,
    min_rate: float = 0.0,
    baseline: str = "facets",
    max_cycle: int = 6,
    leray: bool = False,
    cap: int | None = 4,
    max_link_of: int | None = 3,
    holdout: NeuralCode | np.ndarray | None = None,
    max_verify: int = 20,
    holdout_alpha: float | None = None,
    holdout_spacing: int | None = None,
) -> list[DimensionReport]:
    """Lower bounds on the embedding dimension of convex receptive fields, for several thresholds ``r``.

    ``bound`` is the largest bound among *decided witnesses* (empty simplices,
    chordless cycles, octahedra; see :meth:`EstimatedComplex.witnesses`).  It
    is the number to report.  ``leray`` is the Leray number of the whole
    estimated complex, computed twice (undetermined sets as faces, and as
    non-faces); it is an upper reference only, because a single misjudged set
    can create a high-dimensional sphere (Section E5 of the note).  A bound
    that holds across the grid of ``r`` is more trustworthy than one at a
    single ``r`` (small atoms, Proposition E4).

    ``max_size`` limits the sets tested; witnesses of bound <= 3 use sets of
    at most 4 neurons, and with sparse firing larger sets are mostly
    untestable anyway.  ``leray=True`` adds the whole-complex Leray number
    (expensive, and only meaningful with ``max_size=None``).

    ``holdout``: a second code on the same neurons from separate (held-out)
    bins, e.g. from :func:`split_code`.  Witnesses are then *found* on ``code``
    and *confirmed* on ``holdout``: for each bound level, the ``max_verify``
    witnesses with the strongest evidence on ``code`` are re-tested, each test
    at level ``alpha / (number of tests at that level)``, and only confirmed
    witnesses count.  This removes the selection bias of searching many
    candidate witnesses on the same data; with independent bins, a false
    witness at a given level survives with probability at most ``alpha``
    (``holdout_alpha`` if given).

    ``holdout`` may instead be the held-out (bins x neurons) 0/1 matrix (in the
    column order of ``code``).  Witnesses are then confirmed with tests that
    stay valid for autocorrelated activity (:func:`verify_witness_calibrated`):
    thinned face tests with spacing ``holdout_spacing`` (default: the median
    autocorrelation time of the cells) and circular-shift tests for non-faces.
    """
    out = []
    for r in max_ratios:
        est = estimate_complex(code, r, alpha, max_size, True, min_rate, baseline)
        wit = est.witnesses(max_cycle=max_cycle)
        if holdout is not None and not isinstance(holdout, NeuralCode):
            from .calibrated import autocorrelation_times

            spacing = holdout_spacing or max(1, int(np.median(autocorrelation_times(np.asarray(holdout, float)))))
        if holdout is not None:
            confirmed = []
            for b in sorted({w.bound for w in wit}, reverse=True):
                level = sorted((w for w in wit if w.bound == b), key=lambda w: -_evidence(est, w, r))[:max_verify]
                n_tests = max(1, sum(len(witness_tests(w)) for w in level))  # Bonferroni within the level
                a_level = (alpha if holdout_alpha is None else holdout_alpha) / n_tests
                if isinstance(holdout, NeuralCode):
                    confirmed += [w for w in level if verify_witness(w, holdout, r, a_level, baseline)]
                else:
                    confirmed += [w for w in level if verify_witness_calibrated(w, holdout, r, a_level, spacing, rng=0)]
            wit = confirmed
        helly = max((w.bound for w in wit if w.kind == "empty simplex"), default=0)
        # a certified non-face pair is two disjoint fields: Δ[{i,j}] is two points, so L >= 1
        bound = max([int(any(len(f) == 2 for f in est.nonfaces))] + [w.bound for w in wit])
        l1 = l2 = -1
        if leray:
            l1 = est.leray(cap, max_link_of).leray
            l2 = l1
            if est.undetermined:
                l2 = estimate_complex(code, r, alpha, max_size, False, min_rate, baseline).leray(cap, max_link_of).leray
        top = sorted(wit, key=lambda w: -w.bound)[:3]
        out.append(
            DimensionReport(
                r,
                bound,
                helly,
                sum(w.kind == "chordless cycle" for w in wit),
                sum(w.kind == "octahedron" for w in wit),
                l1,
                l2,
                len(est.faces) - 1,
                len(est.undetermined),
                [w.describe(code.labels) for w in top],
            )
        )
    return out


def split_code(
    B: np.ndarray,
    fraction: float = 0.5,
    gap: int = 0,
    labels=None,
    block: int | None = None,
    spacing: int = 1,
    holdout_matrix: bool = False,
) -> tuple[NeuralCode, NeuralCode | np.ndarray]:
    """Split a (bins x neurons) 0/1 matrix in time into a search part and a holdout part.

    Without ``block``: the first ``fraction`` of the bins is for finding
    witnesses, the rest (after dropping ``gap`` bins, at least the episode
    length) for confirming them.  With ``block``: consecutive blocks of
    ``block`` bins alternate between the parts (the first ``gap`` bins of each
    block are dropped), which keeps slow drift of the fields out of the
    comparison.

    ``spacing``: keep only every ``spacing``-th bin of the holdout part.  With
    spacing beyond the cells' autocorrelation time
    (:func:`neurocodes.calibrated.autocorrelation_times`), the holdout's Poisson
    tests are valid for (spacing-1)-dependent activity (calibration note,
    Theorems 10–11), at the cost of fewer bins.

    ``holdout_matrix``: return the holdout part as a 0/1 matrix (for the
    calibrated confirmation of :func:`dimension_lower_bound`) instead of a code.
    """
    B = np.asarray(B).astype(bool)
    idx = np.arange(len(B))
    if block is None:
        cut = int(round(fraction * len(B)))
        if not 0 < cut < len(B) - gap:
            raise ValueError("both parts must be nonempty")
        a = idx < cut
        b = idx >= cut + gap
        b &= (idx - (cut + gap)) % spacing == 0
    else:
        k, pos = idx // block, idx % block
        keep = pos >= gap
        a, b = keep & (k % 2 == 0), keep & (k % 2 == 1) & ((pos - gap) % spacing == 0)
    if not a.any() or not b.any():
        raise ValueError("both parts must be nonempty")
    hold = B[b] if holdout_matrix else NeuralCode.from_binary_matrix(B[b], labels)
    return NeuralCode.from_binary_matrix(B[a], labels), hold


# ------------------------------------------------------------- pooled evidence
def _face_p(o: int, T: int, ps: list[tuple[int, int]], r: float, spacing: int) -> float:
    """Smallest level at which the block KL bounds certify ``ν > r`` (bisection on a log scale).

    ``ps`` lists, for each i in σ, (count of i, count of σ - i).
    """
    from .convexity import binomial_lower, binomial_upper

    k = len(ps)

    def ok(a):
        b = a / (1 + 2 * k)
        e_up = sum(binomial_upper(ci, T, b, spacing) * binomial_upper(cr, T, b, spacing) for ci, cr in ps) / k
        return binomial_lower(o, T, b, spacing) > r * e_up

    if not ok(1.0 - 1e-12):
        return 1.0
    lo, hi = -300.0, 0.0  # log10 levels: ok(10**hi) true
    for _ in range(60):
        mid = (lo + hi) / 2
        if ok(10**mid):
            hi = mid
        else:
            lo = mid
    return float(10**hi)


def _block_sums(x: np.ndarray, L: int) -> np.ndarray:
    """Circular sums ``x[j] + ... + x[j+L-1]`` for every start j."""
    c = np.concatenate([[0.0], np.cumsum(np.concatenate([x, x[: L - 1]]).astype(float))])
    return c[L : L + len(x)] - c[: len(x)]


def _face_p_bootstrap(B: np.ndarray, sg: frozenset, r: float, block_len: int, n_boot: int = 9999, rng=0) -> float:
    """Circular block bootstrap p-value for ``ν_σ <= r`` (null) against ``ν_σ > r``.

    Resamples blocks of ``block_len`` bins (longer than the cells'
    autocorrelation time), recomputes the facet-baseline ratio, and returns
    ``(1 + #{ν* <= r}) / (n_boot + 1)``. Asymptotically valid for stationary
    mixing activity (Künsch 1989); not a finite-sample guarantee, unlike the
    KL bounds of :func:`_face_p`, which have far less power.
    """
    rng = np.random.default_rng(rng)
    T = len(B)
    L = max(1, min(block_len, T))
    s = sorted(sg)
    allv = B[:, s].all(1)
    rows = [(B[:, i], B[:, [j for j in s if j != i]].all(1)) for i in s]
    sums = [_block_sums(allv, L)] + [v for a, b in rows for v in (_block_sums(a, L), _block_sums(b, L))]
    nb = -(-T // L)
    starts = rng.integers(0, T, size=(n_boot, nb))
    tt = nb * L
    o = sums[0][starts].sum(1)
    e = np.zeros(n_boot)
    for k in range(len(s)):
        e += (sums[1 + 2 * k][starts].sum(1) / tt) * sums[2 + 2 * k][starts].sum(1)
    e /= len(s)
    nu = np.where(e > 0, o / np.maximum(e, 1e-300), 0.0)
    return float((1 + np.sum(nu <= r)) / (n_boot + 1))


def _face_e_value(
    B: np.ndarray, sg: frozenset, r: float, spacing: int, lag: int | None = None, c: float = 0.95, n_grid: int = 64
) -> float:
    r"""Finite-sample p-value for ``ν_σ <= r`` from an averaged betting e-value (theory note, Proposition E6).

    Assumes the bins of the cells in ``σ`` are stationary and
    ``(spacing-1)``-dependent *jointly* (patterns ``spacing`` or more bins
    apart are independent), with lag ``D = lag`` (default ``spacing``,
    at least ``spacing``).  With ``k = |σ|``, ``X_i`` cell i's activity and
    ``Y_i`` the indicator that ``σ - i`` is all active, the statistic

    .. math:: Z_t = \tfrac12\bigl(1_σ(t) + 1_σ(t+D)\bigr)
              - \tfrac{r}{2k}\sum_{i∈σ}\bigl(X_i(t)Y_i(t+D) + X_i(t+D)Y_i(t)\bigr)

    lies in ``[-r, 1]`` and has mean ``q_σ - r e_σ``, which is ``<= 0`` under
    the null.  Along each residue class ``t ≡ j (mod D + spacing)`` the product
    ``E_j = ∏ (1 + λ_t Z_t)`` is an e-value, because ``λ_t ∈ [0, c/r]`` is
    chosen from the bins up to ``t - spacing`` only (the bet that would have
    grown most on every ``Z_u`` complete by then, plus two mean-zero pseudo
    observations), and those bins are independent of ``(t, t + D)``.  The
    average of the ``E_j`` is an e-value whatever their dependence, so
    ``min(1, 1 / mean_j E_j)`` is a valid p-value (Markov's inequality).

    Compared with the KL bounds of :func:`_face_p` there is no union bound over
    ``1 + 2k`` intervals, no product of two upper bounds and no
    ``ln(spacing)`` penalty, and the bet adapts to how sparse the firing is.
    The lag is the price: cross-dependence between cells at lag ``D`` biases
    ``Z`` (see :func:`lagged_independence_ratio`).
    """
    B = np.asarray(B).astype(bool)
    T = len(B)
    S = max(1, int(spacing))
    D = max(S, int(lag or S))
    s = sorted(sg)
    k = len(s)
    if k < 2 or T <= 2 * (D + S) or not 0 < r:
        return 1.0
    ind = B[:, s].all(1).astype(np.int64)
    a, b = slice(0, T - D), slice(D, T)
    i2 = ind[a] + ind[b]  # 0, 1 or 2
    m = np.zeros(T - D, dtype=np.int64)  # 0 .. 2k
    for i in s:
        x = B[:, i].astype(np.int64)
        y = B[:, [j for j in s if j != i]].all(1).astype(np.int64)
        m += x[a] * y[b] + x[b] * y[a]
    width = 2 * k + 1
    code = i2 * width + m
    vals = np.array([0.5 * (v // width) - (r / (2 * k)) * (v % width) for v in range(3 * width)])
    Z = vals[code]
    N = len(Z)
    grid = np.linspace(0.0, c / r, n_grid)
    log_growth = np.log1p(np.outer(vals, grid))  # value x bet
    prior = np.zeros(3 * width)
    prior[2 * width] = 2 * r / (1 + r)  # Z = +1
    prior[2 * k] = 2 / (1 + r)  # Z = -r; the two pseudo observations have mean 0
    counts = np.zeros((N + 1, 3 * width))
    np.add.at(counts, (np.arange(1, N + 1), code), 1.0)
    counts = np.cumsum(counts, axis=0)  # counts[n]: values of Z_0 .. Z_{n-1}
    usable = np.clip(np.arange(N) - D - S + 1, 0, N)  # Z_u with u + D <= t - S
    lam = grid[np.argmax((counts[usable] + prior) @ log_growth, axis=1)]
    logf = np.log1p(lam * Z)
    g = D + S
    logE = np.array([logf[j::g].sum() for j in range(min(g, N))])
    top = logE.max()
    log_mean = top + math.log(np.exp(logE - top).mean())
    return float(min(1.0, math.exp(-log_mean)))


def lagged_independence_ratio(B: np.ndarray, sg: frozenset, lag: int) -> float:
    """Diagnostic for :func:`_face_e_value`: ``mean_i E[X_i(t) Y_i(t+D)] / mean_i p_i q_{σ-i}`` (estimated).

    Near 1 when cells in σ are independent at lag ``D``.  Below 1, the lagged
    products underestimate ``e_σ`` and the e-value test is anti-conservative,
    as if ``r`` were multiplied by this ratio; above 1 it is conservative.
    """
    B = np.asarray(B).astype(bool)
    T = len(B)
    D = int(lag)
    s = sorted(sg)
    num = den = 0.0
    for i in s:
        x = B[:, i].astype(float)
        y = B[:, [j for j in s if j != i]].all(1).astype(float)
        num += 0.5 * (np.mean(x[: T - D] * y[D:]) + np.mean(x[D:] * y[: T - D]))
        den += x.mean() * y.mean()
    return float(num / den) if den > 0 else float("nan")


def witness_p_value(
    w: Witness,
    B: np.ndarray,
    max_ratio: float,
    spacing: int,
    rng=0,
    face_test: str = "bootstrap",
    lag: int | None = None,
) -> float:
    """A p-value for "the witness is false" under stationary, autocorrelated activity.

    The witness holds only if every one of its sets has the required verdict,
    so the p-value is the largest of the sets' p-values (an intersection–union
    test): non-faces use ``2 * min(thinned exact, shift)`` after the ratio gate
    ``O <= r Ê`` (else 1). Faces use a circular block bootstrap of ``ν`` with
    blocks of ``4 * spacing`` bins (``face_test="bootstrap"``, asymptotic), or
    the level at which block KL bounds show ``ν > r`` (``face_test="kl"``,
    finite-sample, as in :func:`verify_witness_calibrated`), or the averaged
    betting e-value of :func:`_face_e_value` (``face_test="evalue"``, with
    lag ``lag``; finite-sample for jointly ``(spacing-1)``-dependent bins, and
    far more powerful than the KL bounds).
    """
    if face_test not in ("bootstrap", "kl", "evalue"):
        raise ValueError("face_test must be 'bootstrap', 'kl' or 'evalue'")
    from .calibrated import shift_p, thinned_p

    B = np.asarray(B).astype(bool)
    T = len(B)
    full = NeuralCode.from_binary_matrix(B)
    worst = 0.0
    for sg, want in witness_tests(w):
        sg = frozenset(sg)
        o = _count(full, sg)
        if want == "face":
            if face_test == "kl":
                ps = [(_count(full, frozenset([i])), _count(full, sg - {i})) for i in sg]
                pv = _face_p(o, T, ps, max_ratio, spacing)
            elif face_test == "evalue":
                pv = _face_e_value(B, sg, max_ratio, spacing, lag=lag)
            else:
                pv = _face_p_bootstrap(B, sg, max_ratio, 4 * spacing, rng=rng)
        else:
            p = {i: _count(full, frozenset([i])) / T for i in sg}
            e = sum(p[i] * _count(full, sg - {i}) for i in sg) / len(sg)
            if not (e > 0 and o <= max_ratio * e):
                return 1.0
            pt = thinned_p(B, sorted(sg), [], spacing)[0]
            ps = shift_p(B, sorted(sg), [], rng=rng)
            pv = min(1.0, 2 * min(pt, ps))
        worst = max(worst, pv)
        if worst >= 1.0:
            break
    return worst


@dataclass
class SessionEvidence:
    p_value: float  # for "no witness of this bound is real", Bonferroni over all tested witnesses
    n_tested: int
    best: Witness | None
    best_p: float  # the best witness's own p-value (before the correction)


def session_evidence(
    A: np.ndarray,
    bound: int = 2,
    max_ratio: float = 0.3,
    alpha_search: float = 1e-3,
    max_verify: int = 10,
    block: int = 600,
    gap: int = 20,
    spacing: int | None = None,
    labels=None,
    face_test: str = "bootstrap",
    lag: int | None = None,
) -> SessionEvidence:
    """Evidence from one recording that some witness of ``bound`` is real, using all its bins.

    Cross-fitting: the bins are split into alternating blocks; witnesses are
    searched on one half and tested on the other, then the roles are swapped.
    The ``max_verify`` strongest witnesses of ``bound`` from each search are
    tested with :func:`witness_p_value`, and the session p-value is the
    smallest of them times the number tested (Bonferroni), so it is valid
    whatever the dependence between the tests.
    """
    from .calibrated import autocorrelation_times

    A = np.asarray(A).astype(bool)
    if spacing is None:
        spacing = max(1, int(np.median(autocorrelation_times(A.astype(float))))) if A.shape[1] else 1
    idx = np.arange(len(A))
    k, pos = idx // block, idx % block
    keep = pos >= gap
    halves = [keep & (k % 2 == 0), keep & (k % 2 == 1)]
    tested: list[tuple[float, Witness]] = []
    for s_half, h_half in ((0, 1), (1, 0)):
        search = NeuralCode.from_binary_matrix(A[halves[s_half]], labels)
        if search.total == 0 or not halves[h_half].any():
            continue
        est = estimate_complex(search, max_ratio, alpha_search, max_size=4)
        wit = [w for w in est.witnesses() if w.bound == bound]
        wit = sorted(wit, key=lambda w: -_evidence(est, w, max_ratio))[:max_verify]
        for w in wit:
            tested.append((witness_p_value(w, A[halves[h_half]], max_ratio, spacing, face_test=face_test, lag=lag), w))
    if not tested:
        return SessionEvidence(1.0, 0, None, 1.0)
    best_p, best = min(tested, key=lambda t: t[0])
    return SessionEvidence(min(1.0, best_p * len(tested)), len(tested), best, best_p)


def fisher_combine(p_values) -> float:
    """Fisher's method for independent p-values: P(chi2_{2k} >= -2 sum log p)."""
    p = np.clip(np.asarray(list(p_values), dtype=float), 1e-300, 1.0)
    if len(p) == 0:
        return 1.0
    x = -2.0 * np.log(p).sum()
    k = len(p)
    # chi-square survival with even df 2k: exp(-x/2) * sum_{j<k} (x/2)^j / j!
    h = x / 2.0
    term, total = 1.0, 1.0
    for j in range(1, k):
        term *= h / j
        total += term
    return float(min(1.0, math.exp(-h) * total))
