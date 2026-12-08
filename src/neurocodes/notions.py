r"""Exact "dimension" invariants of a noise-free neural code, side by side.

The project uses many different numbers called "dimension" (see
``docs/theory/dimension-notions.md``, the table DN1-DN22).  This module
computes the ones that are exact, finite computations on a code
``C ⊆ {0,1}^n``.  None of them is a statistic for noisy data: one rare false
word can change most of them (compare ``docs/theory/polarized-stability.md``);
for spikes use the noisy estimators named in the note.

Main entry point: :func:`dimension_notions`.  The new algebraic quantities rest
on Proposition V of the note: over any infinite field ``K``, the variety of the
neural ideal is the union of the affine spans of the maximal subcubes
contained in the code,

    V_K(J_C) = ⋃_{Q ⊆ C maximal subcube} A_Q,

so its dimension is the largest subcube dimension, its irreducible components
are the maximal subcubes, and its connected components are those of the
Hamming graph of ``C`` (codewords adjacent when they differ in one neuron).
Over ``F_2`` the variety is the code itself (Curto et al. 2013).

Everything here is exponential in the worst case and meant for small codes
(guards: ``n <= 20``; the subcube and VC searches prune heavily).

This is a research module (MATH workstream), not part of the stable top-level
API.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from itertools import combinations

from .code import NeuralCode

__all__ = [
    "codeword_masks",
    "maximal_subcubes",
    "subcube_dimension",
    "hamming_components",
    "vc_dimension",
    "union_components",
    "linear_rank",
    "code_complex",
    "local_dimension",
    "dimension_notions",
]

MAX_N = 20


def _words(code) -> tuple[int, set[frozenset]]:
    if isinstance(code, NeuralCode):
        return code.n, set(code.codewords)
    words = {frozenset(w) for w in code}
    n = 1 + max((max(w) for w in words if w), default=-1)
    return n, words


def codeword_masks(code) -> set[int]:
    """Codewords as bitmasks (bit ``i`` set when neuron ``i`` is active)."""
    n, words = _words(code)
    if n > MAX_N:
        raise ValueError(f"n = {n} > {MAX_N}: exact invariants are exponential in n")
    return {sum(1 << i for i in w) for w in words}


def _subcube_inside(base: int, free: int, C: set[int]) -> bool:
    """Is the subcube {base with any bits of ``free`` changed} contained in ``C``?"""
    sub = free
    while True:
        if (base ^ sub) not in C:
            return False
        if sub == 0:
            return True
        sub = (sub - 1) & free


def maximal_subcubes(code) -> list[tuple[int, int]]:
    """Maximal subcubes contained in the code, as ``(fixed_ones, free)`` bitmask pairs.

    A subcube ``Q(a, S)`` is the set of words that agree with ``a`` outside the
    free set ``S`` (``a`` has no bits in ``S``).  Its affine span over an
    infinite field is an irreducible component of ``V(J_C)`` (Proposition V of
    ``docs/theory/dimension-notions.md``); over ``F_2`` the components are the
    minimal primes of ``J_C`` (Curto et al. 2013, Thm 5.4).  Free sets inside
    the code are closed under subsets, so the search grows them level by level
    from each codeword.
    """
    C = codeword_masks(code)
    n, _ = _words(code)
    cubes: set[tuple[int, int]] = set()
    for c in C:
        level = {0}
        valid: set[int] = {0}
        while level:
            nxt = set()
            for S in level:
                for i in range(n):
                    b = 1 << i
                    if S & b:
                        continue
                    T = S | b
                    if T in valid or T in nxt:
                        continue
                    # every subset of T with one bit removed must be valid (pruning)
                    if all((T & ~(1 << j)) in valid for j in range(n) if T >> j & 1):
                        if _subcube_inside(c & ~T, T, C):
                            nxt.add(T)
            valid |= nxt
            level = nxt
        for S in valid:
            cubes.add((c & ~S, S))
    # keep maximal ones: Q(a,S) ⊆ Q(a',S') iff S ⊆ S' and a agrees with a' off S'
    out = []
    for a, S in cubes:
        if not any((S2 != S or a2 != a) and (S & ~S2) == 0 and (a & ~S2) == a2 for a2, S2 in cubes):
            out.append((a, S))
    return sorted(out)


def subcube_dimension(code) -> int:
    """Largest ``|S|`` with a subcube ``Q(a, S) ⊆ C``: the dimension of ``V_K(J_C)`` for infinite ``K``.

    ``-1`` for the empty code (empty variety).
    """
    cubes = maximal_subcubes(code)
    return max((bin(S).count("1") for _, S in cubes), default=-1)


def hamming_components(code) -> int:
    """Connected components of the graph on codewords joining words that differ in one neuron.

    Equals the number of connected components of ``V_K(J_C)`` over ``R`` or
    ``C`` (Corollary V3 of the note).
    """
    C = codeword_masks(code)
    n, _ = _words(code)
    seen: set[int] = set()
    comps = 0
    for c in C:
        if c in seen:
            continue
        comps += 1
        stack = [c]
        seen.add(c)
        while stack:
            u = stack.pop()
            for i in range(n):
                v = u ^ (1 << i)
                if v in C and v not in seen:
                    seen.add(v)
                    stack.append(v)
    return comps


def vc_dimension(code) -> int:
    """Boolean independence number: the largest set ``S`` of neurons on which every on/off pattern occurs.

    ``S`` is *shattered* when ``{c ∩ S : c ∈ C} = 2^S``; equivalently the
    fields ``U_i`` (``i ∈ S``) are Boolean-independent (all ``2^|S|`` Venn
    regions occupied).  This is the VC dimension of the code read as a family
    of subsets of the neurons.  Shattered sets are closed under subsets, so the
    search goes up one size at a time and stops at ``⌊log2 |C|⌋``.
    """
    C = codeword_masks(code)
    n, _ = _words(code)
    if not C:
        return -1
    best = 0
    level = [0]
    for k in range(1, n + 1):
        if (1 << k) > len(C):
            break
        nxt = []
        seen = set()
        for S in level:
            for i in range(n):
                if S >> i & 1:
                    continue
                T = S | (1 << i)
                if T in seen:
                    continue
                seen.add(T)
                if len({c & T for c in C}) == (1 << k):
                    nxt.append(T)
        if not nxt:
            break
        best = k
        level = nxt
    return best


def linear_rank(code, field: str = "GF2") -> int:
    """Rank of the codewords as 0/1 vectors over ``"GF2"`` or ``"R"``: the most linearly independent patterns."""
    C = sorted(codeword_masks(code))
    n, _ = _words(code)
    if field == "R":
        import numpy as np

        if not C:
            return 0
        M = np.array([[c >> i & 1 for i in range(n)] for c in C], dtype=float)
        return int(np.linalg.matrix_rank(M))
    basis: dict[int, int] = {}  # leading bit -> row
    for c in C:
        while c:
            h = c.bit_length() - 1
            if h not in basis:
                basis[h] = c
                break
            c ^= basis[h]
    return len(basis)


def code_complex(code) -> set[frozenset]:
    """The simplicial complex Δ(C): every subset of a codeword (including ∅)."""
    _, words = _words(code)
    faces: set[frozenset] = {frozenset()}
    for w in words:
        s = sorted(w)
        for k in range(1, len(s) + 1):
            faces.update(frozenset(t) for t in combinations(s, k))
    return faces


def union_components(code) -> int:
    """Connected components of ``⋃ U_i`` for any realization by connected fields.

    Two fields meet iff their neurons share a codeword, so this is the number
    of components of the graph on active neurons with those edges (Proposition
    DR16 of the note).  It does not depend on the realization, minimal or not.
    """
    _, words = _words(code)
    parent: dict[int, int] = {}

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for w in words:
        for i in w:
            parent.setdefault(i, i)
        s = sorted(w)
        for j in s[1:]:
            a, b = find(s[0]), find(j)
            if a != b:
                parent[a] = b
    return len({find(i) for i in parent})


def local_dimension(faces: Iterable[frozenset]) -> int:
    """``dim_loc(Δ)``: the largest Leray number of a vertex link (``docs/theory/intrinsic-dimension.md`` §1)."""
    from .dimension import leray_number, link

    faces = set(faces) | {frozenset()}
    verts = sorted(set().union(*faces))
    best = 0
    for i in verts:
        lk = link(faces, {i})
        if len(lk) > 1:
            best = max(best, leray_number(lk).leray)
    return best


def dimension_notions(code, boolean_rank_limit: int = 40, interval: bool = True) -> dict:
    """Every exactly computable notion of dimension for a noise-free code, keyed by its DN number.

    Returns a dict of ``{"DNk name": value}``.  Values that are too expensive
    (Boolean rank with too many candidate generators) are ``None``.  Notions
    that are not functions of the code (intrinsic dimension of the stimulus
    space, population-state dimension) or not computable in general (the
    convex embedding dimensions ``odim``/``cdim``) are not included; see the
    note for what the package offers for them (bounds, exact tests in low
    dimension).
    """
    from .boolean import boolean_rank
    from .dimension import helly_bound, leray_number, reduced_betti

    n, words = _words(code)
    C = codeword_masks(code)
    faces = code_complex(code)
    cubes = maximal_subcubes(code)
    betti = reduced_betti(faces) if len(faces) > 1 else {}
    out: dict = {
        "DN1 neurons n": n,
        "DN2 codewords |C|": len(C),
        "DN2 log2|C|": math.log2(len(C)) if C else float("-inf"),
        "DN3 simplicial dimension dim Δ(C)": max((len(w) for w in words), default=0) - 1,
        "DN4 F2-variety points (= |C|; dimension 0)": len(C),
        "DN5 variety dimension over R or C": max((bin(S).count("1") for _, S in cubes), default=-1),
        "DN6 irreducible components over R or C": len(cubes),
        "DN7 connected components over R or C": hamming_components(code),
        "DN8 VC dimension (Boolean independence)": vc_dimension(code),
    }
    try:
        M = [[1 if i in w else 0 for w in sorted(words, key=sorted)] for i in range(n)]
        out["DN9 Boolean rank"] = boolean_rank(M, max_candidates=boolean_rank_limit)[0]
    except ValueError:
        out["DN9 Boolean rank"] = None
    out["DN10 linear rank over GF(2)"] = linear_rank(code, "GF2")
    out["DN10 linear rank over R"] = linear_rank(code, "R")
    out["DN11 components of the union of fields"] = union_components(code)
    out["DN12 reduced Betti numbers of Δ(C)"] = dict(betti)
    out["DN14 Leray number L(Δ)"] = leray_number(faces).leray if len(faces) > 1 else 0
    out["DN15 Helly bound"] = helly_bound(faces) if len(faces) > 1 else 0
    if interval:
        from .interval import is_interval_code

        out["DN13 open intervals realise it (odim <= 1)"] = bool(is_interval_code(set(words), n, dense=True))
        out["DN17 interval code at sampled points (sensor-sparse dimension 1)"] = bool(is_interval_code(set(words), n))
    out["DN19 local dimension dim_loc(Δ)"] = local_dimension(faces)
    return out
