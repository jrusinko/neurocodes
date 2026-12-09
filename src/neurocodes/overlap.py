r"""Overlap pictures: a neural code drawn as overlapping convex receptive fields in dimension 1, 2 or 3.

A *realization* of a code ``C`` on ``n`` neurons in ``R^d`` is a list of open convex sets ``U_1, ..., U_n``
whose code (the set of words ``{i : x ∈ U_i}`` over all points ``x`` of ``R^d``) equals ``C``.  The sets here
are bounded, so silence (the empty word) is always realized; a code without it is realized as ``C ∪ {∅}``.
Every point counts, including points on boundaries: a word that occurs only on a boundary (a region of zero
length, area or volume, ``sizes[word] == 0``) is a word of the code, as in the theorems cited below.

There are two steps, as in Figure 14 of Boucher's 2022 honors thesis:

1. :func:`realize_code` searches for a realization and says what was shown;
2. :func:`neurocodes.viz.plot_realization` draws it, each region labelled with its codeword.

What an answer means (``Realization.status``), in the names of ``docs/theory/dimension-notions.md``:

``"realized"``
    The sets drawn have exactly the target code, so the code's *convex embedding dimension* ``odim`` (DN13) is
    at most ``d``.  In 1-D and 2-D the code of the sets is computed exactly from the intervals and polygons:
    the plane is cut into convex pieces on which the word is constant, and the word is also read at every edge
    and corner of the pieces, so words on boundaries are found (points within ``1e-9`` of a boundary count as
    on it).  In 3-D the sets are prisms over a planar realization when one exists (exact: a prism has the
    code of its base); otherwise the code is checked on a dense sample of points plus the corners and face
    centres of the sets (``check="sampled"``), so a very thin extra region could be missed.
``"impossible"``
    A proof that no realization by open convex sets exists in ``R^d`` (so ``odim > d``): a local obstruction
    (no realization in any dimension; Curto et al. 2017, Theorem 1.3), a *Leray number* (DN14) above ``d``
    (nerves of convex sets in ``R^d`` are ``d``-Leray; Wegner 1975), or, for ``d = 1``, the interval test of
    Rosen and Zhang (``neurocodes.interval.is_interval_code(dense=True)``).  The reasons are listed in
    ``Realization.reasons``.
``"not found"``
    The search failed.  This proves nothing: the code may still be realizable in ``R^d``; more ``tries`` or
    ``steps`` sometimes find one.

In every case the best sets found are returned, with ``missing`` and ``extra`` words, so they can be drawn.

The search places one *anchor* point per nonempty codeword and takes ``U_i`` to be the convex hull of the
anchors of the words containing ``i``, each anchor thickened to a ball of its own radius (in 2-D the hull of
16-gons standing in for discs; in 3-D the polytope cut out by supporting planes of the balls' hull in 48 fixed
directions and along the faces of the anchors' hull).  The anchors and radii are moved by simulated annealing
to remove missing and extra words, then (1-D, 2-D) moved again to enlarge the smallest regions so the picture
is readable.  An interval code starts from its interval order, along a line.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from .code import NeuralCode

Word = frozenset

STATUSES = ("realized", "impossible", "not found")
MAX_NEURONS = 12  # the search keeps one bit per neuron in a table of 2^n entries
_REL_TOL = 1e-12  # pieces below this fraction of the drawing area/length are boundary
_ON = 1e-9  # a point closer than this (relative to the drawing) to a boundary is on it, hence outside the open set


# ------------------------------------------------------------------------------------------------ the target code


def _target(code, n: int | None = None, labels: Sequence | None = None) -> tuple[int, set[Word], list]:
    """Words (with the empty word added), the number of neurons and the labels of any accepted input."""
    if isinstance(code, NeuralCode):
        words, n, lab = set(code.codewords), code.n, list(code.labels)
    else:
        items = list(code)
        if items and all(isinstance(w, str) for w in items):
            nc = NeuralCode(items, n=n)
        else:
            nc = NeuralCode([frozenset(w) for w in items], n=n)
        words, n, lab = set(nc.codewords), nc.n, list(nc.labels)
    if labels is not None:
        lab = list(labels)
        if len(lab) != n:
            raise ValueError("labels must have one entry per neuron")
    return n, words | {frozenset()}, lab


def word_string(word: Iterable[int], n: int) -> str:
    """A word as a 0/1 string, neuron 0 first (the thesis's convention)."""
    w = set(word)
    return "".join("1" if i in w else "0" for i in range(n))


def _mask(word: Iterable[int]) -> int:
    m = 0
    for i in word:
        m |= 1 << int(i)
    return m


def _unmask(m: int) -> Word:
    return frozenset(i for i in range(m.bit_length()) if m >> i & 1)


# ------------------------------------------------------------------------------------------------ convex sets


@dataclass
class ConvexSet:
    """A bounded open convex set ``{x : A x < b}`` with its vertices (for drawing).

    In 1-D the vertices are the two endpoints ``[[lo], [hi]]``; in 2-D the polygon's corners in counter-clockwise
    order; in 3-D the polytope's corners, with ``faces`` listing each face's corners in order.
    """

    A: np.ndarray  # (m, d) outward unit normals
    b: np.ndarray  # (m,)
    vertices: np.ndarray  # (k, d)
    faces: list = field(default_factory=list)  # 3-D only: lists of vertex indices

    @property
    def dim(self) -> int:
        return self.A.shape[1]

    def contains(self, X: np.ndarray) -> np.ndarray:
        """Which rows of ``X`` (shape ``(N, d)``) lie in the open set."""
        X = np.atleast_2d(np.asarray(X, float))
        return np.all(X @ self.A.T < self.b, axis=1)

    def as_dict(self) -> dict:
        return {
            "A": self.A.round(12).tolist(),
            "b": self.b.round(12).tolist(),
            "vertices": self.vertices.round(12).tolist(),
            **({"faces": self.faces} if self.faces else {}),
        }


def _interval(lo: float, hi: float) -> ConvexSet:
    return ConvexSet(np.array([[-1.0], [1.0]]), np.array([-lo, hi]), np.array([[lo], [hi]]))


def _hull_2d(P: np.ndarray) -> np.ndarray:
    """Convex hull (counter-clockwise, no repeated point) by the monotone chain."""
    P = np.unique(P.round(14), axis=0)
    if len(P) <= 2:
        return P
    P = P[np.lexsort((P[:, 1], P[:, 0]))]

    def half(points):
        h: list = []
        for p in points:
            while len(h) >= 2:
                o, a = h[-2], h[-1]
                if (a[0] - o[0]) * (p[1] - o[1]) - (a[1] - o[1]) * (p[0] - o[0]) <= 0:
                    h.pop()
                else:
                    break
            h.append(p)
        return h

    lower, upper = half(P), half(P[::-1])
    return np.array(lower[:-1] + upper[:-1])


def _polygon(V: np.ndarray) -> ConvexSet:
    """Open convex polygon from counter-clockwise corners."""
    E = np.roll(V, -1, axis=0) - V
    N = np.stack([E[:, 1], -E[:, 0]], axis=1)  # outward for counter-clockwise order
    N /= np.linalg.norm(N, axis=1, keepdims=True)
    return ConvexSet(N, np.einsum("ij,ij->i", N, V), V)


_CIRCLE = 16  # corners of the polygon standing in for the disc in 2-D


def _disc(k: int = _CIRCLE) -> np.ndarray:
    t = 2 * np.pi * (np.arange(k) + 0.5) / k
    return np.stack([np.cos(t), np.sin(t)], axis=1)


def _sphere(k: int) -> np.ndarray:
    """``k`` nearly even directions on the sphere (Fibonacci lattice)."""
    i = np.arange(k) + 0.5
    z = 1 - 2 * i / k
    t = np.pi * (1 + 5**0.5) * i
    rho = np.sqrt(1 - z**2)
    return np.stack([rho * np.cos(t), rho * np.sin(t), z], axis=1)


_DIRS3 = _sphere(48)  # fixed face normals of the 3-D sets (besides the faces of the anchors' hull)


def _hull_planes_3d(P: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Supporting planes (unit normals, offsets) of the hull of a few points spanned by triples of them.

    For points in a plane both sides of that plane are returned; collinear triples are skipped.
    """
    m = len(P)
    if m < 3:
        return np.zeros((0, 3)), np.zeros(0)
    T = np.array(list(combinations(range(m), 3)))
    a, b_, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    N = np.cross(b_ - a, c - a)
    norm = np.linalg.norm(N, axis=1)
    keep = norm > 1e-9
    N, a = N[keep] / norm[keep, None], a[keep]
    off = np.einsum("ij,ij->i", N, a)
    S = P @ N.T - off
    eps = 1e-9
    up, low = np.all(S <= eps, axis=0), np.all(S >= -eps, axis=0)
    N, off = np.concatenate([N[up], -N[low]]), np.concatenate([off[up], -off[low]])
    _, idx = np.unique(np.round(N, 8), axis=0, return_index=True)  # one plane per face
    return N[idx], off[idx]


def _polytope_3d(A: np.ndarray, b: np.ndarray) -> ConvexSet:
    """Vertices and ordered faces of ``{x : A x <= b}`` (bounded, small), keeping only the faces that occur."""
    T = np.array(list(combinations(range(len(A)), 3)))
    M = A[T]  # (t, 3, 3)
    ok = np.abs(np.linalg.det(M)) > 1e-9
    T, M = T[ok], M[ok]
    X = np.linalg.solve(M, b[T][..., None])[..., 0]
    feas = np.all(X @ A.T <= b + 1e-9, axis=1)
    V = np.unique(np.round(X[feas], 10), axis=0)
    faces, keepA, keepb = [], [], []
    for a, c in zip(A, b):
        on = np.where(np.abs(V @ a - c) < 1e-7)[0]
        if len(on) < 3:
            continue
        ctr = V[on].mean(axis=0)
        u = V[on[0]] - ctr
        u /= np.linalg.norm(u)
        w = np.cross(a, u)
        ang = np.arctan2((V[on] - ctr) @ w, (V[on] - ctr) @ u)
        faces.append([int(t) for t in on[np.argsort(ang)]])
        keepA.append(a)
        keepb.append(c)
    return ConvexSet(np.array(keepA), np.array(keepb), V, faces)


def _set_from_anchors(P: np.ndarray, r, dim: int) -> ConvexSet:
    """Convex hull of the balls ``B(P[k], r[k])`` (``P`` of shape ``(k, dim)``; ``r`` a number or one per row)."""
    r = np.broadcast_to(np.asarray(r, float), (len(P),))
    if dim == 1:
        return _interval(float((P[:, 0] - r).min()), float((P[:, 0] + r).max()))
    if dim == 2:
        pts = (P[:, None, :] + r[:, None, None] * _disc()[None]).reshape(-1, 2)
        return _polygon(_hull_2d(pts))
    # 3-D: supporting half-spaces of the hull of the balls: in 48 fixed directions, and along the faces of the
    # anchors' hull (so thin sets stay thin).  Their intersection contains the hull of the balls.
    N, _ = _hull_planes_3d(P)
    D = np.concatenate([_DIRS3, N]) if len(N) else _DIRS3
    return ConvexSet(D, (P @ D.T + r[:, None]).max(axis=0), np.zeros((0, 3)))


def _finish_3d(s: ConvexSet) -> ConvexSet:
    return _polytope_3d(s.A, s.b) if s.dim == 3 else s


# ------------------------------------------------------------------------------------------------ exact codes


def _code_1d(sets: Sequence[ConvexSet]) -> tuple[dict[int, float], dict[int, np.ndarray], tuple[float, float]]:
    """Exact code of open intervals: word mask -> total length, a label point per word, and the drawing range."""
    ends = sorted({float(s.vertices[0, 0]) for s in sets} | {float(s.vertices[1, 0]) for s in sets})
    lo, hi = ends[0], ends[-1]
    pad = 0.08 * (hi - lo) + 1e-9
    xs = [lo - pad] + ends + [hi + pad]
    size: dict[int, float] = {}
    best: dict[int, tuple[float, float]] = {}
    for a, b in zip(xs, xs[1:]):
        if b - a <= _REL_TOL * (hi - lo + 2 * pad):
            continue
        x = 0.5 * (a + b)
        m = sum(1 << i for i, s in enumerate(sets) if s.vertices[0, 0] < x < s.vertices[1, 0])
        size[m] = size.get(m, 0.0) + (b - a)
        if m not in best or b - a > best[m][0]:
            best[m] = (b - a, x)
    for x in ends:  # words at the endpoints (on a boundary)
        m = sum(1 << i for i, s in enumerate(sets) if s.vertices[0, 0] < x < s.vertices[1, 0])
        if m not in size:
            size[m] = 0.0
            best[m] = (0.0, x)
    return size, {m: np.array([v[1]]) for m, v in best.items()}, (lo - pad, hi + pad)


def _clip(poly: np.ndarray, a: np.ndarray, c: float) -> np.ndarray:
    """Part of a convex polygon with ``a·x <= c`` (Sutherland–Hodgman against one half-plane)."""
    if len(poly) == 0:
        return poly
    s = poly @ a - c
    inside = s <= 0
    if inside.all():
        return poly
    if not inside.any():
        return poly[:0]
    out = []
    k = len(poly)
    for i in range(k):
        j = (i + 1) % k
        if inside[i]:
            out.append(poly[i])
        if inside[i] != inside[j]:
            t = s[i] / (s[i] - s[j])
            out.append(poly[i] + t * (poly[j] - poly[i]))
    return np.array(out) if out else poly[:0]


def _area(poly: np.ndarray) -> float:
    if len(poly) < 3:
        return 0.0
    x, y = poly[:, 0], poly[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def _centroid(poly: np.ndarray) -> np.ndarray:
    x, y = poly[:, 0], poly[:, 1]
    cr = x * np.roll(y, -1) - np.roll(x, -1) * y
    a = cr.sum() / 2
    if abs(a) < 1e-300:
        return poly.mean(axis=0)
    return np.array([((x + np.roll(x, -1)) * cr).sum(), ((y + np.roll(y, -1)) * cr).sum()]) / (6 * a)


def _inradius_point(poly: np.ndarray) -> tuple[np.ndarray, float]:
    """A point well inside a convex polygon and its distance to the boundary (from the centroid)."""
    c = _centroid(poly)
    E = np.roll(poly, -1, axis=0) - poly
    L = np.linalg.norm(E, axis=1)
    ok = L > 0
    d = np.abs(E[ok, 0] * (c[1] - poly[ok, 1]) - E[ok, 1] * (c[0] - poly[ok, 0])) / L[ok]
    return c, float(d.min()) if len(d) else 0.0


def _arrangement_2d(sets: Sequence[ConvexSet]) -> tuple[list[tuple[np.ndarray, int]], np.ndarray]:
    """Split a box around the polygons into convex pieces on which the word is constant (exact)."""
    allv = np.concatenate([s.vertices for s in sets])
    lo, hi = allv.min(axis=0), allv.max(axis=0)
    pad = 0.08 * (hi - lo).max() + 1e-9
    lo, hi = lo - pad, hi + pad
    box = np.array([[lo[0], lo[1]], [hi[0], lo[1]], [hi[0], hi[1]], [lo[0], hi[1]]])
    tol = _REL_TOL * float(np.prod(hi - lo))
    pieces: list[tuple[np.ndarray, int]] = [(box, 0)]
    for i, s in enumerate(sets):
        slo, shi = s.vertices.min(axis=0), s.vertices.max(axis=0)
        new: list[tuple[np.ndarray, int]] = []
        for poly, m in pieces:
            plo, phi = poly.min(axis=0), poly.max(axis=0)
            if np.any(phi <= slo) or np.any(plo >= shi):
                new.append((poly, m))
                continue
            rest = poly
            for a, c in zip(s.A, s.b):
                out = _clip(rest, -a, -c)
                if _area(out) > tol:
                    new.append((out, m))
                rest = _clip(rest, a, c)
                if _area(rest) <= tol:
                    rest = None
                    break
            if rest is not None:
                new.append((rest, m | 1 << i))
        pieces = new
    return pieces, np.array([lo, hi])


def _strict_word(sets: Sequence[ConvexSet], X: np.ndarray, tol: float) -> np.ndarray:
    """Word mask of each row of ``X``; a point within ``tol`` of a set's boundary is outside the (open) set."""
    M = np.zeros(len(X), dtype=np.int64)
    for i, s in enumerate(sets):
        M |= np.all(X @ s.A.T < s.b - tol, axis=1).astype(np.int64) << i
    return M


def _code_2d(sets: Sequence[ConvexSet]):
    pieces, box = _arrangement_2d(sets)
    size: dict[int, float] = {}
    best: dict[int, tuple[float, np.ndarray]] = {}
    for poly, m in pieces:
        a = _area(poly)
        size[m] = size.get(m, 0.0) + a
        c, rad = _inradius_point(poly)
        if m not in best or rad > best[m][0]:
            best[m] = (rad, c)
    # lower-dimensional strata: corners and edge midpoints of every piece
    P = np.concatenate([np.concatenate([poly, 0.5 * (poly + np.roll(poly, -1, axis=0))]) for poly, _ in pieces])
    tol = _ON * float((box[1] - box[0]).max())
    for m, x in zip(_strict_word(sets, P, tol), P):
        if int(m) not in size:
            size[int(m)] = 0.0
            best[int(m)] = (0.0, x)
    return size, {m: v[1] for m, v in best.items()}, box, pieces


def _sample_points(lo: np.ndarray, hi: np.ndarray, per_axis: int, rng: np.random.Generator) -> np.ndarray:
    d = len(lo)
    g = [np.linspace(lo[k], hi[k], per_axis) for k in range(d)]
    X = np.stack(np.meshgrid(*g, indexing="ij"), axis=-1).reshape(-1, d)
    step = (hi - lo) / (per_axis - 1)
    return np.concatenate([X, X + (rng.random(X.shape) - 0.5) * step])


def _code_sampled(sets: Sequence[ConvexSet], per_axis: int, rng: np.random.Generator):
    allv = np.concatenate([s.vertices for s in sets])
    lo, hi = allv.min(axis=0), allv.max(axis=0)
    pad = 0.08 * (hi - lo).max() + 1e-9
    lo, hi = lo - pad, hi + pad
    X = _sample_points(lo, hi, per_axis, rng)
    M = np.zeros(len(X), dtype=np.int64)
    depth = np.full(len(X), np.inf)
    for i, s in enumerate(sets):
        slack = s.b - X @ s.A.T  # positive inside
        inside = np.all(slack > 0, axis=1)
        M |= inside.astype(np.int64) << i
        # distance to this set's boundary (inside: min slack; outside: how far out)
        depth = np.minimum(depth, np.where(inside, slack.min(axis=1), -slack.min(axis=1)))
    # corners and face centres of the sets, read strictly (words on boundaries)
    B = [s.vertices for s in sets if len(s.vertices)]
    B += [np.array([s.vertices[f].mean(axis=0) for f in s.faces]) for s in sets if s.faces]
    n_grid = len(X)
    if B:
        P = np.concatenate(B)
        Mb = _strict_word(sets, P, _ON * float((hi - lo).max()))
        X, M = np.concatenate([X, P]), np.concatenate([M, Mb])
        depth = np.concatenate([depth, np.zeros(len(P))])
    vol = float(np.prod(hi - lo)) / n_grid
    size: dict[int, float] = {}
    best: dict[int, tuple[float, np.ndarray]] = {}
    for m in np.unique(M):
        sel = np.where(M == m)[0]
        size[int(m)] = int(np.sum(sel < n_grid)) * vol
        j = sel[np.argmax(depth[sel])]
        best[int(m)] = (float(depth[j]), X[j])
    return size, {m: v[1] for m, v in best.items()}, np.array([lo, hi]), len(X)


# ------------------------------------------------------------------------------------------------ proofs


def obstructions(code, dim: int, n: int | None = None) -> list[str]:
    """Proofs that the code has no realization by open convex sets in ``R^dim`` (empty list: none found).

    Each entry is one sentence naming the theorem used.  An empty list does not mean the code is realizable.
    """
    from .convexity import local_obstructions
    from .dimension import closure, leray_number
    from .interval import is_interval_code

    n, words, _ = _target(code, n)
    reasons = []
    for ob in local_obstructions(words, include_undetermined=False):
        reasons.append(
            f"word {word_string(ob.word, n)} is missing but its link is not contractible (a local obstruction), "
            "so no realization by open convex sets exists in any dimension (Curto et al. 2017, Theorem 1.3)"
        )
    nonempty = [w for w in words if w]
    if nonempty:
        lr = leray_number(closure(nonempty))
        if lr.leray > dim:
            reasons.append(
                f"the code's simplicial complex has Leray number {lr.leray} > {dim} (link of "
                f"{word_string(lr.witness_face, n)} has homology in degree {lr.leray - 1}); nerves of convex sets "
                f"in R^{dim} are {dim}-Leray (Wegner 1975)"
            )
    if dim == 1 and not is_interval_code(words, n, dense=True):
        reasons.append(
            "the code is not realizable by open intervals on a line (Rosen and Zhang, Theorem 3.11, as tested by "
            "neurocodes.interval.is_interval_code(dense=True))"
        )
    return reasons


# ------------------------------------------------------------------------------------------------ the result


@dataclass
class Realization:
    """Convex sets for a code in ``R^dim``, the code they realize, and what that shows.  See the module docstring."""

    dim: int
    n: int
    labels: list
    target: frozenset  # words, with the empty word
    sets: list  # ConvexSet per neuron
    realized: frozenset  # words of the sets (regions of positive size), with the empty word
    status: str  # "realized", "impossible" or "not found"
    check: str  # "exact" (1-D, 2-D) or "sampled" (3-D)
    reasons: list  # proofs of impossibility (empty unless status == "impossible")
    sizes: dict  # word -> total length/area/volume of its region
    label_points: dict  # word -> a point inside its region
    box: np.ndarray  # (2, dim): the drawing box
    anchors: dict  # nonempty word -> its anchor point
    tries: int = 0
    seed: int | None = None
    samples: int = 0  # 3-D: points checked
    radii: dict = field(default_factory=dict)  # nonempty word -> radius of its anchor ball
    lifted_from: int | None = None  # 2 when the 3-D sets are prisms over a planar realization

    @property
    def missing(self) -> list[Word]:
        return sorted(self.target - self.realized, key=lambda w: (len(w), sorted(w)))

    @property
    def extra(self) -> list[Word]:
        return sorted(self.realized - self.target, key=lambda w: (len(w), sorted(w)))

    @property
    def found(self) -> bool:
        return not self.missing and not self.extra

    def word_strings(self, words: Iterable[Word]) -> list[str]:
        return [word_string(w, self.n) for w in words]

    def summary(self) -> str:
        """Plain-language statement of the result (what was shown, how it was checked)."""
        nw = len(self.target)
        if self.status == "realized":
            how = (
                "computed exactly from the sets"
                if self.check == "exact"
                else f"checked on {self.samples:,} sample points (a very thin extra region could be missed)"
            )
            if self.lifted_from:
                return (
                    f"Realized in R^{self.dim} as prisms over a realization in R^{self.lifted_from}: the {self.n} "
                    f"convex sets drawn have exactly the {nw} target words (code computed exactly; a prism has the "
                    f"code of its base). So the code's convex embedding dimension odim is at most "
                    f"{self.lifted_from}."
                )
            return (
                f"Realized in R^{self.dim}: the {self.n} convex sets drawn have exactly the {nw} target words "
                f"(code {how}). So the code's convex embedding dimension odim is at most {self.dim}."
            )
        best = (
            f"The sets drawn are the best found: missing {', '.join(self.word_strings(self.missing)) or 'none'}; "
            f"extra {', '.join(self.word_strings(self.extra)) or 'none'}."
        )
        if self.status == "impossible":
            return f"No realization in R^{self.dim} exists, so odim > {self.dim} (proof: {self.reasons[0]}). " + best
        return (
            f"No realization in R^{self.dim} found after {self.tries} tries. This is not a proof: the code may "
            f"still be realizable in R^{self.dim}. " + best
        )

    def as_dict(self) -> dict:
        def ws(words):
            return [word_string(w, self.n) for w in sorted(words, key=lambda w: (len(w), sorted(w)))]

        return {
            "dim": self.dim,
            "n": self.n,
            "labels": [str(x) for x in self.labels],
            "status": self.status,
            "check": self.check,
            "summary": self.summary(),
            "reasons": list(self.reasons),
            "target": ws(self.target),
            "realized": ws(self.realized),
            "missing": ws(self.missing),
            "extra": ws(self.extra),
            "sizes": {word_string(w, self.n): round(float(v), 12) for w, v in self.sizes.items()},
            "label_points": {word_string(w, self.n): np.round(p, 9).tolist() for w, p in self.label_points.items()},
            "sets": [None if s is None else s.as_dict() for s in self.sets],
            "tries": self.tries,
            "seed": self.seed,
            "samples": self.samples,
            "lifted_from": self.lifted_from,
        }


# ------------------------------------------------------------------------------------------------ the search


class _Search:
    """Anchors for the nonempty words; sets are thickened hulls; the objective is computed on a grid."""

    def __init__(self, n: int, words: list[Word], dim: int, rng: np.random.Generator, grid: int):
        self.n, self.words, self.dim, self.rng = n, words, dim, rng
        self.target_masks = {_mask(w) for w in words} | {0}
        self.neuron_words = [[k for k, w in enumerate(words) if i in w] for i in range(n)]
        self.used = [i for i in range(n) if self.neuron_words[i]]
        lo, hi = -0.45, 1.45  # anchors stay in [0, 1] and radii below 0.4, so every set fits
        g = np.linspace(lo, hi, grid)
        self.X = np.stack(np.meshgrid(*([g] * dim), indexing="ij"), axis=-1).reshape(-1, dim)
        self.min_cells = 2  # a target word must cover this many grid points to count as visible

    def sets(self, anchors: np.ndarray, r: np.ndarray, only=None) -> dict[int, ConvexSet]:
        idx = self.used if only is None else only
        return {i: _set_from_anchors(anchors[self.neuron_words[i]], r[self.neuron_words[i]], self.dim) for i in idx}

    def masks(self, sets: dict[int, ConvexSet], cache: dict[int, np.ndarray]) -> dict[int, np.ndarray]:
        out = dict(cache)
        for i, s in sets.items():
            out[i] = s.contains(self.X)
        return out

    def counts(self, member: dict[int, np.ndarray]) -> np.ndarray:
        M = np.zeros(len(self.X), dtype=np.int64)
        for i, v in member.items():
            M |= v.astype(np.int64) << i
        return np.bincount(M, minlength=1 << self.n)

    def score(self, member: dict[int, np.ndarray]) -> tuple[float, int]:
        counts = self.counts(member)
        present = np.nonzero(counts)[0]
        extra = [m for m in present if m not in self.target_masks]
        miss = 0.0
        hard = len(extra)
        for m in self.target_masks:
            if m == 0:
                continue
            c = counts[m]
            if c < self.min_cells:
                hard += 1
                miss += 1 - c / self.min_cells
        extra_mass = sum(int(counts[m]) for m in extra) / len(self.X)
        return 4.0 * hard + miss + 20.0 * extra_mass, hard


def _jaccard_layout(words: list[Word], dim: int, rng: np.random.Generator) -> np.ndarray:
    m = len(words)
    if m == 1:
        return np.full((1, dim), 0.5)
    D = np.zeros((m, m))
    for a in range(m):
        for b in range(a + 1, m):
            u = len(words[a] | words[b])
            D[a, b] = D[b, a] = 1 - len(words[a] & words[b]) / u if u else 0.0
    J = np.eye(m) - 1.0 / m
    B = -0.5 * J @ (D**2) @ J
    vals, vecs = np.linalg.eigh(B)
    order = np.argsort(vals)[::-1][:dim]
    Y = vecs[:, order] * np.sqrt(np.clip(vals[order], 0, None))
    Y = Y + 0.02 * rng.standard_normal(Y.shape)
    if Y.shape[1] < dim:
        Y = np.concatenate([Y, 0.5 + np.zeros((m, dim - Y.shape[1]))], axis=1)
    lo, hi = Y.min(axis=0), Y.max(axis=0)
    return 0.1 + 0.8 * (Y - lo) / np.where(hi - lo > 1e-9, hi - lo, 1.0)


def _interval_layout(
    n: int, words: list[Word], dim: int, rng: np.random.Generator
) -> tuple[np.ndarray, np.ndarray] | None:
    """Anchors on a line from an interval order (Rosen–Zhang), or None if the code is not an interval code."""
    from .interval import consecutive_ones_order

    items = sorted(set(words) | {frozenset()}, key=lambda w: (len(w), sorted(w)))
    tree = consecutive_ones_order(items, [[w for w in items if i in w] for i in range(n)])
    if tree is None:
        return None
    orders = [tree.frontier()] + [tree.random_frontier(rng) for _ in range(5)]
    best = None
    for order in orders:
        pos = {w: k for k, w in enumerate(order)}
        m = max(len(order) - 1, 1)
        A = np.full((len(words), dim), 0.5)
        A[:, 0] = [0.1 + 0.8 * pos[w] / m for w in words]
        r = np.full(len(words), 0.8 / m * 0.25)
        sets = [_set_from_anchors(A[[k for k, w in enumerate(words) if i in w], :1], 0.8 / m * 0.25, 1)
                for i in range(n) if any(i in w for w in words)]
        if not sets:
            return A, r
        size, _, _ = _code_1d(sets)
        used = [i for i in range(n) if any(i in w for w in words)]
        got = {_unmask_used(mk, used) for mk in size}
        if got == set(words) | {frozenset()}:
            return A, r
        best = best or (A, r)
    return best


def _unmask_used(m: int, used: list[int]) -> Word:
    return frozenset(used[k] for k in range(len(used)) if m >> k & 1)


def _evaluate(n: int, dim: int, sets_by_neuron: dict[int, ConvexSet], rng, sample_axis: int):
    """Exact (1-D, 2-D) or sampled (3-D) code of the sets; masks are over all n neurons."""
    used = sorted(sets_by_neuron)
    sets = [sets_by_neuron[i] for i in used]
    samples = 0
    if dim == 1:
        size, pts, box = _code_1d(sets)
        box = np.array([[box[0]], [box[1]]])
    elif dim == 2:
        size, pts, box, _ = _code_2d(sets)
    else:
        size, pts, box, samples = _code_sampled(sets, sample_axis, rng)
    size_w = {}
    pts_w = {}
    for m, v in size.items():
        w = _unmask_used(m, used)
        size_w[w] = size_w.get(w, 0.0) + v
        if w not in pts_w:
            pts_w[w] = pts[m]
    return size_w, pts_w, box, samples


def realize_code(
    code,
    dim: int = 2,
    *,
    n: int | None = None,
    labels: Sequence | None = None,
    tries: int = 6,
    steps: int = 2500,
    seed: int | None = 0,
    grid: int | None = None,
    sample_axis: int = 48,
    search_if_impossible: bool = True,
    polish: int = 2000,
    prisms: bool = True,
) -> Realization:
    """Search for open convex sets in ``R^dim`` (``dim`` = 1, 2 or 3) whose code is ``code``.

    Parameters
    ----------
    code:
        A :class:`~neurocodes.NeuralCode`, 0/1 strings such as ``"01101"`` (neuron 0 first), or sets of neuron
        indices (then give ``n``).  The empty word is added.
    dim:
        1 (intervals), 2 (convex polygons) or 3 (convex polytopes).
    tries, steps:
        Restarts of the annealing search and moves per restart.  The search stops at the first realization.
    seed:
        Seed of the search (the answer is reproducible for a given seed).
    grid:
        Grid points per axis for the search objective (default 160 in 1-D and 2-D, 30 in 3-D).
    sample_axis:
        3-D only: sample points per axis for the final check (twice ``sample_axis**3`` points, a grid and a
        jittered copy).
    polish:
        Moves spent, once a realization is found in 1-D or 2-D, on making its smallest regions larger so the
        picture is readable (0 to skip).  The realization is checked again afterwards.
    prisms:
        3-D only: first look for a realization in the plane and, if one is found, return the prisms
        ``U_i × (0, 1)`` over it (their code is exactly the planar code, so the check is exact).  Set False to
        search in space directly.
    search_if_impossible:
        When a proof of impossibility is found, still search for the best sets to draw (default) or return
        at once with no sets.

    Returns
    -------
    Realization
        ``status`` says what was shown (see the module docstring); ``summary()`` says it in words.
    """
    if dim not in (1, 2, 3):
        raise ValueError("dim must be 1, 2 or 3 (a picture needs at most three dimensions)")
    n, words_all, lab = _target(code, n, labels)
    if n > MAX_NEURONS:
        raise ValueError(f"at most {MAX_NEURONS} neurons can be drawn (got {n}); restrict the code first")
    rng = np.random.default_rng(seed)
    words = sorted((w for w in words_all if w), key=lambda w: (len(w), sorted(w)))
    reasons = obstructions(words_all, dim, n)
    grid = grid or (160 if dim < 3 else 30)

    def build(anchors: np.ndarray, r: np.ndarray, tries_done: int) -> Realization:
        search = _Search(n, words, dim, rng, 3)
        sets_by = {i: _finish_3d(s) for i, s in search.sets(anchors, r).items()}
        size, pts, box, samples = _evaluate(n, dim, sets_by, rng, sample_axis)
        realized = frozenset(size) | {frozenset()}
        status = "realized" if realized == frozenset(words_all) else ("impossible" if reasons else "not found")
        if status == "realized" and reasons:
            raise AssertionError(  # a realization contradicting a proof means a bug; never report both
                "internal error: a realization was found for a code with a proof of impossibility: " + reasons[0]
            )
        # neurons that fire in no word get an empty set far away (nothing to draw)
        sets = [sets_by.get(i) for i in range(n)]
        return Realization(
            dim=dim, n=n, labels=lab, target=frozenset(words_all), sets=sets, realized=realized, status=status,
            check="exact" if dim < 3 else "sampled", reasons=reasons, sizes=size, label_points=pts, box=box,
            anchors={w: anchors[k].copy() for k, w in enumerate(words)}, tries=tries_done, seed=seed,
            samples=samples, radii={w: float(r[k]) for k, w in enumerate(words)},
        )

    if not words:  # only silence: nothing to draw
        return Realization(dim, n, lab, frozenset(words_all), [None] * n, frozenset({frozenset()}), "realized",
                           "exact" if dim < 3 else "sampled", [], {frozenset(): 1.0}, {frozenset(): np.zeros(dim)},
                           np.array([np.zeros(dim), np.ones(dim)]), {}, 0, seed, 0)

    starts: list[tuple[np.ndarray, np.ndarray]] = []
    line = _interval_layout(n, words, dim, rng)
    if line is not None:
        starts.append(line)
    if dim == 3 and not reasons and prisms:  # a planar realization gives prisms in space with the same code
        flat = realize_code(words_all, 2, n=n, labels=lab, tries=tries, steps=steps, seed=seed, grid=None,
                            search_if_impossible=False, polish=polish)
        if flat.status == "realized":
            return _prisms(flat)
    if reasons and not search_if_impossible:
        anchors, r = starts[0] if starts else (_jaccard_layout(words, dim, rng), np.full(len(words), 0.05))
        return build(anchors, r, 0)

    best = None
    for t in range(max(tries, 1)):
        if t < len(starts):
            anchors, r = starts[t][0].copy(), starts[t][1].copy()
        elif t == len(starts):
            anchors, r = _jaccard_layout(words, dim, rng), np.full(len(words), 0.06)
        else:
            anchors, r = 0.1 + 0.8 * rng.random((len(words), dim)), rng.uniform(0.03, 0.08, len(words))
        if dim == 1 and t >= len(starts):
            r = np.minimum(r, 0.02)
        res = _anneal(n, words, dim, anchors, r, rng, grid, steps)
        cand = build(res[0], res[1], t + 1)
        if cand.status == "realized" and polish and dim < 3:
            pol = build(*_polish(n, words, dim, res[0].copy(), res[1].copy(), rng, grid, polish), t + 1)
            if pol.status == "realized":
                cand = pol
        key = (len(cand.missing) + len(cand.extra), -min((cand.sizes.get(w, 0.0) for w in words), default=0.0))
        if best is None or key < best[0]:
            best = (key, cand)
        if cand.status == "realized":
            return cand
    out = best[1]
    out.tries = max(tries, 1)
    return out


def _prisms(flat: Realization, z0: float = 0.0, z1: float = 0.3) -> Realization:
    """Prisms ``U_i × (z0, z1)`` over a planar realization: a point is in the prism iff its height is in
    ``(z0, z1)`` and its shadow is in ``U_i``, so the code is the planar code (outside the slab: silence)."""
    sets = []
    for s in flat.sets:
        if s is None:
            sets.append(None)
            continue
        A = np.concatenate([np.c_[s.A, np.zeros(len(s.A))], [[0, 0, 1.0], [0, 0, -1.0]]])
        b = np.concatenate([s.b, [z1, -z0]])
        k = len(s.vertices)
        V = np.concatenate([np.c_[s.vertices, np.full(k, z0)], np.c_[s.vertices, np.full(k, z1)]])
        faces = [list(range(k))[::-1], list(range(k, 2 * k))]
        faces += [[j, (j + 1) % k, k + (j + 1) % k, k + j] for j in range(k)]
        sets.append(ConvexSet(A, b, V, faces))
    zc = 0.5 * (z0 + z1)
    lo, hi = flat.box
    return Realization(
        dim=3, n=flat.n, labels=flat.labels, target=flat.target, sets=sets, realized=flat.realized,
        status="realized", check="exact", reasons=[], sizes={w: v * (z1 - z0) for w, v in flat.sizes.items()},
        label_points={w: np.r_[p, zc] for w, p in flat.label_points.items()},
        box=np.array([np.r_[lo, z0 - 0.4], np.r_[hi, z1 + 0.4]]),
        anchors={w: np.r_[p, zc] for w, p in flat.anchors.items()}, tries=flat.tries, seed=flat.seed,
        radii=dict(flat.radii), lifted_from=2,
    )


def _anneal(n, words, dim, anchors, r, rng, grid, steps):
    """Simulated annealing over anchor positions and radii; returns the best (anchors, radii) seen."""
    s = _Search(n, words, dim, rng, grid)
    member = s.masks(s.sets(anchors, r), {})
    f, hard = s.score(member)
    best = (f, anchors.copy(), r.copy())
    if hard == 0:
        return anchors, r
    T0, T1 = 2.0, 0.02
    m = len(words)
    for k in range(steps):
        T = T0 * (T1 / T0) ** (k / max(steps - 1, 1))
        A2, r2 = anchors.copy(), r.copy()
        u = rng.random()
        j = int(rng.integers(m))
        touched = sorted(words[j])
        if u < 0.04:  # all radii together
            r2 = np.clip(r * np.exp(0.2 * rng.standard_normal()), 0.004, 0.4)
            touched = None
        elif u < 0.16:  # one word's radius
            r2[j] = float(np.clip(r[j] * np.exp(0.35 * rng.standard_normal()), 0.004, 0.4))
        elif u < 0.22:  # jump
            A2[j] = 0.05 + 0.9 * rng.random(dim)
        elif u < 0.28 and m > 1:  # swap two anchors
            j2 = int(rng.integers(m))
            A2[[j, j2]] = A2[[j2, j]]
            touched = sorted(words[j] | words[j2])
        else:  # nudge
            A2[j] = np.clip(A2[j] + (0.02 + 0.2 * T / T0) * rng.standard_normal(dim), 0.0, 1.0)
        member2 = s.masks(s.sets(A2, r2, touched), member)
        f2, hard2 = s.score(member2)
        if f2 <= f or rng.random() < np.exp(-(f2 - f) / T):
            anchors, r, member, f = A2, r2, member2, f2
            if f < best[0]:
                best = (f, anchors.copy(), r.copy())
            if hard2 == 0:
                return anchors, r
    return best[1], best[2]


def _polish(n, words, dim, anchors, r, rng, grid, steps):
    """Keep a realization and make its smallest regions larger (for a readable picture).

    Moves that lose a word or add one on the search grid are rejected; among the rest, the smallest region
    (in grid points) is made as large as possible, then the sets are kept compact.  The exact check is redone
    by the caller.
    """
    s = _Search(n, words, dim, rng, grid)
    member = s.masks(s.sets(anchors, r), {})
    targets = [_mask(w) for w in words]

    def quality(mem):
        f, hard = s.score(mem)
        if hard or f > 0:
            return None
        c = s.counts(mem)
        sizes = np.array([c[m] for m in targets], float)
        covered = len(s.X) - c[0]
        return float(np.log(sizes).min() + 0.3 * np.log(sizes).mean() - 0.5 * np.log(max(covered, 1)))

    q = quality(member)
    if q is None:
        return anchors, r
    m = len(words)
    T0, T1 = 0.3, 0.003
    best = (q, anchors.copy(), r.copy())
    for k in range(steps):
        T = T0 * (T1 / T0) ** (k / max(steps - 1, 1))
        A2, r2 = anchors.copy(), r.copy()
        j = int(rng.integers(m))
        if rng.random() < 0.25:
            r2[j] = float(np.clip(r[j] * np.exp(0.2 * rng.standard_normal()), 0.004, 0.4))
        else:
            A2[j] = np.clip(A2[j] + 0.03 * rng.standard_normal(dim), 0.0, 1.0)
        member2 = s.masks(s.sets(A2, r2, sorted(words[j])), member)
        q2 = quality(member2)
        if q2 is None:
            continue
        if q2 >= q or rng.random() < np.exp((q2 - q) / T):
            anchors, r, member, q = A2, r2, member2, q2
            if q > best[0]:
                best = (q, anchors.copy(), r.copy())
    return best[1], best[2]
