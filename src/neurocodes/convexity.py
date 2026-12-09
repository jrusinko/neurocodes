r"""Denoised codes, local obstructions to convexity, and margin certificates.

Three steps, matching docs/theory/margin-certificates.md:

1. **Denoised code.**  The statistical canonical form ``SCF`` (from
   :func:`neurocodes.noise.significant_relations`) defines the code
   :math:`V(\mathrm{SCF}) = \{w : f(w) = 0 \ \forall f \in \mathrm{SCF}\}`
   (:func:`denoised_code`).  The raw code is useless for convexity questions
   because noise eventually produces every word (theory notes, Proposition 5).

2. **Local obstructions** (Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu,
   Youngs, *What makes a neural code convex?*, SIAGA 2017, Theorem 1.3).  A
   code containing the empty word has no local obstructions iff it contains
   every face of its simplicial complex whose link is not contractible (the
   *mandatory* codewords).  Convex codes have none.  Only intersections of
   facets can be mandatory (otherwise the link is a cone).  Contractibility is
   decided as far as cheaply possible: a cone or a complex that collapses to a
   point is contractible; nonzero reduced homology over GF(2) proves
   non-contractibility; anything else is reported as ``"undetermined"``.

3. **Margin certificate.**  Denoising deletes words, and deleting words can
   only create obstructions (Proposition 6); a convex code can be denoised
   into one with an obstruction (Proposition 7).  So each obstruction comes
   with the relations that removed the word, their ``kappa-hat``, and
   confidence bounds (:func:`certify_obstruction`):

   * ``m_bar``: if the true code had the word, or had any face that would
     change the word's link, the region involved would have probability at
     most ``m_bar``.  The obstruction is real unless the true code has an atom
     of probability at most ``m_bar``.  No data can remove this proviso
     (Proposition A of the margin note: the margin has no nontrivial
     confidence lower bound).
   * ``gamma_lower``: a lower confidence bound on the regions of the words
     that span the word's link, so the link itself is real.
   * ``word_lower``: a lower confidence bound on the region where exactly the
     word is active among its star's neurons.  If positive, the data show the
     word (or a larger star) is real and the obstruction is an artifact of
     denoising: verdict ``"refuted"``.

The noise enters only through *upper bounds* on each cell's false-positive
rate (``false_positive``) and dropout rate (``dropout``), which the user
supplies (defaults 0: the noise-free reading).  Bounds assume independent
bins; with activity in episodes of about ``L`` bins, pass ``block=L``
(valid for ``(L-1)``-dependent bins, theory notes Theorem 9).  The guarantee
also needs the bins used for the bounds to be separate from those used to
find the obstruction: split with :func:`split_bins` and pass ``holdout=`` to
:func:`convexity_report` (margin note, Section 4.1).
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from .algebra import PseudoMonomial
from .code import NeuralCode

# ---------------------------------------------------------------- denoised code


def _as_pm(rel) -> PseudoMonomial:
    return rel if isinstance(rel, PseudoMonomial) else rel.pm


def denoised_code(
    relations: Iterable,
    n: int,
    observed: NeuralCode | Iterable | None = None,
    max_words: int = 200_000,
) -> set[frozenset]:
    r"""The code :math:`V(\mathrm{SCF})` cut out by a set of relations.

    Parameters
    ----------
    relations: pseudo-monomials or :class:`~neurocodes.noise.ScoredRelation`.
    n: number of neurons.
    observed: if given, return only the words of :math:`V` that also occur in
        this code (or iterable of words), plus the empty word.  Without it the
        whole variety is enumerated, which is what the theory calls the
        denoised code; it can be huge when few relations were certified.
    max_words: raise ``ValueError`` rather than enumerate more words than this.
    """
    pms = [_as_pm(r) for r in relations]
    if observed is not None:
        words = observed.codewords if isinstance(observed, NeuralCode) else {frozenset(w) for w in observed}
        out = {w for w in words if not any(p(w) for p in pms)}
        if not any(p(frozenset()) for p in pms):
            out.add(frozenset())
        return out
    type1 = [p.sigma for p in pms if not p.tau]
    by_vertex: dict[int, list[frozenset]] = {}
    for s in type1:
        if s:
            by_vertex.setdefault(max(s), []).append(s)
    others = [p for p in pms if p.tau or not p.sigma]
    # depth-first enumeration of the complex {w : no Type-1 sigma inside w},
    # adding vertices in increasing order; a Type-1 relation is checked when its
    # largest vertex is added.
    out: set[frozenset] = set()
    count = 0
    stack: list[tuple[frozenset, int]] = [(frozenset(), 0)]
    if any(not s for s in type1):  # the relation "1": empty variety
        return set()
    while stack:
        w, start = stack.pop()
        count += 1
        if count > max_words:
            raise ValueError(f"denoised code has more than {max_words} words; restrict the neurons or pass observed=")
        if not any(p(w) for p in others):
            out.add(w)
        for k in range(start, n):
            nw = w | {k}
            if any(s <= nw for s in by_vertex.get(k, ())):
                continue
            stack.append((nw, k + 1))
    return out


# ------------------------------------------------------------ simplicial tools


def facets(words: Iterable[frozenset]) -> list[frozenset]:
    """Maximal words (the facets of the simplicial complex the words generate)."""
    ws = sorted({frozenset(w) for w in words}, key=len, reverse=True)
    out: list[frozenset] = []
    for w in ws:
        if not any(w <= f for f in out):
            out.append(w)
    return out


def facet_intersections(fac: Sequence[frozenset]) -> set[frozenset]:
    """All nonempty intersections of one or more facets."""
    found = {f for f in fac if f}
    frontier = set(found)
    while frontier:
        new = set()
        for a in frontier:
            for f in fac:
                c = a & f
                if c and c not in found:
                    new.add(c)
        found |= new
        frontier = new
    return found


def link_facets(fac: Sequence[frozenset], sigma: frozenset) -> list[frozenset]:
    """Facets of the link of ``sigma`` in the complex with facets ``fac``."""
    return facets(f - sigma for f in fac if sigma <= f)


def _all_faces(fac: Sequence[frozenset], max_faces: int) -> set[frozenset]:
    faces: set[frozenset] = set()
    for f in fac:
        if len(f) > 22:
            raise ValueError("link facet too large to enumerate")
        for k in range(len(f) + 1):
            for c in combinations(sorted(f), k):
                faces.add(frozenset(c))
                if len(faces) > max_faces:
                    raise ValueError("link too large to enumerate")
    return faces


def _gf2_rank(rows: list[int]) -> int:
    rank = 0
    pivots: dict[int, int] = {}
    for r in rows:
        while r:
            top = r.bit_length() - 1
            if top in pivots:
                r ^= pivots[top]
            else:
                pivots[top] = r
                rank += 1
                break
    return rank


def reduced_betti_gf2(fac: Sequence[frozenset], max_faces: int = 50_000) -> tuple[int, ...]:
    r"""Reduced Betti numbers over GF(2), :math:`\tilde\beta_{-1}, \tilde\beta_0, \dots`.

    ``fac`` are the facets.  The void complex (no faces) is not represented;
    ``[frozenset()]`` is the complex :math:`\{\emptyset\}`, whose only reduced
    Betti number is :math:`\tilde\beta_{-1} = 1`.
    """
    faces = _all_faces(fac, max_faces)
    by_dim: dict[int, list[frozenset]] = {}
    for f in faces:
        by_dim.setdefault(len(f) - 1, []).append(f)
    top = max(by_dim)
    index = {d: {f: i for i, f in enumerate(sorted(by_dim[d], key=sorted))} for d in by_dim}
    ranks = {}
    for d in range(0, top + 1):  # boundary from dim d to dim d-1
        rows = []
        lower = index.get(d - 1, {})
        for f in by_dim.get(d, []):
            r = 0
            for v in f:
                r |= 1 << lower[f - {v}]
            rows.append(r)
        ranks[d] = _gf2_rank(rows)
    betti = []
    for d in range(-1, top + 1):
        betti.append(len(by_dim.get(d, [])) - ranks.get(d, 0) - ranks.get(d + 1, 0))
    return tuple(betti)


def _is_cone(fac: Sequence[frozenset]) -> bool:
    if not fac:
        return False
    common = frozenset.intersection(*fac)
    return bool(common)


def _collapses_to_point(fac: Sequence[frozenset], max_faces: int = 50_000) -> bool:
    """Greedy elementary collapses; True means the complex is collapsible (so contractible).

    False does not prove non-contractibility (greedy collapsing can get stuck).
    """
    faces = _all_faces(fac, max_faces)
    faces.discard(frozenset())
    if not faces:
        return False
    cofaces: dict[frozenset, set] = {f: set() for f in faces}
    for f in faces:
        for v in f:
            g = f - {v}
            if g:
                cofaces[g].add(f)
    changed = True
    while changed and len(faces) > 1:
        changed = False
        for g in list(faces):
            if g not in faces or len(cofaces[g]) != 1:
                continue
            (f,) = cofaces[g]
            # g is a free face of f: remove both
            for h in (g, f):
                faces.discard(h)
                for v in h:
                    k = h - {v}
                    if k in cofaces:
                        cofaces[k].discard(h)
            changed = True
    return len(faces) == 1


def link_status(link: Sequence[frozenset]) -> tuple[str, tuple[int, ...] | None]:
    """Classify a link given by its facets.

    Returns ``("contractible", None)`` for a cone or collapsible complex,
    ``("non-contractible", betti)`` when some reduced GF(2) Betti number is
    nonzero, and ``("undetermined", betti)`` otherwise (acyclic over GF(2)
    but not shown collapsible; rare for small complexes).
    """
    if _is_cone(link):
        return "contractible", None
    betti = reduced_betti_gf2(link)
    if any(betti):
        return "non-contractible", betti
    if _collapses_to_point(link):
        return "contractible", betti
    return "undetermined", betti


@dataclass
class LocalObstruction:
    """A face of the code's complex, missing from the code, whose link is not contractible."""

    word: frozenset
    link: list[frozenset]  # facets of the link
    status: str  # "non-contractible" (a proved local obstruction) or "undetermined"
    betti: tuple[int, ...] | None

    def describe(self, labels=None) -> str:
        lab = labels or {}

        def name(w):
            return "{" + ",".join(str(lab[i]) if lab else str(i) for i in sorted(w)) + "}"

        return f"{name(self.word)} missing; link facets " + " ".join(name(f) for f in self.link)


def local_obstructions(words: Iterable, include_undetermined: bool = True) -> list[LocalObstruction]:
    r"""Mandatory codewords missing from a code (Curto et al. 2017, Theorem 1.3).

    The code is taken to contain the empty word (their convention), so the
    empty face is never an obstruction.  A nonempty answer with status
    ``"non-contractible"`` proves the code is not convex (in any dimension);
    an empty answer does not prove convexity.
    """
    code = {frozenset(w) for w in words} | {frozenset()}
    fac = facets(code)
    out = []
    for sigma in sorted(facet_intersections(fac), key=lambda s: (len(s), sorted(s))):
        if sigma in code:
            continue
        lk = link_facets(fac, sigma)
        try:
            status, betti = link_status(lk)
        except ValueError:  # too many faces for the homology computation
            status, betti = "undetermined", None
        if status == "contractible" or (status == "undetermined" and not include_undetermined):
            continue
        out.append(LocalObstruction(sigma, sorted(lk, key=lambda f: (len(f), sorted(f))), status, betti))
    return out


# ----------------------------------------------------------- confidence bounds


def _kl(p: float, q: float) -> float:
    eps = 1e-300
    out = 0.0
    if p > 0:
        out += p * math.log(p / max(q, eps))
    if p < 1:
        out += (1 - p) * math.log((1 - p) / max(1 - q, eps))
    return out


def binomial_upper(count: float, T: int, alpha: float, block: int = 1) -> float:
    r"""Upper confidence bound for a probability from ``count`` successes in ``T`` bins.

    Chernoff (KL) bound: the largest ``q`` with
    :math:`\lfloor T/b\rfloor\,\mathrm{kl}(\hat p, q)\le\ln(b/\alpha)`, ``b = block``.
    Valid at level ``alpha`` for independent bins (``b = 1``) and for
    ``(b-1)``-dependent bins (split into ``b`` interleaved independent
    subsequences; margin note, Lemma B).
    """
    if T <= 0:
        return 1.0
    return _binomial_upper_log(count, T, math.log(block / alpha), block)


def _binomial_upper_log(count: float, T: int, log_b_over_alpha: float, block: int = 1) -> float:
    """:func:`binomial_upper` with the level given as ``ln(block / alpha)`` (no underflow for tiny levels)."""
    if T <= 0:
        return 1.0
    ph = count / T
    teff = T // block
    if teff <= 0 or not math.isfinite(log_b_over_alpha):
        return 1.0
    target = log_b_over_alpha / teff
    lo, hi = ph, 1.0
    if _kl(ph, 1.0 - 1e-15) <= target:
        return 1.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if _kl(ph, mid) > target:
            hi = mid
        else:
            lo = mid
    return hi


def binomial_lower(count: float, T: int, alpha: float, block: int = 1) -> float:
    """Lower confidence bound, the mirror image of :func:`binomial_upper`."""
    if T <= 0:
        return 0.0
    return 1.0 - binomial_upper(T - count, T, alpha, block)


# --------------------------------------------------------------- certificates


def _per_cell(x, n) -> np.ndarray:
    a = np.broadcast_to(np.asarray(x, dtype=float), (n,)).copy()
    if np.any(a < 0) or np.any(a >= 1):
        raise ValueError("noise-rate bounds must lie in [0, 1)")
    return a


@dataclass
class RemovingRelation:
    """A relation of the SCF that vanishes nowhere on the obstruction word (so removed it)."""

    relation: object  # ScoredRelation or neurocodes.calibrated.CalibratedRelation
    fragile: bool  # kappa-hat within a factor 2 of max_ratio (or the calibrated test's own flag)

    @property
    def kappa_hat(self) -> float:
        r = self.relation
        return r.observed / r.expected if r.expected else float("nan")


@dataclass
class MarginCertificate:
    word: frozenset
    star: frozenset  # the word and its link's vertices
    T: int
    alpha: float
    word_count: int  # bins in which, among the star's neurons, exactly `word` is active
    word_upper: float  # upper bound on that region's probability (noise-corrected)
    word_lower: float  # lower bound on it (noise-corrected); > 0 refutes
    outside_count: int  # bins with the word active and some neuron outside the star active
    outside_upper: float
    # (sigma ∪ tau, count, upper) for each minimal non-face tau of the link
    nonface_bounds: list[tuple[frozenset, int, float]]
    span_bounds: list[tuple[frozenset, int, float]]  # (star facet, count, lower)
    m_bar: float
    gamma_lower: float
    removed_by: list[RemovingRelation] = field(default_factory=list)
    n_bounds: int = 0  # confidence statements, each at level alpha / n_bounds
    resolution: float | None = None  # m0: atoms smaller than this are assumed absent (Section 5)
    noise_floor: float = math.nan  # plug-in estimate of m_bar as T -> infinity (Proposition G(b))

    @property
    def certifiable(self) -> bool:
        """False when the estimated noise floor is at or above the resolution m0.

        Then more bins of the same kind would not make the verdict "certified"
        (Proposition G(b), with the point estimates in place of the true
        pattern probabilities and the rate bounds in place of the rates).
        """
        return self.resolution is None or not (self.noise_floor >= self.resolution)

    @property
    def ratio(self) -> float:
        return self.gamma_lower / self.m_bar if self.m_bar > 0 else math.inf

    @property
    def verdict(self) -> str:
        """``"refuted"``, ``"certified"`` or ``"inconclusive"``.

        Certified means: real unless the true code has an atom <= ``m_bar``.
        With a ``resolution`` m0 the test is ``m_bar < m0`` (Theorem D with the
        stated assumption that no atom is smaller than m0); without one it is
        the heuristic ``m_bar < gamma_lower``.
        """
        if self.word_lower > 0:
            return "refuted"
        bar = self.gamma_lower if self.resolution is None else self.resolution
        if self.gamma_lower > 0 and self.m_bar < bar:
            return "certified"
        return "inconclusive"

    def summary(self, labels=None) -> str:
        lab = labels or {}

        def name(w):
            return "{" + ",".join(str(lab[i]) if lab else str(i) for i in sorted(w)) + "}"

        proviso = " (real unless the true code has an atom <= m_bar)" if self.verdict == "certified" else ""
        rel = "; ".join(
            f"{r.relation.describe(labels)} (kappa^={r.kappa_hat:.3f}{', fragile' if r.fragile else ''})"
            for r in self.removed_by
        )
        floor = "" if self.certifiable else f" Noise floor {self.noise_floor:.2e} >= m0: more data cannot certify."
        return (
            f"{name(self.word)}: {self.verdict}{proviso}. m_bar={self.m_bar:.2e}, gamma_lower={self.gamma_lower:.2e}, "
            f"word seen {self.word_count}/{self.T} (lower bound {self.word_lower:.2e}). Removed by: {rel or 'none'}."
            + floor
        )


def _minimal_nonfaces(link: Sequence[frozenset], max_faces: int = 200_000) -> list[frozenset]:
    """All minimal non-faces of a complex (given by facets) on its own vertex set.

    A minimal non-face ``s`` has ``s - {v}`` a face for every ``v`` in ``s``, so
    it is a face plus one vertex; enumerating those candidates costs
    (number of faces) x (number of vertices), whatever the number of vertices.
    """
    verts = sorted(set().union(*link)) if link else []
    faces = _all_faces(link, max_faces) if link else {frozenset()}
    out = set()
    for f in faces:
        for v in verts:
            if v in f:
                continue
            s = f | {v}
            if len(s) >= 2 and s not in faces and all(s - {u} in faces for u in s):
                out.add(s)
    return sorted(out, key=lambda x: (len(x), sorted(x)))


def certify_obstruction(
    raw: NeuralCode,
    denoised: Iterable,
    word: frozenset,
    relations: Sequence = (),
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    block=1,
    max_ratio: float | None = None,
    resolution: float | None = None,
) -> MarginCertificate:
    r"""Margin certificate for one local obstruction of a denoised code.

    Parameters
    ----------
    raw: the observed code with counts (bins).
    denoised: the denoised code (e.g. :func:`denoised_code`).
    word: the obstruction (a face of the denoised code's complex missing from it).
    relations: the SCF; those with ``f(word) = 1`` are reported as having
        removed the word, with their kappa-hat.
    false_positive, dropout: upper bounds on each cell's rates (scalars or
        length-``n`` arrays).  Zero means the noise-free reading.
    alpha: the bounds hold simultaneously with probability >= 1 - alpha
        (Bonferroni over this obstruction's bounds).
    block: episode length in bins; bounds are valid for ``(block-1)``-dependent bins.
        Either one integer, or a length-``n`` array of per-cell lengths (e.g.
        :func:`neurocodes.calibrated.autocorrelation_times` computed on the
        selection half); each bound then uses the largest length among the
        cells its pattern involves (margin note, Section 4.4).
    max_ratio: the ``max_ratio`` used for the SCF; a removing relation is
        flagged fragile when its kappa-hat exceeds ``max_ratio / 2``, or when
        it is a calibrated relation that flags itself fragile.
    resolution: the m0 of Section 5; the verdict is then ``certified`` iff
        ``m_bar < m0`` (and the link is shown real).

    See docs/theory/margin-certificates.md, Theorem D, for what the bounds mean.
    """
    n = raw.n
    eps = _per_cell(false_positive, n)
    dlt = _per_cell(dropout, n)
    word = frozenset(word)
    code = {frozenset(w) for w in denoised} | {frozenset()}
    fac = facets(code)
    star_facets = [f for f in fac if word <= f]
    if not star_facets:
        raise ValueError("word is not a face of the denoised code's complex")
    star = frozenset().union(*star_facets)
    lk = link_facets(fac, word)
    nonfaces = _minimal_nonfaces(lk)

    words = list(raw.counts)
    W = np.zeros((len(words), n), dtype=bool)
    for r, w in enumerate(words):
        W[r, list(w)] = True
    cnt = np.array([raw.counts[w] for w in words], dtype=float)
    T = int(cnt.sum())
    star_l = sorted(star)
    outside = [k for k in range(n) if k not in star]
    per_cell = np.ndim(block) > 0
    if per_cell:
        bl = np.asarray(block, dtype=int)
        if bl.shape != (n,) or np.any(bl < 1):
            raise ValueError("block must be a positive integer or one positive integer per cell")

    def blk(cells) -> int:
        return int(max(bl[list(cells)])) if per_cell and len(cells) else (1 if per_cell else int(block))

    b_star = blk(star_l)

    def restricted_equals(w):
        m = np.ones(len(words), dtype=bool)
        for i in star_l:
            m &= W[:, i] if i in w else ~W[:, i]
        return int(cnt[m].sum())

    def all_on(s):
        return W[:, sorted(s)].all(axis=1) if s else np.ones(len(words), dtype=bool)

    # one bound each: word upper/lower, non-faces, outside, star facets, plus the
    # upper bounds on the Hamming neighbours used by the sharp lower bounds
    neighbours = {w ^ {i} for w in [word, *star_facets] for i in star}
    k_bounds = 2 + len(nonfaces) + len(star_facets) + (1 if outside else 0) + len(neighbours)
    a = alpha / k_bounds

    def on_factor(s):
        return float(np.prod(1 - dlt[sorted(s)])) if s else 1.0

    # word region: exactly `word` among the star (upper and lower bounds)
    wc = restricted_equals(word)
    off_part = sorted(star - word)
    keep = on_factor(word) * (float(np.prod(1 - eps[off_part])) if off_part else 1.0)
    w_up = min(1.0, binomial_upper(wc, T, a, b_star) / keep)

    def eta(w):
        cand = [eps[i] for i in w] + [dlt[j] for j in star - w]
        return max(cand) if cand else 0.0

    nb_upper: dict[frozenset, float] = {}

    def upper_region(v):
        if v not in nb_upper:
            off = sorted(star - v)
            k = on_factor(v) * (float(np.prod(1 - eps[off])) if off else 1.0)
            nb_upper[v] = min(1.0, binomial_upper(restricted_equals(v), T, a, b_star) / k)
        return nb_upper[v]

    def lower_region(w, c):
        lo = binomial_lower(c, T, a, b_star)
        e = eta(w)
        crude = (lo - e) / (1 - e)  # Proposition C(d)
        # Proposition C(e): contamination from one-flip neighbours (each at most its
        # upper bound, times its flip rate) and from everything else (at most the
        # product of the two largest flip rates), with total mass at most 1.
        rate = {i: (eps[i] if i in w else dlt[i]) for i in star}
        top = sorted(rate.values(), reverse=True)
        eta2 = top[0] * top[1] if len(top) > 1 else 0.0
        items = sorted(((rate[i], upper_region(w ^ {i})) for i in star), reverse=True)
        items.append((eta2, 1.0))
        items.sort(reverse=True)
        room, contam = 1.0, 0.0
        for r_i, cap in items:
            take = min(cap, room)
            contam += take * r_i
            room -= take
            if room <= 0:
                break
        return max(0.0, crude, lo - contam)

    w_lo = lower_region(word, wc)

    # faces that would change the link
    ob = []
    for tau in nonfaces:
        s = word | tau
        c = int(cnt[all_on(s)].sum())
        ob.append((s, c, min(1.0, binomial_upper(c, T, a, blk(sorted(s))) / on_factor(s))))
    out_c, out_up = 0, 0.0
    if outside:
        m = all_on(word) & W[:, outside].any(axis=1)
        out_c = int(cnt[m].sum())
        out_up = min(
            1.0,
            binomial_upper(out_c, T, a, blk(sorted(word) + outside))
            / (on_factor(word) * float(np.min(1 - dlt[outside]))),
        )
    m_bar = max([w_up, out_up] + [b for _, _, b in ob])
    # Proposition G(b): the same patterns at their point estimates, divided by the same noise factors
    floor = [wc / T / keep if T else math.nan] + [c / T / on_factor(s) if T else math.nan for s, c, _ in ob]
    if outside and T:
        floor.append(out_c / T / (on_factor(word) * float(np.min(1 - dlt[outside]))))
    noise_floor = min(1.0, max(floor)) if T else math.nan

    span = []
    for f in star_facets:
        c = restricted_equals(f)
        span.append((f, c, lower_region(f, c)))
    gamma = min(b for _, _, b in span)

    removed = []
    for r in relations:
        if isinstance(r, PseudoMonomial) or not hasattr(r, "expected"):
            continue
        if r.pm(word):
            kh = r.observed / r.expected if r.expected else float("nan")
            fragile = bool(getattr(r, "fragile", False)) or (max_ratio is not None and kh > max_ratio / 2)
            removed.append(RemovingRelation(r, fragile))
    return MarginCertificate(
        word=word,
        star=star,
        T=T,
        alpha=alpha,
        word_count=wc,
        word_upper=w_up,
        word_lower=w_lo,
        outside_count=out_c,
        outside_upper=out_up,
        nonface_bounds=ob,
        span_bounds=span,
        m_bar=m_bar,
        gamma_lower=gamma,
        removed_by=removed,
        n_bounds=k_bounds,
        resolution=resolution,
        noise_floor=noise_floor,
    )


@dataclass
class ConvexityReport:
    denoised: set[frozenset]
    obstructions: list[LocalObstruction]
    certificates: list[MarginCertificate]
    relations: list = field(default_factory=list)
    false_positive: np.ndarray | None = None  # rate bounds used (certify_convexity)
    dropout: np.ndarray | None = None
    block: np.ndarray | None = None  # per-cell episode lengths used (certify_convexity)
    pruned: set = field(default_factory=set)  # observed words dropped by supported_words

    def summary(self, labels=None) -> str:
        head = f"denoised code ({len(self.denoised)} words"
        if self.pruned:
            head += f"; {len(self.pruned)} unsupported observed words pruned"
        head += ")"
        if not self.obstructions:
            if self.pruned and self.denoised <= {frozenset()}:
                return head + (
                    ": pruning left only the empty word, so the data do not show any atom is non-empty"
                    " under these noise-rate bounds; no conclusion about convexity"
                )
            return head + ": no local obstructions found"
        lines = [f"{head}: {len(self.obstructions)} local obstruction(s)"]
        for o, c in zip(self.obstructions, self.certificates):
            lines.append(f"  [{o.status}] {c.summary(labels)}")
        return "\n".join(lines)


def convexity_report(
    raw: NeuralCode,
    relations: Sequence,
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    block=1,
    max_ratio: float | None = None,
    observed_only: bool = False,
    max_words: int = 200_000,
    holdout: NeuralCode | None = None,
    familywise: bool = True,
    resolution: float | None = None,
    prune: bool = False,
    prune_rates: tuple | None = None,
    prune_alpha: float = 0.05,
    prune_block=None,
    prune_family: str = "size",
    prune_max_size: int | None = None,
) -> ConvexityReport:
    """Denoise with ``relations``, find local obstructions, and certify each one.

    ``relations`` is usually the output of
    :func:`neurocodes.noise.significant_relations` on ``raw``.  With
    ``observed_only`` the denoised code keeps only words seen in ``raw``
    (needed when few relations were certified and the variety is huge).

    ``holdout``: bins *not* used to find ``relations`` (see :func:`split_bins`).
    The certificates are then computed on them, which is what the guarantee
    of Theorem D needs: the obstruction and its star are chosen from ``raw``,
    and confidence bounds computed on the same bins are not valid after that
    selection (margin note, Section 4.1).  Without a holdout the bounds are
    descriptive.

    ``familywise``: divide ``alpha`` by the number of obstructions, so that
    all certificates hold simultaneously with probability >= 1 - alpha
    (margin note, Proposition H).  With ``False`` each holds on its own.

    ``prune``: also drop words of ``raw`` whose atom the data do not show
    (:func:`supported_words` at level ``prune_alpha``, with noise-rate bounds
    ``prune_rates = (false_positive, dropout)`` estimated on ``raw`` only;
    default: the certificate's rates).  Implies ``observed_only``.  Pass
    ``prune_rates`` whenever the certificate's rates come from the holdout,
    so the denoised code does not depend on it.  ``prune_block`` (default
    ``block``) is the episode length used by the pruning bounds; any choice
    leaves the certificates valid, since pruning only looks at ``raw``.
    ``prune_family`` and ``prune_max_size`` are passed to
    :func:`supported_words` as ``family`` and ``max_size``.
    """
    den = denoised_code(relations, raw.n, observed=raw if (observed_only or prune) else None, max_words=max_words)
    if prune:
        fp, dr = prune_rates if prune_rates is not None else (false_positive, dropout)
        kept = supported_words(
            raw,
            fp,
            dr,
            prune_alpha,
            block if prune_block is None else prune_block,
            family=prune_family,
            max_size=prune_max_size,
        )
        pruned = {w for w in den if w not in kept}
        den -= pruned
    else:
        pruned = set()
    obs = local_obstructions(den)
    data = raw if holdout is None else holdout
    a = alpha / len(obs) if (familywise and obs) else alpha
    certs = [
        certify_obstruction(data, den, o.word, relations, false_positive, dropout, a, block, max_ratio, resolution)
        for o in obs
    ]
    return ConvexityReport(den, obs, certs, list(relations), pruned=pruned)


def _log_comb(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def size_weighted_levels(n: int, alpha: float, max_size: int | None = None, weights=None, classes: bool = False):
    r"""Per-word log-levels of the size-weighted family of bounds (margin note, Proposition J′).

    Returns two functions of a word size ``s``: ``log_lower(s)`` and
    ``log_upper(s)``, each giving :math:`\ln(1/\beta)` for the level
    :math:`\beta` of the Lemma B lower bound of a nonempty word of size ``s``
    (resp. the upper bound of any word of size ``s``); ``inf`` means level 0
    (no bound: lower bound 0, upper bound 1).  The levels are
    :math:`\beta=\alpha\,\omega_s/\binom{n}{s}` with size weights fixed
    before the data, so the whole family of all :math:`2^n-1` lower and
    :math:`2^n` upper bounds has total level at most ``alpha`` whatever words
    are later looked at.

    ``weights``: ``(lower, upper)``, sequences indexed by size (``lower[0]`` is
    ignored), non-negative with total at most 1.  Default: geometric,
    :math:`\omega^L_s=2^{-s-1}` (s ≥ 1) and :math:`\omega^U_s=2^{-s-2}` (s ≥ 0),
    restricted to ``s <= max_size`` (lower) and ``s <= max_size + 1`` (upper)
    when ``max_size`` is given, then renormalised to total 1.  ``max_size`` must also be
    fixed before the data.

    ``classes=True`` (Proposition J″) replaces the per-word upper bounds by
    upper bounds for the *flip classes* of each word ``w``: for every pair
    ``(a, b) != (0, 0)`` the event that the observed word misses exactly
    ``a`` cells of ``w`` and has exactly ``b`` cells outside it.  A word of
    size ``s`` has :math:`m_s=(s+1)(n-s+1)-1` classes; each gets the level
    :math:`\alpha\,\omega^C_s/(\binom ns m_s)`.  Returns
    ``(log_lower, log_class)``.  Default weights
    :math:`\omega^L_s=\omega^C_s=2^{-s-1}` (s ≥ 1, ``s <= max_size``),
    renormalised; ``weights`` is then ``(lower, class)``.
    """
    if classes:
        top = n if max_size is None else max(1, min(int(max_size), n))
        if weights is None:
            lo = [0.0] + [2.0 ** (-s - 1) if s <= top else 0.0 for s in range(1, n + 1)]
            cl = list(lo)
            tot = sum(lo) + sum(cl)
            lo, cl = [x / tot for x in lo], [x / tot for x in cl]
        else:
            lo, cl = ((list(map(float, w)) + [0.0] * (n + 1))[: n + 1] for w in weights)
            lo[0] = cl[0] = 0.0
            if min(lo + cl) < 0 or sum(lo) + sum(cl) > 1 + 1e-12:
                raise ValueError("size weights must be non-negative with total at most 1")

        def f_lo(s: int) -> float:
            w = lo[s] if 1 <= s <= n else 0.0
            return math.inf if w <= 0 else math.log(1 / alpha) - math.log(w) + _log_comb(n, s)

        def f_cl(s: int) -> float:
            w = cl[s] if 1 <= s <= n else 0.0
            m = (s + 1) * (n - s + 1) - 1
            return math.inf if w <= 0 else math.log(1 / alpha) - math.log(w) + _log_comb(n, s) + math.log(m)

        return f_lo, f_cl
    if weights is None:
        top = n if max_size is None else max(1, min(int(max_size), n))
        lo = [0.0] + [2.0 ** (-s - 1) if s <= top else 0.0 for s in range(1, n + 1)]
        up = [2.0 ** (-s - 2) if s <= top + 1 else 0.0 for s in range(n + 1)]
        tot = sum(lo) + sum(up)
        lo = [x / tot for x in lo]
        up = [x / tot for x in up]
    else:
        lo, up = (list(map(float, w)) for w in weights)
        lo = (lo + [0.0] * (n + 1))[: n + 1]
        up = (up + [0.0] * (n + 1))[: n + 1]
        lo[0] = 0.0
        if min(lo + up) < 0 or sum(lo) + sum(up) > 1 + 1e-12:
            raise ValueError("size weights must be non-negative with total at most 1")

    def make(ws):
        def f(s: int) -> float:
            w = ws[s] if 0 <= s <= n else 0.0
            if w <= 0:
                return math.inf
            return math.log(1 / alpha) - math.log(w) + _log_comb(n, s)

        return f

    return make(lo), make(up)


def _supported_words_classes(code, eps, dlt, alpha, b, max_size, size_weights) -> set[frozenset]:
    """Proposition J″ (margin note §4.5): flip-class bounds on each word's own observed share."""
    n, T = code.n, code.total
    log_lo, log_cl = size_weighted_levels(n, alpha, max_size, size_weights, classes=True)
    logb = math.log(b)
    observed = [(v, c) for v, c in code.counts.items() if c > 0]
    V = np.zeros((len(observed), n), dtype=bool)
    for k, (v, _) in enumerate(observed):
        V[k, sorted(v)] = True
    cnt = np.array([c for _, c in observed], dtype=float)
    with np.errstate(divide="ignore"):
        odds_e = np.where(eps < 1, eps / np.where(eps < 1, 1 - eps, 1.0), np.inf)
        odds_d = np.where(dlt < 1, dlt / np.where(dlt < 1, 1 - dlt, 1.0), np.inf)
    ucache: dict[tuple[int, float], float] = {}

    def ubound(count: int, lev_c: float) -> float:
        key = (count, lev_c)
        if key not in ucache:
            ucache[key] = _binomial_upper_log(count, T, logb + lev_c, b) if math.isfinite(lev_c) else 1.0
        return ucache[key]

    out = {frozenset()}
    for w in (v for v, _ in observed if v):
        s = len(w)
        lev, lev_c = log_lo(s), log_cl(s)
        if not math.isfinite(lev):
            continue
        lo = 1.0 - _binomial_upper_log(T - code.counts[w], T, logb + lev, b)
        if lo <= 0:
            continue
        inw = np.zeros(n, dtype=bool)
        inw[sorted(w)] = True
        miss = (~V[:, inw]).sum(axis=1)  # a: cells of w that v lacks (false positives needed)
        extra = V[:, ~inw].sum(axis=1)  # b: cells outside w that v has (dropouts needed)
        mass = np.zeros((s + 1, n - s + 1))
        np.add.at(mass, (miss, extra), cnt)
        oe = np.concatenate(([1.0], np.cumprod(np.sort(odds_e[inw])[::-1])))  # top-a products
        od = np.concatenate(([1.0], np.cumprod(np.sort(odds_d[~inw])[::-1])))  # top-b products
        items = []
        for a in range(s + 1):
            for bb in range(n - s + 1):
                if a == 0 and bb == 0:
                    continue
                with np.errstate(invalid="ignore"):
                    rate = float(oe[a] * od[bb])
                if rate == 0.0 or math.isnan(rate):
                    continue
                cap = ubound(int(mass[a, bb]), lev_c)
                items.append((rate, cap))
        items.sort(reverse=True)
        room, contam = 1.0, 0.0
        for rate, cap in items:
            take = min(cap, room)
            if take <= 0:
                break
            contam += take * rate
            room -= take
        if lo - contam > 0:
            out.add(w)
    return out


def supported_words(
    code: NeuralCode,
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    block=1,
    family: str = "size",
    max_size: int | None = None,
    size_weights=None,
    candidates=None,
    depth: int | None = None,
    sharp: bool | None = None,
) -> set[frozenset]:
    """Observed words whose atom has a positive lower confidence bound (margin note, Propositions J, J′, J″).

    For each observed word ``w`` the probability ``P(W = w)`` is bounded below
    (Lemma B) and the most that noise could have moved there from the other
    words is subtracted: Proposition C(d) and C(e) with ``V`` = all cells, the
    words ``v`` within Hamming distance ``depth`` of ``w`` bounded above by
    C(a) and weighted by the product of their flip rates, every farther word
    by the product of the ``depth + 1`` largest rates.  A word is kept when
    what remains is positive, i.e. the data show that its atom is not empty,
    given the noise-rate bounds.  The empty word is always kept.

    How ``alpha`` is split over the bounds (``family``):

    - ``"size"`` (default, Proposition J′): each bound gets a level fixed
      before the data that depends only on the word's size
      (:func:`size_weighted_levels`, options ``max_size`` and
      ``size_weights``).  With probability >= 1 - alpha every kept word is a
      true codeword, although the words examined are the observed ones.
      Every word's upper bound is already paid for, so ``depth`` (default 2)
      costs no level.
    - ``"candidates"`` (Proposition J): ``candidates`` is a list of words
      fixed before the data (for example from an earlier, independent part
      of the recording); only those words can be kept, and ``alpha`` is split
      equally over their lower bounds and their neighbours' upper bounds.
    - ``"observed"``: the round-5 rule, ``alpha`` split equally over the
      observed words and their neighbours.  The number of bounds is then
      random and the guarantee is **not proved** (margin note, Section 4.5);
      kept for comparison.

    ``depth`` is 1 or 2 (default 2 for ``"size"``, 1 otherwise; ``depth=1``
    is the round-5 rule).

    ``sharp`` (Proposition J″; default ``True`` for ``"size"``, only allowed
    there; ``depth`` is then unused) charges noise differently: every other
    true word ``v`` sends to ``w`` at most its *own* observed share
    ``P(X = W = v)`` times the odds ``r/(1-r)`` of the flips that turn it
    into ``w``, and those shares are bounded class by class (all ``v``
    missing ``a`` cells of ``w`` and having ``b`` cells outside it) by one
    upper bound per class.  This is what keeps true words at high dropout.
    ``sharp=False`` is Proposition J′.

    The guarantee assumes independent bins or
    ``block`` as in Lemma B.  Use it on the *selection* part to drop co-firing
    words produced by false positives that no certified relation removed; the
    holdout certificate stays valid however the denoised code was chosen
    (Section 4.1).
    """
    n = code.n
    eps = np.minimum(_per_cell(false_positive, n), 1.0)
    dlt = np.minimum(_per_cell(dropout, n), 1.0)
    b = int(np.max(block)) if np.ndim(block) > 0 else int(block)
    T = code.total
    if depth is None:
        depth = 2 if family == "size" else 1
    if depth not in (1, 2):
        raise ValueError("depth must be 1 or 2")
    if sharp is None:
        sharp = family == "size"
    if sharp and family != "size":
        raise ValueError('sharp=True needs family="size" (its class bounds are part of the size-weighted family)')
    if family == "candidates":
        if candidates is None:
            raise ValueError('family="candidates" needs a candidate list fixed before the data')
        words = sorted({frozenset(w) for w in candidates if w}, key=sorted)
    elif family in ("size", "observed"):
        words = [w for w in code.counts if w]
    else:
        raise ValueError(f"unknown family {family!r}")
    if not words or T == 0:
        return {frozenset()}
    if sharp:
        return _supported_words_classes(code, eps, dlt, alpha, b, max_size, size_weights)
    if family == "size":
        log_lo, log_up = size_weighted_levels(n, alpha, max_size, size_weights)
    else:
        neigh = {w ^ {i} for w in words for i in range(n)}
        if depth == 2:
            neigh |= {w ^ {i, j} for w in words for i in range(n) for j in range(i + 1, n)}
        flat = math.log((len(words) + len(neigh)) / alpha)
        log_lo = log_up = lambda s: flat  # noqa: E731
    logb = math.log(b)
    with np.errstate(divide="ignore"):
        l_eps, l_dlt = np.log1p(-eps), np.log1p(-dlt)
    base = float(np.sum(l_eps))  # ln of the keep factor of the empty word
    dlog = l_dlt - l_eps  # change when a cell is switched on

    def keep_log(v) -> float:
        return base + (float(np.sum(dlog[sorted(v)])) if v else 0.0)

    u_cache: dict[tuple[int, int], float] = {}

    def u_raw(count: int, size: int) -> float:
        key = (count, size)
        if key not in u_cache:
            u_cache[key] = _binomial_upper_log(count, T, logb + log_up(size), b) if 0 <= size <= n else 1.0
        return u_cache[key]

    def cap(u: float, klog: float) -> float:
        if u >= 1.0 or not math.isfinite(klog):
            return 1.0
        return min(1.0, u * math.exp(-klog))

    observed = [(v, c) for v, c in code.counts.items() if c > 0]
    out = {frozenset()}
    for w in words:
        lev = log_lo(len(w))
        if not math.isfinite(lev):
            continue
        cnt = code.counts.get(w, 0)
        lo = 1.0 - _binomial_upper_log(T - cnt, T, logb + lev, b)
        if lo <= 0:
            continue
        inw = np.zeros(n, dtype=bool)
        inw[sorted(w)] = True
        rate = np.where(inw, eps, dlt)
        sig = np.where(inw, -1, 1)  # size change when the cell is flipped
        top = np.sort(rate)[::-1]
        eta = float(top[0])
        crude = (lo - eta) / (1 - eta) if eta < 1 else -math.inf
        far = float(np.prod(top[: depth + 1])) if n > depth else 0.0
        kw = keep_log(w)
        sw = len(w)
        # neighbours at distance 1 (all counts zero first; observed ones fixed below)
        k1 = kw + sig * dlog
        u1 = np.array([u_raw(0, sw + int(sig[i])) for i in range(n)])
        cap1 = np.minimum(1.0, np.where(u1 >= 1.0, 1.0, u1 * np.exp(-k1)))
        rho = [rate]
        caps = [cap1]
        if depth == 2:
            iu, ju = np.triu_indices(n, 1)
            k2 = kw + sig[iu] * dlog[iu] + sig[ju] * dlog[ju]
            s2 = sw + sig[iu] + sig[ju]
            u2 = np.array([u_raw(0, int(x)) for x in range(n + 1)])[np.clip(s2, 0, n)]
            cap2 = np.minimum(1.0, np.where(u2 >= 1.0, 1.0, u2 * np.exp(-k2)))
            rho.append(rate[iu] * rate[ju])
            caps.append(cap2)
        for v, c in observed:
            d = v ^ w
            if not d or len(d) > depth:
                continue
            ucap = cap(u_raw(c, len(v)), keep_log(v))
            if len(d) == 1:
                (i,) = d
                caps[0][i] = ucap
            else:
                i, j = sorted(d)
                caps[1][i * n - i * (i + 1) // 2 + (j - i - 1)] = ucap
        r_all = np.concatenate(rho + [np.array([far])])
        c_all = np.concatenate(caps + [np.array([1.0])])
        order = np.argsort(-r_all, kind="stable")
        r_s, c_s = r_all[order], c_all[order]
        before = np.concatenate(([0.0], np.cumsum(c_s)[:-1]))
        take = np.clip(np.minimum(c_s, 1.0 - before), 0.0, None)
        contam = float(np.sum(take * r_s))
        if max(crude, lo - contam) > 0:
            out.add(w)
    return out


def split_bins(B: np.ndarray, fraction: float = 0.5, gap: int = 0, labels=None) -> tuple[NeuralCode, NeuralCode]:
    """Split a (bins x neurons) 0/1 matrix in time into a selection part and a holdout part.

    The first ``fraction`` of the bins builds the code used to find relations
    and obstructions; the rest, after dropping ``gap`` bins (use at least the
    episode length, so the parts are nearly independent), is the holdout for
    :func:`convexity_report`.
    """
    B = np.asarray(B).astype(bool)
    cut = int(round(fraction * len(B)))
    if not 0 < cut < len(B) - gap:
        raise ValueError("both parts must be nonempty")
    return NeuralCode.from_binary_matrix(B[:cut], labels), NeuralCode.from_binary_matrix(B[cut + gap :], labels)


# ------------------------------------------------------- estimated noise rates


def noise_rate_bounds(
    active,
    reference=None,
    outside=None,
    alpha: float = 0.05,
    block: int = 1,
    default_false_positive: float = 0.0,
    default_dropout: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Upper confidence bounds on each cell's false-positive and dropout rates, from data.

    ``reference[t, j]`` marks bins known to lie in cell *j*'s field (as in
    :func:`neurocodes.dropout.estimate_dropout`); the share of them in which *j*
    is off estimates ``delta_j``.  ``outside[t, j]`` marks bins known to lie
    outside *j*'s field; the share in which *j* is on estimates ``eps_j``.
    Each estimate is replaced by its Chernoff upper bound (:func:`binomial_upper`,
    with ``block`` for dependent bins), and ``alpha`` is split over all bounds
    computed, so all hold together with probability >= 1 - alpha (margin note,
    Proposition F).  Cells without such bins get the defaults, which are then
    assumptions, not estimates.

    The bins must really be inside (outside) the fields.  Marking them with
    fields estimated from the same activity, as the place-cell pipeline does,
    makes the bounds approximate.

    Returns ``(false_positive, dropout)``, arrays of length n, for
    :func:`certify_obstruction` and :func:`convexity_report`.
    """
    active = np.asarray(active, dtype=bool)
    T, n = active.shape
    eps = np.full(n, float(default_false_positive))
    dlt = np.full(n, float(default_dropout))
    jobs = []
    for marks, rate, count_on in ((reference, dlt, False), (outside, eps, True)):
        if marks is None:
            continue
        marks = np.asarray(marks, dtype=bool)
        if marks.shape != active.shape:
            raise ValueError("reference/outside must have the same shape as active")
        for j in range(n):
            m = int(marks[:, j].sum())
            if m:
                k = int((active[:, j] & marks[:, j]).sum()) if count_on else int((~active[:, j] & marks[:, j]).sum())
                jobs.append((rate, j, k, m))
    for rate, j, k, m in jobs:
        rate[j] = min(1 - 1e-9, binomial_upper(k, m, alpha / len(jobs), block))
    return eps, dlt


# ------------------------------------------------------ resolution and power


def resolution_mass(positions, length: float) -> float:
    """Smallest occupancy probability of any interval of the given length (1-D stimulus).

    ``positions`` are the stimulus values of the analysed bins (e.g. track
    position).  An atom smaller than this would be a region shorter than
    ``length`` that the animal barely visits; on a track with roughly uniform
    occupancy over length L it is about ``length / L``.  Use it as the
    resolution ``m0`` in the certificate's proviso (margin note, Section 5).
    """
    x = np.sort(np.asarray(positions, dtype=float).ravel())
    if len(x) == 0 or length <= 0:
        raise ValueError("need positions and a positive length")
    lo, hi = x[0], x[-1]
    if hi - lo <= length:
        return 1.0
    starts = np.linspace(lo, hi - length, 2000)
    counts = np.searchsorted(x, starts + length, side="right") - np.searchsorted(x, starts, side="left")
    return float(counts.min() / len(x))


def resolution_length(positions, bin_size: float, smoothing: float = 0.0) -> float:
    """A default length scale for :func:`resolution_mass`: median speed x max(bin, 2 x smoothing width).

    Activity is binned at ``bin_size`` seconds and smoothed with a Gaussian of
    ``smoothing`` seconds, so regions crossed faster than that are not resolved
    as separate codewords.  This is a modelling choice, not a theorem.
    """
    pos = np.asarray(positions, dtype=float).ravel()
    speed = float(np.median(np.abs(np.diff(pos)))) / bin_size
    return speed * max(bin_size, 2 * smoothing)


def _kl_v(u: float, c: float) -> float | None:
    """The v < u with kl(v, u) = c, or None when kl(0, u) <= c."""
    if _kl(0.0, u) <= c:
        return None
    lo, hi = 0.0, u
    for _ in range(100):
        mid = (lo + hi) / 2
        if _kl(mid, u) > c:
            lo = mid
        else:
            hi = mid
    return lo


def certification_failure_bound(q, keep, m0: float, T: int, alpha: float, k: int, block: int = 1) -> float:
    r"""Upper bound on ``P(m_bar >= m0)`` (margin note, Proposition G).

    ``q[i]`` are the true probabilities of the observed patterns behind
    ``m_bar`` (the word among its star, each non-face all on, the word with an
    outside cell on), ``keep[i]`` the matching noise factors of Proposition
    C(a)-(c), ``k`` the number of bounds in the certificate (they are computed
    at level ``alpha / k``), ``block`` as in :func:`binomial_upper`.
    """
    teff = T // block
    if teff <= 0:
        return 1.0
    c = math.log(block * k / alpha) / teff
    total = 0.0
    for qi, ki in zip(np.atleast_1d(q), np.atleast_1d(keep)):
        u = m0 * ki
        v = _kl_v(u, c) if u < 1 else None
        if v is None or v <= qi:
            return 1.0
        if qi > 0:  # with q = 0 the pattern never occurs and q-hat = 0 < v
            total += block * math.exp(-teff * _kl(v, qi))
    return min(1.0, total)


def required_bins(q, keep, m0: float, alpha: float, beta: float, k: int, block: int = 1, max_T: int = 10**9) -> int:
    """Smallest ``T`` (to within 1%) with :func:`certification_failure_bound` <= ``beta``.

    Raises ``ValueError`` if there is none below ``max_T``.
    """
    T = max(block, 16)
    while certification_failure_bound(q, keep, m0, T, alpha, k, block) > beta:
        T *= 2
        if T > max_T:
            raise ValueError("not certifiable at this resolution (the patterns are too frequent) or max_T too small")
    lo, hi = T // 2, T
    while hi - lo > max(1, hi // 100):
        mid = (lo + hi) // 2
        if certification_failure_bound(q, keep, m0, mid, alpha, k, block) <= beta:
            hi = mid
        else:
            lo = mid
    return hi


# ------------------------------------------------ cross-fitted reference bins


def cross_fitted_reference(
    active,
    positions,
    edges,
    train,
    fraction: float = 0.5,
    outside_fraction: float = 0.1,
) -> tuple[np.ndarray, np.ndarray]:
    """Reference (in-field) and outside bins for :func:`noise_rate_bounds`, from fields fitted on other bins.

    Each cell's *activity map* (share of bins at each position in which it is
    on, as in :func:`neurocodes.pipeline.activity_reference`) is computed on
    the ``train`` bins only.  Its field is where the map reaches ``fraction``
    of its peak, and its clearly-outside region is where the map is below
    ``outside_fraction`` of its peak.  The returned masks mark the *other*
    bins (``~train``) by position.

    Because the fields do not depend on the activity of the marked bins, the
    rate bounds are valid even though the fields are estimates: a marked bin
    that is really outside the field can only raise the dropout estimate
    (it is on with probability eps <= 1 - delta), and similarly for the
    outside bins (margin note, Proposition F').  Marking bins with fields
    fitted on the same activity is not valid (check M9).
    """
    from .pipeline import field_reference

    A = np.asarray(active, dtype=bool)
    pos = np.asarray(positions, dtype=float)
    train = np.asarray(train, dtype=bool)
    if train.shape != (len(A),):
        raise ValueError("train must be a boolean mask over bins")
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    ok = train & ~np.isnan(pos2).any(axis=1)
    shape = tuple(len(e) - 1 for e in edges)
    occ, _ = np.histogramdd(pos2[ok], bins=edges)
    maps = []
    for j in range(A.shape[1]):
        on, _ = np.histogramdd(pos2[ok], bins=edges, weights=A[ok, j].astype(float))
        with np.errstate(invalid="ignore", divide="ignore"):
            maps.append(np.where(occ > 0, on / np.maximum(occ, 1), np.nan))
    maps = np.array(maps).reshape(A.shape[1], *shape)
    flat = maps.reshape(len(maps), -1)
    peak = np.nanmax(np.where(np.isnan(flat), -np.inf, flat), axis=1)
    peak = np.where(np.isfinite(peak), peak, 0.0).reshape(-1, *([1] * len(shape)))
    visited = ~np.isnan(maps)
    inside = visited & (np.nan_to_num(maps) >= fraction * peak) & (peak > 0)
    out = visited & (np.nan_to_num(maps) < outside_fraction * peak) & (peak > 0)
    ref = field_reference(inside, edges, pos) & ~train[:, None]
    away = field_reference(out, edges, pos) & ~train[:, None]
    return ref, away


# ------------------------------------------------------------ end to end


def certify_convexity(
    active,
    positions=None,
    edges=None,
    fraction: float = 0.5,
    gap: int | None = None,
    max_degree: int = 3,
    max_ratio: float = 0.3,
    alpha_relations: float = 1e-3,
    method: str = "thinned",
    alpha: float = 0.05,
    rate_alpha: float = 0.05,
    rate_block: int = 1,
    false_positive=None,
    dropout=None,
    segments=None,
    observed_only: bool = True,
    max_words: int = 200_000,
    resolution: float | str | None = "auto",
    bin_size: float = 0.05,
    smoothing: float = 0.2,
    prune: bool = True,
    prune_block: int = 1,
    prune_family: str = "size",
    prune_max_size: int | None = None,
) -> ConvexityReport:
    """Split, find calibrated relations, denoise, and certify every local obstruction.

    1. The first ``fraction`` of the bins (time order) is the *selection* part,
       the rest after ``gap`` bins the *holdout* (Section 4.1).  ``gap``
       defaults to the largest autocorrelation time on the selection part.
    2. Relations come from :func:`neurocodes.calibrated.relation_tests` on the
       selection part with ``method`` (default ``"thinned"``, W1).
    3. Per-cell episode lengths (:func:`neurocodes.calibrated.autocorrelation_times`
       on the selection part) set ``block`` for each bound on the holdout
       (Section 4.4).
    4. Noise-rate bounds: ``false_positive`` / ``dropout`` if given (assumed
       upper bounds); otherwise, when ``positions`` and ``edges`` are given,
       :func:`noise_rate_bounds` on holdout bins marked by
       :func:`cross_fitted_reference` with fields fitted on the selection part
       (Proposition F'); otherwise zero (the noise-free reading).
       ``rate_block`` is 1 by default: under M1 the noise is independent
       across bins *given the stimulus*, so the trajectory's autocorrelation
       does not matter for these bounds.  With dropout shared within laps
       (W2, Theorem D3) set it to the number of bins per field pass.
    5. :func:`convexity_report` with ``holdout`` and family-wise ``alpha``.
       ``resolution="auto"`` (with 1-D ``positions``) sets m0 by
       :func:`resolution_mass` at :func:`resolution_length` (``bin_size``,
       ``smoothing`` in seconds), and verdicts compare ``m_bar`` with it.

    ``prune`` (default on) drops co-firing words of the selection part whose
    atom the selection data do not show (:func:`supported_words`), with rate
    bounds cross-fitted *within* the selection part, so the denoised code
    never looks at the holdout (Propositions J and J′; ``prune_family`` and
    ``prune_max_size`` as in :func:`supported_words`).  ``prune_block`` is 1 by
    default: pruning is a screen, and with the autocorrelation block it is so
    conservative on short recordings that it drops true words too.  With
    ``prune_block=1`` the kept words are true codewords with probability
    ``1 - 0.05`` (Proposition J′, default ``prune_family="size"``) only for
    independent bins; the certificates are valid
    either way.

    The certificates then hold together with probability at least
    ``1 - alpha - rate_alpha`` (or ``1 - alpha`` with assumed rates), under
    the hypotheses of the margin note.  ``observed_only`` keeps the denoised
    code to observed words, which is needed beyond a few neurons.
    """
    from .calibrated import autocorrelation_times, relation_tests

    A = np.asarray(active, dtype=bool)
    T, n = A.shape
    cut = int(round(fraction * T))
    sel_A = A[:cut]
    tau = autocorrelation_times(sel_A)
    if gap is None:
        gap = int(tau.max())
    if not 0 < cut < T - gap:
        raise ValueError("both parts must be nonempty")
    hold_A = A[cut + gap :]
    seg = None if segments is None else np.asarray(segments)[:cut]
    rel = relation_tests(
        sel_A, max_degree=max_degree, max_ratio=max_ratio, alpha=alpha_relations, method=method, segments=seg
    )
    sel, hold = NeuralCode.from_binary_matrix(sel_A), NeuralCode.from_binary_matrix(hold_A)
    sel.n = hold.n = n
    if false_positive is not None or dropout is not None:
        eps = np.zeros(n) if false_positive is None else _per_cell(false_positive, n)
        dlt = np.zeros(n) if dropout is None else _per_cell(dropout, n)
    elif positions is not None and edges is not None:
        train = np.zeros(T, dtype=bool)
        train[:cut] = True
        ref, away = cross_fitted_reference(A, positions, edges, train)
        keep = slice(cut + gap, T)
        eps, dlt = noise_rate_bounds(hold_A, ref[keep], away[keep], alpha=rate_alpha, block=rate_block)
    else:
        eps, dlt = np.zeros(n), np.zeros(n)
    prune_rates = None
    if prune:
        if false_positive is not None or dropout is not None:
            prune_rates = (eps, dlt)
        elif positions is not None and edges is not None:
            half = cut // 2
            tr = np.zeros(cut, dtype=bool)
            tr[:half] = True
            pos_sel = np.asarray(positions)[:cut]
            r2, a2 = cross_fitted_reference(sel_A, pos_sel, edges, tr)
            prune_rates = noise_rate_bounds(sel_A[half:], r2[half:], a2[half:], alpha=rate_alpha, block=rate_block)
        else:
            prune_rates = (np.zeros(n), np.zeros(n))
    m0 = None
    if resolution == "auto":
        if positions is not None and np.ndim(positions) == 1:
            m0 = resolution_mass(positions, resolution_length(positions, bin_size, smoothing))
    elif resolution is not None:
        m0 = float(resolution)
    rep = convexity_report(
        sel,
        rel,
        eps,
        dlt,
        alpha,
        tau,
        max_ratio,
        observed_only=observed_only,
        max_words=max_words,
        holdout=hold,
        resolution=m0,
        prune=prune,
        prune_rates=prune_rates,
        prune_block=prune_block,
        prune_family=prune_family,
        prune_max_size=prune_max_size,
    )
    rep.false_positive, rep.dropout, rep.block = eps, dlt, tau
    return rep
