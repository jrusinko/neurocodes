r"""Threshold sweeps and the persistent canonical form.

A receptive field is usually defined by a threshold: neuron ``i`` is active at
a stimulus ``x`` when its normalised rate ``lam_i(x) / max lam_i`` is at least
``theta``.  Every choice of ``theta`` gives a code ``C(theta)`` and a canonical
form ``CF(theta)``.  This module tracks the whole family at once.

For a pseudo-monomial ``f = x_sigma prod_{j in tau} (1 - x_j)`` write, at each
stimulus point ``x``,

* ``b_f(x) = min_{i in sigma} lam_i(x)`` (``+inf`` if ``sigma`` is empty),
* ``a_f(x) = max_{j in tau} lam_j(x)`` (``-inf`` if ``tau`` is empty).

The codeword at ``x`` violates ``f`` exactly when ``a_f(x) < theta <= b_f(x)``,
so ``f`` fails at ``theta`` iff ``theta`` lies in the union of the intervals
``(a_f(x), b_f(x)]``.  The *violation margin*

.. math::  g_f(\theta) = \max_x \min\big(b_f(x) - \theta,\ \theta - a_f(x)\big)

is positive where ``f`` fails and negative where it holds, and the *canonical
margin* ``c_f(theta) = min(-g_f(theta), min_k g_{f/k}(theta))`` (``f/k`` drops one
factor) is positive where ``f`` is in the canonical form and negative where it
is not.  Both move by at most ``eps`` when every normalised tuning curve moves
by at most ``eps`` in the sup norm (docs/theory/persistent-canonical-form.md,
Theorem 1), so the sets ``{c_f > eps}`` are the parts of the canonical form
that survive any such perturbation.

Everything is computed exactly, as unions of intervals in ``theta``, from a
matrix of normalised rates (points x neurons): spatial bins of rate maps, or
any other finite stimulus set.  Interval endpoints are reported as numbers;
whether an endpoint itself belongs to a set is not tracked (it is a single
threshold value).

For spike data without the stimulus, the exact sweep is the wrong estimator
(the maximum over time bins of noisy rates grows with recording length).
:func:`spike_threshold_sweep` instead runs the statistical canonical form of
:mod:`neurocodes.noise` on a grid of thresholds.

The Type-1 part of the sweep is a filtered simplicial complex (Theorem 8(b) of
the statistical-canonical-form notes): :func:`type1_persistence` computes its
persistence diagram and :func:`bottleneck_distance` compares diagrams.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from .algebra import PseudoMonomial
from .binarize import binarize_rates, count_spikes, interval_bins, smoothed_rates
from .code import NeuralCode
from .noise import significant_relations

Intervals = list[tuple[float, float]]


# ------------------------------------------------------------------ intervals
TOL = 1e-12  # interval pieces and gaps shorter than this are floating-point artefacts


def merge_intervals(iv: Iterable[tuple[float, float]], tol: float = TOL) -> Intervals:
    """Union of intervals, as sorted disjoint ``(lo, hi)`` pairs with ``lo < hi``.

    Pieces shorter than ``tol`` are dropped and gaps shorter than ``tol`` are closed.
    """
    iv = sorted((float(a), float(b)) for a, b in iv if b - a > tol)
    out: Intervals = []
    for a, b in iv:
        if out and a <= out[-1][1] + tol:
            if b > out[-1][1]:
                out[-1] = (out[-1][0], b)
        else:
            out.append((a, b))
    return out


def complement(iv: Intervals, lo: float, hi: float) -> Intervals:
    """``[lo, hi]`` minus a union of disjoint sorted intervals."""
    out, cur = [], lo
    for a, b in iv:
        if a > cur:
            out.append((cur, min(a, hi)))
        cur = max(cur, b)
        if cur >= hi:
            break
    if cur < hi:
        out.append((cur, hi))
    return [(a, b) for a, b in out if b - a > TOL]


def intersect(x: Intervals, y: Intervals) -> Intervals:
    """Intersection of two unions of disjoint sorted intervals."""
    i = j = 0
    out = []
    while i < len(x) and j < len(y):
        a, b = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
        if b - a > TOL:
            out.append((a, b))
        if x[i][1] < y[j][1]:
            i += 1
        else:
            j += 1
    return out


def total_length(iv: Intervals) -> float:
    return float(sum(b - a for a, b in iv))


def contains(iv: Intervals, theta: float) -> bool:
    return any(a < theta < b for a, b in iv)


# ------------------------------------------------------------- normalisation
def normalize_rates(rates: np.ndarray, peaks: np.ndarray | None = None) -> np.ndarray:
    """(points, neurons) rates divided by each neuron's peak (rows with NaN dropped).

    Neurons whose peak is 0 get all-zero columns.
    """
    r = np.asarray(rates, dtype=float)
    r = r[~np.isnan(r).any(axis=1)]
    peaks = np.nanmax(r, axis=0) if peaks is None else np.asarray(peaks, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(peaks[None, :] > 0, r / peaks[None, :], 0.0)
    return out


def rate_map_values(maps) -> np.ndarray:
    """Normalised rates at the visited spatial bins of a :class:`~neurocodes.place.RateMaps`."""
    n = maps.rates.shape[0]
    vals = maps.rates.reshape(n, -1).T[maps.visited.ravel()]
    return normalize_rates(np.nan_to_num(vals))


# ----------------------------------------------------------- margins and sets
def _ab(values: np.ndarray, pm: PseudoMonomial) -> tuple[np.ndarray, np.ndarray]:
    N = values.shape[0]
    s, t = sorted(pm.sigma), sorted(pm.tau)
    b = values[:, s].min(axis=1) if s else np.full(N, np.inf)
    a = values[:, t].max(axis=1) if t else np.full(N, -np.inf)
    return a, b


def fail_set(values: np.ndarray, pm: PseudoMonomial, lo: float, hi: float, s: float = 0.0) -> Intervals:
    """Thresholds in ``[lo, hi]`` where the violation margin ``g_f`` exceeds ``s``.

    With ``s = 0`` these are the thresholds where the relation ``f`` fails
    (up to endpoints).  ``g_f(theta) > s`` iff some point has
    ``a_f(x) + s < theta < b_f(x) - s``.
    """
    if not pm.sigma and not pm.tau:
        return [(lo, hi)]
    a, b = _ab(values, pm)
    a = np.maximum(a + s, lo)
    b = np.minimum(b - s, hi)
    keep = b > a
    return merge_intervals(zip(a[keep], b[keep]))


def violation_margin(values: np.ndarray, pm: PseudoMonomial, thetas: np.ndarray) -> np.ndarray:
    """``g_f(theta)`` on a grid of thresholds (positive: f fails, negative: f holds)."""
    thetas = np.asarray(thetas, dtype=float)
    if not pm.sigma and not pm.tau:
        return np.full(thetas.shape, np.inf)
    a, b = _ab(values, pm)
    m = np.minimum(b[:, None] - thetas[None, :], thetas[None, :] - a[:, None])
    return m.max(axis=0)


def _divisors(pm: PseudoMonomial) -> list[PseudoMonomial]:
    """Pseudo-monomials obtained by dropping one factor."""
    out = [PseudoMonomial(pm.sigma - {i}, pm.tau) for i in pm.sigma]
    out += [PseudoMonomial(pm.sigma, pm.tau - {j}) for j in pm.tau]
    return out


def canonical_margin(
    values: np.ndarray, pm: PseudoMonomial, thetas: np.ndarray, include_type3: bool = False
) -> np.ndarray:
    """``c_f(theta)`` on a grid (positive: f is in the canonical form, negative: it is not).

    With ``include_type3=False``, divisors with empty ``sigma`` are treated as
    outside the scanned family (as in :func:`neurocodes.noise.significant_relations`).
    """
    c = -violation_margin(values, pm, thetas)
    for d in _divisors(pm):
        if not d.sigma and not include_type3:
            continue
        c = np.minimum(c, violation_margin(values, d, thetas))
    return c


# ------------------------------------------------------------- the exact sweep
@dataclass
class RelationBars:
    """Where one relation holds and where it is in the canonical form, as unions of threshold intervals."""

    pm: PseudoMonomial
    holds: Intervals
    canonical: Intervals

    @property
    def relation_type(self) -> int:
        return self.pm.relation_type

    @property
    def persistence(self) -> float:
        """Total length of thresholds at which the relation is in the canonical form."""
        return total_length(self.canonical)

    @property
    def longest_bar(self) -> float:
        return max((b - a for a, b in self.canonical), default=0.0)

    def describe(self, labels=None) -> str:
        bars = ", ".join(f"({a:.3f}, {b:.3f}]" for a, b in self.canonical)
        return f"{self.pm.describe(labels)}  in CF for theta in {bars}"


@dataclass
class ThresholdSweep:
    """The persistent canonical form of a finite set of normalised tuning values.

    ``values`` is (points, neurons) with entries in [0, 1]; ``bars`` lists every
    scanned relation that is in the canonical form for some threshold in
    ``[theta_min, theta_max]``.
    """

    values: np.ndarray
    theta_min: float
    theta_max: float
    max_degree: int
    include_type3: bool
    bars: list[RelationBars] = field(default_factory=list)
    labels: list | None = None

    def __post_init__(self):
        self._index = {b.pm: b for b in self.bars}

    def relation(self, pm: PseudoMonomial) -> RelationBars | None:
        return self._index.get(pm)

    def canonical_form_at(self, theta: float) -> set[PseudoMonomial]:
        """Scanned canonical-form relations at one threshold (avoid exact breakpoints)."""
        return {b.pm for b in self.bars if contains(b.canonical, theta)}

    def robust(self, pm: PseudoMonomial, eps: float) -> Intervals:
        """``{theta: c_f(theta) > eps}``: where ``f`` stays in the canonical form under any eps-perturbation.

        With ``eps < 0`` this is the larger set of thresholds where ``f`` *could*
        be in the canonical form of some curves within ``|eps|`` of these.
        """
        lo, hi = self.theta_min, self.theta_max
        out = complement(fail_set(self.values, pm, lo, hi, -eps), lo, hi)
        for d in _divisors(pm):
            if not d.sigma and not self.include_type3:
                continue
            out = intersect(out, fail_set(self.values, d, lo, hi, eps))
            if not out:
                break
        return out

    def margin(self, pm: PseudoMonomial, thetas: np.ndarray) -> np.ndarray:
        return canonical_margin(self.values, pm, thetas, self.include_type3)

    def type1_critical(self) -> dict[frozenset, float]:
        """``theta*_sigma = max_x min_{i in sigma} lam_i(x)`` for every scanned set (Theorem 8(b))."""
        n = self.values.shape[1]
        out = {}
        for k in range(1, self.max_degree + 1):
            for s in combinations(range(n), k):
                out[frozenset(s)] = float(self.values[:, list(s)].min(axis=1).max())
        return out

    def summary(self, labels=None, min_persistence: float = 0.0) -> list[dict]:
        labels = labels if labels is not None else self.labels
        rows = []
        for b in sorted(self.bars, key=lambda b: -b.persistence):
            if b.persistence < min_persistence:
                continue
            rows.append(
                dict(
                    relation=b.pm.describe(labels),
                    type=b.relation_type,
                    degree=b.pm.degree,
                    bars=[(round(x, 4), round(y, 4)) for x, y in b.canonical],
                    persistence=round(b.persistence, 4),
                )
            )
        return rows


def threshold_sweep(
    values: np.ndarray,
    max_degree: int = 2,
    theta_min: float = 0.05,
    theta_max: float = 1.0,
    include_type3: bool = False,
    labels: Sequence | None = None,
) -> ThresholdSweep:
    """Exact persistent canonical form (degree <= ``max_degree``) over ``[theta_min, theta_max]``.

    Parameters
    ----------
    values:
        (points, neurons) normalised rates in [0, 1], e.g. from
        :func:`rate_map_values` or :func:`normalize_rates`.  Points may be
        spatial bins, stimuli, or anything else; only which points exist
        matters, not how often they were visited.
    max_degree:
        largest ``|sigma| + |tau|`` scanned.
    theta_min, theta_max:
        threshold range.  Near 0 every field covers everything, so the range
        normally starts a little above 0.
    include_type3:
        also scan relations with empty ``sigma`` (``X`` covered by a union).
    """
    V = np.asarray(values, dtype=float)
    n = V.shape[1]
    lo, hi = float(theta_min), float(theta_max)
    fails: dict[PseudoMonomial, Intervals] = {}

    def F(pm):
        if pm not in fails:
            fails[pm] = fail_set(V, pm, lo, hi)
        return fails[pm]

    bars = []
    for deg in range(1, max_degree + 1):
        for s in range(0 if include_type3 else 1, deg + 1):
            for sigma in combinations(range(n), s):
                rest = [j for j in range(n) if j not in sigma]
                for tau in combinations(rest, deg - s):
                    pm = PseudoMonomial(sigma, tau)
                    holds = complement(F(pm), lo, hi)
                    if not holds:
                        continue
                    cf = holds
                    for d in _divisors(pm):
                        if not d.sigma and not include_type3:
                            continue
                        cf = intersect(cf, F(d))
                        if not cf:
                            break
                    if cf:
                        bars.append(RelationBars(pm, holds, cf))
    return ThresholdSweep(V, lo, hi, max_degree, include_type3, bars, list(labels) if labels is not None else None)


# --------------------------------------------------- Type-1 persistent homology
@dataclass
class PersistencePair:
    dim: int
    birth: float  # threshold at which the class appears (thresholds decrease)
    death: float  # threshold at which it disappears; theta_min if essential
    essential: bool = False

    @property
    def persistence(self) -> float:
        return self.birth - self.death


def type1_filtration(values: np.ndarray, max_size: int = 3, theta_min: float = 0.05) -> dict[tuple, float]:
    """Simplices (sets of neurons, size <= ``max_size``) with their critical thresholds ``theta*_sigma >= theta_min``.

    A set ``sigma`` is a face of the code's simplicial complex exactly for
    ``theta <= theta*_sigma``, so as the threshold *decreases* this is a
    filtered simplicial complex.
    """
    V = np.asarray(values, dtype=float)
    n = V.shape[1]
    filt: dict[tuple, float] = {}
    for i in range(n):
        t = float(V[:, i].max())
        if t >= theta_min:
            filt[(i,)] = t
    for k in range(2, max_size + 1):
        for s in combinations(range(n), k):
            if any(f not in filt for f in combinations(s, k - 1)):
                continue
            t = float(V[:, list(s)].min(axis=1).max())
            if t >= theta_min:
                filt[s] = t
    return filt


def persistence_diagram(
    filt: dict[tuple, float], theta_min: float = 0.0, max_dim: int | None = None
) -> list[PersistencePair]:
    """Persistence (Z/2 coefficients) of a decreasing-threshold filtration by standard column reduction.

    ``filt`` maps each simplex (sorted tuple) to the threshold at which it
    enters; faces must enter no later than cofaces (``filt[face] >= filt[s]``).
    Pairs of zero persistence are dropped.  Classes never killed are reported
    with ``death = theta_min`` and ``essential=True``.
    """
    simplices = sorted(filt, key=lambda s: (-filt[s], len(s), s))
    index = {s: k for k, s in enumerate(simplices)}
    top = max_dim if max_dim is not None else max(len(s) for s in simplices) - 2
    cols: list[set] = []
    for s in simplices:
        cols.append({index[f] for f in combinations(s, len(s) - 1)} if len(s) > 1 else set())
    low_of: dict[int, int] = {}
    paired = set()
    pairs = []
    for j, col in enumerate(cols):
        while col:
            low = max(col)
            if low in low_of:
                col ^= cols[low_of[low]]
            else:
                low_of[low] = j
                paired.update((low, j))
                b, d = filt[simplices[low]], filt[simplices[j]]
                dim = len(simplices[low]) - 1
                if b > d and dim <= top:
                    pairs.append(PersistencePair(dim, b, d))
                break
    for k, s in enumerate(simplices):
        dim = len(s) - 1
        if k not in paired and not cols[k] and dim <= top:
            pairs.append(PersistencePair(dim, filt[s], theta_min, essential=True))
    return pairs


def type1_persistence(values: np.ndarray, max_dim: int = 1, theta_min: float = 0.05) -> list[PersistencePair]:
    """Persistence diagram of the Type-1 filtration in homological dimensions ``<= max_dim``."""
    filt = type1_filtration(values, max_size=max_dim + 2, theta_min=theta_min)
    if not filt:
        return []
    return persistence_diagram(filt, theta_min=theta_min, max_dim=max_dim)


def _can_match(A: np.ndarray, B: np.ndarray, delta: float) -> bool:
    """Is there a matching of A ∪ diag(B) with B ∪ diag(A) with all costs <= delta (L-infinity)."""
    nA, nB = len(A), len(B)
    size = nA + nB
    adj: list[list[int]] = [[] for _ in range(size)]
    halfA = (A[:, 0] - A[:, 1]) / 2 if nA else np.empty(0)
    halfB = (B[:, 0] - B[:, 1]) / 2 if nB else np.empty(0)
    for i in range(nA):
        for j in range(nB):
            if max(abs(A[i, 0] - B[j, 0]), abs(A[i, 1] - B[j, 1])) <= delta:
                adj[i].append(j)
        if halfA[i] <= delta:
            adj[i].append(nB + i)  # A point to its own diagonal copy
    for j in range(nB):
        if halfB[j] <= delta:
            adj[nA + j].append(j)  # diagonal copy of B_j matched to B_j
        for i in range(nA):
            adj[nA + j].append(nB + i)  # diagonal to diagonal is free
    match_r = [-1] * size

    def augment(u, seen):
        for v in adj[u]:
            if v in seen:
                continue
            seen.add(v)
            if match_r[v] == -1 or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    return all(augment(u, set()) for u in range(size))


def bottleneck_distance(
    d1: Sequence[PersistencePair], d2: Sequence[PersistencePair], dim: int | None = None, truncated: bool = True
) -> float:
    """Bottleneck (L-infinity) distance between two persistence diagrams.

    With ``truncated=True`` (the default) essential classes are treated as
    ordinary points dying at ``theta_min``: this is the diagram of the
    filtration with every value clipped below at ``theta_min``, which is what
    the stability theorem applies to when the sweep stops at ``theta_min``.
    With ``truncated=False`` essential classes are matched among themselves by
    sorted birth (``inf`` if their numbers differ).  With ``dim=None`` the
    maximum over dimensions is returned.
    """
    dims = {p.dim for p in d1} | {p.dim for p in d2} if dim is None else {dim}
    best = 0.0
    for k in dims:
        if not truncated:
            e1 = sorted(p.birth for p in d1 if p.dim == k and p.essential)
            e2 = sorted(p.birth for p in d2 if p.dim == k and p.essential)
            if len(e1) != len(e2):
                return float("inf")
            if e1:
                best = max(best, float(np.max(np.abs(np.array(e1) - np.array(e2)))))
        A = np.array([(p.birth, p.death) for p in d1 if p.dim == k and (truncated or not p.essential)]).reshape(-1, 2)
        B = np.array([(p.birth, p.death) for p in d2 if p.dim == k and (truncated or not p.essential)]).reshape(-1, 2)
        cands = {0.0}
        cands.update(((A[:, 0] - A[:, 1]) / 2).tolist())
        cands.update(((B[:, 0] - B[:, 1]) / 2).tolist())
        for i in range(len(A)):
            for j in range(len(B)):
                cands.add(float(max(abs(A[i, 0] - B[j, 0]), abs(A[i, 1] - B[j, 1]))))
        c = sorted(cands)
        lo, hi = 0, len(c) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if _can_match(A, B, c[mid]):
                hi = mid
            else:
                lo = mid + 1
        best = max(best, c[lo])
    return best


# --------------------------------------------------------------- from spikes
@dataclass
class SpikeSweep:
    """Statistical canonical form on a grid of thresholds (from spikes, no stimulus used).

    ``accepted[pm]`` is a boolean array over ``thetas``: whether ``pm`` was in
    the statistical canonical form at each threshold.  ``ratio[pm]`` holds the
    observed/expected violation ratio where accepted (NaN elsewhere).
    """

    thetas: np.ndarray
    accepted: dict[PseudoMonomial, np.ndarray]
    ratio: dict[PseudoMonomial, np.ndarray]
    n_bins: int
    params: dict = field(default_factory=dict)

    def intervals(self, pm: PseudoMonomial) -> Intervals:
        """Runs of grid thresholds where ``pm`` was accepted, as ``(first, last)`` grid values."""
        acc = self.accepted.get(pm)
        if acc is None:
            return []
        out, start = [], None
        for k, ok in enumerate(acc):
            if ok and start is None:
                start = k
            if (not ok or k == len(acc) - 1) and start is not None:
                end = k if ok else k - 1
                out.append((float(self.thetas[start]), float(self.thetas[end])))
                start = None
        return out

    def type1_onset(self, sigma) -> float:
        """Smallest grid threshold from which ``x_sigma`` is accepted at every larger grid threshold
        up to the last threshold where it is accepted at all (NaN if never accepted).

        This is the spike-based estimate of the Type-1 critical threshold; by
        the theory notes it estimates a *mass-weighted* critical threshold, not
        ``theta*_sigma`` itself.
        """
        acc = self.accepted.get(PseudoMonomial(sigma, ()))
        if acc is None or not acc.any():
            return float("nan")
        ks = np.flatnonzero(acc)
        last = ks[-1]
        k = last
        while k - 1 >= 0 and acc[k - 1]:
            k -= 1
        return float(self.thetas[k])

    def persistence(self, pm: PseudoMonomial) -> float:
        """Fraction of the threshold grid on which ``pm`` was accepted."""
        acc = self.accepted.get(pm)
        return float(acc.mean()) if acc is not None else 0.0


def spike_threshold_sweep(
    rates: np.ndarray,
    thetas: Sequence[float],
    max_degree: int = 2,
    max_ratio: float = 0.3,
    alpha: float = 1e-3,
    peak_percentile: float = 99.0,
    keep: np.ndarray | None = None,
) -> SpikeSweep:
    """Statistical canonical form at each threshold of a grid.

    ``rates`` is (time bins, neurons), e.g. from
    :func:`neurocodes.binarize.smoothed_rates`.  At threshold ``theta`` a
    neuron is active when its rate is at least ``theta`` times its own peak
    (:func:`neurocodes.binarize.binarize_rates`), and relations are found with
    :func:`neurocodes.noise.significant_relations`.  ``keep`` optionally
    selects time bins after binarisation (e.g. bins with valid position).
    """
    thetas = np.asarray(thetas, dtype=float)
    acc: dict[PseudoMonomial, np.ndarray] = {}
    rat: dict[PseudoMonomial, np.ndarray] = {}
    n_bins = 0
    for k, th in enumerate(thetas):
        active = binarize_rates(rates, th, peak_percentile)
        if keep is not None:
            active = active[keep]
        n_bins = active.shape[0]
        code = NeuralCode.from_binary_matrix(active)
        for r in significant_relations(code, max_degree, max_ratio, alpha):
            if r.pm not in acc:
                acc[r.pm] = np.zeros(len(thetas), dtype=bool)
                rat[r.pm] = np.full(len(thetas), np.nan)
            acc[r.pm][k] = True
            rat[r.pm][k] = r.ratio
    params = dict(max_degree=max_degree, max_ratio=max_ratio, alpha=alpha, peak_percentile=peak_percentile)
    return SpikeSweep(thetas, acc, rat, n_bins, params)


def multiscale_spike_sweep(
    spike_times: Sequence[np.ndarray],
    intervals: Sequence[tuple[float, float]],
    thetas: Sequence[float],
    scales: Sequence[tuple[float, float]],
    **kwargs,
) -> dict[tuple[float, float], SpikeSweep]:
    """:func:`spike_threshold_sweep` for several ``(bin_size, smooth_sigma)`` pairs (seconds).

    This is the two-parameter (threshold x time scale) version of the
    persistent canonical form as far as it can be estimated from spikes.
    """
    out = {}
    for bin_size, sigma in scales:
        bins, seg = interval_bins(intervals, bin_size, return_index=True)
        counts = count_spikes(spike_times, bins)
        rates = smoothed_rates(counts, bin_size, sigma, seg)
        out[(bin_size, sigma)] = spike_threshold_sweep(rates, thetas, **kwargs)
    return out


# ------------------------------------------------- mass-weighted margins (C2)
def _upper_quantile(h: np.ndarray, weights: np.ndarray, m: float) -> np.ndarray:
    """Column-wise ``sup{t : sum(weights[h > t]) >= m}`` (``-inf`` if the total weight is below ``m``)."""
    order = np.argsort(-h, axis=0, kind="stable")
    hs = np.take_along_axis(h, order, axis=0)
    cw = np.cumsum(weights[order], axis=0)
    reach = cw >= m - 1e-15
    first = reach.argmax(axis=0)
    out = hs[first, np.arange(h.shape[1])]
    out[~reach.any(axis=0)] = -np.inf
    return out


def mass_violation_margin(
    values: np.ndarray, weights: np.ndarray, pm: PseudoMonomial, thetas: np.ndarray, m: float
) -> np.ndarray:
    """Mass-weighted violation margin ``g_f^(m)(theta)``.

    ``weights`` is the occupancy distribution over the points (normalised to
    sum 1).  ``g_f^(m)(theta) = sup{t : mu{x : min(b_f(x) - theta, theta - a_f(x)) > t} >= m}``.
    Positive: ``f`` is violated on a set of mass at least ``m``; negative: the
    violations have mass below ``m``.  As ``m -> 0`` it tends to the essential
    version of :func:`violation_margin`.
    """
    thetas = np.asarray(thetas, dtype=float)
    if not pm.sigma and not pm.tau:
        return np.full(thetas.shape, np.inf)
    w = np.asarray(weights, dtype=float)
    w = w / w.sum()
    a, b = _ab(values, pm)
    h = np.minimum(b[:, None] - thetas[None, :], thetas[None, :] - a[:, None])
    return _upper_quantile(h, w, m)


def mass_canonical_margin(
    values: np.ndarray,
    weights: np.ndarray,
    pm: PseudoMonomial,
    thetas: np.ndarray,
    m: float,
    include_type3: bool = False,
) -> np.ndarray:
    """Mass-weighted canonical margin ``c_f^(m)``: positive where ``f`` holds up to mass ``m``
    and every divisor obtained by dropping one factor is violated on mass at least ``m``."""
    c = -mass_violation_margin(values, weights, pm, thetas, m)
    for d in _divisors(pm):
        if not d.sigma and not include_type3:
            continue
        c = np.minimum(c, mass_violation_margin(values, weights, d, thetas, m))
    return c


def type1_critical_mass(values: np.ndarray, weights: np.ndarray, sigma, m: float) -> float:
    """``theta*_sigma(m) = sup{theta : mu(U_sigma(theta)) >= m}`` (the upper m-quantile of ``min_sigma lam``)."""
    w = np.asarray(weights, dtype=float)
    w = w / w.sum()
    b = np.asarray(values, dtype=float)[:, sorted(sigma)].min(axis=1)
    return float(_upper_quantile(b[:, None], w, m)[0])


# ---------------------------------------------- bootstrap confidence band (C2)
@dataclass
class BootstrapBand:
    """Lap-bootstrap band for normalised rate maps.

    ``eps`` is the ``level`` quantile of ``sup |V* - V|`` over bootstrap
    resamples of laps, where ``V`` are the normalised rates at the visited
    spatial bins (rows) and ``V*`` the same from resampled laps.  By Theorem 1
    of the persistent-canonical-form notes, relations whose canonical margin
    exceeds ``eps`` are then certified at that level (to the extent the
    bootstrap is valid, which is checked numerically, not proved).
    """

    values: np.ndarray
    weights: np.ndarray
    eps: float
    errors: np.ndarray
    level: float
    method: str = "normalized"

    def certified(self, sweep: ThresholdSweep) -> list[tuple[PseudoMonomial, Intervals]]:
        """Relations and the thresholds at which they are in the canonical form with margin above ``eps``."""
        out = []
        for bar in sweep.bars:
            iv = sweep.robust(bar.pm, self.eps)
            if iv:
                out.append((bar.pm, iv))
        return out


def bootstrap_band(
    spike_counts: np.ndarray,
    positions: np.ndarray,
    bin_duration: float,
    edges: Sequence[np.ndarray],
    segment: np.ndarray,
    n_boot: int = 200,
    level: float = 0.9,
    smooth_bins: float = 1.0,
    seed: int = 0,
    method: str = "normalized",
) -> BootstrapBand:
    """Resample laps (or trials) with replacement and measure how far the normalised rate maps move.

    ``method="normalized"`` (default) bootstraps ``sup |V* - V|`` for the
    normalised maps directly.  It is asymptotically exact when each cell's
    population rate map has a single peak bin, and can under-cover when two
    bins tie for a cell's peak (docs/theory/persistent-canonical-form.md,
    Theorem 9).  ``method="relative"`` bootstraps the raw-rate error relative
    to each cell's peak, ``max_i sup_g |r*_ig - r_ig| / max_g r_ig``, and
    reports twice its quantile; by Lemma 3 this bounds the normalised error
    and is asymptotically valid (conservative) with or without ties.

    Parameters
    ----------
    spike_counts: (time bins, neurons) counts.
    positions: (time bins,) or (time bins, d) position per time bin (NaN rows ignored).
    bin_duration: seconds per time bin.
    edges: spatial bin edges per dimension.
    segment: lap or trial label of each time bin (e.g. from ``interval_bins(..., return_index=True)``).
    """
    from .place import rate_maps

    counts = np.asarray(spike_counts)
    pos = np.asarray(positions, dtype=float)
    segment = np.asarray(segment)
    maps = rate_maps(counts, pos, bin_duration, edges, smooth_bins=smooth_bins)
    vis = maps.visited.ravel()
    n = counts.shape[1]

    if method not in ("normalized", "relative"):
        raise ValueError("method must be 'normalized' or 'relative'")

    def raw_values(mp):
        return mp.rates.reshape(n, -1).T[vis]

    def norm_values(r):
        with np.errstate(invalid="ignore"):
            peaks = np.nanmax(np.where(np.isnan(r), -np.inf, r), axis=0)
            return np.where(peaks > 0, r / peaks, 0.0)

    R = raw_values(maps)
    V = norm_values(R)
    peaks = np.nanmax(np.where(np.isnan(R), -np.inf, R), axis=0)
    scale = np.where(peaks > 0, peaks, np.inf)
    weights = maps.occupancy.ravel()[vis]
    labels = np.unique(segment)
    rows_of = {s: np.flatnonzero(segment == s) for s in labels}
    rng = np.random.default_rng(seed)
    errs = np.empty(n_boot)
    for k in range(n_boot):
        pick = rng.choice(labels, size=len(labels), replace=True)
        rows = np.concatenate([rows_of[s] for s in pick])
        Rb = raw_values(rate_maps(counts[rows], pos[rows], bin_duration, edges, smooth_bins=smooth_bins))
        if method == "normalized":
            errs[k] = np.nanmax(np.abs(norm_values(Rb) - V))
        else:
            errs[k] = np.nanmax(np.abs(Rb - R) / scale)
    q = float(np.quantile(errs, level))
    eps = q if method == "normalized" else 2 * q
    return BootstrapBand(V, weights / weights.sum(), eps, errs, level, method)


# ------------------------------------- containment across thresholds (C1)
@dataclass
class ContainmentSweep:
    """W2's dropout-aware containment test run at each threshold of a grid.

    Arrays are (n, n, len(thetas)): row *i*, column *j* is ``U_i ⊆ U_j``.
    ``kappa`` is the dropout-corrected ratio κ̃, ``kappa_raw`` the plain ratio
    ``P(j off | i on) / (1 - p_j)``; ``accepted`` and ``certified`` are as in
    :class:`neurocodes.dropout.ContainmentTable`.
    """

    thetas: np.ndarray
    kappa: np.ndarray
    kappa_raw: np.ndarray
    accepted: np.ndarray
    certified: np.ndarray
    params: dict = field(default_factory=dict)

    def intervals(self, i: int, j: int, which: str = "accepted") -> Intervals:
        """Runs of grid thresholds where ``U_i ⊆ U_j`` was accepted (or certified), as ``(first, last)``."""
        m = (self.accepted if which == "accepted" else self.certified)[i, j]
        out, start = [], None
        for k, ok in enumerate(m):
            if ok and start is None:
                start = k
            if (not ok or k == len(m) - 1) and start is not None:
                end = k if ok else k - 1
                out.append((float(self.thetas[start]), float(self.thetas[end])))
                start = None
        return out

    def plain_ok(self, max_ratio: float | None = None) -> np.ndarray:
        """Where the *plain* ratio is below ``max_ratio`` (the large-sample acceptance rule of the plain test)."""
        r = self.params.get("max_ratio", 0.3) if max_ratio is None else max_ratio
        with np.errstate(invalid="ignore"):
            return np.nan_to_num(self.kappa_raw, nan=np.inf) <= r


def field_reference_at(maps, positions: np.ndarray, offset: float = 0.1):
    """Reference bins for each threshold: bins whose position lies in the rate-map field at ``theta + offset``.

    Returns a function ``theta -> (time bins, cells)`` boolean array.  Choosing
    the reference field a little *inside* the threshold (``offset > 0``) keeps
    the dropout estimate away from the field's boundary layer
    (docs/theory/persistent-canonical-form.md, Proposition 8).
    """
    from .pipeline import field_reference

    n = maps.rates.shape[0]
    rates = np.nan_to_num(maps.rates)
    peaks = rates.reshape(n, -1).max(axis=1)
    norm = rates / np.where(peaks > 0, peaks, 1).reshape(-1, *([1] * (rates.ndim - 1)))

    def ref(theta: float) -> np.ndarray:
        fields = (norm >= min(theta + offset, 1.0)) & maps.visited[None]
        return field_reference(fields, maps.edges, positions)

    return ref


def containment_sweep(
    rates: np.ndarray,
    thetas: Sequence[float],
    reference_at,
    groups: np.ndarray,
    keep: np.ndarray | None = None,
    peak_percentile: float = 99.0,
    **test_params,
) -> ContainmentSweep:
    """Dropout-aware pairwise containment test (:func:`neurocodes.dropout.containment_test`) at each threshold.

    Parameters
    ----------
    rates: (time bins, neurons) smoothed rates; neuron *i* is active at threshold
        ``theta`` when its rate is at least ``theta`` times its own peak.
    thetas: threshold grid.
    reference_at: function ``theta -> (time bins, neurons)`` reference bins
        (e.g. :func:`field_reference_at`), or a fixed array used at every threshold.
    groups: lap or trial id per time bin.
    keep: optional mask of time bins to analyse (e.g. bins with known position).
    test_params: passed to ``containment_test`` (``max_ratio``, ``alpha``, ``n_boot``, ...).
    """
    from .dropout import containment_test

    thetas = np.asarray(thetas, dtype=float)
    keep = np.ones(len(rates), dtype=bool) if keep is None else np.asarray(keep, dtype=bool)
    groups = np.asarray(groups)[keep]
    n = rates.shape[1]
    shape = (n, n, len(thetas))
    K, KR = np.full(shape, np.nan), np.full(shape, np.nan)
    A, C = np.zeros(shape, dtype=bool), np.zeros(shape, dtype=bool)
    params: dict = {}
    for k, th in enumerate(thetas):
        active = binarize_rates(rates, th, peak_percentile)[keep]
        ref = reference_at(th) if callable(reference_at) else np.asarray(reference_at, dtype=bool)
        tab = containment_test(active, np.asarray(ref, dtype=bool)[keep], groups=groups, **test_params)
        K[..., k], KR[..., k], A[..., k], C[..., k] = tab.kappa, tab.kappa_raw, tab.accepted, tab.certified
        params = tab.params
    return ContainmentSweep(thetas, K, KR, A, C, params)


# ------------------------------------------- threshold x time scale (C3)
def loglog(theta) -> np.ndarray:
    """Log-log threshold coordinate ``u = log(-log theta)`` (``-inf`` at ``theta >= 1``).

    For Gaussian fields, smoothing in time at width ``s`` raises each
    normalised tuning curve to the power ``1 / rho_i(s)``,
    ``rho_i(s) = 1 + (v s / w_i)^2`` (Theorem 3(b)), which in this coordinate
    is the shift ``u -> u - log rho_i(s)`` (Proposition 12 of the notes).
    """
    t = np.clip(np.asarray(theta, dtype=float), 1e-300, 1.0)
    with np.errstate(divide="ignore"):
        return np.log(-np.log(t))


@dataclass
class ScaleProfile:
    """Type-1 critical thresholds across time scales: the threshold x scale summary (C3).

    ``profiles[sigma][k]`` is ``theta*_sigma`` (or its mass-weighted version)
    at ``scales[k]``, clipped below at ``theta_min``.  For each scale the
    complexes ``{sigma : theta*_sigma(s) >= theta}`` form a filtration in
    ``theta``, so the profiles determine the whole two-parameter family.  It is
    a bifiltration (monotone in ``s`` too) only for special fields such as
    Gaussians (Proposition 10); in general the summary is the *vineyard*
    ``diagrams[k]``, which is stable in ``s`` (Theorem 11).
    """

    scales: np.ndarray
    profiles: dict[tuple, np.ndarray]
    diagrams: list[list[PersistencePair]]
    theta_min: float
    m: float = 0.0

    def profile(self, sigma) -> np.ndarray:
        return self.profiles[tuple(sorted(sigma))]

    def is_bifiltration(self, tol: float = 1e-9) -> bool:
        """Whether every profile is nondecreasing in the scale (so the family is a bifiltration)."""
        return all(bool(np.all(np.diff(p) >= -tol)) for p in self.profiles.values())

    def vineyard_steps(self, dim: int | None = None) -> np.ndarray:
        """Bottleneck distance between the Type-1 diagrams at consecutive scales."""
        d = self.diagrams
        return np.array([bottleneck_distance(d[k], d[k + 1], dim=dim) for k in range(len(d) - 1)])

    def profile_distance(self, a: int, b: int, coords: str = "theta", align: bool = False) -> float:
        """Sup over simplices of size >= 2 of the change of the critical threshold between scale indices ``a``, ``b``.

        ``coords="loglog"`` measures it in ``u = log(-log theta)``, using only
        simplices whose threshold is above ``theta_min`` at both scales.  With
        ``align=True`` the best common shift is removed first (half the range
        of the differences), which for Gaussian fields is at most half the
        log-spread of the cells' widening factors (Proposition 12(b)) and zero
        for equal widths.  The bottleneck distance of the diagrams in the same
        coordinates is at most this number (stability theorem).
        """
        diffs = []
        for s, p in self.profiles.items():
            if len(s) < 2:
                continue
            x, y = p[a], p[b]
            if coords == "loglog":
                if min(x, y) <= self.theta_min or max(x, y) >= 1.0:
                    continue
                x, y = loglog(x), loglog(y)
            diffs.append(float(y - x))
        if not diffs:
            return 0.0
        d = np.array(diffs)
        if align:
            return float((d.max() - d.min()) / 2)
        return float(np.abs(d).max())


def scale_profile(
    values_by_scale: Sequence[np.ndarray],
    scales: Sequence[float],
    max_size: int = 3,
    max_dim: int = 1,
    theta_min: float = 0.05,
    weights: np.ndarray | None = None,
    m: float = 0.0,
) -> ScaleProfile:
    """Type-1 profiles and vineyard from normalised rates at several time scales.

    ``values_by_scale[k]`` is a (points, neurons) array of normalised rates at
    ``scales[k]`` (e.g. rate maps built from rates smoothed in time at that
    width, or noise-free model curves).  With ``m > 0`` the mass-weighted
    critical thresholds ``theta*_sigma(m)`` (Proposition 7) are used, with
    ``weights`` the occupancy of the points (uniform if omitted); these are what
    spikes estimate (Proposition 5).  Do not pass single-pass spike rates here:
    their plug-in maximum is inconsistent (Proposition 4); use
    :func:`spike_scale_profile` for spikes alone.
    """
    scales = np.asarray(scales, dtype=float)
    vals = [np.asarray(v, dtype=float) for v in values_by_scale]
    n = vals[0].shape[1]
    simplices = [s for k in range(1, max_size + 1) for s in combinations(range(n), k)]
    prof = {s: np.empty(len(vals)) for s in simplices}
    diagrams = []
    for k, V in enumerate(vals):
        w = np.full(V.shape[0], 1.0 / V.shape[0]) if weights is None else np.asarray(weights, dtype=float)
        filt = {}
        for s in simplices:
            b = V[:, list(s)].min(axis=1)
            t = float(_upper_quantile(b[:, None], w / w.sum(), m)[0]) if m > 0 else float(b.max())
            prof[s][k] = max(t, theta_min)
            if t >= theta_min and all(f in filt for f in combinations(s, len(s) - 1) if f):
                filt[s] = t
        diagrams.append(persistence_diagram(filt, theta_min=theta_min, max_dim=max_dim) if filt else [])
    return ScaleProfile(scales, prof, diagrams, theta_min, m)


_TRIM_K = 2.5  # default trimmed window, in units of tau


def _phi_cdf(z: float) -> float:
    from math import erf, sqrt

    return 0.5 * (1 + erf(z / sqrt(2)))


def _trim_sd_factor(k: float) -> float:
    from math import exp, pi, sqrt

    return sqrt(1 - 2 * k * exp(-k * k / 2) / sqrt(2 * pi) / (2 * _phi_cdf(k) - 1))


def _pass_spikes(st: np.ndarray, intervals) -> list[np.ndarray]:
    st = np.asarray(st, dtype=float)
    return [st[(st >= lo) & (st < hi)] for lo, hi in intervals]


def _trimmed_centre(t: np.ndarray, tau: float, k: float = _TRIM_K) -> np.ndarray:
    """Spikes of one pass within ``k * tau`` of their (re-centred) centre, starting from the median."""
    m, u = float(np.median(t)), t
    for _ in range(3):
        u = t[np.abs(t - m) <= k * tau]
        if len(u) == 0:
            return u
        m = float(u.mean())
    return u


def rescale_passes(
    spike_times: Sequence[np.ndarray], intervals: Sequence[tuple[float, float]]
) -> tuple[list[np.ndarray], list[tuple[float, float]]]:
    """Stretch each pass to the mean pass duration (speed-aware passes; Section 14 of the notes).

    Pass ``L = [a_L, b_L)`` becomes ``[a_L, a_L + T)`` with ``T`` the mean of
    ``b_L - a_L``, and a spike at ``t`` in it moves to ``a_L + (t - a_L) T / (b_L - a_L)``.
    When every pass covers the same stretch of track at a speed that is constant
    within the pass, ``v_L`` is proportional to ``1 / (b_L - a_L)``, so after the
    stretch every field has the same time centre, width and offsets in every
    pass.  Spikes outside every pass are dropped.  Returns new spike times
    and intervals.
    """
    iv = [(float(lo), float(hi)) for lo, hi in intervals]
    T = float(np.mean([hi - lo for lo, hi in iv]))
    new_iv = [(lo, lo + T) for lo, hi in iv]
    out = []
    for st in spike_times:
        st = np.asarray(st, dtype=float)
        parts = [lo + (st[(st >= lo) & (st < hi)] - lo) * (T / (hi - lo)) for lo, hi in iv]
        out.append(np.sort(np.concatenate(parts)) if parts else np.zeros(0))
    return out, new_iv


def pass_time_scales(
    spike_times: Sequence[np.ndarray],
    intervals: Sequence[tuple[float, float]],
    min_spikes: int = 2,
    robust: bool = False,
    n_iter: int = 10,
    trim: float = _TRIM_K,
) -> np.ndarray:
    """Each cell's field crossing time ``tau_i`` (seconds): pooled within-pass standard deviation of its spike times.

    ``intervals`` are the passes (e.g. laps), each assumed to cross a cell's
    field at most once.  Within a pass, spike times have density proportional
    to ``lam_i(x(t))``, so for a Gaussian field of width ``w_i`` crossed at
    speed ``v`` the variance is ``(w_i / v)^2``; the pooled estimate (each pass
    centred on its own mean, ``n - 1`` denominators) is unbiased for it.  No
    position and no peak rate are needed.  Passes with fewer than
    ``min_spikes`` spikes are skipped; cells with none get ``nan``.

    ``robust=True`` is for real data, where spikes outside the field (stray
    spikes, firing at the track ends) make the standard deviation much too
    large.  It starts from the median of the within-pass absolute pairwise
    differences divided by ``0.6745 * sqrt(2)`` (consistent for Gaussian
    fields at any number of spikes per pass), then iterates a trimmed
    estimate: in each pass, spikes within ``trim * tau`` of the pass centre,
    their pooled standard deviation divided by that of a standard normal
    truncated to ``[-trim, trim]``.  A smaller ``trim`` resists more stray
    spikes but is biased low with few spikes per pass (see the notes,
    Section 12.1).
    """
    out = np.full(len(spike_times), np.nan)
    kmin = max(min_spikes, 2)
    fac = _trim_sd_factor(trim)
    for i, st in enumerate(spike_times):
        passes = [t for t in _pass_spikes(st, intervals) if len(t) >= kmin]
        if not passes:
            continue
        if not robust:
            ss = sum(float(((t - t.mean()) ** 2).sum()) for t in passes)
            out[i] = np.sqrt(ss / sum(len(t) - 1 for t in passes))
            continue
        diffs = []
        for t in passes:
            a, b = np.triu_indices(len(t), 1)
            diffs.append(np.abs(t[a] - t[b]))
        tau = float(np.median(np.concatenate(diffs))) / (0.6745 * np.sqrt(2))
        for _ in range(n_iter):
            ss, dof = 0.0, 0
            for t in passes:
                u = _trimmed_centre(t, tau, trim)
                if len(u) >= 2:
                    ss += float(((u - u.mean()) ** 2).sum())
                    dof += len(u) - 1
            if dof == 0 or ss == 0:
                break
            tau = np.sqrt(ss / dof) / fac
        out[i] = tau
    return out


def scale_exponents(tau: np.ndarray, s: float, s_ref: float = 0.0) -> np.ndarray:
    """Per-cell exponents ``kappa_i = rho_i(s) / rho_i(s_ref)``, ``rho_i(s) = 1 + (s / tau_i)^2``.

    For Gaussian fields, the normalised rates at time scale ``s`` raised to the
    power ``kappa_i`` equal those at ``s_ref`` (Theorem 3(b), Proposition
    12(c)); ``s_ref = 0`` gives the rate-map scale.  ``tau`` comes from
    :func:`pass_time_scales` (or ``w_i / v`` when widths and speed are known).
    """
    tau = np.asarray(tau, dtype=float)
    return (1 + (s / tau) ** 2) / (1 + (s_ref / tau) ** 2)


def rescale_values(values: np.ndarray, exponents: np.ndarray) -> np.ndarray:
    """Normalised rates raised to per-cell powers (the scale correction of Proposition 12(c))."""
    return np.clip(np.asarray(values, dtype=float), 0.0, 1.0) ** np.asarray(exponents, dtype=float)[None, :]


def spike_scale_profile(sweeps: dict, simplices: Iterable) -> dict[tuple, np.ndarray]:
    """Spike-based Type-1 onsets of ``simplices`` across the scales of :func:`multiscale_spike_sweep`.

    Returns ``{sigma: onsets}`` with one entry per scale, in the order of
    ``sweeps``.  At each scale the onset estimates the mass-weighted critical
    threshold up to the boundary layer (Proposition 5); Theorem 11 bounds how
    fast the target moves with the scale.
    """
    keys = list(sweeps)
    return {tuple(sorted(s)): np.array([sweeps[k].type1_onset(s) for k in keys]) for s in simplices}


# ------------------------------------------ scale-free estimates from spikes
@dataclass
class GaussianPassModel:
    """Gaussian fields fitted from spike times within passes (no position, no smoothing).

    ``centers[i]`` is the time (seconds, relative; mean 0) at which a pass
    reaches cell ``i``'s field centre and ``tau[i]`` the field's crossing time
    (standard deviation of spike times within a pass).  In time units the
    normalised tuning curve along a pass is ``exp(-(t - centers[i])^2 / 2 tau[i]^2)``,
    so the whole threshold sweep at the rate-map scale (``s = 0``) follows in
    closed form (Proposition 13 of the notes), with no time scale involved.

    ``extra`` (optional, from ``gaussian_pass_model(..., max_fields=2)``) maps a
    cell with a second field to ``(offset, tau2, height)``: the second field's
    centre is ``centers[i] + offset`` and its peak is ``height`` times the first
    field's.  Such a cell's curve is the normalised sum of its two Gaussians, and
    thresholds involving it are computed on a fine time grid
    (``theta*_sigma = max_t min_i f_i(t)``; Section 13).
    """

    centers: np.ndarray
    tau: np.ndarray
    n_passes: np.ndarray  # passes in which each cell fired at least once
    extra: dict = field(default_factory=dict)

    def _grid(self, cells, n_points: int = 4001, pad: float = 4.0) -> np.ndarray:
        lo, hi = np.inf, -np.inf
        for i in cells:
            lo, hi = min(lo, self.centers[i] - pad * self.tau[i]), max(hi, self.centers[i] + pad * self.tau[i])
            if i in self.extra:
                off, t2, _ = self.extra[i]
                lo = min(lo, self.centers[i] + off - pad * t2)
                hi = max(hi, self.centers[i] + off + pad * t2)
        return np.linspace(lo, hi, n_points)

    def curve(self, i: int, t: np.ndarray) -> np.ndarray:
        """Cell ``i``'s normalised tuning curve at times ``t`` (pass time, same origin as ``centers``)."""
        f = np.exp(-0.5 * ((t - self.centers[i]) / self.tau[i]) ** 2)
        if i in self.extra:
            off, t2, h = self.extra[i]
            f = f + h * np.exp(-0.5 * ((t - self.centers[i] - off) / t2) ** 2)
            peak = float(np.max(self.curve_peak_grid(i)))
            f = f / peak
        return f

    def curve_peak_grid(self, i: int) -> np.ndarray:
        off, t2, h = self.extra[i]
        g = self._grid([i])
        return np.exp(-0.5 * ((g - self.centers[i]) / self.tau[i]) ** 2) + h * np.exp(
            -0.5 * ((g - self.centers[i] - off) / t2) ** 2
        )

    def type1_critical(self, sigma) -> float:
        """``theta*_sigma = min over pairs of exp(-(t_i - t_j)^2 / 2 (tau_i + tau_j)^2)`` (1 for a single cell).

        With a two-field cell in ``sigma``: ``max_t min_{i in sigma} f_i(t)`` on a fine grid.
        """
        s = sorted(sigma)
        if any(i in self.extra for i in s):
            t = self._grid(s)
            return float(np.min([self.curve(i, t) for i in s], axis=0).max())
        out = 1.0
        for i, j in combinations(s, 2):
            d = self.centers[j] - self.centers[i]
            out = min(out, float(np.exp(-(d**2) / (2 * (self.tau[i] + self.tau[j]) ** 2))))
        return out

    def containment_threshold(self, i: int, j: int) -> float:
        """Largest threshold at which ``U_i`` is inside ``U_j`` (it is for all lower ones); 0 if never.

        ``exp(-(t_i - t_j)^2 / 2 (tau_j - tau_i)^2)`` when ``tau_j > tau_i``; on a
        grid of thresholds (step 0.005) when either cell has two fields.
        """
        if i in self.extra or j in self.extra:
            t = self._grid([i, j])
            fi, fj = self.curve(i, t), self.curve(j, t)
            best = 0.0
            for th in np.arange(0.005, 1.0, 0.005):
                if np.all(fj[fi >= th] >= th):
                    best = float(th)
                else:
                    break
            return best
        if self.tau[j] <= self.tau[i]:
            return 0.0
        d = self.centers[j] - self.centers[i]
        return float(np.exp(-(d**2) / (2 * (self.tau[j] - self.tau[i]) ** 2)))

    def values(self, n_points: int = 2001, pad: float = 4.0) -> np.ndarray:
        """Model curves on a uniform time grid covering every field to ``pad`` widths (points x cells)."""
        t = self._grid(range(len(self.centers)), n_points, pad)
        return np.stack([self.curve(i, t) for i in range(len(self.centers))], axis=1)


def gaussian_pass_model(
    spike_times: Sequence[np.ndarray],
    intervals: Sequence[tuple[float, float]],
    n_iter: int = 100,
    robust: bool | str = False,
    trim: float = _TRIM_K,
    max_fields: int = 1,
    rescale: bool = False,
) -> GaussianPassModel:
    """Fit :class:`GaussianPassModel` from spike times and passes (e.g. laps).

    ``tau`` is :func:`pass_time_scales`.  The centres solve the weighted least
    squares problem ``m_iL ~ t_i + o_L`` for the within-pass mean spike times
    ``m_iL`` (weights ``n_iL / tau_i^2``), with a free offset ``o_L`` per pass,
    so only differences of spike times inside the same pass are used.  Each
    pass is assumed to cross each field once, at a speed that is constant
    within the pass.

    ``robust=True`` uses the robust ``tau`` of :func:`pass_time_scales` and,
    for the pass centres, the mean of the spikes within ``trim * tau`` of the
    pass median.  Use it on real data, where spikes outside the field give heavy
    tails.

    ``robust="mixture"`` fits each cell as Gaussian field(s) plus a uniform
    background by EM (:func:`pass_mixture_fit`, Section 13 of the notes); it
    has no trimming trade-off.  With it, ``max_fields=2`` lets a cell have two
    fields per pass (kept when the BIC prefers it), stored in ``extra``.

    ``rescale=True`` first stretches every pass to the mean pass duration
    (:func:`rescale_passes`), which removes the effect of speed changes between
    passes when each pass covers the same track; times are then in units of
    the mean pass.
    """
    if rescale:
        spike_times, intervals = rescale_passes(spike_times, intervals)
    n = len(spike_times)
    P = len(intervals)
    m = np.full((n, P), np.nan)
    cnt = np.zeros((n, P))
    extra = {}
    if robust == "mixture":
        fits = pass_mixture_fit(spike_times, intervals, max_fields=max_fields, trim=trim)
        tau = np.full(n, np.nan)
        for i, f in enumerate(fits):
            if f is None:
                continue
            tau[i] = f.tau[0]
            ok = np.isfinite(f.mu) & (f.field_counts > 0)
            m[i, ok], cnt[i, ok] = f.mu[ok], f.field_counts[ok]
            if f.n_fields == 2:
                extra[i] = (float(f.delta[1]), float(f.tau[1]), float(f.heights()[1] / f.heights()[0]))
    elif max_fields != 1:
        raise ValueError('max_fields > 1 needs robust="mixture"')
    else:
        tau = pass_time_scales(spike_times, intervals, robust=robust, trim=trim)
        for i, st in enumerate(spike_times):
            st = np.asarray(st, dtype=float)
            for L, (lo, hi) in enumerate(intervals):
                t = st[(st >= lo) & (st < hi)]
                if robust and len(t) and np.isfinite(tau[i]):
                    t = _trimmed_centre(t, float(tau[i]), trim)
                if len(t):
                    m[i, L], cnt[i, L] = t.mean(), len(t)
    tau_safe = np.where(np.isfinite(tau) & (tau > 0), tau, np.nanmedian(tau))
    W = np.where(cnt > 0, cnt / tau_safe[:, None] ** 2, 0.0)
    M = np.nan_to_num(m)
    t = np.zeros(n)
    o = np.zeros(P)
    for _ in range(n_iter):
        wl = W.sum(axis=0)
        o = np.where(wl > 0, (W * (M - t[:, None])).sum(axis=0) / np.where(wl > 0, wl, 1), 0.0)
        wi = W.sum(axis=1)
        t = np.where(wi > 0, (W * (M - o[None, :])).sum(axis=1) / np.where(wi > 0, wi, 1), np.nan)
        t = t - np.nanmean(t)
        t = np.nan_to_num(t)
    t[W.sum(axis=1) == 0] = np.nan
    return GaussianPassModel(t, tau, (cnt > 0).sum(axis=1), extra)


# ------------------------------------- mixture fit, model check, two-field cells
_SQ2PI = float(np.sqrt(2 * np.pi))


@dataclass
class PassMixtureFit:
    """One cell's fit of ``lam_L(t) = sum_k A_k N(t; mu_L + delta_k, tau_k^2) + b`` within passes.

    ``A[k]`` is the expected number of spikes per pass from field ``k``,
    ``tau[k]`` its crossing time (seconds), ``delta[k]`` its offset from field 0
    (``delta[0] = 0``, field 0 is the earliest), ``b`` the background rate (Hz),
    ``mu[L]`` the time of field 0's centre in pass ``L`` (``nan`` where unknown).
    ``loglik`` is the Poisson-process log likelihood and ``bic`` its Bayesian
    information criterion (``-2 loglik + p log n``).  ``n_fields`` is ``len(A)``.
    """

    A: np.ndarray
    tau: np.ndarray
    delta: np.ndarray
    b: float
    mu: np.ndarray
    loglik: float
    bic: float
    n_spikes: int
    field_counts: np.ndarray = field(default_factory=lambda: np.zeros(0))  # expected field spikes in each pass

    @property
    def n_fields(self) -> int:
        return len(self.A)

    def heights(self) -> np.ndarray:
        """Peak rates ``A_k / (sqrt(2 pi) tau_k)`` of the fields, divided by the largest."""
        h = self.A / (_SQ2PI * self.tau)
        return h / h.max()


def _mix_density(t, mu, A, tau, delta, b):
    """Field densities (n x K) and total intensity (n) at spike times ``t`` with pass centres ``mu`` (n)."""
    z = (t[:, None] - mu[:, None] - delta[None, :]) / tau[None, :]
    f = A[None, :] * np.exp(-0.5 * z * z) / (_SQ2PI * tau[None, :])
    return f, f.sum(axis=1) + b


def _em_cell(t, L, lens, mu, A, tau, delta, b, n_iter=200, tol=1e-7, min_tau=1e-3):
    # min_tau keeps a field from collapsing onto single spikes (the likelihood is unbounded there)
    """EM for one cell (spike times ``t`` with pass labels ``L``); returns fitted parameters and log likelihood."""
    P, K = len(lens), len(A)
    A, tau, delta, mu = A.astype(float).copy(), tau.astype(float).copy(), delta.astype(float).copy(), mu.copy()
    total_len = float(np.sum(lens))
    has = np.bincount(L, minlength=P) > 0
    prev = -np.inf
    for _ in range(n_iter):
        f, lam = _mix_density(t, mu[L], A, tau, delta, b)
        ll = float(np.log(lam).sum() - P * A.sum() - b * total_len)
        r = f / lam[:, None]
        A = r.sum(axis=0) / P
        b = max(float((b / lam).sum()) / total_len, 1e-12)
        w = r / tau[None, :] ** 2
        num = np.bincount(L, (w * (t[:, None] - delta[None, :])).sum(axis=1), minlength=P)
        den = np.bincount(L, w.sum(axis=1), minlength=P)
        mu = np.where(den > 1e-12, num / np.where(den > 1e-12, den, 1.0), mu)
        res = t - mu[L]
        for k in range(1, K):
            if r[:, k].sum() > 1e-9:
                delta[k] = float((r[:, k] * res).sum() / r[:, k].sum())
        # one degree of freedom per pass is spent on mu_L, shared out over the fields by responsibility
        # the leverage of the weighted pass centre: E sum r (t - mu_hat)^2 ~ tau^2 (R_L - sum r^2 / R_L)
        rt = r.sum(axis=1)
        RLtot = np.bincount(L, rt, minlength=P)
        lev = np.bincount(L, rt**2, minlength=P) / np.where(RLtot > 0, RLtot, 1.0)
        use = RLtot > 1e-9
        for k in range(K):
            ss = float((r[:, k] * (res - delta[k]) ** 2)[use[L]].sum())
            RLk = np.bincount(L, r[:, k], minlength=P)
            dof = float((RLk[use] * (1 - lev[use] / RLtot[use])).sum())
            if dof > 0.5 and ss > 0:
                tau[k] = max(np.sqrt(ss / dof), min_tau)
        if ll - prev < tol * max(1.0, abs(ll)):
            break
        prev = ll
    f, lam = _mix_density(t, mu[L], A, tau, delta, b)
    ll = float(np.log(lam).sum() - P * A.sum() - b * total_len)
    mu = np.where(has, mu, np.nan)
    RL = np.bincount(L, (f / lam[:, None]).sum(axis=1), minlength=P)
    return A, tau, delta, b, mu, ll, RL


def _fit_cell(st, intervals, max_fields, robust_tau, trim):
    lens = np.array([hi - lo for lo, hi in intervals], dtype=float)
    P = len(intervals)
    passes = _pass_spikes(st, intervals)
    t = np.concatenate(passes) if passes else np.zeros(0)
    L = np.concatenate([np.full(len(p), k, dtype=int) for k, p in enumerate(passes)]) if passes else np.zeros(0, int)
    n = len(t)
    if n < 3 or not np.isfinite(robust_tau):
        return None
    tau0 = float(robust_tau)
    mu0 = np.zeros(P)
    for k, p in enumerate(passes):
        if len(p):
            u = _trimmed_centre(p, tau0, trim)
            mu0[k] = float(u.mean()) if len(u) else float(np.median(p))
    near = np.abs(t - mu0[L]) <= trim * tau0
    A0 = max(near.sum() / P, 1e-3)
    b0 = max((n - near.sum()) / lens.sum(), 1e-3 / lens.mean())
    floor = 0.2 * tau0  # no field narrower than a fifth of the robust start
    one = _em_cell(t, L, lens, mu0, np.array([A0]), np.array([tau0]), np.zeros(1), b0, min_tau=floor)
    fits = [(one, 1)]
    if max_fields >= 2:
        A1, tau1, _, b1, mu1, _, _ = one
        mu1f = np.where(np.isfinite(mu1), mu1, mu0)
        # two equal fields straddling the single fit, at several separations
        inits = [
            (mu1f - d / 2, np.array([A1[0] / 2, A1[0] / 2]), np.array([sd, sd]), np.array([0.0, d]))
            for d in np.array([1.0, 1.5, 2.0, 3.0, 4.0]) * tau0
            for sd in (tau0 / 2, tau0)
        ]
        # a second field where the background-heavy spikes cluster, relative to the first
        f, lam = _mix_density(t, mu1f[L], A1, tau1, np.zeros(1), b1)
        bg = (b1 / lam) > 0.5
        if bg.sum() >= 3:
            off = float(np.median(t[bg] - mu1f[L][bg]))
            sd = float(np.median(np.abs(t[bg] - mu1f[L][bg] - off))) / 0.6745 + 1e-3
            inits.append(
                (mu1f, np.array([A1[0], bg.sum() / P]), np.array([tau1[0], max(sd, tau1[0] / 2)]), np.array([0.0, off]))
            )
        for mu_i, A_i, tau_i, d_i in inits:
            fits.append((_em_cell(t, L, lens, mu_i, A_i, np.maximum(tau_i, floor), d_i, b1, min_tau=floor), 2))
    out = []
    for (A, tau, delta, b, mu, ll, RL), K in fits:
        if K == 2:  # field 0 is the earlier one
            if delta[1] < 0:
                mu, delta, A, tau = mu + delta[1], np.array([0.0, -delta[1]]), A[::-1].copy(), tau[::-1].copy()
            # a second field must carry real mass and sit apart from the first
            if min(A) < 0.1 * max(A) or delta[1] < tau.max() or min(tau) <= floor * 1.0001:
                continue
        p = 3 * K - 1 + 1 + int(np.sum(np.isfinite(mu)))  # A, tau per field, offsets, background, pass centres
        out.append(PassMixtureFit(A, tau, delta, float(b), mu, ll, -2 * ll + p * np.log(max(n, 2)), n, RL))
    one_fit = out[0]
    two = [f for f in out[1:]]
    if not two:
        return one_fit
    best2 = min(two, key=lambda f: f.bic)
    return best2 if best2.bic < one_fit.bic else one_fit


def pass_mixture_fit(
    spike_times: Sequence[np.ndarray],
    intervals: Sequence[tuple[float, float]],
    max_fields: int = 1,
    trim: float = _TRIM_K,
    rescale: bool = False,
) -> list[PassMixtureFit | None]:
    """Fit each cell's spikes in each pass as Gaussian field(s) plus a uniform background (EM).

    The intensity in pass ``L`` is ``sum_k A_k N(t; mu_L + delta_k, tau_k^2) + b``:
    ``A_k`` spikes per pass from field ``k``, a background rate ``b`` (Hz), a
    free centre ``mu_L`` per pass.  This replaces the trimming of
    ``robust=True`` (no trade-off between stray spikes and few spikes per pass;
    Section 13 of the notes).  It starts from the robust ``tau`` of
    :func:`pass_time_scales`.  ``max_fields=2`` also fits two fields per pass
    at a fixed time offset and keeps that fit when its BIC is lower (cells with
    two fields on the path).  Cells with fewer than 3 spikes get ``None``.
    ``rescale=True`` fits on :func:`rescale_passes` (times in units of the mean pass).
    """
    if rescale:
        spike_times, intervals = rescale_passes(spike_times, intervals)
    tau_r = pass_time_scales(spike_times, intervals, robust=True, trim=trim)
    return [_fit_cell(np.asarray(st, float), intervals, max_fields, tau_r[i], trim) for i, st in enumerate(spike_times)]


def _simulate_fit(fit: PassMixtureFit, intervals, rng) -> np.ndarray:
    """Spike times drawn from a fitted cell (same passes and pass centres)."""
    out = []
    mu = np.where(np.isfinite(fit.mu), fit.mu, [0.5 * (lo + hi) for lo, hi in intervals])
    for L, (lo, hi) in enumerate(intervals):
        parts = [rng.uniform(lo, hi, rng.poisson(fit.b * (hi - lo)))]
        for A, tau, d in zip(fit.A, fit.tau, fit.delta):
            parts.append(rng.normal(mu[L] + d, tau, rng.poisson(A)))
        t = np.concatenate(parts)
        out.append(t[(t >= lo) & (t < hi)])
    return np.sort(np.concatenate(out))


def _fit_stats(fit: PassMixtureFit, st: np.ndarray, intervals) -> tuple[float, float]:
    """(Cramer-von Mises statistic of the within-pass PIT values, field-weighted skewness of residuals)."""
    from math import erf

    erf_v = np.vectorize(erf)
    us, zs, ws = [], [], []
    for L, (lo, hi) in enumerate(intervals):
        t = st[(st >= lo) & (st < hi)]
        if len(t) == 0 or not np.isfinite(fit.mu[L]):
            continue
        num = fit.b * (t - lo)
        tot = fit.b * (hi - lo)
        dens0 = None
        for k, (A, tau, d) in enumerate(zip(fit.A, fit.tau, fit.delta)):
            c, s2 = fit.mu[L] + d, tau * np.sqrt(2)
            Phi_t, Phi_lo, Phi_hi = (0.5 * (1 + erf_v((x - c) / s2)) for x in (t, lo, hi))
            num = num + A * (Phi_t - Phi_lo)
            tot = tot + A * (Phi_hi - Phi_lo)
            dk = A * np.exp(-0.5 * ((t - c) / tau) ** 2) / (_SQ2PI * tau)
            if k == 0:
                dens0, lam = dk, dk.copy()
            else:
                lam = lam + dk
        us.append(num / tot)
        zs.append((t - fit.mu[L]) / fit.tau[0])
        ws.append(dens0 / (lam + fit.b))
    if not us:
        return float("nan"), float("nan")
    u = np.sort(np.concatenate(us))
    n = len(u)
    cvm = float(1 / (12 * n) + ((u - (2 * np.arange(1, n + 1) - 1) / (2 * n)) ** 2).sum())
    z, w = np.concatenate(zs), np.concatenate(ws)
    skew = float((w * z**3).sum() / max(w.sum(), 1e-12))
    return cvm, skew


@dataclass
class PassModelCheck:
    """Spike-only goodness of fit of the pass model, one entry per cell (Section 13 of the notes).

    ``p_value``: parametric-bootstrap p-value of the Cramer-von Mises statistic
    of the within-pass probability integral transforms (any misfit).
    ``skewness``: field-weighted third moment of the standardised residuals
    ``(t - mu_L) / tau`` (0 for a Gaussian field; negative when the field
    trails behind its centre), with its own bootstrap p-value ``p_skew``.
    ``n_fields`` is the number of fields in the fit that was checked.
    """

    p_value: np.ndarray
    p_skew: np.ndarray
    skewness: np.ndarray
    n_fields: np.ndarray

    def flagged(self, alpha: float = 0.05) -> np.ndarray:
        """Cells where either p-value, Bonferroni-corrected for the two, is below ``alpha``."""
        p = np.fmin(self.p_value, self.p_skew)
        return np.where(np.isfinite(p), 2 * p < alpha, False)


def pass_model_check(
    spike_times: Sequence[np.ndarray],
    intervals: Sequence[tuple[float, float]],
    fits: Sequence[PassMixtureFit | None] | None = None,
    max_fields: int = 1,
    n_boot: int = 99,
    seed: int = 0,
    rescale: bool = False,
) -> PassModelCheck:
    """Check, from spike times alone, whether each cell's pass model fits.

    ``fits`` defaults to ``pass_mixture_fit(spike_times, intervals, max_fields)``.
    Each cell is refitted to ``n_boot`` data sets simulated from its fit (same
    number of fields, same passes), so the p-values account for the fitted
    pass centres.  Use it before reading ``gaussian_pass_model(...,
    robust="mixture")`` thresholds: a flagged cell's field is not Gaussian along
    the path (skewed, or a second field) and its thresholds carry model bias.
    The smallest p-value is ``1 / (n_boot + 1)``, so ``flagged(alpha)`` needs
    ``n_boot + 1 > 2 / alpha`` (at least 40 at ``alpha = 0.05``).
    ``rescale=True`` checks the fit on :func:`rescale_passes` (pass ``fits`` made
    with ``rescale=True`` too, or leave ``fits`` out).
    """
    if rescale:
        spike_times, intervals = rescale_passes(spike_times, intervals)
    if fits is None:
        fits = pass_mixture_fit(spike_times, intervals, max_fields=max_fields)
    rng = np.random.default_rng(seed)
    n = len(spike_times)
    pv, ps, sk, nf = (np.full(n, np.nan) for _ in range(4))
    lens = np.array([hi - lo for lo, hi in intervals], dtype=float)
    for i, (st, f) in enumerate(zip(spike_times, fits)):
        if f is None:
            continue
        st = np.asarray(st, float)
        cvm, skew = _fit_stats(f, st, intervals)
        sk[i], nf[i] = skew, f.n_fields
        bc, bs = [], []
        for _ in range(n_boot):
            sim = _simulate_fit(f, intervals, rng)
            passes = _pass_spikes(sim, intervals)
            t = np.concatenate(passes)
            L = np.concatenate([np.full(len(p), k, dtype=int) for k, p in enumerate(passes)])
            if len(t) < 3:
                continue
            mu0 = np.where(np.isfinite(f.mu), f.mu, 0.0)
            A, tau, delta, b, mu, ll, RL = _em_cell(
                t, L, lens, mu0, f.A, f.tau, f.delta, max(f.b, 1e-6), min_tau=0.2 * float(f.tau.min())
            )
            g = PassMixtureFit(A, tau, delta, b, mu, ll, 0.0, len(t), RL)
            c2, s2 = _fit_stats(g, sim, intervals)
            bc.append(c2)
            bs.append(s2)
        bc, bs = np.array(bc), np.array(bs)
        pv[i] = (1 + np.sum(bc >= cvm)) / (1 + len(bc))
        ps[i] = (1 + np.sum(np.abs(bs - np.median(bs)) >= abs(skew - np.median(bs)))) / (1 + len(bs))
    return PassModelCheck(pv, ps, sk, nf.astype(float))
