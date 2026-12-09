r"""Time-persistent homology and relations: how a population code changes from lap to lap.

The threshold sweep (:mod:`neurocodes.threshold`) follows the code of one fixed
set of tuning curves as the detection threshold ``theta`` varies.  On a linear
track the curves themselves can change over the session: fields appear, move
or sharpen as the animal learns a new track, and sampling noise makes every
lap's map different.  This module adds the time axis.

Objects (``docs/theory/time-persistence.md`` has definitions and proofs)
-----------------------------------------------------------------------
Laps are grouped, in time order, into windows ``W_1, ..., W_T`` of ``w`` laps.
Window ``t`` has normalised rate maps ``lam^(t)`` (each cell divided by its
own peak in that window), hence at threshold ``theta`` a code ``C_t(theta)``,
its Type-1 complex ``Delta_t(theta)`` (sets of cells whose fields share a
point), its neural ideal and canonical form.

* **Time zigzag** (fixed ``theta``).  Consecutive complexes are not nested
  (a field can appear and another disappear), so they do not form a
  filtration.  They do form a zigzag of inclusions through unions,
  ``Delta_1 -> Delta_1 u Delta_2 <- Delta_2 -> ...``, and homology turns it into a
  zigzag persistence module, which splits into interval bars (Gabriel).  A
  bar ``[a, b]`` is a component or loop present without interruption from
  window ``a`` to window ``b``.  :func:`zigzag_barcode` computes the bars of
  any zigzag of simplicial complexes (Z/2 coefficients) from the generalised
  rank invariant by Moebius inversion; :func:`union_zigzag` builds the union
  zigzag from a list of complexes.
* **Learning filtration** (cumulative).  ``K_t(theta) = Delta_1 u ... u Delta_t``
  is nested in ``t`` and in ``theta``: a true bifiltration in (time, threshold).
  It records what has *ever* been seen, so noise accumulates in it
  (:func:`cumulative_filtration`).
* **Time-persistent relations and codewords.**  For any family of per-window
  sets (codewords, canonical-form relations, variety components) the time
  zigzag of sets splits into the maximal runs of each element
  (:func:`presence_runs`).
* **Drift test.**  If the laps are exchangeable (no change over the session),
  any order-sensitive statistic has the same law after a random permutation
  of the laps.  :func:`drift_test` compares the slope of the window-to-window
  distance against the time between windows with that permutation null; it is
  exact (finite-sample valid) under exchangeability.

Everything is computed from per-lap occupancy and spike histograms
(:func:`lap_histograms`), so permuting laps costs one sum per window.
"""

from __future__ import annotations

from collections.abc import Callable, Hashable, Sequence
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from .algebra import PseudoMonomial
from .threshold import PersistencePair, bottleneck_distance, canonical_margin, persistence_diagram, type1_filtration

# ------------------------------------------------------------- lap histograms


@dataclass
class LapHistograms:
    """Per-lap occupancy (s per spatial bin) and spike counts (lap x bin x cell) on a 1-D grid."""

    occupancy: np.ndarray  # (L, B)
    counts: np.ndarray  # (L, B, n)
    edges: np.ndarray
    laps: list = field(default_factory=list)

    @property
    def n_laps(self) -> int:
        return self.occupancy.shape[0]

    @property
    def n_cells(self) -> int:
        return self.counts.shape[2]


def lap_histograms(
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    laps: Sequence[tuple[float, float]],
    edges: np.ndarray,
    max_dt: float | None = None,
) -> LapHistograms:
    """Occupancy and spike histograms of each lap on the spatial grid ``edges`` (1-D positions).

    Each position sample counts for the time to the next sample (capped at
    ``max_dt``, default 5 x the median sampling step); each spike is placed at
    the position linearly interpolated at its time.  Samples or spikes with a
    NaN position are dropped.
    """
    t = np.asarray(pos_times, dtype=float)
    x = np.asarray(positions, dtype=float).ravel()
    edges = np.asarray(edges, dtype=float)
    dt = np.diff(t, append=t[-1])
    step = float(np.median(np.diff(t))) if len(t) > 1 else 0.0
    dt = np.clip(dt, 0.0, max_dt if max_dt is not None else 5 * step)
    ok = ~np.isnan(x)
    L, B, n = len(laps), len(edges) - 1, len(spike_times)
    occ = np.zeros((L, B))
    cnt = np.zeros((L, B, n))
    for k, (a, b) in enumerate(laps):
        m = ok & (t >= a) & (t <= b)
        occ[k], _ = np.histogram(x[m], bins=edges, weights=dt[m])
        tt, xx = t[m], x[m]
        if len(tt) < 2:
            continue
        for j, st in enumerate(spike_times):
            s = np.asarray(st, dtype=float)
            s = s[(s >= max(a, tt[0])) & (s <= min(b, tt[-1]))]
            if len(s):
                cnt[k, :, j], _ = np.histogram(np.interp(s, tt, xx), bins=edges)
    return LapHistograms(occ, cnt, edges, list(laps))


def _smooth1d(a: np.ndarray, sigma: float) -> np.ndarray:
    if sigma <= 0:
        return a
    r = int(np.ceil(3 * sigma))
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma) ** 2)
    k /= k.sum()
    pad = np.pad(a, [(r, r)] + [(0, 0)] * (a.ndim - 1), mode="constant")
    out = np.zeros_like(a, dtype=float)
    for i, w in enumerate(k):
        out += w * pad[i : i + len(a)]
    return out


def windows(n_laps: int, window: int, step: int | None = None) -> list[np.ndarray]:
    """Consecutive groups of ``window`` lap positions (step ``window`` by default: non-overlapping)."""
    step = window if step is None else step
    return [np.arange(s, s + window) for s in range(0, n_laps - window + 1, step)]


def window_values(
    h: LapHistograms,
    window: int = 5,
    step: int | None = None,
    order: np.ndarray | None = None,
    smooth_bins: float = 1.0,
    min_spikes: int = 5,
) -> list[np.ndarray]:
    """Normalised rate maps (bins x cells) of each lap window, laps taken in ``order`` (default: time order).

    A cell with fewer than ``min_spikes`` spikes in a window gets a zero column
    there (it is absent from that window's code: dropout).  Bins the window
    never visited are NaN.
    """
    order = np.arange(h.n_laps) if order is None else np.asarray(order)
    out = []
    for w in windows(h.n_laps, window, step):
        laps = order[w]
        occ = h.occupancy[laps].sum(axis=0)
        cnt = h.counts[laps].sum(axis=0)
        occ_s = _smooth1d(occ, smooth_bins)
        cnt_s = _smooth1d(cnt, smooth_bins)
        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(occ[:, None] > 0, cnt_s / occ_s[:, None], np.nan)
        peak = np.nanmax(np.where(np.isnan(r), -np.inf, r), axis=0)
        keep = (cnt.sum(axis=0) >= min_spikes) & (peak > 0)
        v = np.where(keep[None, :], r / np.where(keep, peak, 1.0)[None, :], 0.0)
        v[np.isnan(r)] = np.nan
        out.append(v)
    return out


# ------------------------------------------------------------------ complexes


def type1_complex(values: np.ndarray, theta: float, max_size: int = 3) -> set[tuple]:
    """The Type-1 complex at ``theta``: sets of at most ``max_size`` cells with ``max_x min_i lam_i(x) >= theta``."""
    V = np.nan_to_num(np.asarray(values, dtype=float), nan=0.0)
    return set(type1_filtration(V, max_size=max_size, theta_min=theta))


def window_complexes(values: Sequence[np.ndarray], theta: float, max_size: int = 3) -> list[set[tuple]]:
    """:func:`type1_complex` of each window."""
    return [type1_complex(v, theta, max_size) for v in values]


# ------------------------------------------------------- Z/2 linear algebra
# Vectors over Z/2 are Python ints (bit k = coordinate k).


def _reduce(v: int, ech: dict[int, tuple[int, int]]) -> tuple[int, int]:
    """Reduce ``v`` against an echelon basis {pivot: (vector, tag)}; return (residue, xor of tags used)."""
    tag = 0
    while v:
        p = v.bit_length() - 1
        if p not in ech:
            break
        w, t = ech[p]
        v ^= w
        tag ^= t
    return v, tag


def _rank(vectors: Sequence[int]) -> int:
    ech: dict[int, tuple[int, int]] = {}
    for v in vectors:
        r, _ = _reduce(v, ech)
        if r:
            ech[r.bit_length() - 1] = (r, 0)
    return len(ech)


def _kernel(images: Sequence[int]) -> list[int]:
    """Basis of the kernel of the linear map sending basis vector j to ``images[j]`` (as ints over the domain)."""
    ech: dict[int, tuple[int, int]] = {}
    ker = []
    for j, v in enumerate(images):
        r, t = _reduce(v, ech)
        t ^= 1 << j
        if r:
            ech[r.bit_length() - 1] = (r, t)
        else:
            ker.append(t)
    return ker


class _Homology:
    """A basis of H_p(K; Z/2) for a complex K, with coordinates of any p-cycle in that basis."""

    def __init__(self, K: set[tuple], p: int, idx_p: dict, idx_q: dict):
        self.idx = idx_p
        bnd = [s for s in K if len(s) == p + 2]
        cells = sorted((s for s in K if len(s) == p + 1), key=lambda s: idx_p[s])
        ech: dict[int, tuple[int, int]] = {}
        for s in bnd:
            v = 0
            for f in combinations(s, p + 1):
                v ^= 1 << idx_p[f]
            r, t = _reduce(v, ech)
            if r:
                ech[r.bit_length() - 1] = (r, t)
        if p == 0:
            cycles = [1 << idx_p[s] for s in cells]
        else:
            imgs = []
            for s in cells:
                v = 0
                for f in combinations(s, p):
                    v ^= 1 << idx_q[f]
                imgs.append(v)
            cycles = []
            for c in _kernel(imgs):
                z = 0
                for j in range(len(cells)):
                    if c >> j & 1:
                        z ^= 1 << idx_p[cells[j]]
                cycles.append(z)
        self.reps: list[int] = []
        for z in cycles:
            r, t = _reduce(z, ech)
            if r:
                tag = 1 << len(self.reps)
                ech[r.bit_length() - 1] = (r, tag)
                self.reps.append(r)
        self.ech = ech

    @property
    def dim(self) -> int:
        return len(self.reps)

    def coords(self, z: int) -> int:
        r, t = _reduce(z, self.ech)
        if r:
            raise ValueError("not a cycle of this complex")
        return t


@dataclass(frozen=True)
class ZigzagBar:
    """An interval ``[start, end]`` (inclusive positions in the zigzag) in homological dimension ``dim``."""

    dim: int
    start: float
    end: float

    @property
    def length(self) -> float:
        return self.end - self.start


def _zigzag_ranks(dims: list[int], maps: list[list[int]], arrows: str) -> np.ndarray:
    """Generalised rank rk[a, b] = rank(lim -> colim) of the zigzag restricted to [a, b], for all a <= b.

    ``maps[k]`` is the matrix of the arrow between positions k and k+1, as a
    list of columns (ints over the target basis); ``arrows[k]`` is 'f' (k -> k+1)
    or 'b' (k <- k+1).
    """
    m = len(dims)
    rk = np.zeros((m, m), dtype=int)
    for a in range(m):
        rk[a, a] = dims[a]
        for b in range(a + 1, m):
            if min(dims[a : b + 1]) == 0:
                break  # lim -> colim factors through every space
            off = [0]
            for k in range(a, b + 1):
                off.append(off[-1] + dims[k])
            # constraint rows: one block per arrow, sized by its target
            roff = [0]
            for k in range(a, b):
                tgt = k + 1 if arrows[k] == "f" else k
                roff.append(roff[-1] + dims[tgt])
            images = []
            for k in range(a, b + 1):
                for j in range(dims[k]):
                    v = 0
                    if k < b:  # arrow k (between k and k+1)
                        if arrows[k] == "f":
                            v ^= maps[k][j] << roff[k - a]
                        else:
                            v ^= (1 << j) << roff[k - a]
                    if k > a:  # arrow k-1 (between k-1 and k)
                        if arrows[k - 1] == "f":
                            v ^= (1 << j) << roff[k - 1 - a]
                        else:
                            v ^= maps[k - 1][j] << roff[k - 1 - a]
                    images.append(v)
            lim = _kernel(images)  # ints over the total space (bit = global coordinate)
            if not lim:
                continue
            rel = []
            for k in range(a, b):
                if arrows[k] == "f":
                    for j in range(dims[k]):
                        rel.append((1 << (off[k - a] + j)) ^ (maps[k][j] << off[k + 1 - a]))
                else:
                    for j in range(dims[k + 1]):
                        rel.append((1 << (off[k + 1 - a] + j)) ^ (maps[k][j] << off[k - a]))
            mask_a = (1 << dims[a]) - 1
            proj = [v & mask_a for v in lim]  # the slot-a part of each limit vector
            rk[a, b] = _rank(rel + proj) - _rank(rel)
    return rk


def zigzag_barcode(spaces: Sequence[set[tuple]], arrows: str, max_dim: int = 1) -> list[ZigzagBar]:
    """Barcode (Z/2) of a zigzag of simplicial complexes ``spaces[0] ? spaces[1] ? ...``.

    ``arrows[k]`` is 'f' if ``spaces[k] ⊆ spaces[k+1]`` and 'b' if
    ``spaces[k] ⊇ spaces[k+1]``.  Complexes are sets of sorted tuples closed
    under faces.  Bars are returned with integer positions (inclusive).

    Method: the zigzag module of H_p is interval decomposable (Gabriel's
    theorem); the number of bars containing ``[a, b]`` equals the rank of the
    canonical map from the limit to the colimit of the module restricted to
    ``[a, b]`` (the generalised rank invariant), and Moebius inversion gives
    the multiplicity of each bar.  Cost grows like (positions)^2 x (total
    Betti number)^2; fine for tens of windows.
    """
    if len(arrows) != len(spaces) - 1:
        raise ValueError("need one arrow between each pair of consecutive spaces")
    for k, d in enumerate(arrows):
        small, big = (spaces[k], spaces[k + 1]) if d == "f" else (spaces[k + 1], spaces[k])
        if d not in "fb" or not small <= big:
            raise ValueError(f"arrow {k} ({d}) is not an inclusion")
    allK = set().union(*spaces) if spaces else set()
    bars: list[ZigzagBar] = []
    m = len(spaces)
    for p in range(max_dim + 1):
        idx_p = {s: k for k, s in enumerate(sorted(s for s in allK if len(s) == p + 1))}
        idx_q = {s: k for k, s in enumerate(sorted(s for s in allK if len(s) == p))}
        H = [_Homology(K, p, idx_p, idx_q) for K in spaces]
        dims = [h.dim for h in H]
        maps = []
        for k in range(m - 1):
            src, tgt = (H[k], H[k + 1]) if arrows[k] == "f" else (H[k + 1], H[k])
            maps.append([tgt.coords(z) for z in src.reps])
        rk = _zigzag_ranks(dims, maps, arrows)

        def r(a, b, rk=rk):
            return int(rk[a, b]) if 0 <= a <= b < m else 0

        for a in range(m):
            for b in range(a, m):
                mult = r(a, b) - r(a - 1, b) - r(a, b + 1) + r(a - 1, b + 1)
                if mult < 0:
                    raise RuntimeError("negative multiplicity: inconsistent zigzag")
                bars += [ZigzagBar(p, float(a), float(b))] * mult
    return bars


def union_zigzag(complexes: Sequence[set[tuple]], max_dim: int = 1) -> list[ZigzagBar]:
    """Bars of ``K_0 -> K_0 u K_1 <- K_1 -> ...`` with positions in window units (k + 0.5 = the union of k, k+1).

    A bar ``[a, b]`` with integer ends is a feature present in windows a..b; a
    half-integer end means it is born or dies in a union only (it needs two
    windows pooled to exist).
    """
    spaces, arrows = [], ""
    for k, K in enumerate(complexes):
        spaces.append(set(K))
        if k + 1 < len(complexes):
            spaces.append(set(K) | set(complexes[k + 1]))
            arrows += "fb"
    bars = zigzag_barcode(spaces, arrows, max_dim)
    return [ZigzagBar(b.dim, b.start / 2, b.end / 2) for b in bars]


def intersection_zigzag(complexes: Sequence[set[tuple]], max_dim: int = 1) -> list[ZigzagBar]:
    """Bars of ``K_0 <- K_0 n K_1 -> K_1 <- ...`` (positions in window units, k + 0.5 = the intersection)."""
    spaces, arrows = [], ""
    for k, K in enumerate(complexes):
        spaces.append(set(K))
        if k + 1 < len(complexes):
            spaces.append(set(K) & set(complexes[k + 1]))
            arrows += "bf"
    bars = zigzag_barcode(spaces, arrows, max_dim)
    return [ZigzagBar(b.dim, b.start / 2, b.end / 2) for b in bars]


def betti(K: set[tuple], p: int) -> int:
    """The Z/2 Betti number b_p of a complex."""
    return len([b for b in zigzag_barcode([K], "", max_dim=p) if b.dim == p])


# ---------------------------------------------------- learning filtration


def cumulative_filtration(complexes: Sequence[set[tuple]]) -> dict[tuple, int]:
    """First window (0-based) in which each simplex appears: ``K_t = Delta_0 u ... u Delta_t``."""
    first: dict[tuple, int] = {}
    for t, K in enumerate(complexes):
        for s in K:
            first.setdefault(s, t)
    return first


def cumulative_persistence(complexes: Sequence[set[tuple]], max_dim: int = 1) -> list[ZigzagBar]:
    """Barcode of the learning filtration in window units; essential classes end at the last window."""
    first = cumulative_filtration(complexes)
    if not first:
        return []
    T = len(complexes)
    filt = {s: float(T - t) for s, t in first.items()}  # decreasing value = later entry
    out = []
    for p in persistence_diagram(filt, theta_min=0.0, max_dim=max_dim):
        start = T - p.birth
        end = T - 1 if p.essential else T - p.death - 1
        out.append(ZigzagBar(p.dim, float(start), float(end)))
    return out


# ------------------------------------------------------ sets and relations


def presence_runs(
    sets: Sequence[set], items: Sequence[Hashable] | None = None
) -> dict[Hashable, list[tuple[int, int]]]:
    """Maximal runs ``(a, b)`` of consecutive windows in which each element is present.

    These are exactly the bars of the union zigzag of the sets (the free
    vector spaces on them), read in window units (theory note, Proposition Z2).
    """
    items = set().union(*sets) if items is None else items
    out: dict[Hashable, list[tuple[int, int]]] = {}
    for x in items:
        runs, start = [], None
        for t, S in enumerate(sets):
            if x in S and start is None:
                start = t
            if x not in S and start is not None:
                runs.append((start, t - 1))
                start = None
        if start is not None:
            runs.append((start, len(sets) - 1))
        out[x] = runs
    return out


def window_code(values: np.ndarray, theta: float) -> set[frozenset]:
    """The code ``C_t(theta)``: the set of words ``{i : lam_i(x) >= theta}`` over visited bins ``x``."""
    V = np.asarray(values, dtype=float)
    V = V[~np.isnan(V).any(axis=1)]
    return {frozenset(np.flatnonzero(row >= theta).tolist()) for row in V}


def degree2_canonical_form(values: np.ndarray, theta: float, present: np.ndarray | None = None) -> set[PseudoMonomial]:
    """Canonical-form relations of degree 2 at ``theta``: disjoint pairs ``x_i x_j`` and containments ``x_i(1-x_j)``.

    Computed from W3's canonical margin (positive = in the canonical form);
    only cells present in the window (nonzero column) are used.
    """
    V = np.nan_to_num(np.asarray(values, dtype=float), nan=0.0)
    V = V[(V > 0).any(axis=1)] if len(V) else V
    cells = np.flatnonzero(V.max(axis=0) > 0) if present is None else np.flatnonzero(present)
    th = np.array([theta])
    out = set()
    for i, j in combinations(cells.tolist(), 2):
        pm = PseudoMonomial({i, j}, set())
        if canonical_margin(V, pm, th)[0] > 0:
            out.add(pm)
    for i in cells.tolist():
        for j in cells.tolist():
            if i != j:
                pm = PseudoMonomial({i}, {j})
                if canonical_margin(V, pm, th)[0] > 0:
                    out.add(pm)
    return out


# ------------------------------------------------------------- drift test


def map_distance(va: np.ndarray, vb: np.ndarray) -> float:
    """Mean over cells present in both windows of the mean |difference| of normalised maps over bins both visited."""
    ok = ~(np.isnan(va).any(axis=1) | np.isnan(vb).any(axis=1))
    a, b = va[ok], vb[ok]
    cells = (a.max(axis=0) > 0) & (b.max(axis=0) > 0) if len(a) else np.zeros(va.shape[1], bool)
    if not cells.any():
        return float("nan")
    return float(np.abs(a[:, cells] - b[:, cells]).mean())


def complex_distance(Ka: set[tuple], Kb: set[tuple], size: int = 2) -> float:
    """Jaccard distance between the simplices of one size (default: edges) of two complexes."""
    A = {s for s in Ka if len(s) == size}
    B = {s for s in Kb if len(s) == size}
    U = A | B
    return 0.0 if not U else 1.0 - len(A & B) / len(U)


def diagram_distance(va: np.ndarray, vb: np.ndarray, max_dim: int = 1, theta_min: float = 0.05) -> float:
    """Bottleneck distance between the Type-1 (threshold) persistence diagrams of two windows."""
    from .threshold import type1_persistence

    da = type1_persistence(np.nan_to_num(va, nan=0.0), max_dim=max_dim, theta_min=theta_min)
    db = type1_persistence(np.nan_to_num(vb, nan=0.0), max_dim=max_dim, theta_min=theta_min)
    return float(bottleneck_distance(da, db))


def pairwise_distances(values: Sequence[np.ndarray], dist: Callable) -> np.ndarray:
    T = len(values)
    D = np.full((T, T), np.nan)
    for a in range(T):
        D[a, a] = 0.0
        for b in range(a + 1, T):
            D[a, b] = D[b, a] = dist(values[a], values[b])
    return D


def drift_slope(D: np.ndarray) -> float:
    """Least-squares slope of d(W_s, W_t) on |s - t| over all pairs s < t (0 in expectation without drift)."""
    T = len(D)
    iu = np.triu_indices(T, 1)
    lag = (iu[1] - iu[0]).astype(float)
    d = D[iu]
    ok = ~np.isnan(d)
    if ok.sum() < 3 or np.ptp(lag[ok]) == 0:
        return float("nan")
    lag, d = lag[ok], d[ok]
    return float(np.sum((lag - lag.mean()) * (d - d.mean())) / np.sum((lag - lag.mean()) ** 2))


def drift_curve(D: np.ndarray) -> np.ndarray:
    """Mean distance between windows k apart, for k = 1 .. T-1."""
    T = len(D)
    return np.array([np.nanmean([D[t, t + k] for t in range(T - k)]) for k in range(1, T)])


@dataclass
class DriftTest:
    """Result of :func:`drift_test`: observed statistic, permutation null and exact Monte Carlo p-value."""

    statistic: float
    null: np.ndarray
    p_value: float
    curve: np.ndarray
    null_curves: np.ndarray
    distances: np.ndarray

    def null_band(self, q: float = 0.95) -> tuple[np.ndarray, np.ndarray]:
        lo = np.nanquantile(self.null_curves, (1 - q) / 2, axis=0)
        hi = np.nanquantile(self.null_curves, 1 - (1 - q) / 2, axis=0)
        return lo, hi


def drift_test(
    h: LapHistograms,
    window: int = 5,
    distance: str | Callable = "map",
    theta: float = 0.3,
    n_perm: int = 199,
    seed: int = 0,
    **kw,
) -> DriftTest:
    """Do windows further apart in time differ more than windows close in time?  Lap-permutation test.

    Statistic: :func:`drift_slope` of the window distance matrix.  Null: the
    same statistic after permuting the laps uniformly at random (windows are
    then re-formed in the permuted order).  If the laps' data are
    exchangeable, the p-value ``(1 + #{null >= observed}) / (1 + n_perm)`` is
    exact (theory note, Proposition D1).  ``distance``: "map" (mean absolute
    difference of normalised maps), "edges" (Jaccard distance of the Type-1
    edges at ``theta``), "diagram" (bottleneck distance of Type-1 diagrams), or
    a callable on two value matrices.
    """
    if distance == "map":
        dist = map_distance
    elif distance == "edges":

        def dist(a, b):
            return complex_distance(type1_complex(a, theta, 2), type1_complex(b, theta, 2))

    elif distance == "diagram":
        dist = diagram_distance
    else:
        dist = distance
    rng = np.random.default_rng(seed)

    def stat(order):
        D = pairwise_distances(window_values(h, window=window, order=order, **kw), dist)
        return drift_slope(D), drift_curve(D), D

    s0, c0, D0 = stat(np.arange(h.n_laps))
    null, curves = [], []
    for _ in range(n_perm):
        s, c, _ = stat(rng.permutation(h.n_laps))
        null.append(s)
        curves.append(c)
    null = np.array(null)
    p = (1 + np.sum(null >= s0)) / (1 + n_perm)
    return DriftTest(s0, null, float(p), c0, np.array(curves), D0)


# ---------------------------------------------------------- whole analysis


@dataclass
class TimePersistence:
    """Per-window maps, complexes, zigzag bars and relation runs at a set of thresholds."""

    values: list[np.ndarray]
    thetas: list[float]
    complexes: dict[float, list[set[tuple]]]
    zigzag: dict[float, list[ZigzagBar]]
    cumulative: dict[float, list[ZigzagBar]]
    diagrams: list[list[PersistencePair]]
    edge_runs: dict[float, dict]
    relation_runs: dict[float, dict]

    @property
    def n_windows(self) -> int:
        return len(self.values)


def time_persistence(
    values: Sequence[np.ndarray],
    thetas: Sequence[float] = (0.3,),
    max_dim: int = 1,
    relations: bool = True,
    theta_min: float = 0.05,
) -> TimePersistence:
    """Time zigzag, learning filtration, vineyard of threshold diagrams and relation runs for lap windows."""
    from .threshold import type1_persistence

    values = list(values)
    cx, zz, cum, er, rr = {}, {}, {}, {}, {}
    for th in thetas:
        th = float(th)
        cx[th] = window_complexes(values, th, max_size=max_dim + 2)
        zz[th] = union_zigzag(cx[th], max_dim=max_dim)
        cum[th] = cumulative_persistence(cx[th], max_dim=max_dim)
        edges = [{s for s in K if len(s) == 2} for K in cx[th]]
        er[th] = presence_runs(edges)
        if relations:
            rr[th] = presence_runs([degree2_canonical_form(v, th) for v in values])
    diagrams = [type1_persistence(np.nan_to_num(v, nan=0.0), max_dim=max_dim, theta_min=theta_min) for v in values]
    return TimePersistence(values, [float(t) for t in thetas], cx, zz, cum, diagrams, er, rr)


# ------------------------------------------------- other order statistics


def edge_fragmentation(complexes: Sequence[set[tuple]]) -> float:
    """Mean number of presence runs per Type-1 edge that ever appears (1 = every edge appears in one unbroken run).

    Under exchangeable laps the windows are exchangeable, so this has the same
    law in time order and in permuted order; a value *below* the permutation
    null means edges persist in contiguous stretches (slow change), not flicker.
    """
    runs = presence_runs([{s for s in K if len(s) == 2} for K in complexes])
    return float(np.mean([len(r) for r in runs.values()])) if runs else float("nan")


def field_centres(values: Sequence[np.ndarray], centres: np.ndarray | None = None) -> np.ndarray:
    """Centre of mass (in bin units, or in ``centres`` units) of each cell's normalised map in each window (T x n).

    NaN where the cell is absent from the window.  Only bins visited in every
    window are used, so the centres are comparable across windows.
    """
    V = np.stack([np.asarray(v, dtype=float) for v in values])  # T x B x n
    ok = ~np.isnan(V).any(axis=(0, 2))
    V = V[:, ok, :]
    x = (np.arange(len(ok)) if centres is None else np.asarray(centres))[ok]
    mass = V.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        com = (V * x[None, :, None]).sum(axis=1) / mass
    com[mass <= 0] = np.nan
    return com


def centre_slopes(com: np.ndarray, min_windows: int = 3) -> np.ndarray:
    """Least-squares slope of each cell's centre of mass against window index (NaN if present in < min_windows)."""
    T, n = com.shape
    t = np.arange(T, dtype=float)
    out = np.full(n, np.nan)
    for j in range(n):
        ok = ~np.isnan(com[:, j])
        if ok.sum() >= min_windows:
            tt, cc = t[ok], com[ok, j]
            out[j] = np.sum((tt - tt.mean()) * (cc - cc.mean())) / np.sum((tt - tt.mean()) ** 2)
    return out


@dataclass
class PermutationTest:
    """Observed statistic, its lap-permutation null and the exact Monte Carlo p-value."""

    statistic: float | np.ndarray  # an array when the statistic is vector-valued (one p-value per component)
    null: np.ndarray
    p_value: float | np.ndarray
    alternative: str | list


def lap_permutation_test(
    h: LapHistograms,
    statistic: Callable[[list[np.ndarray]], float | Sequence[float]],
    window: int = 5,
    n_perm: int = 199,
    seed: int = 0,
    alternative: str | Sequence[str] = "greater",
    **kw,
) -> PermutationTest:
    """Test "the laps are exchangeable" with any statistic of the lap windows.

    ``statistic`` receives the list of window maps (:func:`window_values` with
    ``window`` and ``kw``) and returns a number.  The p-value counts permuted
    statistics at least as extreme as the observed one ("greater", "less" or
    "two-sided" on |statistic|), plus one, over ``n_perm + 1``: exact under
    exchangeability (theory note, Proposition D1).  A vector-valued statistic
    is tested component by component on the same permutations (``alternative``
    may then be a list); no multiplicity correction is applied.
    """
    rng = np.random.default_rng(seed)

    def f(order):
        return np.atleast_1d(np.asarray(statistic(window_values(h, window=window, order=order, **kw)), dtype=float))

    s0 = f(np.arange(h.n_laps))
    null = np.array([f(rng.permutation(h.n_laps)) for _ in range(n_perm)])  # n_perm x k
    alts = [alternative] * len(s0) if isinstance(alternative, str) else list(alternative)
    ps = []
    for k, alt in enumerate(alts):
        x, x0 = null[:, k], s0[k]
        if alt == "greater":
            c = np.sum(x >= x0)
        elif alt == "less":
            c = np.sum(x <= x0)
        else:
            c = np.sum(np.abs(x) >= abs(x0))
        ps.append((1 + c) / (1 + n_perm))
    if len(s0) == 1:
        return PermutationTest(float(s0[0]), null[:, 0], float(ps[0]), alts[0])
    return PermutationTest(s0, null, np.array(ps), alts)
