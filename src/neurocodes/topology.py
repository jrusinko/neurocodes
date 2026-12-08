"""The shape of the space a population code describes: nerve, barcodes, layout, reconstruction.

Place cells tile a track with overlapping fields.  The *nerve* of those fields
(one vertex per cell, a simplex for every set of cells whose fields share a
point) is a picture of the track: by the nerve lemma it has the track's
topology.  The same complex can be estimated from spikes alone, as the
co-firing complex, so the question "what space does this population map?"
can be asked of any sense, including ones whose receptive fields cannot be
measured.

This module computes, from spikes alone (position is used only to grade the
answer):

* a **dropout-robust co-firing score** for every pair of cells
  (:func:`lap_lift`): the log of observed over expected co-firing, computed on
  the laps where both cells fired;
* the **co-firing nerve** as a filtration (strongest co-firing first) and its
  **barcode** (:func:`nerve_persistence`), with a circular-shift null
  (:func:`shuffle_lift`) for what chance co-firing looks like;
* a **layout** of the nerve (:func:`cell_layout`, Isomap on the co-firing
  graph) and a **reconstruction** of the animal's position from the layout
  (:func:`decode_coordinate`);
* the **population manifold** (:func:`population_manifold`, Isomap on the
  time bins' population vectors): the "mental map" as a point cloud.

and, from position, the ground truth to compare with (:func:`overlap_profile`,
:func:`field_nerve`).

Why the lap-restricted lift handles dropout
-------------------------------------------
Model the observed activity as ``X_i(t) = Y_i(t) Z_i(t)``, where ``Y_i`` is
the noise-free activity and ``Z_i`` is a keep/drop variable with
``P(Z_i = 1) = 1 - δ_i``, independent of the ``Y``'s and of the other cells'
``Z``'s (per bin, or constant over a lap).  Then
``E[X_i X_j] = (1-δ_i)(1-δ_j) E[Y_i Y_j]`` and ``E[X_i] = (1-δ_i) E[Y_i]``, so
the lift ``P(X_i X_j)/(P(X_i) P(X_j))`` equals the noise-free lift whatever
the dropout rates: independent dropout thins co-firing and marginals by the
same factors.  Raw co-firing counts or the Jaccard index do not have this
property.  Dropout *shared* across cells (a lap on which the whole map
falls silent) multiplies every lift by ``1/(1-δ)`` and so would push pairs
with unrelated fields above the independence line.  Restricting each pair to
the laps on which both cells fired at least once removes skipped laps,
shared or not, before the ratio is formed.  What is left uncorrected is
dropout shared *within* laps (for example cells silenced together for part
of a pass).

Why a flag complex
------------------
On a line, intervals that pairwise intersect have a common point (Helly
number 2), so the nerve of interval fields is the flag (clique) complex of
their overlap graph.  :func:`flag_filtration` uses exactly that.  In higher
dimension the flag complex is only an approximation of the nerve.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from .threshold import PersistencePair, persistence_diagram, type1_persistence

# --- co-firing scores -------------------------------------------------------


def lap_lift(
    active: np.ndarray, segments: np.ndarray, present_only: bool = True, prior: float = 1.0
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Log-lift of co-firing for every pair of cells, from a (bins x cells) 0/1 matrix.

    ``L_ij = log((N_ij + prior) / (E_ij + prior))`` with ``N_ij`` the bins where
    both cells are active and ``E_ij = N_i N_j / N`` the count expected if they
    fired independently.  With ``present_only`` the counts for a pair use only
    the laps (``segments`` labels) on which both cells were active at least
    once; see the module docstring for why this makes the score robust to
    dropout.  ``prior`` shrinks scores supported by few co-firings towards 0
    (independence).

    Returns ``(L, N_ij, E_ij)``; the diagonal of ``L`` is 0.
    """
    A = np.asarray(active, dtype=float)
    seg = np.asarray(segments)
    n = A.shape[1]
    N = np.zeros((n, n))
    Ni = np.zeros((n, n))
    Nj = np.zeros((n, n))
    Nij = np.zeros((n, n))
    for lap in np.unique(seg):
        a = A[seg == lap]
        s = a.sum(axis=0)
        m = (s > 0).astype(float) if present_only else np.ones(n)
        M = np.outer(m, m)
        N += M * len(a)
        Ni += M * s[:, None]
        Nj += M * s[None, :]
        Nij += M * (a.T @ a)
    E = np.where(N > 0, Ni * Nj / np.maximum(N, 1), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.log((Nij + prior) / (E + prior))
    L = np.nan_to_num(L, nan=0.0, neginf=-50.0)
    np.fill_diagonal(L, 0.0)
    return L, Nij, E


def jaccard(active: np.ndarray) -> np.ndarray:
    """Jaccard index of co-activity (a dropout-sensitive baseline for comparison)."""
    A = np.asarray(active, dtype=float)
    inter = A.T @ A
    s = A.sum(axis=0)
    union = s[:, None] + s[None, :] - inter
    J = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    np.fill_diagonal(J, 0.0)
    return J


def shift_columns(active: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Circularly shift each cell's activity by an independent random offset (over all analysed bins).

    Keeps each cell's firing statistics and autocorrelation; destroys which
    cells co-fire.  The laps are joined end to end, as in
    :func:`neurocodes.pipeline.shuffle_test`.
    """
    A = np.asarray(active)
    T = len(A)
    return np.column_stack([np.roll(A[:, j], int(rng.integers(T))) for j in range(A.shape[1])])


def shuffle_lift(
    active: np.ndarray, segments: np.ndarray, n_shuffles: int = 20, seed: int = 0, **kw
) -> list[np.ndarray]:
    """:func:`lap_lift` of ``n_shuffles`` circularly shifted copies of the activity."""
    rng = np.random.default_rng(seed)
    return [lap_lift(shift_columns(active, rng), segments, **kw)[0] for _ in range(n_shuffles)]


def null_threshold(null_lifts: Sequence[np.ndarray], quantile: float = 0.99) -> float:
    """The ``quantile`` of all pairwise scores under the shuffle null: edges above it are 'co-firing beyond chance'."""
    vals = np.concatenate([S[np.triu_indices(len(S), 1)] for S in null_lifts])
    return float(np.quantile(vals, quantile)) if len(vals) else 0.0


# --- nerve and persistence --------------------------------------------------


def flag_filtration(S: np.ndarray, threshold: float = 0.0, max_dim: int = 1) -> dict[tuple, float]:
    """Decreasing filtration of the flag complex of the graph ``S_ij > threshold``.

    Vertices enter first (at ``max S + 1``), an edge at its score, a simplex
    when its last edge enters (the minimum over its edges).  Simplices up to
    dimension ``max_dim + 1`` are listed, enough for homology in degree
    ``max_dim``.  The format is the one :func:`neurocodes.threshold.persistence_diagram` reads.
    """
    S = np.asarray(S, dtype=float)
    n = len(S)
    top = float(S.max()) + 1.0 if n else 1.0
    filt: dict[tuple, float] = {(i,): top for i in range(n)}
    adj = (S > threshold) & ~np.eye(n, dtype=bool)
    for i, j in zip(*np.nonzero(np.triu(adj, 1))):
        filt[(int(i), int(j))] = float(S[i, j])
    for size in range(3, max_dim + 3):
        for s in combinations(range(n), size):
            if all(adj[a, b] for a, b in combinations(s, 2)):
                filt[s] = float(min(S[a, b] for a, b in combinations(s, 2)))
    return filt


def nerve_persistence(S: np.ndarray, threshold: float = 0.0, max_dim: int = 1) -> list[PersistencePair]:
    """Barcode of the co-firing nerve filtered by score, down to ``threshold``.

    A bar alive at ``threshold`` (``essential``) is a component or loop of the
    complex of all edges above it.
    """
    return persistence_diagram(flag_filtration(S, threshold, max_dim), theta_min=threshold, max_dim=max_dim)


def field_nerve(rates: np.ndarray, max_dim: int = 1, theta_min: float = 0.05) -> list[PersistencePair]:
    """Ground-truth barcode: the nerve of the place fields ``{rate >= θ · peak}`` as θ falls from 1.

    Uses W3's exact Type-1 filtration (:func:`neurocodes.threshold.type1_persistence`)
    on rate maps normalised per cell.  ``rates`` is (cells, spatial bins).
    """
    R = np.nan_to_num(np.asarray(rates, dtype=float).reshape(len(rates), -1))
    V = (R / np.maximum(R.max(axis=1, keepdims=True), 1e-12)).T
    return type1_persistence(V, max_dim=max_dim, theta_min=theta_min)


def betti_at(pairs: Sequence[PersistencePair], value: float, dim: int) -> int:
    """Number of bars of dimension ``dim`` alive at filtration value ``value`` (filtrations decrease)."""
    return sum(1 for p in pairs if p.dim == dim and p.birth >= value and (p.essential or p.death < value))


# --- layouts ----------------------------------------------------------------


def knn_graph(S: np.ndarray, k: int) -> np.ndarray:
    """Symmetric boolean k-nearest-neighbour graph from a similarity matrix (self excluded)."""
    S = np.array(S, dtype=float)
    np.fill_diagonal(S, -np.inf)
    k = min(k, len(S) - 1)
    nn = np.argsort(-S, axis=1)[:, :k]
    G = np.zeros(S.shape, dtype=bool)
    G[np.repeat(np.arange(len(S)), k), nn.ravel()] = True
    return G | G.T


def hop_distances(G: np.ndarray) -> np.ndarray:
    """All-pairs shortest-path lengths in hops (``inf`` between components), by matrix BFS."""
    n = len(G)
    D = np.full((n, n), np.inf)
    np.fill_diagonal(D, 0.0)
    A = np.asarray(G, dtype=np.float32)
    reach = np.eye(n, dtype=bool)
    front = reach.copy()
    h = 0
    while front.any():
        h += 1
        new = (front.astype(np.float32) @ A) > 0
        new &= ~reach
        D[new] = h
        reach |= new
        front = new
    return D


def weighted_distances(W: np.ndarray) -> np.ndarray:
    """All-pairs shortest paths (Floyd–Warshall) for edge lengths ``W`` (``inf`` = no edge)."""
    D = np.array(W, dtype=float)
    np.fill_diagonal(D, 0.0)
    for k in range(len(D)):
        D = np.minimum(D, D[:, k, None] + D[None, k, :])
    return D


def classical_mds(D: np.ndarray, n_components: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Classical (Torgerson) MDS of a distance matrix; returns coordinates and the top eigenvalues."""
    n = len(D)
    J = np.eye(n) - 1.0 / n
    B = -0.5 * J @ (np.asarray(D, dtype=float) ** 2) @ J
    w, v = np.linalg.eigh(B)
    order = np.argsort(-w)
    w, v = w[order], v[:, order]
    Y = v[:, :n_components] * np.sqrt(np.maximum(w[:n_components], 0.0))
    return Y, w[: max(n_components, 5)]


def _largest_component(D: np.ndarray) -> np.ndarray:
    fin = np.isfinite(D)
    best = np.zeros(len(D), dtype=bool)
    seen = np.zeros(len(D), dtype=bool)
    for i in range(len(D)):
        if not seen[i]:
            comp = fin[i]
            seen |= comp
            if comp.sum() > best.sum():
                best = comp
    return best


@dataclass
class Layout:
    """Coordinates of the points in the largest connected component (NaN elsewhere)."""

    coords: np.ndarray  # (n, n_components)
    kept: np.ndarray  # boolean, in the largest component
    eigenvalues: np.ndarray  # top MDS eigenvalues: how many dimensions the layout needs
    graph: np.ndarray  # adjacency used

    @property
    def coordinate(self) -> np.ndarray:
        """First layout coordinate (the line along which the points are spread most)."""
        return self.coords[:, 0]


def isomap(G: np.ndarray, lengths: np.ndarray | None = None, n_components: int = 2) -> Layout:
    """Isomap: shortest-path distances on the graph ``G`` (hops, or ``lengths`` per edge), then classical MDS."""
    G = np.asarray(G, dtype=bool)
    if lengths is None:
        D = hop_distances(G)
    else:
        D = weighted_distances(np.where(G, lengths, np.inf))
    kept = _largest_component(D)
    Y = np.full((len(G), n_components), np.nan)
    sub = D[np.ix_(kept, kept)]
    Yk, w = classical_mds(sub, n_components)
    Y[kept] = Yk
    return Layout(Y, kept, w, G)


def spectral_layout(W: np.ndarray, n_components: int = 2) -> Layout:
    """Laplacian eigenmap of a weighted graph: the first non-trivial eigenvectors of the random-walk Laplacian.

    The first coordinate (the Fiedler vector) orders the vertices along the
    graph's longest stretch; on a path-like graph it recovers the path order.
    Isolated vertices (no positive weight) get NaN.
    """
    W = np.maximum(np.asarray(W, dtype=float), 0.0)
    W = (W + W.T) / 2
    np.fill_diagonal(W, 0.0)
    G = W > 0
    kept = _largest_component(hop_distances(G))
    Wk = W[np.ix_(kept, kept)]
    d = Wk.sum(axis=1)
    dm = 1.0 / np.sqrt(np.maximum(d, 1e-12))
    Lsym = np.eye(len(Wk)) - dm[:, None] * Wk * dm[None, :]
    w, v = np.linalg.eigh(Lsym)
    Y = np.full((len(W), n_components), np.nan)
    m = min(n_components, max(len(Wk) - 1, 0))
    Y[kept, :m] = (v * dm[:, None])[:, 1 : m + 1]
    return Layout(Y, kept, w[: max(n_components + 1, 5)], G)


def cell_layout(L: np.ndarray, n_components: int = 2) -> Layout:
    """Layout of the co-firing nerve: Laplacian eigenmap of the graph weighted by ``max(L, 0)``.

    Only co-firing above independence counts; the weights, not a threshold,
    decide where each cell goes, so pairs with few co-firings (shrunk towards
    0 by the prior in :func:`lap_lift`) pull weakly.
    """
    return spectral_layout(np.maximum(L, 0.0), n_components)


def geodesic_coordinate(layout: Layout) -> np.ndarray:
    """Distance along the graph from one end: a point farthest from a farthest point (NaN off the main component).

    On a path-like point cloud this is arc length, so a curved or folded
    curve is unrolled, unlike the first MDS coordinate.
    """
    D = hop_distances(layout.graph)
    kept = layout.kept
    out = np.full(len(D), np.nan)
    if not kept.any():
        return out
    i0 = int(np.flatnonzero(kept)[0])
    a = int(np.argmax(np.where(kept, D[i0], -1)))
    b = int(np.argmax(np.where(kept, D[a], -1)))
    # average the two ends' views to reduce ties: distance from a, minus distance from b, rescaled
    out[kept] = (D[a, kept] + (D[a, b] - D[b, kept])) / 2
    return out


def decode_coordinate(active: np.ndarray, coordinate: np.ndarray) -> np.ndarray:
    """Each time bin's coordinate: the mean coordinate of its active cells (NaN when none is active)."""
    A = np.asarray(active, dtype=float)
    c = np.asarray(coordinate, dtype=float)
    ok = ~np.isnan(c)
    A, c = A[:, ok], c[ok]
    n = A.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, (A @ c) / n, np.nan)


def to_track(decoded: np.ndarray, positions: np.ndarray) -> np.ndarray:
    """Put a decoded coordinate on the track's scale by rank (quantile matching), oriented to agree with position.

    Uses only the *distribution* of positions and one bit (the orientation),
    not which position goes with which bin, so the agreement between the
    output and the true position is still evidence from spikes alone.
    """
    d = np.asarray(decoded, dtype=float)
    p = np.asarray(positions, dtype=float)
    ok = ~(np.isnan(d) | np.isnan(p))
    out = np.full(len(d), np.nan)
    if ok.sum() < 3:
        return out
    if np.corrcoef(d[ok], p[ok])[0, 1] < 0:
        d = -d
    ranks = np.argsort(np.argsort(d[ok], kind="stable"), kind="stable") / max(ok.sum() - 1, 1)
    out[ok] = np.quantile(p[ok], ranks)
    return out


def population_manifold(
    vectors: np.ndarray, k: int = 15, n_points: int = 2000, seed: int = 0, n_components: int = 2
) -> tuple[np.ndarray, Layout]:
    """Isomap of population vectors (rows): cosine k-NN graph, hop distances, classical MDS.

    ``n_points`` rows are drawn at random (without replacement, kept in time
    order) to bound the cost; returns the indices drawn and the layout.
    """
    X = np.asarray(vectors, dtype=float)
    rng = np.random.default_rng(seed)
    idx = np.arange(len(X))
    if len(X) > n_points:
        idx = np.sort(rng.choice(len(X), n_points, replace=False))
    Y = X[idx] / np.maximum(np.linalg.norm(X[idx], axis=1, keepdims=True), 1e-12)
    return idx, isomap(knn_graph(Y @ Y.T, k), n_components=n_components)


# --- ground truth from position ---------------------------------------------


@dataclass
class OverlapProfile:
    """How the fields cover the track, and how often cells are silent inside their own fields."""

    centers: np.ndarray  # spatial bin centres
    cover: np.ndarray  # fields covering each spatial bin
    bin_dropout: np.ndarray  # mean over covering cells of P(silent | in field, time bin)
    pass_dropout: np.ndarray  # mean over covering cells of P(silent for a whole pass through the field)
    cell_bin_dropout: np.ndarray  # per cell
    cell_pass_dropout: np.ndarray  # per cell


def overlap_profile(
    fields: np.ndarray, edges: np.ndarray, active: np.ndarray, positions: np.ndarray, segments: np.ndarray
) -> OverlapProfile:
    """Cover multiplicity and dropout along a 1-D track.

    ``fields`` is (cells, spatial bins); ``active`` (time bins, cells);
    ``positions`` and ``segments`` give each time bin's position and lap.
    """
    F = np.asarray(fields, dtype=bool)
    edges = np.asarray(edges, dtype=float)
    pos = np.asarray(positions, dtype=float)
    seg = np.asarray(segments)
    nb = len(edges) - 1
    k = np.searchsorted(edges, np.nan_to_num(pos, nan=-1.0), side="right") - 1
    ok = (~np.isnan(pos)) & (k >= 0) & (k < nb)
    kk = np.clip(k, 0, nb - 1)
    n_cells = F.shape[0]
    per_bin = np.full((n_cells, nb), np.nan)
    cell_bin = np.full(n_cells, np.nan)
    cell_pass = np.full(n_cells, np.nan)
    for j in range(n_cells):
        inside = ok & F[j, kk]
        if not inside.any():
            continue
        silent = ~np.asarray(active[:, j], dtype=bool)
        cell_bin[j] = silent[inside].mean()
        passes = [silent[inside & (seg == lap)].all() for lap in np.unique(seg[inside])]
        cell_pass[j] = float(np.mean(passes))
        for b in np.flatnonzero(F[j]):
            m = ok & (kk == b)
            if m.any():
                per_bin[j, b] = silent[m].mean()
    cover = F.sum(axis=0)
    with np.errstate(invalid="ignore"):
        bin_dropout = np.array([np.nanmean(per_bin[F[:, b], b]) if F[:, b].any() else np.nan for b in range(nb)])
        pass_dropout = np.array([np.nanmean(cell_pass[F[:, b]]) if F[:, b].any() else np.nan for b in range(nb)])
    return OverlapProfile((edges[:-1] + edges[1:]) / 2, cover, bin_dropout, pass_dropout, cell_bin, cell_pass)


def overlap_matrix(fields: np.ndarray) -> np.ndarray:
    """(cells, cells) boolean: do the fields share a spatial bin (off-diagonal)."""
    F = np.asarray(fields, dtype=bool).reshape(len(fields), -1).astype(int)
    over = (F @ F.T) > 0
    np.fill_diagonal(over, False)
    return over


def auc(score: np.ndarray, label: np.ndarray) -> float:
    """Probability that a random positive outscores a random negative (ties count half)."""
    s = np.asarray(score, dtype=float)
    y = np.asarray(label, dtype=bool)
    pos, neg = s[y], s[~y]
    if not len(pos) or not len(neg):
        return float("nan")
    order = np.argsort(np.concatenate([pos, neg]), kind="stable")
    allv = np.concatenate([pos, neg])[order]
    ranks = np.empty(len(allv))
    ranks[order] = np.arange(1, len(allv) + 1)
    for v in np.unique(allv):  # average ranks for ties
        m = np.concatenate([pos, neg]) == v
        ranks[m] = ranks[m].mean()
    return float((ranks[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


# --- one call for a track session -------------------------------------------


@dataclass
class TrackTopology:
    """Everything the topology figures need for one run (session and running direction)."""

    name: str
    labels: list
    edges: np.ndarray  # spatial bin edges (m)
    rates: np.ndarray  # (cells, spatial bins) rate maps, Hz
    fields: np.ndarray  # (cells, spatial bins) place fields
    peaks: np.ndarray  # (cells,) field peak position (m): used only to grade and colour
    active: np.ndarray  # (time bins, cells) binary code from spikes
    segments: np.ndarray  # lap of each time bin
    positions: np.ndarray  # true position of each time bin (grading only)
    lift: np.ndarray  # lap_lift, present laps
    lift_all_laps: np.ndarray  # lap_lift on all laps (for comparison)
    threshold: float  # shuffle-null threshold for 'co-firing beyond chance'
    spike_bars: list  # barcode of the co-firing nerve (down to threshold)
    null_bars: list  # barcodes of the shuffled nerves
    field_bars: list  # barcode of the field nerve across rate thresholds
    layout: Layout  # cell layout of the co-firing nerve
    decoded: np.ndarray  # per time bin, on the track's scale (to_track)
    manifold_index: np.ndarray  # time bins in the population manifold
    manifold: Layout
    manifold_coordinate: np.ndarray  # geodesic coordinate of each manifold point (arc length, in hops)
    manifold_track: np.ndarray  # the same on the track's scale (to_track)
    profile: OverlapProfile
    stats: dict = field(default_factory=dict)
    floor: float = 0.0  # the barcodes run down to this log-lift (0 = independence)


def _spearman(a, b) -> float:
    from .interval import rank_correlation

    return rank_correlation(a, b)


def track_topology(
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    laps: Sequence[tuple[float, float]],
    edges: np.ndarray,
    labels: Sequence | None = None,
    name: str = "",
    n_shuffles: int = 20,
    null_quantile: float = 0.99,
    k_bins: int = 15,
    n_points: int = 2000,
    seed: int = 0,
    floor: float = 0.0,
    **params,
) -> TrackTopology:
    """Run the topology analysis on one set of laps of a 1-D track.

    Place cells, their fields and the binary code come from
    :func:`neurocodes.pipeline.analyze_place_cells` (same defaults: 50 ms
    bins, 0.2 s smoothing, 30%-of-peak activity, 30% field threshold);
    ``params`` are passed on to it.  Everything in the topology except the
    grading uses spikes only.

    ``floor`` is the log-lift down to which the co-firing barcodes (data and
    shuffles) are computed: 0 (the default) stops at independence; a negative
    value such as ``log 0.2`` lets pairs that co-fire less than chance enter,
    which the barcode-band note needs when true overlaps have lift below 1
    (``docs/theory/barcode-band.md``, Section 10.3).  The shuffle threshold
    ``tau`` and the counts at it are unchanged.
    """
    from .binarize import bin_centers, interval_bins, sample_at, smoothed_rates
    from .pipeline import DEFAULTS, analyze_place_cells, spike_code

    p = {**DEFAULTS, **params}
    r = analyze_place_cells(spike_times, pos_times, positions, laps, [edges], labels=labels, **params)
    cells = r.params["cells"]
    if len(cells) < 3:
        raise ValueError(f"only {len(cells)} place cells: too few for a map")
    spikes = [spike_times[c] for c in cells]
    bins, counts, active = spike_code(spikes, laps, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
    _, seg = interval_bins(laps, p["bin_size"], return_index=True)
    pos = sample_at(pos_times, positions, bin_centers(bins))
    rates = np.nan_to_num(r.maps.rates.reshape(len(cells), -1))
    centers = (edges[:-1] + edges[1:]) / 2
    peaks = centers[rates.argmax(axis=1)] if len(cells) else np.empty(0)
    fields = r.fields.reshape(len(cells), -1)

    L, Nij, _ = lap_lift(active, seg)
    L_all, _, _ = lap_lift(active, seg, present_only=False)
    null = shuffle_lift(active, seg, n_shuffles=n_shuffles, seed=seed)
    tau = max(null_threshold(null, null_quantile), 0.0)
    spike_bars = nerve_persistence(L, floor)
    null_bars = [nerve_persistence(S, floor) for S in null]
    field_bars = field_nerve(rates)
    lay = cell_layout(L)
    dec_raw = decode_coordinate(active, lay.coordinate)
    decoded = to_track(dec_raw, pos)

    rates_t = smoothed_rates(counts, p["bin_size"], p["smooth_sigma"], seg)
    rates_t = rates_t / np.maximum(np.percentile(rates_t, 99, axis=0), 1e-12)
    usable = np.flatnonzero((active.sum(axis=1) > 0) & ~np.isnan(pos))
    sub, man = population_manifold(rates_t[usable], k=k_bins, n_points=n_points, seed=seed)
    man_idx = usable[sub]
    man_coord = geodesic_coordinate(man)
    man_track = to_track(man_coord, pos[man_idx])

    prof = overlap_profile(fields, edges, active, pos, seg)
    over = overlap_matrix(fields)
    iu = np.triu_indices(len(cells), 1)
    rng = np.random.default_rng(seed + 1)
    null_rho = []
    for S in null[: min(len(null), 20)]:
        lay0 = cell_layout(S)
        null_rho.append(abs(_spearman(lay0.coordinate, peaks)))
    null_dec = []
    for _ in range(min(n_shuffles, 20)):
        A0 = shift_columns(active, rng)
        L0, _, _ = lap_lift(A0, seg)
        d0 = decode_coordinate(A0, cell_layout(L0).coordinate)
        null_dec.append(abs(_spearman(d0, pos)))

    def h1_max(bars):
        return max((b.persistence for b in bars if b.dim == 1), default=0.0)

    stats = dict(
        name=name,
        n_cells=len(cells),
        n_laps=len(laps),
        n_time_bins=int(len(active)),
        null_threshold=tau,
        true_overlap_share=float(over[iu].mean()) if len(iu[0]) else float("nan"),
        edges_beyond_chance=int((L[iu] > tau).sum()),
        edge_precision=float(over[iu][L[iu] > tau].mean()) if (L[iu] > tau).any() else float("nan"),
        edge_recall=float((L[iu] > tau)[over[iu]].mean()) if over[iu].any() else float("nan"),
        auc_lift_present=auc(L[iu], over[iu]),
        auc_lift_all=auc(L_all[iu], over[iu]),
        auc_jaccard=auc(jaccard(active)[iu], over[iu]),
        components_beyond_chance=betti_at(spike_bars, tau, 0),
        loops_beyond_chance=betti_at(spike_bars, tau, 1),
        barcode_floor=float(floor),
        never_cofire_above_floor=int(((Nij[iu] == 0) & (L[iu] > floor)).sum()),
        h1_longest=h1_max(spike_bars),
        h1_longest_null_95=float(np.percentile([h1_max(b) for b in null_bars], 95)) if null_bars else float("nan"),
        field_loops_at_0_3=betti_at(field_bars, 0.3, 1),
        field_components_at_0_3=betti_at(field_bars, 0.3, 0),
        layout_cells=int(lay.kept.sum()),
        layout_rho=abs(_spearman(lay.coordinate, peaks)),
        layout_rho_null_mean=float(np.mean(null_rho)) if null_rho else float("nan"),
        layout_eig_ratio=float(lay.eigenvalues[1] / lay.eigenvalues[0]) if lay.eigenvalues[0] > 0 else float("nan"),
        decoded_rho=abs(_spearman(dec_raw, pos)),
        decoded_rho_null_mean=float(np.mean(null_dec)) if null_dec else float("nan"),
        decoded_median_error_m=float(np.nanmedian(np.abs(decoded - pos))),
        decoded_share=float(np.mean(~np.isnan(dec_raw))),
        manifold_rho=abs(_spearman(man_coord, pos[man_idx])),
        manifold_median_error_m=float(np.nanmedian(np.abs(man_track - pos[man_idx]))),
        manifold_eig_ratio=float(man.eigenvalues[1] / man.eigenvalues[0]) if man.eigenvalues[0] > 0 else float("nan"),
        median_bin_dropout=float(np.nanmedian(prof.cell_bin_dropout)),
        median_pass_dropout=float(np.nanmedian(prof.cell_pass_dropout)),
    )
    return TrackTopology(
        name=name,
        labels=list(r.labels),
        edges=np.asarray(edges, dtype=float),
        rates=rates,
        fields=fields,
        peaks=peaks,
        active=active,
        segments=seg,
        positions=pos,
        lift=L,
        lift_all_laps=L_all,
        threshold=tau,
        spike_bars=spike_bars,
        null_bars=null_bars,
        field_bars=field_bars,
        layout=lay,
        decoded=decoded,
        manifold_index=man_idx,
        manifold=man,
        manifold_coordinate=man_coord,
        manifold_track=man_track,
        profile=prof,
        floor=float(floor),
        stats=stats,
    )
