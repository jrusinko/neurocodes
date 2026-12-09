"""Circular stimulus variables (head direction): from spikes to the shape of the map, graded against a known ring.

Head-direction cells fire when the head points in one direction, so their
receptive fields are arcs of a circle and the population map should be a
ring.  This module takes one recording of such cells and asks, from spikes
alone, whether the population describes a loop; head direction is used only
to grade the answer.  Everything here reuses the package's estimators:

* **co-firing complex** (:func:`neurocodes.dimension.estimate_complex`, W8):
  Betti numbers at each threshold ``r`` (a Betti curve).  Theorem T1 of
  ``docs/theory/loop-recovery.md`` says this complex recovers the loop when
  the fields are a good cover (arcs at most half the circle, Lemma L1) and
  ``r`` lies in the window ``(ν_out, ν_in)`` of Lemma W.
* **the window, estimated** (:func:`ring_window`): the ratios ``ν̂_σ`` of the
  faces and minimal non-faces of the nerve of the *measured* arcs, so the
  report can say whether the conditions of T1 look met in this recording.
* **co-firing barcode and layout** (:mod:`neurocodes.topology`): the lift
  filtration's H1 bars against a circular-shift null, and the cells laid out
  from co-firing alone.
* **population manifold** (:func:`neurocodes.topology.population_manifold`):
  Isomap of the population vectors; its angle is compared with head
  direction after the best rotation and reflection.
* **embedding dimension** (:func:`neurocodes.dimension.dimension_lower_bound`):
  arcs of a circle are convex in the plane but no family of intervals of a
  line has a loop in its nerve, so the expected lower bound for a ring is 2.

Labels used in reports: *proved* statements are the project's informal
proofs (T1, L1, P3; awaiting independent review), *numerical* statements are
computations on the recording, *conjectured* statements are interpretations.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from .binarize import binarize_rates, count_spikes, interval_bins, smoothed_rates
from .code import NeuralCode
from .dimension import dimension_lower_bound, estimate_complex, reduced_betti, split_code
from .topology import cell_layout, lap_lift, nerve_persistence, population_manifold, shift_columns, shuffle_lift

TWO_PI = 2 * np.pi

#: defaults of the ring analysis (each is an option of the report)
RING_DEFAULTS = dict(
    bin_size=0.1,  # s; head-direction cells fire tens of spikes per second near their preferred direction
    smooth_sigma=0.1,  # s
    active_fraction=0.3,  # active when the smoothed rate is >= this fraction of the cell's own peak
    n_angle_bins=36,  # 10 degree bins for tuning curves
    field_threshold=0.3,  # field: tuning >= min + this x (max - min)
    min_mvl=0.3,  # 'tuned' cells: mean vector length at least this ...
    sharp_mvl=0.6,  # 'sharp' cells (primary set): vector length at least this; fixed on one session (results page)
    min_peak_rate=1.0,  # ... and peak tuning rate at least this (Hz)
    manifold_sigma=0.25,  # s; smoothing of the population vectors for the manifold (square-root rates)
    block=60.0,  # s; blocks for the dropout-robust lift and for resampling
    gap=0.5,  # s; tracking gaps longer than this split the analysed intervals
    max_cells=40,  # cap on cells of the tuned sets (most tuned first) to bound the cost of triples; not for "all"
    null_curves=5,  # shuffles for the Betti-curve null (each is a full curve; the costliest step)
)

#: thresholds r of the Betti curve
RING_RATIOS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)


class RingError(ValueError):
    """The recording lacks what the ring analysis needs; the message says what."""


# --------------------------------------------------------------------------- recording
@dataclass
class CircularRecording:
    """Spikes and one circular variable (radians in [0, 2π)) over the analysed epoch."""

    name: str
    spikes: list  # spike times (s) per cell
    labels: list  # unit ids
    times: np.ndarray  # samples of the circular variable
    angle: np.ndarray  # radians, NaN where not tracked
    epoch: tuple  # (start, stop) of the analysed epoch
    flags: dict = field(default_factory=dict)  # per-cell columns from the units table (e.g. is_head_direction)
    meta: dict = field(default_factory=dict)


def to_radians(a: np.ndarray) -> tuple[np.ndarray, str]:
    """Angles in radians in [0, 2π), and which unit the input was read as (degrees if any |value| > 2π + 0.5)."""
    a = np.asarray(a, dtype=float).ravel()
    unit = "degrees" if np.nanmax(np.abs(a)) > TWO_PI + 0.5 else "radians"
    if unit == "degrees":
        a = np.deg2rad(a)
    return np.mod(a, TWO_PI), unit


HD_SERIES_NAMES = ("head-direction", "head_direction", "headdirection", "hd")
EPOCH_WORDS = ("wake", "open", "square", "field", "explor", "run", "arena")
#: epochs never chosen by default: sleep, and manipulations (optogenetic or other stimulation)
EPOCH_AVOID = ("sleep", "opto", "stim", "laser", "light")


def find_angle_series(position: dict) -> str | None:
    """The head-direction series among a session's spatial series (by name; 1-D)."""
    for k, (_, d) in position.items():
        if np.ndim(d) == 1 and k.lower().replace(" ", "_") in HD_SERIES_NAMES:
            return k
    for k, (_, d) in position.items():
        if np.ndim(d) == 1 and "head" in k.lower() and "dir" in k.lower():
            return k
    return None


def epochs_of(session) -> list[tuple[float, float, str]]:
    """(start, stop, label) of every row of the session's ``epochs`` table (label from tags and epoch names)."""
    df = session.intervals.get("epochs")
    if df is None:
        return []
    out = []
    for _, row in df.iterrows():
        bits = []
        for c in ("tags", "lab_epoch", "epoch", "label", "name"):
            if c in df.columns:
                v = row[c]
                bits += [str(x) for x in v] if isinstance(v, (list, tuple, np.ndarray)) else [str(v)]
        out.append((float(row["start_time"]), float(row["stop_time"]), " ".join(bits)))
    return out


def choose_epoch(session, t: np.ndarray, a: np.ndarray, pattern: str | None = None) -> tuple[float, float, str]:
    """The epoch to analyse: the one whose label contains ``pattern``; by default the awake, unmanipulated epoch
    (label with a word of :data:`EPOCH_WORDS`, none of :data:`EPOCH_AVOID`) with most tracked samples."""
    eps = epochs_of(session)
    ok = np.isfinite(a)
    if pattern:
        hits = [e for e in eps if pattern.lower() in e[2].lower()]
        if not hits:
            raise RingError(f"no epoch label contains {pattern!r}; epochs: {[e[2] for e in eps] or 'none'}")
        return max(hits, key=lambda e: e[1] - e[0])
    if not eps:
        return float(t[ok][0]), float(t[ok][-1]), "tracked samples"

    def tracked(e):
        m = (t >= e[0]) & (t <= e[1])
        return int(np.count_nonzero(ok & m))

    awake = [
        e
        for e in eps
        if not any(w in e[2].lower() for w in EPOCH_AVOID) and any(w in e[2].lower() for w in EPOCH_WORDS)
    ]
    awake = [e for e in awake if tracked(e) > 0]
    return max(awake or eps, key=tracked)


def recording_from_session(
    session,
    name: str,
    angle_series: str | None = None,
    epoch: str | None = None,
) -> CircularRecording:
    """Spikes of every unit, the head-direction series and the epoch to analyse, from a loaded NWB session."""
    key = angle_series or find_angle_series(session.position)
    if key is None or key not in session.position:
        one_d = [k for k, (_, d) in session.position.items() if np.ndim(d) == 1]
        raise RingError(f"no head-direction series found; give its name (1-D series in the file: {one_d or 'none'})")
    t, raw = session.position[key]
    t = np.asarray(t, dtype=float)
    a, unit = to_radians(raw)
    a[~np.isfinite(np.asarray(raw, dtype=float).ravel())] = np.nan
    start, stop, label = choose_epoch(session, t, a, epoch)
    m = (t >= start) & (t <= stop)
    flags = {
        k: list(v)
        for k, v in session.unit_info.items()
        if len(v) == len(session.spike_times) and all(np.ndim(x) == 0 for x in v[:5])
    }
    return CircularRecording(
        name=name,
        spikes=[np.asarray(s, dtype=float) for s in session.spike_times],
        labels=list(session.unit_ids),
        times=t[m],
        angle=a[m],
        epoch=(start, stop),
        flags=flags,
        meta=dict(angle_series=key, angle_unit=unit, epoch_label=label, epoch=[start, stop],
                  units_total=len(session.spike_times)),
    )  # fmt: skip


def tracked_intervals(times: np.ndarray, angle: np.ndarray, gap: float = 0.5, min_len: float = 1.0) -> list:
    """Stretches of time with the angle tracked, split at gaps longer than ``gap`` seconds."""
    ok = np.isfinite(angle)
    t = times[ok]
    if len(t) < 2:
        return []
    cut = np.flatnonzero(np.diff(t) > gap)
    starts = np.r_[t[0], t[cut + 1]]
    stops = np.r_[t[cut], t[-1]]
    return [(float(a), float(b)) for a, b in zip(starts, stops) if b - a >= min_len]


def angle_at(times: np.ndarray, angle: np.ndarray, query: np.ndarray) -> np.ndarray:
    """Circular interpolation of the angle at ``query`` times (NaN outside the tracked samples)."""
    ok = np.isfinite(angle)
    t, a = times[ok], angle[ok]
    c = np.interp(query, t, np.cos(a), left=np.nan, right=np.nan)
    s = np.interp(query, t, np.sin(a), left=np.nan, right=np.nan)
    return np.mod(np.arctan2(s, c), TWO_PI)


# --------------------------------------------------------------------------- binning and tuning
@dataclass
class RingCode:
    """The binned recording: counts, smoothed rates, binary code, angle per bin, block labels."""

    bins: np.ndarray
    counts: np.ndarray  # (bins, cells)
    rates: np.ndarray  # Hz, smoothed
    active: np.ndarray  # bool
    angle: np.ndarray  # radians per bin
    blocks: np.ndarray  # block label per bin (``block`` seconds of analysed time each)
    intervals: list
    segment: np.ndarray  # tracked stretch of each bin (for smoothing)


def ring_code(rec: CircularRecording, p: dict) -> RingCode:
    ivs = tracked_intervals(rec.times, rec.angle, gap=p["gap"])
    if not ivs:
        raise RingError("the angle is never tracked for a second or more in the chosen epoch")
    bins, seg = interval_bins(ivs, p["bin_size"], return_index=True)
    counts = count_spikes(rec.spikes, bins)
    rates = smoothed_rates(counts, p["bin_size"], p["smooth_sigma"], seg)
    active = binarize_rates(rates, p["active_fraction"]).astype(bool)
    ang = angle_at(rec.times, rec.angle, bins.mean(axis=1))
    keep = np.isfinite(ang)
    blocks = (np.cumsum(np.ones(keep.sum())) * p["bin_size"] // p["block"]).astype(int)
    return RingCode(bins[keep], counts[keep], rates[keep], active[keep], ang[keep], blocks, ivs, seg[keep])


def manifold_vectors(code: RingCode, idx, p: dict) -> np.ndarray:
    """Population vectors for the manifold: square roots of rates smoothed with ``manifold_sigma`` (spikes only)."""
    R = smoothed_rates(code.counts[:, idx], p["bin_size"], p["manifold_sigma"], code.segment)
    return np.sqrt(np.maximum(R, 0.0))


@dataclass
class Tuning:
    """Head-direction tuning of every cell."""

    centers: np.ndarray  # angle-bin centres (rad)
    curves: np.ndarray  # (cells, angle bins) Hz
    occupancy: np.ndarray  # seconds per angle bin
    preferred: np.ndarray  # rad
    mvl: np.ndarray  # mean vector length of the tuning curve
    peak: np.ndarray  # Hz
    fields: np.ndarray  # (cells, angle bins) bool: the receptive-field arc (the one containing the peak)
    pieces: np.ndarray  # arcs above the field threshold per cell (side lobes are dropped from ``fields``)
    bin_index: np.ndarray  # angle bin of each time bin


def circular_smooth(curves: np.ndarray, sigma_bins: float = 1.0) -> np.ndarray:
    n = curves.shape[-1]
    k = np.exp(-0.5 * (np.minimum(np.arange(n), n - np.arange(n)) / sigma_bins) ** 2)
    k /= k.sum()
    return np.real(np.fft.ifft(np.fft.fft(curves, axis=-1) * np.fft.fft(k), axis=-1))


def tuning(code: RingCode, p: dict) -> Tuning:
    nb = p["n_angle_bins"]
    edges = np.linspace(0, TWO_PI, nb + 1)
    idx = np.clip(np.digitize(code.angle, edges) - 1, 0, nb - 1)
    occ = np.bincount(idx, minlength=nb) * p["bin_size"]
    tot = np.zeros((code.counts.shape[1], nb))
    for j in range(nb):
        tot[:, j] = code.counts[idx == j].sum(axis=0)
    curves = circular_smooth(np.divide(tot, occ, out=np.zeros_like(tot), where=occ > 0))
    centers = (edges[:-1] + edges[1:]) / 2
    w = np.maximum(curves, 0)
    z = (w * np.exp(1j * centers)).sum(axis=1) / np.maximum(w.sum(axis=1), 1e-12)
    lo, hi = curves.min(axis=1, keepdims=True), curves.max(axis=1, keepdims=True)
    above = (curves - lo) >= p["field_threshold"] * np.maximum(hi - lo, 1e-12)
    fields = main_arc(above, curves)
    pieces = np.array([arc_pieces(f) for f in above])
    return Tuning(centers, curves, occ, np.mod(np.angle(z), TWO_PI), np.abs(z), curves.max(axis=1), fields, pieces, idx)


def main_arc(above: np.ndarray, curves: np.ndarray) -> np.ndarray:
    """For each cell, the arc of ``above`` that contains the peak of its tuning curve (side lobes dropped)."""
    out = np.zeros_like(above, dtype=bool)
    n = above.shape[1]
    for i, (f, c) in enumerate(zip(above, curves)):
        j = int(np.argmax(c))
        if not f[j]:
            continue
        if f.all():
            out[i] = True
            continue
        out[i, j] = True
        for step in (1, -1):
            k = (j + step) % n
            while f[k] and not out[i, k]:
                out[i, k] = True
                k = (k + step) % n
    return out


def arc_pieces(mask: np.ndarray) -> int:
    """Number of arcs (circular runs of True) of a boolean field on the circle."""
    m = np.asarray(mask, dtype=int)
    if m.all():
        return 1
    return int(np.count_nonzero((m == 1) & (np.roll(m, 1) == 0)))


def select_cells(rec: CircularRecording, tun: Tuning, cells: str, p: dict) -> tuple[np.ndarray, str]:
    """Indices of the cells to analyse and a description: ``flagged`` (authors' flag), ``tuned`` or ``all``."""
    n = len(rec.spikes)
    if cells == "sharp":
        ok = (tun.mvl >= p["sharp_mvl"]) & (tun.peak >= p["min_peak_rate"])
        idx, why = (
            np.flatnonzero(ok),
            f"sharply tuned: vector length >= {p['sharp_mvl']}, peak >= {p['min_peak_rate']} Hz",
        )
    elif cells == "all":
        idx, why = np.arange(n), "all units"
    elif cells == "tuned":
        ok = (tun.mvl >= p["min_mvl"]) & (tun.peak >= p["min_peak_rate"])
        idx, why = np.flatnonzero(ok), f"tuning vector length >= {p['min_mvl']} and peak >= {p['min_peak_rate']} Hz"
    elif cells == "flagged":
        col = next((c for c in ("is_head_direction", "is_hd_cell", "hd_cell", "is_hd") if c in rec.flags), None)
        if col is None:
            raise RingError("no head-direction flag in the units table; use cells='tuned'")
        idx, why = np.flatnonzero([bool(v) for v in rec.flags[col]]), f"authors' flag {col}"
    else:
        raise RingError(f"cells must be sharp, flagged, tuned or all (got {cells!r})")
    idx = idx[tun.peak[idx] > 0]
    if cells != "all" and len(idx) > p["max_cells"]:
        idx = np.sort(idx[np.argsort(-tun.mvl[idx])[: p["max_cells"]]])
        why += f", the {p['max_cells']} most tuned"
    return idx, why


# --------------------------------------------------------------------------- complex, window
def word_counts(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Distinct rows of a 0/1 matrix and how often each occurs."""
    W, cnt = np.unique(np.asarray(A, dtype=np.uint8), axis=0, return_counts=True)
    return W.astype(np.float64), cnt.astype(np.float64)


def ratios_for(A: np.ndarray, sets) -> dict:
    """``ν̂_σ = q̂_σ / ê_σ`` for each set (size 2 or 3) of columns, with ``ê_σ = mean_i p̂_i q̂_{σ-i}``."""
    W, c = word_counts(A)
    T = c.sum()
    p = (W * c[:, None]).sum(0) / T
    out = {}
    for s in sets:
        s = tuple(s)
        q = float((np.prod(W[:, list(s)], axis=1) * c).sum() / T)
        e = 0.0
        for i in s:
            rest = [j for j in s if j != i]
            e += p[i] * float((np.prod(W[:, rest], axis=1) * c).sum() / T)
        e /= len(s)
        out[s] = q / e if e > 0 else float("nan")
    return out


def field_nerve_faces(fields: np.ndarray, max_size: int = 3) -> set:
    """Faces of size <= ``max_size`` of the nerve of the measured arcs (common angle bin)."""
    F = np.asarray(fields, dtype=bool)
    n = len(F)
    faces = {frozenset()} | {frozenset([i]) for i in range(n) if F[i].any()}
    for size in range(2, max_size + 1):
        for s in combinations(range(n), size):
            if np.logical_and.reduce(F[list(s)], axis=0).any():
                faces.add(frozenset(s))
    return faces


def minimal_nonfaces_upto(faces: set, n: int, max_size: int = 3) -> list:
    out = []
    for size in range(2, max_size + 1):
        for s in combinations(range(n), size):
            fs = frozenset(s)
            if fs not in faces and all(fs - {i} in faces for i in fs):
                out.append(fs)
    return out


def betti(faces, top: int = 1) -> list[int]:
    """Betti numbers β_0..β_top (unreduced, GF(2)) of a complex given by its faces."""
    fs = [f for f in faces if f]
    if not fs:
        return [0] * (top + 1)
    rb = reduced_betti(set(fs) | {frozenset()}, max_degree=top)
    b = [int(rb.get(k, 0)) for k in range(top + 1)]
    b[0] += 1
    return b


@dataclass
class Window:
    """Lemma W's window for the nerve K of the measured arcs, with ratios estimated from the code."""

    nu_out: float  # max ν̂ over minimal non-faces of K (size <= 3); 0 if none
    nu_in: float  # min ν̂ over faces of K of size 2..3
    n_faces: int
    n_minimal_nonfaces: int
    worst_face: tuple | None
    worst_nonface: tuple | None
    face_quantiles: dict  # ν̂ quantiles over faces (5%, 50%)
    nonface_quantiles: dict  # ν̂ quantiles over minimal non-faces (50%, 95%)
    nerve_betti: list  # Betti numbers of K (β0, β1)

    @property
    def open(self) -> bool:
        return self.nu_out < self.nu_in


def ring_window(A: np.ndarray, fields: np.ndarray) -> Window:
    """The window ``(ν̂_out, ν̂_in)`` of Lemma W for the nerve of the measured fields, size <= 3 (T1 with m = 3)."""
    K = field_nerve_faces(fields, 3)
    n = len(fields)
    faces = [f for f in K if len(f) >= 2]
    mnf = minimal_nonfaces_upto(K, n, 3)
    nu_f = ratios_for(A, [tuple(sorted(f)) for f in faces])
    nu_n = ratios_for(A, [tuple(sorted(f)) for f in mnf])
    vf = np.array([v for v in nu_f.values() if np.isfinite(v)])
    vn = np.array([v for v in nu_n.values() if np.isfinite(v)])
    return Window(
        nu_out=float(vn.max()) if len(vn) else 0.0,
        nu_in=float(vf.min()) if len(vf) else float("inf"),
        n_faces=len(faces),
        n_minimal_nonfaces=len(mnf),
        worst_face=min(nu_f, key=nu_f.get) if nu_f else None,
        worst_nonface=max(nu_n, key=nu_n.get) if nu_n else None,
        face_quantiles={q: float(np.quantile(vf, q)) for q in (0.05, 0.5)} if len(vf) else {},
        nonface_quantiles={q: float(np.quantile(vn, q)) for q in (0.5, 0.95)} if len(vn) else {},
        nerve_betti=betti(K, 1),
    )


def t1_conditions(A: np.ndarray, bin_index: np.ndarray, fields: np.ndarray) -> dict:
    """Plug-in check of the sufficient conditions (i) and (ii) of loop-recovery.md §4 (m = 3), fields = measured arcs.

    With ``ε̂_i`` = P(active | angle outside the arc), ``δ̂_i`` = P(silent | inside), ``μ̂(U_σ)`` = time
    fraction in the common arc of σ: (i) holds at ``r`` when ``r > r_lo = max_σ |σ| max_i ε̂_i/p̂_i`` over
    minimal non-faces of size <= 3, and (ii) when ``r < r_hi = min_σ μ̂(U_σ) ∏(1-δ̂_i) / max_i p̂_i q̂_{σ-i}``
    over faces of size 2..3.  Averages stand in for M1's pointwise bounds, so this is a numerical
    reading of the conditions, not a verification of them.
    """
    A = np.asarray(A, dtype=bool)
    F = np.asarray(fields, dtype=bool)
    n = A.shape[1]
    occ = np.bincount(bin_index, minlength=F.shape[1]) / len(bin_index)
    inarc = F[:, bin_index].T
    p = A.mean(axis=0)
    eps = np.array([A[~inarc[:, i], i].mean() if (~inarc[:, i]).any() else 0.0 for i in range(n)])
    dlt = np.array([1 - A[inarc[:, i], i].mean() if inarc[:, i].any() else 1.0 for i in range(n)])
    K = field_nerve_faces(F, 3)
    faces = [tuple(sorted(f)) for f in K if len(f) >= 2]
    mnf = [tuple(sorted(f)) for f in minimal_nonfaces_upto(K, n, 3)]
    with np.errstate(divide="ignore", invalid="ignore"):
        fp = np.where(p > 0, eps / p, np.inf)
    lo_vals = {s: len(s) * max(fp[list(s)]) for s in mnf}
    W, c = word_counts(A)
    T = c.sum()

    def q(s):
        return float((np.prod(W[:, list(s)], axis=1) * c).sum() / T)

    hi_vals = {}
    for s in faces:
        mu = float(occ[np.logical_and.reduce(F[list(s)], axis=0)].sum())
        den = max(p[i] * q([j for j in s if j != i]) for i in s)
        hi_vals[s] = mu * float(np.prod(1 - dlt[list(s)])) / den if den > 0 else float("inf")
    r_lo = max(lo_vals.values()) if lo_vals else 0.0
    r_hi = min(hi_vals.values()) if hi_vals else float("inf")
    return dict(
        r_lo=float(r_lo),
        r_hi=float(r_hi),
        holds_somewhere=bool(r_lo < r_hi and r_lo < 1),
        median_false_positive=float(np.median(eps)),
        median_dropout=float(np.median(dlt)),
        median_eps_over_p=float(np.median(fp[np.isfinite(fp)])) if np.isfinite(fp).any() else None,
        n_nonfaces_failing_i_at_0_5=int(sum(v >= 0.5 for v in lo_vals.values())),
        n_faces_failing_ii_at_0_5=int(sum(v <= 0.5 for v in hi_vals.values())),
        n_faces=len(faces),
        n_minimal_nonfaces=len(mnf),
    )


def betti_curve(A: np.ndarray, ratios, alpha: float = 1e-3) -> list[dict]:
    """Betti numbers (β0, β1) of the estimated co-firing complex (max_size 3) at each threshold r."""
    code = NeuralCode.from_binary_matrix(np.asarray(A, dtype=np.uint8))
    out = []
    for r in ratios:
        est = estimate_complex(code, max_ratio=r, alpha=alpha, max_size=3)
        b = betti(est.faces, 1)
        out.append(dict(r=float(r), b0=b[0], b1=b[1], n_edges=sum(1 for f in est.faces if len(f) == 2),
                        n_triangles=sum(1 for f in est.faces if len(f) == 3),
                        n_undetermined=len(est.undetermined)))  # fmt: skip
    return out


def is_ring(row: dict) -> bool:
    return row["b0"] == 1 and row["b1"] == 1


# --------------------------------------------------------------------------- decoding
def circular_error(true: np.ndarray, est: np.ndarray) -> tuple[np.ndarray, int, float]:
    """|true − (s·est + offset)| wrapped to [0, π], with the reflection s = ±1 and offset that fit best (median)."""
    ok = np.isfinite(true) & np.isfinite(est)
    best = None
    for s in (1, -1):
        d = true[ok] - s * est[ok]
        off = float(np.angle(np.mean(np.exp(1j * d))))
        e = np.abs(np.angle(np.exp(1j * (d - off))))
        if best is None or np.median(e) < np.median(best[0]):
            best = (e, s, off)
    return best


def layout_angle(coords: np.ndarray) -> np.ndarray:
    c = coords - np.nanmean(coords, axis=0)
    return np.mod(np.arctan2(c[:, 1], c[:, 0]), TWO_PI)


def manifold_decode(rates: np.ndarray, angle: np.ndarray, n_points: int = 1000, k: int = 15, seed: int = 0) -> dict:
    """Isomap of population vectors; angle of the 2-D layout vs the true angle (after rotation and reflection)."""
    idx, lay = population_manifold(rates, k=k, n_points=n_points, seed=seed)
    kept = lay.kept
    est = np.full(len(idx), np.nan)
    est[kept] = layout_angle(lay.coords[kept])
    err, s, off = circular_error(angle[idx], est)
    ev = lay.eigenvalues
    return dict(
        idx=idx,
        coords=lay.coords,
        decoded=est,
        error=err,
        median_error_deg=float(np.degrees(np.median(err))),
        reflection=s,
        eig_ratio_2_1=float(ev[1] / ev[0]) if ev[0] > 0 else float("nan"),
        eig_ratio_3_2=float(ev[2] / ev[1]) if ev[1] > 0 else float("nan"),
        kept_fraction=float(kept.mean()),
    )


def block_bootstrap_median(err: np.ndarray, groups: np.ndarray, n_boot: int = 500, seed: int = 0) -> tuple:
    """95% interval of the median of ``err`` resampling whole groups (blocks of time)."""
    rng = np.random.default_rng(seed)
    labels = np.unique(groups)
    by = [err[groups == g] for g in labels]
    meds = []
    for _ in range(n_boot):
        pick = rng.integers(len(by), size=len(by))
        meds.append(np.median(np.concatenate([by[i] for i in pick])))
    return float(np.quantile(meds, 0.025)), float(np.quantile(meds, 0.975))


# --------------------------------------------------------------------------- the analysis
@dataclass
class RingResult:
    """Everything the ring analysis of one cell set computed (``data`` is JSON-able)."""

    data: dict
    objects: dict


def ring_analysis(
    rec: CircularRecording,
    cells: str = "flagged",
    params: dict | None = None,
    ratios=RING_RATIOS,
    n_shuffles: int = 20,
    dimension: bool = True,
    dimension_ratios=(0.1, 0.2, 0.3, 0.5),
    dimension_max_size: int = 4,
    dimension_shuffles: int = 10,
    seed: int = 0,
    code: RingCode | None = None,
    progress=None,
) -> RingResult:
    """Run every ring readout on one cell set of one recording; position (angle) only grades."""
    p = {**RING_DEFAULTS, **(params or {})}
    say = progress or (lambda *_: None)
    code = code or ring_code(rec, p)
    tun = tuning(code, p)
    idx, why = select_cells(rec, tun, cells, p)
    if len(idx) < 4:
        raise RingError(f"only {len(idx)} cells selected ({why}); at least 4 are needed")
    A = code.active[:, idx]
    rng = np.random.default_rng(seed)
    F = tun.fields[idx]
    arc_deg = F.sum(axis=1) * 360.0 / p["n_angle_bins"]
    pieces = tun.pieces[idx]
    covered = F.any(axis=0)
    pref = np.sort(tun.preferred[idx][tun.mvl[idx] >= p["min_mvl"]])
    gap_deg = float(np.degrees(np.diff(np.r_[pref, pref[0] + TWO_PI]).max())) if len(pref) else 360.0

    data: dict = dict(
        cells=cells,
        cell_selection=why,
        n_cells=int(len(idx)),
        cell_labels=[str(rec.labels[i]) for i in idx],
        n_bins=int(len(A)),
        seconds_analysed=float(len(A) * p["bin_size"]),
        params=p,
        mean_active_cells=float(A.sum(1).mean()),
        tuning=dict(
            median_mvl=float(np.median(tun.mvl[idx])),
            n_mvl_ge=int((tun.mvl[idx] >= p["min_mvl"]).sum()),
            largest_gap_between_preferred_deg=gap_deg,
            field_width_deg_median=float(np.median(arc_deg)),
            field_width_deg_max=float(arc_deg.max()),
            n_fields_over_half_circle=int((arc_deg > 180).sum()),
            n_fields_with_side_lobes=int((pieces > 1).sum()),
            uncovered_deg=float((~covered).sum() * 360.0 / p["n_angle_bins"]),
        ),
    )
    # good cover (Lemma L1): single arcs of length <= half circle that cover the circle
    # good cover (Lemma L1): the main arcs are single arcs; they must be at most half the circle and cover it
    data["good_cover_L1"] = bool(
        data["tuning"]["n_fields_over_half_circle"] == 0 and data["tuning"]["uncovered_deg"] == 0
    )
    data["t1_conditions"] = t1_conditions(A, tun.bin_index, F)

    say("    window and field nerve")
    win = ring_window(A, F)
    lab = [str(rec.labels[i]) for i in idx]
    data["window"] = dict(nu_out=win.nu_out, nu_in=win.nu_in, open=win.open, n_faces=win.n_faces,
                          n_minimal_nonfaces=win.n_minimal_nonfaces,
                          worst_face=[lab[i] for i in win.worst_face] if win.worst_face else None,
                          worst_nonface=[lab[i] for i in win.worst_nonface] if win.worst_nonface else None,
                          face_q05=win.face_quantiles.get(0.05), face_median=win.face_quantiles.get(0.5),
                          nonface_median=win.nonface_quantiles.get(0.5), nonface_q95=win.nonface_quantiles.get(0.95),
                          field_nerve_betti=win.nerve_betti)  # fmt: skip

    say("    Betti curve of the co-firing complex")
    curve = betti_curve(A, ratios)
    data["betti_curve"] = curve
    data["ring_ratios"] = [row["r"] for row in curve if is_ring(row)]
    # stability over time: the same curve on each quarter of the recording
    q = np.array_split(np.arange(len(A)), 4)
    data["betti_quarters"] = [
        [dict(r=row["r"], b0=row["b0"], b1=row["b1"]) for row in betti_curve(A[ix], ratios)] for ix in q
    ]
    # shuffle null: each cell's activity circularly shifted by its own offset
    nulls = []
    n_null_curve = min(n_shuffles, p["null_curves"])
    for _ in range(n_null_curve):
        nulls.append(betti_curve(shift_columns(A, rng), ratios))
    data["betti_null"] = [[dict(r=row["r"], b0=row["b0"], b1=row["b1"]) for row in c] for c in nulls]
    data["betti_null_ring_fraction"] = {
        str(r): float(np.mean([is_ring(c[k]) for c in nulls])) if nulls else None for k, r in enumerate(ratios)
    }

    say("    co-firing barcode, cell layout")
    segments = code.blocks
    L, _, _ = lap_lift(A, segments)
    bars = nerve_persistence(L, threshold=0.0, max_dim=1)
    h1 = sorted([b.birth - (0.0 if b.essential else b.death) for b in bars if b.dim == 1], reverse=True)
    null_h1 = []
    for S in shuffle_lift(A, segments, n_shuffles=n_shuffles, seed=seed):
        nb = nerve_persistence(S, threshold=0.0, max_dim=1)
        null_h1.append(max([b.birth - (0.0 if b.essential else b.death) for b in nb if b.dim == 1], default=0.0))
    lay = cell_layout(L)
    cell_ang = layout_angle(lay.coords)
    cerr, cs, coff = circular_error(tun.preferred[idx], cell_ang)
    data["barcode"] = dict(
        h1_longest=float(h1[0]) if h1 else 0.0,
        h1_second=float(h1[1]) if len(h1) > 1 else 0.0,
        h1_null_95=float(np.quantile(null_h1, 0.95)) if null_h1 else None,
        h1_null=[float(v) for v in null_h1],
    )
    data["cell_layout"] = dict(
        median_error_deg=float(np.degrees(np.nanmedian(cerr))),
        kept=int(lay.kept.sum()),
    )

    say("    population manifold")
    R = manifold_vectors(code, idx, p)
    man = manifold_decode(R, code.angle, seed=seed)
    lo, hi = block_bootstrap_median(man["error"], code.blocks[man["idx"]][np.isfinite(man["decoded"])], seed=seed)
    null_err = []
    for _ in range(min(n_shuffles, 10)):
        Rs = np.column_stack([np.roll(R[:, j], int(rng.integers(len(R)))) for j in range(R.shape[1])])
        null_err.append(manifold_decode(Rs, code.angle, seed=seed)["median_error_deg"])
    data["manifold"] = dict(
        median_error_deg=man["median_error_deg"],
        ci95_deg=[float(np.degrees(lo)), float(np.degrees(hi))],
        chance_deg=90.0,
        null_median_error_deg=[float(v) for v in null_err],
        eig_ratio_2_1=man["eig_ratio_2_1"],
        eig_ratio_3_2=man["eig_ratio_3_2"],
        reflection=int(man["reflection"]),
    )

    if dimension:
        say("    dimension lower bound")
        data["dimension"] = ring_witness_bound(A, dimension_ratios, dimension_max_size, dimension_shuffles, rng)

    objects = dict(code=code, tuning=tun, idx=idx, lift=L, bars=bars, layout=lay, manifold=man, window=win)
    return RingResult(data, objects)


def _consensus(bounds) -> int:
    b = sorted(bounds, reverse=True)
    return int(b[(len(b) - 1) // 2])


def ring_dimension(A: np.ndarray, ratios, max_size: int, n_shuffles: int, rng) -> dict:
    """Deprecated alias of :func:`ring_witness_bound` (removed in 0.4)."""
    warnings.warn(
        "ring_dimension is deprecated; use ring_witness_bound (it bounds the convex embedding dimension, "
        "not the ring's intrinsic dimension 1)",
        DeprecationWarning,
        stacklevel=2,
    )
    return ring_witness_bound(A, ratios, max_size, n_shuffles, rng)


def ring_witness_bound(A: np.ndarray, ratios, max_size: int, n_shuffles: int, rng) -> dict:
    """Witness lower bound on the convex embedding dimension: same bins, and found/confirmed on held-out halves.

    For arcs of a circle the expected bound is 2 (the circle's intrinsic dimension is 1); see
    ``docs/theory/dimension-notions.md`` (DN13, DN16, DN20).
    """
    code = NeuralCode.from_binary_matrix(np.asarray(A, dtype=np.uint8))
    plain = dimension_lower_bound(code, ratios, max_size=max_size)
    block = 600 if len(A) >= 2400 else max(40, len(A) // 4)
    search, hold = split_code(A, gap=20, block=block)
    held = dimension_lower_bound(search, ratios, max_size=max_size, holdout=hold)
    out = dict(
        ratios=list(ratios),
        max_size=max_size,
        plain=[r.as_dict() for r in plain],
        plain_consensus=_consensus([r.bound for r in plain]),
        holdout=[r.as_dict() for r in held],
        holdout_consensus=_consensus([r.bound for r in held]),
    )
    null = []
    for _ in range(n_shuffles):
        s = NeuralCode.from_binary_matrix(shift_columns(np.asarray(A, dtype=np.uint8), rng))
        null.append(_consensus([r.bound for r in dimension_lower_bound(s, ratios, max_size=max_size)]))
    out["null_plain_consensus"] = null
    return out


# --------------------------------------------------------------------------- simulation
def simulate_head_direction(
    n_cells: int = 20,
    duration: float = 600.0,
    peak_rate: float = 20.0,
    background: float = 0.5,
    kappa: float = 4.0,
    turn_speed: float = 1.5,
    dt: float = 0.01,
    seed: int = 0,
) -> CircularRecording:
    """Head-direction cells with von Mises tuning, evenly spaced preferred directions, Poisson spikes.

    The head turns as a random walk (``turn_speed`` rad/√s).  The known answer is a ring; used by the tests and
    by ``neurocodes report simulated --variable head_direction``.
    """
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, duration, dt)
    a = np.mod(np.cumsum(rng.normal(0.0, turn_speed * np.sqrt(dt), len(t))), TWO_PI)
    pref = np.mod(np.arange(n_cells) * TWO_PI / n_cells + rng.uniform(0, TWO_PI), TWO_PI)
    spikes = []
    for c in pref:
        lam = background + (peak_rate - background) * np.exp(kappa * (np.cos(a - c) - 1))
        k = rng.poisson(lam * dt)
        spikes.append(np.sort(np.repeat(t, k) + rng.uniform(0, dt, k.sum())))
    return CircularRecording(
        name="simulated",
        spikes=spikes,
        labels=list(range(n_cells)),
        times=t,
        angle=a,
        epoch=(0.0, duration),
        flags={"is_head_direction": [True] * n_cells},
        meta=dict(source="simulation", epoch_label="simulated", units_total=n_cells, preferred=pref.tolist(),
                  simulation=dict(n_cells=n_cells, duration=duration, peak_rate=peak_rate, background=background,
                                  kappa=kappa, turn_speed=turn_speed, seed=seed)),
    )  # fmt: skip
