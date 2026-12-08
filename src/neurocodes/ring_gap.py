"""Ring or horseshoe? Telling a closed circle from an arc with a gap, in head-direction codes.

A head-direction population could describe a **ring** (the code treats "all the way round to the left" and "all
the way round to the right" as the same direction) or a **horseshoe** (an arc whose two ends the code keeps
apart).  This module holds the tools of ``docs/theory/ring-or-arc.md`` and ``docs/results/ring-or-arc.md``:

* **exact arc covers** (:func:`gap_nerve`, :func:`straddlers`): the nerve of arcs of the circle after a closed
  gap is removed, for checking Theorem G (the nerve has a loop iff some field contains the whole gap);
* **simulations** (:func:`simulate_gap`): a ring, a ring that the head never turns through over a gap
  (``stimulus_gap``), an arc code (``neural_arc``: cells tile an interval, as for head-on-body angle), and a
  helix (``helix``: cells tuned to cumulative rotation);
* **virtual gaps on real data** (:func:`gap_sweep`): delete the bins in which the head pointed into an arc
  ``G`` and recompute the co-firing complex; the measured fields say in advance (Theorem G) whether the loop
  should survive;
* **winding** (:func:`winding_analysis`): is a cell's tuning the same after the head has turned a full circle
  more to the left as to the right?  (A ring says yes; a helix, which codes cumulative rotation, says no.)
* **internal ring** (:func:`interval_curve`): the co-firing complex on an epoch without head direction
  (sleep), where only the network can close the loop.

Labels: Theorem G and its corollaries are the project's informal proofs (unreviewed); everything on data is
numerical.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np

from .binarize import binarize_rates, count_spikes, interval_bins, smoothed_rates
from .ring import (
    RING_RATIOS,
    TWO_PI,
    CircularRecording,
    RingCode,
    betti,
    betti_curve,
    is_ring,
)
from .topology import shift_columns

# --------------------------------------------------------------------------- exact arc covers (Theorem G)


def _in_open_arc(x, start, length):
    """x in the open arc (start, start + length) of the circle R/Z."""
    d = np.mod(np.asarray(x) - start, 1.0)
    return (d > 0) & (d < length)


def _in_closed_arc(x, start, length, tol=1e-12):
    d = np.mod(np.asarray(x) - start, 1.0)
    return d <= length + tol


def gap_nerve(starts, lengths, gap_start: float, gap_length: float, max_size: int = 3) -> dict:
    """Faces (size <= ``max_size``) and Betti numbers of the nerve of ``U_i minus G``.

    ``U_i`` are open arcs ``(starts[i], starts[i] + lengths[i])`` of the circle R/Z (circumference 1), ``G`` is
    the closed arc ``[gap_start, gap_start + gap_length]`` (empty if ``gap_length < 0``).  Exact: every set
    involved is a finite union of intervals with endpoints among the arcs' endpoints, so an intersection is
    nonempty iff it contains one of those endpoints or the midpoint between two consecutive ones.
    """
    a = np.mod(np.asarray(starts, float), 1.0)
    L = np.asarray(lengths, float)
    has_gap = gap_length >= 0
    ends = [a, a + L] + ([np.array([gap_start, gap_start + gap_length])] if has_gap else [])
    e = np.sort(np.mod(np.concatenate(ends), 1.0))
    mids = np.mod((e + np.r_[e[1:], e[0] + 1.0]) / 2.0, 1.0)
    pts = np.r_[e, mids]
    out_gap = ~_in_closed_arc(pts, gap_start, gap_length) if has_gap else np.ones(len(pts), bool)
    M = np.array([_in_open_arc(pts, a[i], L[i]) & out_gap for i in range(len(a))])
    verts = [i for i in range(len(a)) if M[i].any()]
    faces = {frozenset([i]) for i in verts}
    for k in range(2, max_size + 1):
        for s in combinations(verts, k):
            if np.logical_and.reduce(M[list(s)]).any():
                faces.add(frozenset(s))
    covered = bool(np.logical_or.reduce(M, axis=0)[out_gap].all()) if len(a) else False
    return dict(faces=faces, vertices=verts, betti=betti(faces, 1), covers_visited=covered)


def straddlers(starts, lengths, gap_start: float, gap_length: float) -> list[int]:
    """Arcs that contain the whole closed gap ``[gap_start, gap_start + gap_length]`` (Theorem G's bridges)."""
    a = np.mod(np.asarray(starts, float), 1.0)
    L = np.asarray(lengths, float)
    d = np.mod(gap_start - a, 1.0)
    return [int(i) for i in np.nonzero((d > 0) & (d + gap_length < L))[0]]


# --------------------------------------------------------------------------- simulations
GAP_MODELS = ("ring", "stimulus_gap", "neural_arc", "helix")


def _reflected_walk(n: int, lo: float, hi: float, step_sd: float, rng) -> np.ndarray:
    """Random walk on [lo, hi] reflected at both ends."""
    x = np.empty(n)
    x[0] = rng.uniform(lo, hi)
    span = hi - lo
    steps = rng.normal(0.0, step_sd, n)
    for t in range(1, n):
        y = x[t - 1] + steps[t] - lo
        y = np.mod(y, 2 * span)
        x[t] = lo + (2 * span - y if y > span else y)
    return x


def simulate_gap(
    model: str = "ring",
    gap_deg: float = 0.0,
    n_cells: int = 20,
    duration: float = 1200.0,
    peak_rate: float = 20.0,
    background: float = 0.5,
    kappa: float = 4.0,
    turn_speed: float = 1.5,
    dropout: float = 0.0,
    dropout_block: float = 1.0,
    dt: float = 0.01,
    seed: int = 0,
) -> CircularRecording:
    """Head-direction-like cells under one of four models of the map (``GAP_MODELS``).

    * ``ring``: the head turns freely (random walk on the circle); von Mises tuning on the circle.
    * ``stimulus_gap``: the same circular tuning, but the head never enters an arc of ``gap_deg`` degrees
      (reflected at its edges).  Cells whose tuning spans the gap still exist.
    * ``neural_arc``: the variable is an interval of ``360 - gap_deg`` degrees (head-on-body angle, say); cells
      tile it with the same tuning width measured along the interval, which does not wrap.
    * ``helix``: the head turns freely, but cells are tuned to *cumulative* rotation (unwrapped angle) over the
      range the head actually covers; ``gap_deg`` is ignored.

    ``dropout``: each cell is silent in a random ``dropout`` share of ``dropout_block``-second blocks (bin-level
    dropout, independent across cells: Proposition P3 of ``loop-recovery.md``).  The recorded angle is the
    variable modulo 360°; ``meta['unwrapped']`` holds the cumulative angle.
    """
    if model not in GAP_MODELS:
        raise ValueError(f"model must be one of {GAP_MODELS}")
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, duration, dt)
    sd = turn_speed * np.sqrt(dt)
    g = np.radians(gap_deg) if model in ("stimulus_gap", "neural_arc") else 0.0
    width = 1.0 / np.sqrt(kappa)  # von Mises ~ Gaussian with this s.d. (rad) for the interval code
    if model in ("ring", "helix"):
        x = np.cumsum(rng.normal(0.0, sd, len(t)))  # unwrapped
        ang = np.mod(x, TWO_PI)
    else:
        x = _reflected_walk(len(t), 0.0, TWO_PI - g, sd, rng)  # visited: [0, 2π - g]; the gap is (2π - g, 2π)
        ang = x.copy()
    if model == "neural_arc":
        pref = (np.arange(n_cells) + 0.5) * (TWO_PI - g) / n_cells
    elif model == "helix":
        lo, hi = float(x.min()), float(x.max())
        pref = lo + (np.arange(n_cells) + 0.5) * (hi - lo) / n_cells
    else:
        pref = np.mod(np.arange(n_cells) * TWO_PI / n_cells + rng.uniform(0, TWO_PI / n_cells), TWO_PI)
    nblock = int(np.ceil(duration / dropout_block))
    spikes = []
    for c in pref:
        if model in ("ring", "stimulus_gap"):
            shape = np.exp(kappa * (np.cos(ang - c) - 1))
        else:  # interval or helix: Gaussian in the non-wrapping coordinate
            shape = np.exp(-0.5 * ((x - c) / width) ** 2)
        lam = background + (peak_rate - background) * shape
        if dropout > 0:
            silent = rng.random(nblock) < dropout
            lam = lam * ~silent[np.minimum((t // dropout_block).astype(int), nblock - 1)]
        k = rng.poisson(lam * dt)
        spikes.append(np.sort(np.repeat(t, k) + rng.uniform(0, dt, k.sum())))
    return CircularRecording(
        name=f"simulated-{model}",
        spikes=spikes,
        labels=list(range(n_cells)),
        times=t,
        angle=ang,
        epoch=(0.0, duration),
        flags={"is_head_direction": [True] * n_cells},
        meta=dict(source="simulation", epoch_label="simulated", units_total=n_cells,
                  preferred=np.asarray(pref).tolist(),
                  unwrapped=x, simulation=dict(model=model, gap_deg=gap_deg, n_cells=n_cells, duration=duration,
                  peak_rate=peak_rate, background=background, kappa=kappa, turn_speed=turn_speed, dropout=dropout,
                  seed=seed)),
    )  # fmt: skip


# --------------------------------------------------------------------------- loop rule
def loop_detected(curve: list[dict], consecutive: int = 2) -> bool:
    """β = (1, 1) at ``consecutive`` or more neighbouring thresholds (the survey's rule (a), without the null)."""
    run = best = 0
    for row in curve:
        run = run + 1 if is_ring(row) else 0
        best = max(best, run)
    return best >= consecutive


# --------------------------------------------------------------------------- virtual gaps on recorded data
def in_gap(angle: np.ndarray, center: float, width: float) -> np.ndarray:
    """Bins whose angle lies in the arc of ``width`` radians centred on ``center``."""
    return np.abs(np.angle(np.exp(1j * (np.asarray(angle) - center)))) <= width / 2


def field_straddles(fields: np.ndarray, center: float, width: float) -> np.ndarray:
    """Which measured field arcs (cells x angle bins, bool) contain the whole gap with a bin to spare on each side.

    The discrete form of Theorem G's condition ``G ⊂ U_i``: every angle bin that meets the gap is in the field,
    and so are the two bins just outside it (so that the field, with the gap removed, has two pieces).
    """
    F = np.asarray(fields, bool)
    nb = F.shape[1]
    centers = (np.arange(nb) + 0.5) * TWO_PI / nb
    half_bin = np.pi / nb
    # bins meeting the gap: |centre - c| <= width/2 + half a bin
    d = np.abs(np.angle(np.exp(1j * (centers - center))))
    hit = d < width / 2 + half_bin
    if not hit.any():
        hit[np.argmin(d)] = True
    idx = np.nonzero(hit)[0]
    # the run of hit bins (contiguous on the circle) and its two neighbours
    order = np.sort(np.mod(idx - idx[0], nb))
    first = (idx[0] + order[0]) % nb
    last = (idx[0] + order[-1]) % nb
    if len(idx) >= nb - 1:
        return np.zeros(len(F), bool)
    need = np.zeros(nb, bool)
    need[idx] = True
    need[(first - 1) % nb] = True
    need[(last + 1) % nb] = True
    return (F[:, need]).all(axis=1)


def gap_sweep(
    A: np.ndarray,
    angle: np.ndarray,
    fields: np.ndarray,
    widths_deg=(0, 10, 20, 30, 45, 60, 90, 120, 180),
    n_centers: int = 8,
    ratios=RING_RATIOS,
    center_offset: float = 0.0,
    times: np.ndarray | None = None,
    margin: float = 0.0,
) -> list[dict]:
    """Delete the bins in which the head pointed into an arc and recompute the co-firing complex.

    For each gap width and each of ``n_centers`` evenly spaced centres: the Betti curve of the remaining bins,
    whether a loop is detected (:func:`loop_detected`), how many measured fields straddle the gap (Theorem G
    predicts a loop iff at least one does), and how many cells keep any activity.

    ``margin`` (seconds, needs ``times``, the bin centres): also delete every bin within ``margin`` of a bin in
    the gap.  Without it, a bin just outside the gap can hold activity of cells on the far side (the head
    crossed the gap within the bin or within the smoothing window), which bridges the gap in time although no
    head direction inside it is kept.
    """
    A = np.asarray(A, bool)
    out = []
    for w in widths_deg:
        cs = [0.0] if w == 0 else [center_offset + k * TWO_PI / n_centers for k in range(n_centers)]
        for c in cs:
            keep = ~in_gap(angle, c, np.radians(w)) if w > 0 else np.ones(len(A), bool)
            if margin > 0 and w > 0 and times is not None and (~keep).any():
                tg = np.asarray(times)[~keep]
                k = np.searchsorted(tg, times)
                lo, hi = tg[np.maximum(k - 1, 0)], tg[np.minimum(k, len(tg) - 1)]
                near = np.minimum(np.abs(times - lo), np.abs(times - hi)) <= margin
                keep &= ~near
            B = A[keep]
            alive = B.any(axis=0)
            curve = betti_curve(B[:, alive], ratios)
            st = field_straddles(fields, c, np.radians(w)) if w > 0 else np.ones(len(fields), bool)
            out.append(dict(width_deg=float(w), center_deg=float(np.degrees(c)), n_bins=int(keep.sum()),
                            n_cells_active=int(alive.sum()), n_straddlers=int(st.sum()),
                            predicted_loop=bool(st.any()), loop=loop_detected(curve),
                            betti=[[row["r"], row["b0"], row["b1"]] for row in curve]))  # fmt: skip
    return out


# --------------------------------------------------------------------------- winding
def unwrap_bins(code: RingCode) -> np.ndarray:
    """Cumulative head angle per bin: unwrapped within each tracked stretch, joined across stretches by the
    smallest turn (an assumption: a tracking gap hides no full turn)."""
    return np.unwrap(code.angle)


def winding_analysis(
    code: RingCode,
    idx,
    n_angle_bins: int = 36,
    min_occupancy: float = 2.0,
    bin_size: float = 0.1,
    n_boot: int = 200,
    block: float = 60.0,
    seed: int = 0,
    unwrapped: np.ndarray | None = None,
) -> dict:
    """Does a cell's tuning depend on how far the head has turned in total, or only on where it points?

    Bins are split at the median cumulative angle φ into a *left-wound* and a *right-wound* half; tuning curves
    of each cell are computed in each half and compared (Pearson r over angle bins visited at least
    ``min_occupancy`` seconds in both halves).  The same is done for a split at the median *time* (first vs
    second half), which carries the same drift and the same amount of data but no winding information.  A ring
    predicts similar curves under both splits; a helix (cells tuned to cumulative rotation) predicts dissimilar
    curves under the winding split only.  Interval: bootstrap over ``block``-second blocks of the difference
    of the median dissimilarities.
    """
    phi = unwrap_bins(code) if unwrapped is None else np.asarray(unwrapped)
    R = code.rates[:, idx]
    ang = code.angle
    b = np.minimum((ang / TWO_PI * n_angle_bins).astype(int), n_angle_bins - 1)
    turns = (phi - np.median(phi)) / TWO_PI
    split_w = phi > np.median(phi)
    split_t = np.arange(len(phi)) > len(phi) // 2
    blocks = (np.arange(len(phi)) * bin_size // block).astype(int)

    def dissim(weight: np.ndarray, split: np.ndarray) -> np.ndarray:
        out = np.full(len(idx), np.nan)
        curves = []
        for half in (False, True):
            w = weight * (split == half)
            occ = np.bincount(b, weights=w, minlength=n_angle_bins) * bin_size
            s = np.stack([np.bincount(b, weights=w * R[:, j], minlength=n_angle_bins) for j in range(len(idx))])
            with np.errstate(invalid="ignore", divide="ignore"):
                curves.append((s * bin_size / occ, occ))
        ok = (curves[0][1] >= min_occupancy) & (curves[1][1] >= min_occupancy)
        if ok.sum() < 6:
            return out
        for j in range(len(idx)):
            x, y = curves[0][0][j, ok], curves[1][0][j, ok]
            if x.std() > 0 and y.std() > 0:
                out[j] = 1.0 - float(np.corrcoef(x, y)[0, 1])
        return out

    ones = np.ones(len(phi))
    dw, dt_ = dissim(ones, split_w), dissim(ones, split_t)
    rng = np.random.default_rng(seed)
    nblk = int(blocks.max()) + 1
    diffs = []
    for _ in range(n_boot):
        wblk = np.bincount(rng.integers(nblk, size=nblk), minlength=nblk).astype(float)
        wt = wblk[blocks]
        a1, a2 = dissim(wt, split_w), dissim(wt, split_t)
        if np.isfinite(a1).any() and np.isfinite(a2).any():
            diffs.append(float(np.nanmedian(a1) - np.nanmedian(a2)))
    return dict(
        turns_range=[float(turns.min()), float(turns.max())],
        net_turns_span=float(turns.max() - turns.min()),
        n_cells=int(len(idx)),
        dissimilarity_winding_median=float(np.nanmedian(dw)) if np.isfinite(dw).any() else None,
        dissimilarity_time_median=float(np.nanmedian(dt_)) if np.isfinite(dt_).any() else None,
        difference_ci95=[float(np.quantile(diffs, 0.025)), float(np.quantile(diffs, 0.975))] if diffs else None,
        per_cell_winding=[None if not np.isfinite(v) else float(v) for v in dw],
        per_cell_time=[None if not np.isfinite(v) else float(v) for v in dt_],
    )


# --------------------------------------------------------------------------- epochs without head direction
def interval_code(spikes, idx, intervals, p: dict) -> np.ndarray:
    """Binary code (bins x selected cells) over a list of (start, stop) intervals, binned as in the ring code."""
    bins, seg = interval_bins(list(intervals), p["bin_size"], return_index=True)
    counts = count_spikes([spikes[i] for i in idx], bins)
    rates = smoothed_rates(counts, p["bin_size"], p["smooth_sigma"], seg)
    return binarize_rates(rates, p["active_fraction"]).astype(bool)


def interval_curve(A: np.ndarray, ratios=RING_RATIOS, n_shuffles: int = 5, seed: int = 0) -> dict:
    """Betti curve of a binary code with its circular-shift null (no angle needed)."""
    rng = np.random.default_rng(seed)
    curve = betti_curve(A, ratios)
    nulls = [betti_curve(shift_columns(np.asarray(A, np.uint8), rng), ratios) for _ in range(n_shuffles)]
    null_ring = [any(is_ring(c[k]) for c in nulls) for k in range(len(ratios))]
    # loop: (1,1) at >= 2 consecutive thresholds where no shuffle gives (1,1)
    run = best = 0
    for k, row in enumerate(curve):
        run = run + 1 if (is_ring(row) and not null_ring[k]) else 0
        best = max(best, run)
    return dict(
        n_bins=int(len(A)),
        betti=[[row["r"], row["b0"], row["b1"]] for row in curve],
        null_ring_at=[float(r) for r, z in zip(ratios, null_ring) if z],
        loop=best >= 2,
        loop_without_null=loop_detected(curve),
    )
