r"""Test the theory's predictions on place-cell data (theory notes, Theorems 1, 3 and 9).

For place cells the receptive fields are measured, so every quantity in the
bit-flip observation model (M1) can be estimated directly:

* ``a_i`` -- the share of analysed time bins in which the animal is inside
  cell *i*'s field;
* ``eps_i`` -- the false-positive rate, P(i active | outside its field);
* ``delta_i`` -- the dropout rate, P(i silent | inside its field).

From these the model predicts the violation ratio
:math:`\kappa_f = q_f / \pi_f` of every true relation *f* (Theorem 3), and
Theorem 1 says that with unlimited data *f* is accepted iff
:math:`\kappa_f < r` (``max_ratio``).  This module compares the predicted
:math:`\kappa_f` with the observed :math:`\hat\kappa_f = O_f/\hat E_f`
computed from the spike-derived code, and measures how recall grows with the
number of laps.

Two predictions are computed for each relation:

``kappa_bitflip``
    M1 with bit-flip noise: cell *i* is active with probability
    ``1 - delta_i`` inside its field and ``eps_i`` outside, independently
    of the other cells given position.  This is the model of Theorem 3.
``kappa_tuning``
    M1 with position-dependent rates: cell *i* is active at position *x* with
    the observed probability P(i active | x), independently of the other
    cells given position.  It keeps the field shape (soft edges), so the gap
    between it and the observed ratio isolates *noise correlations*: cells
    that co-vary beyond what position explains (shared lap-to-lap gain,
    theta sequences).

Observed ratios come with a confidence interval from a bootstrap over laps,
which respects the autocorrelation within a lap (Theorem 9 shows the
per-bin Poisson p-value does not).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from .algebra import PseudoMonomial, implied_by, in_neural_ideal
from .binarize import bin_centers, interval_bins, sample_at
from .compare import compare_relations
from .noise import _poisson_cdf
from .pipeline import PlaceAnalysis, infer_relations, spike_code


# ----------------------------------------------------------------- inputs
@dataclass
class TrackData:
    """Time-binned activity of the analysed cells, with position and lap of each bin.

    Only bins with a known position are kept, exactly as in
    :func:`neurocodes.pipeline.analyze_place_cells`, so ``active`` is the
    data from which the pipeline inferred its relations.
    """

    active: np.ndarray  # (T, n) bool, spike-derived activity
    xbin: np.ndarray  # (T,) int, flat spatial bin of each time bin
    lap: np.ndarray  # (T,) int, index of the interval (lap) of each time bin
    fields: np.ndarray  # (n, n_xbins) bool, measured place fields
    pos: np.ndarray | None = None  # (T, d) position of each bin

    @property
    def in_field(self) -> np.ndarray:
        """(T, n) bool: the animal is inside the cell's measured field."""
        return self.fields[:, self.xbin].T

    @property
    def n_laps(self) -> int:
        return int(self.lap.max()) + 1 if len(self.lap) else 0


def _flat_spatial_bin(pos2: np.ndarray, edges: Sequence[np.ndarray]) -> np.ndarray:
    idx = []
    for d, e in enumerate(edges):
        k = np.searchsorted(e, pos2[:, d], side="right") - 1
        idx.append(np.clip(k, 0, len(e) - 2))
    shape = tuple(len(e) - 1 for e in edges)
    return np.ravel_multi_index(tuple(idx), shape)


def track_data(
    result: PlaceAnalysis,
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
) -> TrackData:
    """Rebuild the binned activity of the analysed cells, with position and lap labels.

    ``spike_times``, ``pos_times``, ``positions`` and ``intervals`` must be
    the arguments given to :func:`~neurocodes.pipeline.analyze_place_cells`.
    """
    p = result.params
    cells = p["cells"]
    bins, seg = interval_bins(intervals, p["bin_size"], return_index=True)
    _, _, active = spike_code(
        [spike_times[c] for c in cells], intervals, p["bin_size"], p["smooth_sigma"], p["active_fraction"]
    )
    pos = sample_at(pos_times, positions, bin_centers(bins))
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    ok = ~np.isnan(pos2).any(axis=1)
    xbin = _flat_spatial_bin(pos2[ok], result.maps.edges)
    fields = result.fields.reshape(len(cells), -1)
    return TrackData(active[ok], xbin, seg[ok], fields, pos2[ok])


# ------------------------------------------------------------ noise rates
@dataclass
class NoiseRates:
    a: np.ndarray  # share of bins inside the field
    eps: np.ndarray  # P(active | outside field)
    delta: np.ndarray  # P(silent | inside field)
    p: np.ndarray  # P(active)
    lap_dropout: np.ndarray  # share of field passes (laps entering the field) with no activity in the field


def noise_rates(data: TrackData) -> NoiseRates:
    """Bin-level false-positive and dropout rates of each cell, and its lap-level dropout."""
    act, inf = data.active, data.in_field
    n_in = inf.sum(axis=0)
    n_out = (~inf).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        delta = 1 - (act & inf).sum(axis=0) / n_in
        eps = (act & ~inf).sum(axis=0) / n_out
    lap_drop = np.full(act.shape[1], np.nan)
    L = data.n_laps
    if L:
        passes = np.zeros((L, act.shape[1]), dtype=bool)
        hits = np.zeros((L, act.shape[1]), dtype=bool)
        np.logical_or.at(passes, data.lap, inf)
        np.logical_or.at(hits, data.lap, act & inf)
        with np.errstate(invalid="ignore", divide="ignore"):
            lap_drop = 1 - hits.sum(axis=0) / passes.sum(axis=0)
    return NoiseRates(a=inf.mean(axis=0), eps=eps, delta=delta, p=act.mean(axis=0), lap_dropout=lap_drop)


def activity_by_distance(data: TrackData, max_dist: int = 10) -> np.ndarray:
    """P(active) as a function of distance (in spatial bins) from the cell's field, pooled over cells.

    Entry 0 is inside the field (1 - mean dropout); entry k > 0 is k bins
    outside it.  The bit-flip model assumes entries 1, 2, ... are all equal
    (to eps); a decay with distance is the boundary layer of Remark 8.1.
    Uses the flat spatial index, so it is meant for 1-D tracks.
    """
    nx = data.fields.shape[1]
    hits = np.zeros(max_dist + 1)
    tot = np.zeros(max_dist + 1)
    grid = np.arange(nx)
    for i in range(data.fields.shape[0]):
        fb = np.flatnonzero(data.fields[i])
        if not len(fb):
            continue
        dist = np.abs(grid[:, None] - fb[None, :]).min(axis=1)
        d = np.minimum(dist[data.xbin], max_dist)
        hits += np.bincount(d, weights=data.active[:, i], minlength=max_dist + 1)
        tot += np.bincount(d, minlength=max_dist + 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return hits / tot


# -------------------------------------------------------------- predicted κ
def occupancy_weights(data: TrackData) -> np.ndarray:
    """Share of analysed bins in each spatial bin (the stimulus distribution mu)."""
    w = np.bincount(data.xbin, minlength=data.fields.shape[1]).astype(float)
    return w / w.sum()


def bitflip_rates(fields: np.ndarray, eps: np.ndarray, delta: np.ndarray) -> np.ndarray:
    """(n, n_xbins) activation probabilities s_i(x) of the bit-flip model."""
    f = fields.astype(float)
    return (1 - delta)[:, None] * f + eps[:, None] * (1 - f)


def tuning_rates(data: TrackData, edges: Sequence[np.ndarray] | None = None, n_folds: int = 1):
    """Observed P(active | spatial bin), shape (n_folds, n, n_xbins), and the occupancy weights.

    With ``n_folds > 1`` the laps are split into folds (lap index modulo
    ``n_folds``) and the rates are estimated in each fold separately, so that
    :func:`crossfit_kappa` can take each cell's rate from a different fold.
    ``edges`` gives a spatial grid other than the one of the place fields
    (needs ``data.pos``).
    """
    if edges is None:
        xb, nx = data.xbin, data.fields.shape[1]
    else:
        xb = _flat_spatial_bin(data.pos, edges)
        nx = int(np.prod([len(e) - 1 for e in edges]))
    n = data.active.shape[1]
    S = np.zeros((n_folds, n, nx))
    fold = data.lap % n_folds
    for f in range(n_folds):
        m = fold == f
        occ = np.bincount(xb[m], minlength=nx).astype(float)
        for i in range(n):
            hits = np.bincount(xb[m], weights=data.active[m, i], minlength=nx)
            S[f, i] = np.where(occ > 0, hits / np.maximum(occ, 1), np.nan)
    # a spatial bin never visited in some fold: fall back to the pooled estimate
    if n_folds > 1:
        occ = np.bincount(xb, minlength=nx).astype(float)
        pooled = np.zeros((n, nx))
        for i in range(n):
            pooled[i] = np.bincount(xb, weights=data.active[:, i], minlength=nx) / np.maximum(occ, 1)
        S = np.where(np.isnan(S), pooled[None], S)
    S = np.nan_to_num(S)
    w = np.bincount(xb, minlength=nx).astype(float)
    return S, w / w.sum()


def crossfit_kappa(pm: PseudoMonomial, S_folds: np.ndarray, weights: np.ndarray) -> float:
    r"""Predicted :math:`\kappa_f` under conditional independence given position, cross-fitted.

    Estimating every cell's tuning from the same bins builds their noise
    correlation into the prediction (with one bin per position the
    "prediction" would equal the observation).  Here the *k*-th cell of the
    relation takes its tuning from fold ``(c + k) mod K``, and the result is
    averaged over the K rotations ``c``; so no two cells share data, as long
    as K is at least the degree of the relation.
    """
    K = S_folds.shape[0]
    cells = sorted(pm.sigma | pm.tau)
    if K < len(cells):
        raise ValueError(f"need at least {len(cells)} folds for a degree-{len(cells)} relation")
    q = pi = 0.0
    for c in range(K):
        S = np.empty((len(cells), S_folds.shape[2]))
        for k, cell in enumerate(cells):
            S[k] = S_folds[(c + k) % K, cell]
        sub = PseudoMonomial([cells.index(i) for i in pm.sigma], [cells.index(j) for j in pm.tau])
        qq, pp = _q_pi(sub, S, weights)
        q += qq
        pi += pp
    return q / pi if pi > 0 else float("nan")


def _q_pi(pm: PseudoMonomial, S: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    sig, tau = sorted(pm.sigma), sorted(pm.tau)
    g = np.ones(S.shape[1])
    for i in sig:
        g = g * S[i]
    for j in tau:
        g = g * (1 - S[j])
    p = S @ weights
    return float(g @ weights), float(np.prod(p[sig]) * np.prod(1 - p[tau]))


def predicted_kappa(pm: PseudoMonomial, S: np.ndarray, weights: np.ndarray) -> float:
    r"""Violation ratio :math:`\kappa_f = q_f/\pi_f` when cells are independent given the stimulus.

    ``S[i, x]`` is the probability that cell *i* is active at stimulus *x* and
    ``weights`` is the stimulus distribution (theory notes, Section 0).
    """
    q, pi = _q_pi(pm, S, weights)
    return q / pi if pi > 0 else float("nan")


def type2_barrier(rates: NoiseRates, j: int, r: float) -> float:
    """Largest dropout of the containing cell j for which U_i ⊆ U_j can be certified: r(1 - p_j) (Corollary 3.1)."""
    return r * (1 - rates.p[j])


# ------------------------------------------------------------- observed κ̂
def _lap_counts(data: TrackData, pm: PseudoMonomial):
    """Per-lap bins, violations, and active counts of the cells in the relation."""
    cells = sorted(pm.sigma | pm.tau)
    A = data.active
    v = np.ones(len(A), dtype=bool)
    for i in pm.sigma:
        v &= A[:, i]
    for j in pm.tau:
        v &= ~A[:, j]
    L = data.n_laps
    T_l = np.bincount(data.lap, minlength=L).astype(float)
    O_l = np.bincount(data.lap, weights=v, minlength=L)
    act_l = np.column_stack([np.bincount(data.lap, weights=A[:, c], minlength=L) for c in cells])
    return cells, T_l, O_l, act_l


def _ratio(pm, cells, T, n_obs, act):
    """O / E for (possibly batched) totals; act has the cells on the last axis."""
    p = act / T[..., None]
    E = T.copy()
    for k, c in enumerate(cells):
        E = E * (p[..., k] if c in pm.sigma else 1 - p[..., k])
    with np.errstate(invalid="ignore", divide="ignore"):
        return n_obs / E, E


def observed_kappa(data: TrackData, pm: PseudoMonomial, n_boot: int = 500, level: float = 0.9, rng=None) -> dict:
    r"""Observed :math:`\hat\kappa_f = O_f/\hat E_f` with a lap-bootstrap confidence interval."""
    rng = np.random.default_rng(0) if rng is None else rng
    cells, T_l, O_l, act_l = _lap_counts(data, pm)
    k, E = _ratio(pm, cells, np.array(T_l.sum()), np.array(O_l.sum()), act_l.sum(axis=0))
    lo = hi = float("nan")
    L = len(T_l)
    if n_boot and L > 1:
        W = rng.multinomial(L, np.full(L, 1 / L), size=n_boot).astype(float)
        kb, _ = _ratio(pm, cells, W @ T_l, W @ O_l, W @ act_l)
        kb = kb[np.isfinite(kb)]
        if len(kb):
            lo, hi = np.quantile(kb, [(1 - level) / 2, (1 + level) / 2])
    return dict(
        observed=float(O_l.sum()), expected=float(E), kappa_hat=float(k), kappa_lo=float(lo), kappa_hi=float(hi)
    )


# ------------------------------------------------------------ relation table
def relation_table(
    result: PlaceAnalysis,
    data: TrackData,
    n_boot: int = 500,
    seed: int = 0,
    n_folds: int = 4,
    fine_factor: int = 2,
) -> tuple[list[dict], NoiseRates]:
    """One row per true relation (canonical form of the measured fields, degree <= max_degree).

    Columns: relation, type, degree, observed and expected violations,
    ``kappa_hat`` with its lap-bootstrap interval, ``kappa_bitflip``,
    ``kappa_tuning`` (cross-fitted over ``n_folds`` lap folds, on the
    field grid and on a grid ``fine_factor`` times finer), whether the pipeline recovered it (implied by the
    inferred relations), whether it was detectable (E >= ln(1/alpha)), and
    for single containments U_i ⊆ U_j the dropout of j and its barrier.
    """
    p = result.params
    r, alpha = p["max_ratio"], p["alpha"]
    rates = noise_rates(data)
    w = occupancy_weights(data)
    S_bf = bitflip_rates(data.fields, np.nan_to_num(rates.eps), np.nan_to_num(rates.delta))
    S_tu, w_tu = tuning_rates(data, n_folds=n_folds)
    fine = None
    if fine_factor and fine_factor > 1 and data.pos is not None:
        fine_edges = [np.linspace(e[0], e[-1], fine_factor * (len(e) - 1) + 1) for e in result.maps.edges]
        fine = tuning_rates(data, fine_edges, n_folds=n_folds)
    inferred = [q.pm for q in result.relations]
    true_inferred = [q for q in inferred if in_neural_ideal(q, result.truth_code)]
    rng = np.random.default_rng(seed)
    rows = []
    order = sorted(result.cf_truth, key=lambda q: (q.relation_type, q.degree, sorted(q.sigma), sorted(q.tau)))
    for pm in order:
        obs = observed_kappa(data, pm, n_boot=n_boot, rng=rng)
        row = dict(
            relation=pm.describe(result.labels),
            sigma=sorted(pm.sigma),
            tau=sorted(pm.tau),
            type=pm.relation_type,
            degree=pm.degree,
            **obs,
            kappa_bitflip=predicted_kappa(pm, S_bf, w),
            kappa_tuning=crossfit_kappa(pm, S_tu, w_tu),
            kappa_tuning_fine=crossfit_kappa(pm, *fine) if fine is not None else float("nan"),
            recovered=bool(implied_by(pm, inferred)),
            # implied by an inferred relation that is itself true (a true relation
            # can also be "implied" by a spurious divisor, e.g. a near-miss pair)
            recovered_strict=bool(implied_by(pm, true_inferred)),
            accepted=bool(pm in inferred),
            detectable=bool(obs["expected"] >= math.log(1 / alpha)),
        )
        if pm.relation_type == 2 and len(pm.sigma) == 1 and len(pm.tau) == 1:
            j = next(iter(pm.tau))
            row.update(delta_container=float(rates.delta[j]), barrier=float(type2_barrier(rates, j, r)))
        rows.append(row)
    return rows, rates


def summarize_predictions(rows: list[dict], r: float) -> dict:
    """Per relation type: how well predicted κ matches κ̂, and the recall ceilings they imply."""
    out = {}
    for t in (1, 2):
        R = [x for x in rows if x["type"] == t]
        if not R:
            continue
        kh = np.array([x["kappa_hat"] for x in R])
        kb = np.array([x["kappa_bitflip"] for x in R])
        kt = np.array([x["kappa_tuning"] for x in R])
        ok = np.isfinite(kh) & np.isfinite(kb) & np.isfinite(kt)
        n_obs = np.array([x["observed"] for x in R])
        E = np.array([x["expected"] for x in R])
        good = ok & (E > 0)
        Es = E[good].sum()
        out[t] = dict(
            # ratio estimators pooled over relations: the median of per-relation
            # ratios is biased low when E is small and violations come in clumps
            pooled_kappa_hat=float(n_obs[good].sum() / Es) if Es else float("nan"),
            pooled_kappa_bitflip=float((kb[good] * E[good]).sum() / Es) if Es else float("nan"),
            pooled_kappa_tuning=float((kt[good] * E[good]).sum() / Es) if Es else float("nan"),
            n=len(R),
            recall=float(np.mean([x["recovered"] for x in R])),
            recall_strict=float(np.mean([x["recovered_strict"] for x in R])),
            detectable=float(np.mean([x["detectable"] for x in R])),
            median_kappa_hat=float(np.nanmedian(kh)),
            median_kappa_bitflip=float(np.nanmedian(kb)),
            median_kappa_tuning=float(np.nanmedian(kt)),
            # Theorem 1: with unlimited data a relation is accepted iff kappa < r
            ceiling_hat=float(np.mean(kh[np.isfinite(kh)] < r)) if np.isfinite(kh).any() else float("nan"),
            ceiling_bitflip=float(np.mean(kb[np.isfinite(kb)] < r)),
            ceiling_tuning=float(np.mean(kt[np.isfinite(kt)] < r)),
            agree_bitflip=float(np.mean((kb[ok] < r) == (kh[ok] < r))) if ok.any() else float("nan"),
            agree_tuning=float(np.mean((kt[ok] < r) == (kh[ok] < r))) if ok.any() else float("nan"),
            spearman_bitflip=_spearman(kb[ok], kh[ok]),
            spearman_tuning=_spearman(kt[ok], kh[ok]),
        )
        B = [x for x in R if "barrier" in x and np.isfinite(x["delta_container"])]
        if B:
            below = [x for x in B if x["delta_container"] < x["barrier"]]
            above = [x for x in B if x["delta_container"] >= x["barrier"]]
            out[t].update(
                n_single_containments=len(B),
                share_below_barrier=len(below) / len(B),
                recall_below_barrier=float(np.mean([x["recovered_strict"] for x in below])) if below else float("nan"),
                recall_above_barrier=float(np.mean([x["recovered_strict"] for x in above])) if above else float("nan"),
            )
    return out


def _spearman(x, y) -> float:
    if len(x) < 3:
        return float("nan")
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    if rx.std() == 0 or ry.std() == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def predicted_acceptance(kappa: float, expected: float, scale: float, r: float, alpha: float) -> bool:
    """Plug-in prediction of acceptance with ``scale`` times the data (bins treated as independent)."""
    E = expected * scale
    if not (np.isfinite(kappa) and E > 0) or kappa > r:
        return False
    return _poisson_cdf(kappa * E, E) <= alpha


# -------------------------------------------------------- recall vs. laps
def lap_subsample_recall(
    result: PlaceAnalysis,
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    n_laps: Sequence[int],
    n_draws: int = 10,
    seed: int = 0,
) -> list[dict]:
    """Type-1 and Type-2 recall when only ``k`` randomly chosen laps are used, for each ``k``.

    The ground truth (fields measured from *all* laps) and the selected cells
    are held fixed; only the spike data given to the relation test shrink.
    """
    p = result.params
    cells = p["cells"]
    spikes = [spike_times[c] for c in cells]
    intervals = list(intervals)
    rng = np.random.default_rng(seed)
    out = []
    for k in n_laps:
        k = min(int(k), len(intervals))
        draws = 1 if k == len(intervals) else n_draws
        rec = {1: [], 2: [], "strict1": [], "strict2": [], "all": []}
        for _ in range(draws):
            sub = sorted(rng.choice(len(intervals), size=k, replace=False))
            laps = [intervals[i] for i in sub]
            bins, seg = interval_bins(laps, p["bin_size"], return_index=True)
            _, _, active = spike_code(spikes, laps, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
            pos = sample_at(pos_times, positions, bin_centers(bins))
            pos2 = pos[:, None] if pos.ndim == 1 else pos
            ok = ~np.isnan(pos2).any(axis=1)
            # the same test as the full analysis (p["relation_test"]: "poisson" or a calibrated one)
            pms = [q.pm for q in infer_relations(active[ok], seg[ok], p)]
            c = compare_relations(pms, result.truth_code, result.cf_truth, p["max_degree"])
            strict = [q for q in pms if in_neural_ideal(q, result.truth_code)]
            for t in (1, 2):
                got, tot = (c.by_type or {}).get(t, (0, 0))
                rec[t].append((got, tot))
                truth_t = [q for q in result.cf_truth if q.relation_type == t]
                rec[f"strict{t}"].append((sum(implied_by(q, strict) for q in truth_t), len(truth_t)))
            rec["all"].append((c.n_truth - len(c.missed), c.n_truth))
        row = dict(n_laps=k, n_draws=draws)
        for key, vals in rec.items():
            got = np.array([g for g, _ in vals], dtype=float)
            tot = np.array([t for _, t in vals], dtype=float)
            name = f"type{key}" if isinstance(key, int) else key
            row[f"{name}_got"] = float(got.mean())
            row[f"{name}_n"] = float(tot.mean())
        out.append(row)
    return out


# ------------------------------------------- dropout-aware containment (W2)
def lap_subsample_containment(
    result: PlaceAnalysis,
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    n_laps: Sequence[int],
    n_draws: int = 5,
    seed: int = 0,
    **test_params,
) -> list[dict]:
    """Pairwise containment recall of the dropout-aware test (W2) with ``k`` random laps, for each ``k``.

    Counterpart of :func:`lap_subsample_recall` for
    :func:`neurocodes.pipeline.dropout_containment`.  The ground truth is the
    set of pairwise containments of the fields measured from all laps.  Theorem
    D1 removes the dropout barrier, so unlike the plain test this recall should
    grow with laps.  Returns mean counts per ``k`` (so sessions can be pooled):
    true containments, recovered (accepted), certified, and accepted pairs.
    """
    from .pipeline import dropout_containment, truth_containments

    truth = truth_containments(result.fields, result.maps.visited)
    intervals = list(intervals)
    rng = np.random.default_rng(seed)
    out = []
    for k in n_laps:
        k = min(int(k), len(intervals))
        draws = 1 if k == len(intervals) else n_draws
        vals = []
        for _ in range(draws):
            sub = sorted(rng.choice(len(intervals), size=k, replace=False))
            table, _ = dropout_containment(
                result, spike_times, pos_times, positions, [intervals[i] for i in sub], **test_params
            )
            vals.append(
                (
                    float((table.accepted & truth).sum()),
                    float((table.certified & truth).sum()),
                    float(table.accepted.sum()),
                )
            )
        v = np.array(vals)
        out.append(
            dict(
                n_laps=k,
                n_draws=draws,
                n_true=float(truth.sum()),
                recovered=float(v[:, 0].mean()),
                certified=float(v[:, 1].mean()),
                n_accepted=float(v[:, 2].mean()),
            )
        )
    return out


# ------------------------------------------ threshold-free comparison (W3)
def _auc(score: np.ndarray, label: np.ndarray) -> float:
    """Probability that a random positive scores above a random negative (ties count 1/2)."""
    score, label = np.asarray(score, float), np.asarray(label, bool)
    pos, neg = score[label], score[~label]
    if not len(pos) or not len(neg):
        return float("nan")
    gt = (pos[:, None] > neg[None, :]).mean()
    eq = (pos[:, None] == neg[None, :]).mean()
    return float(gt + 0.5 * eq)


def _onset(acc: np.ndarray, thetas: np.ndarray) -> float:
    """Lowest grid threshold of the last run of acceptances (NaN if never accepted)."""
    if not acc.any():
        return float("nan")
    k = np.flatnonzero(acc)[-1]
    while k - 1 >= 0 and acc[k - 1]:
        k -= 1
    return float(thetas[k])


def threshold_free_comparison(
    result: PlaceAnalysis,
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    thetas: Sequence[float] = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6),
    map_thetas: Sequence[float] | None = None,
    n_boot: int = 100,
    seed: int = 0,
    robust: bool = False,
    scale_correction: bool = False,
) -> dict:
    """Compare pairwise relations from spikes with the measured fields *across thresholds*.

    Ground truth (rate maps, W3): for each pair, the Type-1 critical threshold
    ``theta*_ij = max_x min(lam_i, lam_j)`` (disjoint for every map threshold
    above it, Theorem 8(b)), and for each ordered pair the set of map
    thresholds at which ``U_i ⊆ U_j`` holds, with a lap-bootstrap band ``eps``
    (:func:`neurocodes.threshold.bootstrap_band`).

    Spikes: at each spike threshold in ``thetas`` the pipeline's relation test
    (``result.params["relation_test"]``, degree 2) gives the disjoint pairs, and
    W2's dropout-aware test (:func:`neurocodes.threshold.containment_sweep`)
    gives the containments.

    Threshold-free summaries: how well the map quantities rank the spike
    verdicts (AUC), and, for each spike threshold, the map threshold whose
    relations agree best with it (the correspondence between the two scales).

    ``scale_correction``: bring the rate maps to the spike code's time scale
    (``smooth_sigma``) before comparing, by raising each cell's normalised map
    to the power ``1 / kappa_i`` with ``kappa_i`` from its within-pass spike
    spread (W3, Proposition 12; :func:`neurocodes.threshold.pass_time_scales`).
    Exact for Gaussian fields; cells without a spread estimate are left as they are.
    """
    from .binarize import binarize_rates, count_spikes, smoothed_rates
    from .pipeline import spatial_zone
    from .threshold import (
        bootstrap_band,
        containment_sweep,
        fail_set,
        field_reference_at,
        pass_time_scales,
        rate_map_values,
        rescale_values,
        scale_exponents,
        total_length,
        violation_margin,
    )

    p = result.params
    cells = p["cells"]
    n = len(cells)
    thetas = np.asarray(thetas, dtype=float)
    map_thetas = np.round(np.arange(0.05, 1.0, 0.025), 4) if map_thetas is None else np.asarray(map_thetas, float)
    spikes = [spike_times[c] for c in cells]
    bins, seg = interval_bins(intervals, p["bin_size"], return_index=True)
    counts = count_spikes(spikes, bins)
    rates = smoothed_rates(counts, p["bin_size"], p["smooth_sigma"], seg)
    pos = sample_at(pos_times, positions, bin_centers(bins))
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    ok = ~np.isnan(pos2).any(axis=1)

    # ---- map side
    V = rate_map_values(result.maps)
    tau = np.full(n, np.nan)
    if scale_correction:
        tau = pass_time_scales(spikes, intervals)
        kappa = np.where(np.isfinite(tau) & (tau > 0), scale_exponents(tau, p["smooth_sigma"]), 1.0)
        V = rescale_values(V, 1.0 / kappa)
    band = bootstrap_band(counts[ok], pos[ok], p["bin_size"], result.maps.edges, seg[ok], n_boot=n_boot, seed=seed)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    theta_star = np.array([float(np.minimum(V[:, i], V[:, j]).max()) for i, j in pairs])
    ordered = [(i, j) for i in range(n) for j in range(n) if i != j]
    contain_len, contain_robust = [], []
    for i, j in ordered:
        pm = PseudoMonomial((i,), (j,))
        holds = total_length(fail_set(V, pm, 0.05, 1.0))  # length where it FAILS
        contain_len.append(0.95 - holds)
        contain_robust.append(bool((violation_margin(V, pm, map_thetas) < -band.eps).any()))
    contain_len = np.array(contain_len)
    contain_robust = np.array(contain_robust)

    # ---- spike side: Type 1 with the pipeline's test, degree 2
    p2 = {**p, "max_degree": 2}
    acc1 = np.zeros((len(pairs), len(thetas)), dtype=bool)
    idx = {pr: k for k, pr in enumerate(pairs)}
    for k, th in enumerate(thetas):
        active = binarize_rates(rates, th)[ok]
        for r in infer_relations(active, seg[ok], p2):
            if r.pm.relation_type == 1 and r.pm.degree == 2:
                acc1[idx[tuple(sorted(r.pm.sigma))], k] = True
    onset = np.array([_onset(a, thetas) for a in acc1])

    # ---- spike side: containment with W2's test at each spike threshold
    cs = containment_sweep(
        rates,
        thetas,
        field_reference_at(result.maps, pos),
        seg,
        keep=ok,
        max_ratio=p["max_ratio"],
        alpha=p["alpha"],
        **(dict(robust=True, zones=spatial_zone(pos, result.maps.edges)[ok]) if robust else {}),
    )
    acc2 = np.array([cs.accepted[i, j] for i, j in ordered])  # (ordered pairs, thetas)

    # ---- scale correspondence: best map threshold for each spike threshold (Jaccard)
    def best_match(spike_sets, map_sets):
        out = []
        for s in spike_sets.T:
            jac = [(s & m).sum() / max((s | m).sum(), 1) for m in map_sets.T]
            k = int(np.argmax(jac))
            out.append((float(map_thetas[k]), float(jac[k])))
        return out

    map_disjoint = theta_star[:, None] < map_thetas[None, :]
    map_contain = np.array([violation_margin(V, PseudoMonomial((i,), (j,)), map_thetas) < 0 for i, j in ordered])
    any1, any2 = acc1.any(axis=1), acc2.any(axis=1)
    finite = np.isfinite(onset)
    return dict(
        n_cells=n,
        tau=tau.tolist(),
        eps=band.eps,
        thetas=thetas.tolist(),
        type1=dict(
            n_pairs=len(pairs),
            n_accepted_any=int(any1.sum()),
            accepted_per_theta=acc1.sum(axis=0).tolist(),
            auc_theta_star=_auc(-theta_star, any1),
            spearman_onset=_spearman(theta_star[finite], onset[finite]) if finite.sum() >= 3 else float("nan"),
            precision_any=float((theta_star[any1] < 1.0 - 1e-9).mean()) if any1.any() else float("nan"),
            best_map_theta=best_match(acc1, map_disjoint),
        ),
        type2=dict(
            n_pairs=len(ordered),
            n_true_robust=int(contain_robust.sum()),
            n_accepted_any=int(any2.sum()),
            accepted_per_theta=acc2.sum(axis=0).tolist(),
            auc_persistence=_auc(contain_len, any2),
            recall_robust=float(any2[contain_robust].mean()) if contain_robust.any() else float("nan"),
            precision_any=float((contain_len[any2] > 0).mean()) if any2.any() else float("nan"),
            best_map_theta=best_match(acc2, map_contain),
        ),
        pairs=dict(
            theta_star=theta_star.tolist(),
            onset=onset.tolist(),
            accepted_any=any1.tolist(),
            contain_persistence=contain_len.tolist(),
            contain_accepted_any=any2.tolist(),
        ),
    )


# ------------------------------------------------ per-cell certified bands (W6 with W3, Theorem 9)
@dataclass
class CellBands:
    """Simultaneous lap-bootstrap band with one width per cell.

    ``values`` are the normalised rate maps at the visited spatial bins (rows)
    and ``eps[i]`` the band of cell *i*: with probability about ``level`` (to the
    extent the bootstrap is valid) ``sup_x |V_i(x) - lam_i(x)| <= eps[i]`` for
    *all* cells at once.  ``errors`` holds the per-cell bootstrap errors on the
    normalised scale (resamples × cells), ``scale`` the per-cell scale and
    ``crit`` the studentised critical value, so ``eps = crit * scale``.
    ``single_peak[i]`` says whether cell *i*'s peak stayed within one spatial
    bin in at least 95% of resamples; ``use_normalized[i]`` whether its band
    uses the normalised error (see :func:`cell_bands`).
    """

    values: np.ndarray
    weights: np.ndarray
    eps: np.ndarray
    errors: np.ndarray
    scale: np.ndarray
    crit: float
    level: float
    method: str
    single_peak: np.ndarray
    use_normalized: np.ndarray

    def relation_eps(self, pm: PseudoMonomial) -> float:
        """Band for one relation: the largest band among the cells it involves."""
        cells = sorted(pm.sigma | pm.tau)
        return float(np.max(self.eps[cells])) if cells else 0.0


def cell_bands(
    spike_counts: np.ndarray,
    positions: np.ndarray,
    bin_duration: float,
    edges: Sequence[np.ndarray],
    segment: np.ndarray,
    n_boot: int = 200,
    level: float = 0.9,
    smooth_bins: float = 1.0,
    seed: int = 0,
    method: str = "relative",
    scale_quantile: float = 0.9,
) -> CellBands:
    """Lap-bootstrap band per cell, simultaneous over cells (studentised maximum).

    W3's :func:`neurocodes.threshold.bootstrap_band` gives one width for all
    cells, set by the noisiest cell.  Here each resample *b* gives an error
    ``e_bi`` per cell on the normalised scale:

    * ``method="relative"`` (default; valid with tied peaks, W3 Theorem 9(b)):
      ``e_bi = 2 sup_x |r*_i(x) - r_i(x)| / max_x r_i(x)`` (W3 Lemma 3: the
      normalised error is at most twice the relative error);
    * ``method="normalized"``: ``e_bi = sup_x |V*_i(x) - V_i(x)|`` (W3
      Theorem 9(a): asymptotically exact for cells with one peak bin, can
      under-cover with tied peaks);
    * ``method="hybrid"``: the normalised error for cells whose bootstrap peak
      stays within one spatial bin of the observed peak in at least 95% of
      resamples, the relative error otherwise.  The peak check is a data-driven
      heuristic for Theorem 9(a)'s hypothesis, not a proved pre-test.

    Each cell's scale ``s_i`` is the ``scale_quantile`` quantile of its
    ``e_bi``; the critical value ``c`` is the ``level`` quantile of
    ``max_i e_bi / s_i``; the band is ``eps_i = c s_i``.

    A relation's canonical margin depends only on the columns of the cells it
    involves, so a sup-norm error of at most ``eps_i`` on each cell moves it by
    at most ``max_{i in f} eps_i`` (W3 Theorem 1 applied to those columns).
    Cells with no spikes get ``eps = inf``.
    """
    from .place import rate_maps

    if method not in ("normalized", "relative", "hybrid"):
        raise ValueError("method must be 'normalized', 'relative' or 'hybrid'")
    counts = np.asarray(spike_counts)
    pos = np.asarray(positions, dtype=float)
    segment = np.asarray(segment)
    n = counts.shape[1]
    maps = rate_maps(counts, pos, bin_duration, edges, smooth_bins=smooth_bins)
    vis = maps.visited.ravel()
    grid = np.stack([g.ravel() for g in np.meshgrid(*[np.arange(len(e) - 1) for e in edges], indexing="ij")], axis=1)
    grid = grid[vis]

    def raw(mp):
        return mp.rates.reshape(n, -1).T[vis]

    def peaks_of(r):
        return np.nanmax(np.where(np.isnan(r), -np.inf, r), axis=0)

    def norm(r):
        pk = peaks_of(r)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(pk > 0, r / pk, 0.0)

    R = raw(maps)
    V = norm(R)
    pk = peaks_of(R)
    live = pk > 0
    denom = np.where(live, pk, np.inf)
    arg0 = np.nanargmax(np.where(np.isnan(R), -np.inf, R), axis=0)
    labels = np.unique(segment)
    rows_of = {s: np.flatnonzero(segment == s) for s in labels}
    rng = np.random.default_rng(seed)
    E_rel = np.empty((n_boot, n))
    E_norm = np.empty((n_boot, n))
    moved = np.zeros(n)
    for k in range(n_boot):
        pick = rng.choice(labels, size=len(labels), replace=True)
        rows = np.concatenate([rows_of[s] for s in pick])
        Rb = raw(rate_maps(counts[rows], pos[rows], bin_duration, edges, smooth_bins=smooth_bins))
        E_rel[k] = 2 * np.nanmax(np.abs(Rb - R) / denom, axis=0)
        E_norm[k] = np.nanmax(np.abs(norm(Rb) - V), axis=0)
        argb = np.nanargmax(np.where(np.isnan(Rb), -np.inf, Rb), axis=0)
        moved += np.abs(grid[argb] - grid[arg0]).max(axis=1) > 1
    single = moved / n_boot <= 0.05
    use_norm = np.full(n, method == "normalized") | ((method == "hybrid") & single)
    E = np.where(use_norm[None, :], E_norm, E_rel)
    scale = np.quantile(E, scale_quantile, axis=0)
    scale = np.where(live & (scale > 0), scale, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        T = np.nanmax(E / scale, axis=1) if np.isfinite(scale).any() else np.zeros(n_boot)
    crit = float(np.quantile(T, level))
    eps = np.where(np.isfinite(scale), crit * scale, np.inf)
    w = maps.occupancy.ravel()[vis]
    return CellBands(V, w / w.sum(), eps, E, scale, crit, level, method, single, use_norm)


def certify_relation(values: np.ndarray, pm: PseudoMonomial, eps: float, thetas: np.ndarray) -> tuple[str, float]:
    """Three-way verdict for one relation of the maps under a band ``eps``.

    ``"in"``: the relation is in the canonical form, with margin above ``eps``,
    at some threshold of the grid (certified true there); ``"out"``: its
    canonical margin is below ``-eps`` at every threshold (certified never in
    the canonical form); ``"undetermined"`` otherwise.  Also returns the length
    of the certified threshold set (grid spacing × number of grid points).
    """
    from .threshold import canonical_margin

    thetas = np.asarray(thetas, dtype=float)
    c = canonical_margin(values, pm, thetas)
    step = float(np.median(np.diff(thetas))) if len(thetas) > 1 else 0.0
    if (c > eps).any():
        return "in", step * int((c > eps).sum())
    if (c < -eps).all():
        return "out", 0.0
    return "undetermined", 0.0


# ------------------------------------------------ per-relation bands (W6, 8 Dec 2026, second round)
def _pair_theta_star(V: np.ndarray, pairs: np.ndarray) -> np.ndarray:
    """``theta*_ij = max_x min(V_i, V_j)`` for each row (i, j) of ``pairs``."""
    return np.minimum(V[:, pairs[:, 0]], V[:, pairs[:, 1]]).max(axis=0)


def _containment_g(V: np.ndarray, ordered: np.ndarray, thetas: np.ndarray, chunk: int = 256) -> np.ndarray:
    """Violation margin ``g(theta) = max_x min(V_i - theta, theta - V_j)`` of ``U_i ⊆ U_j``; (pairs, thetas)."""
    out = np.empty((len(ordered), len(thetas)))
    for s in range(0, len(ordered), chunk):
        o = ordered[s : s + chunk]
        a = V[:, o[:, 0]][:, :, None] - thetas[None, None, :]
        b = thetas[None, None, :] - V[:, o[:, 1]][:, :, None]
        out[s : s + chunk] = np.minimum(a, b).max(axis=0)
    return out


def _clipped_margins(theta_star: np.ndarray, g: np.ndarray, thetas: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Positive parts of the canonical margins on the grid: pairs ``min(theta - theta*, 1 - theta)``,
    containments ``min(-g, 1 - theta)``."""
    top = 1 - thetas[None, :]
    c1 = np.maximum(np.minimum(thetas[None, :] - theta_star[:, None], top), 0.0)
    c2 = np.maximum(np.minimum(-g, top), 0.0)
    return c1, c2


@dataclass
class RelationBands:
    """Lap-bootstrap bands for the canonical margins of pairwise relations, simultaneous over all of them.

    ``theta_star[k]`` is the plug-in critical threshold of pair ``pairs[k]``,
    ``g[k]`` the plug-in violation margin of the containment ``ordered[k]`` on
    ``thetas``; ``c1``, ``c2`` the positive parts of their canonical margins and
    ``eps1``, ``eps2`` their bands.  ``crit`` is the shared studentised critical value.
    """

    pairs: np.ndarray
    ordered: np.ndarray
    thetas: np.ndarray
    theta_star: np.ndarray
    g: np.ndarray
    c1: np.ndarray
    c2: np.ndarray
    eps1: np.ndarray
    eps2: np.ndarray
    crit: float
    level: float

    def certified1(self) -> np.ndarray:
        """(pairs, thetas): ``x_i x_j`` certified in the canonical form (margin above its band)."""
        return self.c1 > self.eps1[:, None]

    def certified2(self) -> np.ndarray:
        """(ordered pairs, thetas): ``x_i (1 - x_j)`` certified in the canonical form."""
        return self.c2 > self.eps2[:, None]


def relation_bands(
    spike_counts: np.ndarray,
    positions: np.ndarray,
    bin_duration: float,
    edges: Sequence[np.ndarray],
    segment: np.ndarray,
    thetas: Sequence[float] | None = None,
    n_boot: int = 100,
    level: float = 0.9,
    smooth_bins: float = 1.0,
    seed: int = 0,
    scale_quantile: float = 0.9,
    min_scale: float = 0.025,
    containment: bool = True,
) -> RelationBands:
    """Bands for the margins of all pairwise relations of the normalised rate maps, simultaneous over relations.

    :func:`cell_bands` bounds each map in sup norm and charges every relation
    the largest band among its cells.  A relation's canonical margin moves much
    less: for a pair (Type 1) it is ``c(theta) = min(theta - theta*_ij, 1 - theta)``
    with ``theta*_ij = max_x min(V_i, V_j)``, which depends only on the maps
    where the two fields cross; for a containment ``U_i ⊆ U_j`` (Type 2,
    divisor ``x_i`` only, as in :func:`certify_relation`) it is
    ``min(-g(theta), 1 - theta)`` with ``g(theta) = max_x min(V_i - theta, theta - V_j)``.

    A certificate "f is in the canonical form at theta" is wrong only if the
    true margin is <= 0 there while the estimate exceeds the band, so only the
    positive part ``c+ = max(c, 0)`` matters: if ``|c+_hat - c+| <= eps_f`` at
    every grid threshold, no certificate of f is wrong.  The lap bootstrap is
    applied to that error, ``e_bf = max_theta |c+_b - c+_hat|``; each relation's
    scale ``s_f`` is the ``scale_quantile`` quantile of its errors, ``crit`` the
    ``level`` quantile of ``max_f e_bf / s_f`` over all relations whose errors
    are not all zero, and ``eps_f = crit * s_f``.  (Relations whose margin is
    zero in every resample get ``eps = 0`` and are never certified, since their
    estimate is zero too.)  Errors far from where a relation holds, such as the
    background level of a cell well outside another's field, do not enter.

    Validity is checked numerically only (``examples/ca1_cell_band_coverage.py
    --relations``): the margins are maxima of non-smooth functions of the
    maps, and normalising by a tied peak is not smooth either (W3, Theorem 9).
    """
    from .place import rate_maps

    thetas = np.round(np.arange(0.05, 0.951, 0.05), 4) if thetas is None else np.asarray(thetas, float)
    counts = np.asarray(spike_counts)
    pos = np.asarray(positions, dtype=float)
    segment = np.asarray(segment)
    n = counts.shape[1]
    maps = rate_maps(counts, pos, bin_duration, edges, smooth_bins=smooth_bins)
    vis = maps.visited.ravel()

    def values(mp):
        r = mp.rates.reshape(n, -1).T[vis]
        pk = np.nanmax(np.where(np.isnan(r), -np.inf, r), axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.nan_to_num(np.where(pk > 0, r / pk, 0.0))

    V = values(maps)
    pairs = np.array([(i, j) for i in range(n) for j in range(i + 1, n)], dtype=int).reshape(-1, 2)
    ordered = np.array([(i, j) for i in range(n) for j in range(n) if i != j], dtype=int).reshape(-1, 2)
    if not containment:
        ordered = ordered[:0]
    ts = _pair_theta_star(V, pairs)
    g = _containment_g(V, ordered, thetas)
    c1, c2 = _clipped_margins(ts, g, thetas)
    labels = np.unique(segment)
    rows_of = {s: np.flatnonzero(segment == s) for s in labels}
    rng = np.random.default_rng(seed)
    E = np.empty((n_boot, len(pairs) + len(ordered)))
    for k in range(n_boot):
        pick = rng.choice(labels, size=len(labels), replace=True)
        rows = np.concatenate([rows_of[s] for s in pick])
        Vb = values(rate_maps(counts[rows], pos[rows], bin_duration, edges, smooth_bins=smooth_bins))
        b1, b2 = _clipped_margins(_pair_theta_star(Vb, pairs), _containment_g(Vb, ordered, thetas), thetas)
        E[k, : len(pairs)] = np.abs(b1 - c1).max(axis=1) if len(pairs) else 0.0
        E[k, len(pairs) :] = np.abs(b2 - c2).max(axis=1) if len(ordered) else 0.0
    scale = np.maximum(np.quantile(E, scale_quantile, axis=0), min_scale)
    T = (E / scale).max(axis=1) if E.shape[1] else np.zeros(n_boot)
    crit = float(np.quantile(T, level))
    eps = crit * scale
    return RelationBands(pairs, ordered, thetas, ts, g, c1, c2, eps[: len(pairs)], eps[len(pairs) :], crit, level)
