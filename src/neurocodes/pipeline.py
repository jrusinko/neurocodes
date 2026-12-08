"""End-to-end analysis of a place-cell session.

::

    spikes + position --> rate maps --> place fields --> ground-truth code  (uses position)
    spikes only ------> smoothed rates --> binary code --> RF relations     (no position)
                                                       \\--> compare with ground truth, shuffle null

The ground truth uses position, the inferred relations do not.  Agreement
between the two is the evidence that the pipeline recovers receptive-field
structure from spikes alone, which is what we need before trusting it on
senses where the receptive fields cannot be measured directly.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np

from .algebra import PseudoMonomial, approximate_canonical_form
from .binarize import bin_centers, binarize_rates, count_spikes, interval_bins, sample_at, smoothed_rates
from .calibrated import relation_tests
from .code import NeuralCode
from .compare import RelationComparison, circular_shift, compare_relations, empirical_p
from .noise import significant_relations
from .place import RateMaps, field_code, place_fields, rate_maps, spatial_information

DEFAULTS = dict(
    bin_size=0.05,  # s, time resolution of the code
    smooth_sigma=0.2,  # s, Gaussian kernel for firing rates
    active_fraction=0.3,  # active when rate >= this fraction of the neuron's peak
    max_degree=3,  # largest |sigma| + |tau| in a relation
    max_ratio=0.3,  # observed violations <= max_ratio x expected under independence
    alpha=1e-3,  # Poisson tail probability for accepting a relation
    field_threshold=0.3,  # place field: rate >= this fraction of the rate-map peak
    min_peak_rate=1.0,  # Hz, place-cell selection
    min_info=0.5,  # bits/spike, place-cell selection
    spatial_smooth_bins=1.0,
    # "poisson" is the original bin-level test (valid only for independent bins);
    # "thinned", "episodes" or "shift" use neurocodes.calibrated.relation_tests.
    relation_test="poisson",
)


def infer_relations(active: np.ndarray, segments: np.ndarray, p: dict) -> list:
    """Relations from a (bins x cells) activity matrix with the test chosen in ``p``."""
    if p["relation_test"] == "poisson":
        code = NeuralCode.from_binary_matrix(active)
        return significant_relations(code, p["max_degree"], p["max_ratio"], p["alpha"])
    return relation_tests(
        active, p["max_degree"], p["max_ratio"], p["alpha"], method=p["relation_test"], segments=segments
    )


@dataclass
class PlaceAnalysis:
    """Result of :func:`analyze_place_cells`: selected cells, their fields, the inferred code and relations, grading.

    ``summary()`` gives the headline numbers as a dict; ``null`` is filled in by :func:`shuffle_test`.
    """

    labels: list
    maps: RateMaps
    fields: np.ndarray
    truth_code: NeuralCode  # code of the measured place fields
    cf_truth: set  # its canonical form (Type 1 and 2 relations)
    code: NeuralCode  # binary code inferred from spikes alone
    relations: list  # ScoredRelation or CalibratedRelation; noise-tolerant relations inferred from spikes
    comparison: RelationComparison
    params: dict = field(default_factory=dict)
    null: dict = field(default_factory=dict)

    def summary(self) -> dict:
        d = dict(
            n_cells=len(self.labels),
            n_time_bins=self.code.total,
            n_codewords_observed=len(self.code),
            n_codewords_fields=len(self.truth_code),
            **{f"relations_{k}": v for k, v in self.comparison.as_dict().items()},
        )
        if self.null:
            d.update(
                null_recall_mean=float(np.mean(self.null["recall"])),
                null_precision_mean=float(np.nanmean(self.null["precision"])),
                p_recall=self.null["p_recall"],
            )
        return d


def select_place_cells(
    maps: RateMaps, fields: np.ndarray, min_info: float = 0.5, min_peak_rate: float = 1.0
) -> np.ndarray:
    """Neurons with a place field, peak rate >= ``min_peak_rate`` and spatial information >= ``min_info``."""
    info = spatial_information(maps)
    peak = np.nanmax(np.nan_to_num(maps.rates.reshape(maps.rates.shape[0], -1)), axis=1)
    has_field = fields.reshape(fields.shape[0], -1).any(axis=1)
    return np.flatnonzero(has_field & (info >= min_info) & (peak >= min_peak_rate))


def spike_code(spike_times, intervals, bin_size, smooth_sigma, active_fraction, keep=None):
    """Binary activity from spikes alone; returns (bins, active, keep-mask)."""
    bins, seg = interval_bins(intervals, bin_size, return_index=True)
    counts = count_spikes(spike_times, bins)
    rates = smoothed_rates(counts, bin_size, smooth_sigma, seg)
    active = binarize_rates(rates, active_fraction)
    if keep is not None:
        active = active[keep]
    return bins, counts, active


def analyze_place_cells(
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    edges: Sequence[np.ndarray],
    labels: Sequence | None = None,
    cells: Sequence[int] | None = None,
    **params,
) -> PlaceAnalysis:
    """Analyse one session, or one running direction of a linear track.

    Parameters
    ----------
    spike_times: one array of spike times (s) per neuron.
    pos_times, positions: position tracking; positions (T,) or (T, d).
    intervals: (start, stop) periods to analyse, e.g. laps in one direction.
    edges: spatial bin edges per dimension, e.g. ``[np.linspace(0, 1.6, 33)]``.
    labels: neuron names (e.g. NWB unit ids).
    cells: analyse exactly these neurons instead of selecting place cells.
    params: override any entry of :data:`DEFAULTS`.
    """
    unknown = set(params) - set(DEFAULTS)
    if unknown:
        raise TypeError(f"unknown parameters: {sorted(unknown)}")
    p = {**DEFAULTS, **params}
    labels = list(labels) if labels is not None else list(range(len(spike_times)))

    bins, counts, active = spike_code(spike_times, intervals, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
    _, seg = interval_bins(intervals, p["bin_size"], return_index=True)
    pos = sample_at(pos_times, positions, bin_centers(bins))
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    has_pos = ~np.isnan(pos2).any(axis=1)

    maps = rate_maps(counts, pos, p["bin_size"], edges, smooth_bins=p["spatial_smooth_bins"])
    fields = place_fields(maps, threshold=p["field_threshold"], min_peak_rate=p["min_peak_rate"])
    if cells is None:
        cells = select_place_cells(maps, fields, min_info=p["min_info"], min_peak_rate=p["min_peak_rate"])
    cells = np.asarray(cells, dtype=int)
    sub_labels = [labels[i] for i in cells]

    truth = field_code(fields[cells], maps.visited, labels=sub_labels)
    # Canonical-form relations of the true code up to the degree we test.  The
    # minimal pseudo-monomials of degree <= d in J_C are exactly the
    # canonical-form generators of degree <= d, and computing only those
    # avoids the full canonical form, which can be huge for many neurons.
    cf_truth = {q for q in approximate_canonical_form(truth, 0.0, p["max_degree"]) if q.relation_type != 3}
    code = NeuralCode.from_binary_matrix(active[has_pos][:, cells], labels=sub_labels)
    rel = infer_relations(active[has_pos][:, cells], seg[has_pos], p)
    cmp = compare_relations([r.pm for r in rel], truth, cf_truth, p["max_degree"], observed=code, alpha=p["alpha"])
    p.update(cells=cells.tolist(), n_intervals=len(intervals))
    return PlaceAnalysis(
        labels=sub_labels,
        maps=RateMaps(maps.rates[cells], maps.occupancy, maps.edges),
        fields=fields[cells],
        truth_code=truth,
        cf_truth=cf_truth,
        code=code,
        relations=rel,
        comparison=cmp,
        params=p,
    )


def shuffle_test(
    result: PlaceAnalysis,
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    n_shuffles: int = 100,
    seed: int = 0,
) -> dict:
    """Is the agreement with the place fields better than chance?

    Each selected neuron's spikes are circularly shifted by an independent
    random offset *within the analysed intervals* (the intervals are joined
    end to end, so spikes stay inside laps), the relations are re-inferred
    with the same parameters, and compared with the same ground truth.
    """
    p = result.params
    cells = p["cells"]
    intervals = list(intervals)
    starts = np.array([a for a, _ in intervals], dtype=float)
    lens = np.array([b - a for a, b in intervals], dtype=float)
    offsets = np.concatenate([[0.0], np.cumsum(lens)[:-1]])

    def to_concat(st):
        st = np.asarray(st, dtype=float)
        parts = [st[(st >= a) & (st < a + ln)] - a + off for a, ln, off in zip(starts, lens, offsets)]
        return np.concatenate(parts) if parts else np.array([])

    def from_concat(st):
        idx = np.clip(np.searchsorted(offsets, st, side="right") - 1, 0, len(offsets) - 1)
        return st - offsets[idx] + starts[idx]

    bins, seg = interval_bins(intervals, p["bin_size"], return_index=True)
    pos = sample_at(pos_times, positions, bin_centers(bins))
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    has_pos = ~np.isnan(pos2).any(axis=1)

    concat = [to_concat(spike_times[c]) for c in cells]
    total = float(lens.sum())
    rng = np.random.default_rng(seed)
    rec, prec, nrel = [], [], []
    for _ in range(n_shuffles):
        shifted = [from_concat(s) for s in circular_shift(concat, 0.0, total, rng)]
        _, _, active = spike_code(shifted, intervals, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
        rel = infer_relations(active[has_pos], seg[has_pos], p)
        c = compare_relations([r.pm for r in rel], result.truth_code, result.cf_truth, p["max_degree"])
        rec.append(c.recall)
        prec.append(c.precision)
        nrel.append(c.n_inferred)
    out = dict(
        recall=np.array(rec),
        precision=np.array(prec),
        n_relations=np.array(nrel),
        p_recall=empirical_p(result.comparison.recall, np.array(rec)),
    )
    result.null = out
    return out


def field_reference(fields: np.ndarray, edges, pos: np.ndarray) -> np.ndarray:
    """(n_time_bins, n_cells): is the animal inside each cell's measured field in each time bin?

    Bins with unknown position, or outside the grid, are False.
    """
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    ok = ~np.isnan(pos2).any(axis=1)
    idx = []
    for d, e in enumerate(edges):
        k = np.searchsorted(e, np.nan_to_num(pos2[:, d]), side="right") - 1
        ok &= (k >= 0) & (k < len(e) - 1)
        idx.append(np.clip(k, 0, len(e) - 2))
    flat = np.ravel_multi_index(idx, fields.shape[1:])
    ref = fields.reshape(fields.shape[0], -1)[:, flat].T
    return ref & ok[:, None]


def activity_reference(active: np.ndarray, pos: np.ndarray, edges, fraction: float = 0.5) -> np.ndarray:
    """Reference bins from the binary code itself: where each cell's *activity map* is high.

    The activity map ``A_j(x)`` is the share of time bins at position ``x`` in
    which cell *j* is on.  Under the bit-flip model it equals ``1 - δ_j`` inside
    the field and ``ε_j`` outside, so ``{A_j >= fraction * max A_j}`` recovers
    the field the *code* sees.  This matches the threshold used for the code,
    unlike the rate-map field, which is usually wider (single-lap rates are
    noisier than the lap-averaged map).  Returns (n_time_bins, n_cells).
    """
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    ok = ~np.isnan(pos2).any(axis=1)
    shape = tuple(len(e) - 1 for e in edges)
    occ, _ = np.histogramdd(pos2[ok], bins=edges)
    amap = []
    for j in range(active.shape[1]):
        on, _ = np.histogramdd(pos2[ok], bins=edges, weights=active[ok, j].astype(float))
        with np.errstate(invalid="ignore", divide="ignore"):
            amap.append(np.where(occ > 0, on / occ, 0.0))
    amap = np.array(amap).reshape(active.shape[1], *shape)
    peak = amap.reshape(len(amap), -1).max(axis=1)
    fields = (amap >= fraction * peak.reshape(-1, *([1] * len(shape)))) & (peak.reshape(-1, *([1] * len(shape))) > 0)
    return field_reference(fields, edges, pos)


def spatial_zone(pos: np.ndarray, edges) -> np.ndarray:
    """Flat spatial-bin index of each time bin (-1 where position is unknown or off the grid)."""
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    ok = ~np.isnan(pos2).any(axis=1)
    idx = []
    for d, e in enumerate(edges):
        k = np.searchsorted(e, np.nan_to_num(pos2[:, d]), side="right") - 1
        ok &= (k >= 0) & (k < len(e) - 1)
        idx.append(np.clip(k, 0, len(e) - 2))
    flat = np.ravel_multi_index(idx, tuple(len(e) - 1 for e in edges))
    return np.where(ok, flat, -1)


def truth_containments(fields: np.ndarray, visited: np.ndarray) -> np.ndarray:
    """(n, n) boolean: ``U_i ⊆ U_j`` for the measured fields (on visited bins), i != j, U_i non-empty."""
    f = fields.reshape(fields.shape[0], -1)[:, visited.ravel()]
    nonempty = f.any(axis=1)
    out = ~(f[:, None, :] & ~f[None, :, :]).any(axis=2)
    out &= nonempty[:, None]
    np.fill_diagonal(out, False)
    return out


def field_kappa(fields: np.ndarray, occupancy: np.ndarray, visited: np.ndarray) -> np.ndarray:
    """(n, n) noise-free violation ratio of ``U_i ⊆ U_j`` for the measured fields, occupancy-weighted.

    ``κ⁰_ij = μ(U_i \\ U_j) / (μ(U_i) (1 - μ(U_j)))``: 0 for a containment, 1 for
    fields placed independently.  The dropout-corrected ratio estimates this
    from spikes (dropout note, Theorem D1).
    """
    v = visited.ravel()
    f = fields.reshape(fields.shape[0], -1)[:, v].astype(float)
    w = occupancy.ravel()[v].astype(float)
    w = w / w.sum()
    a = f @ w
    b = (f[:, None, :] * (1 - f[None, :, :])) @ w
    with np.errstate(invalid="ignore", divide="ignore"):
        k = b / (a[:, None] * (1 - a[None, :]))
    np.fill_diagonal(k, np.nan)
    return k


def dropout_containment(
    result: PlaceAnalysis,
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    reference: str = "activity",
    robust: bool | str = False,
    paired: bool = False,
    **test_params,
):
    """Dropout-aware pairwise containment test for an analysed session.

    Uses the same binary code as :func:`analyze_place_cells`.  Position is used
    only to mark each cell's *reference bins*, from which its dropout (one
    number per cell) is estimated; each lap is one group.  ``reference`` is
    ``"activity"`` (:func:`activity_reference`, default) or ``"field"`` (the
    rate-map place field).  ``robust=True`` uses the conservative correction
    for dropout that varies across the field (zones = spatial bins).  The
    report includes how dropout splits into skipped laps and within-lap misses.  Returns
    ``(table, report)``, where ``report`` compares the plain and the
    dropout-aware tests with the measured fields' pairwise containments.
    ``paired=True`` adds the exact lap-paired tests (:func:`neurocodes.dropout.paired_exact_test`,
    zones = spatial bins) to the report under keys starting with ``paired_``.
    """
    from .algebra import implied_by
    from .dropout import containment_test, dropout_profile, paired_exact_test, profile_asymmetry

    p = result.params
    cells = p["cells"]
    bins, seg = interval_bins(intervals, p["bin_size"], return_index=True)
    _, _, active = spike_code(spike_times, intervals, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
    pos = sample_at(pos_times, positions, bin_centers(bins))
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    has_pos = ~np.isnan(pos2).any(axis=1)
    if reference == "field":
        ref = field_reference(result.fields, result.maps.edges, pos)
    elif reference == "activity":
        ref = activity_reference(active[:, cells], pos, result.maps.edges)
    else:
        raise ValueError("reference must be 'activity' or 'field'")
    params = dict(max_ratio=p["max_ratio"], alpha=p["alpha"])
    params.update(test_params)
    zones = spatial_zone(pos, result.maps.edges)
    act, ref, grp, zones = active[has_pos][:, cells], ref[has_pos], seg[has_pos], zones[has_pos]
    table = containment_test(act, ref, groups=grp, zones=zones, robust=robust, **params)
    prof = dropout_profile(act, ref, grp, zones)
    asym, skew = profile_asymmetry(prof["eta_zone"])
    truth = truth_containments(result.fields, result.maps.visited)
    plain = np.zeros_like(truth)
    rel = [r.pm for r in result.relations]
    for i, j in zip(*np.nonzero(truth)):
        plain[i, j] = implied_by(PseudoMonomial((int(i),), (int(j),)), rel)
    n_true = int(truth.sum())

    def rate(m, base):
        return float((m & base).sum() / base.sum()) if base.sum() else float("nan")

    k0 = field_kappa(result.fields, result.maps.occupancy, result.maps.visited)
    off = ~np.eye(len(cells), dtype=bool) & np.isfinite(k0) & np.isfinite(table.kappa)
    report = dict(
        n_true_containments=n_true,
        plain_recall=rate(plain, truth),
        dropout_recall=rate(table.accepted, truth),
        dropout_certified_recall=rate(table.certified, truth),
        dropout_n_accepted=int(table.accepted.sum()),
        dropout_precision=rate(truth, table.accepted),
        # accepted pairs whose measured fields have kappa0 < max_ratio (what the test targets)
        dropout_precision_near=rate(k0 < table.params["max_ratio"], table.accepted),
        kappa_corr=float(np.corrcoef(k0[off], table.kappa[off])[0, 1]) if off.sum() > 2 else float("nan"),
        kappa_raw_corr=float(np.corrcoef(k0[off], table.kappa_raw[off])[0, 1]) if off.sum() > 2 else float("nan"),
        median_delta=float(np.nanmedian(np.diagonal(table.delta, 1))) if len(cells) > 1 else float("nan"),
        median_skip=float(np.nanmedian(prof["skip"])),
        median_eta=float(np.nanmedian(prof["eta"])),
        median_eta_min=float(np.nanmedian(prof["eta_min"])),
        median_eta_max=float(np.nanmedian(prof["eta_max"])),
        median_asymmetry=float(np.nanmedian(asym)),
        share_symmetric=float(np.mean(np.nan_to_num(asym, nan=np.inf) <= 0.05)),
        median_skew=float(np.nanmedian(skew)),
    )
    if paired:
        pt = paired_exact_test(act, ref, grp, max_ratio=params["max_ratio"], alpha=params["alpha"], zones=zones)
        cert = pt.certified()
        eye = np.eye(len(cells), dtype=bool)
        far = ~eye & (k0 >= params["max_ratio"]) & ~truth
        report.update(
            paired_n_certified=int(cert.sum()),
            paired_certified_recall=rate(cert, truth),
            paired_certified_precision=rate(truth, cert),
            paired_certified_precision_near=rate(k0 < params["max_ratio"], cert),
            # exact test of containment at level 0.05: share of measured containments it rejects
            # (should be <= 0.05 if the measured fields were the truth) and of far pairs (power)
            paired_falsified_true=rate(pt.violated(0.05), truth),
            paired_falsified_far=rate(pt.violated(0.05), far),
        )
    return table, report
