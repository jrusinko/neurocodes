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

from .algebra import approximate_canonical_form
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
