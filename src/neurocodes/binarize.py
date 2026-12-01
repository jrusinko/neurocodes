"""Turn spike times into binary activity, restricted to the times that matter.

The 2022 pipeline binned an entire session on a 1-second grid and called a
neuron active if it fired a single spike.  Two things go wrong with that:
most bins fall in gaps where the stimulus is absent, and one stray spike is
enough to add a codeword.  Here bins are laid only inside chosen intervals
(laps, trials, stimulus presentations), and activity can require several
spikes or a firing rate above each neuron's own baseline.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np


def interval_bins(intervals: Sequence[tuple[float, float]], bin_size: float, return_index: bool = False):
    """Edges of consecutive bins inside each (start, stop) interval.

    Returns an array of shape (n_bins, 2) of [left, right) edges.  A partial
    bin at the end of an interval is dropped so all bins have equal width.
    With ``return_index`` also returns which interval each bin belongs to.
    """
    rows, idx = [], []
    for k_int, (start, stop) in enumerate(intervals):
        k = int(np.floor((stop - start) / bin_size + 1e-9))
        left = start + bin_size * np.arange(k)
        rows.append(np.column_stack([left, left + bin_size]))
        idx.append(np.full(k, k_int))
    bins = np.vstack(rows) if rows else np.empty((0, 2))
    if return_index:
        return bins, (np.concatenate(idx) if idx else np.empty(0, dtype=int))
    return bins


def count_spikes(spike_times: Sequence[np.ndarray], bins: np.ndarray) -> np.ndarray:
    """Spike counts, shape (n_bins, n_neurons), for bins given as [left, right) rows."""
    bins = np.asarray(bins, dtype=float)
    out = np.zeros((len(bins), len(spike_times)), dtype=np.int32)
    for j, st in enumerate(spike_times):
        st = np.sort(np.asarray(st, dtype=float))
        out[:, j] = np.searchsorted(st, bins[:, 1], side="left") - np.searchsorted(st, bins[:, 0], side="left")
    return out


def binarize(
    counts: np.ndarray,
    min_spikes: int = 1,
    rate_factor: float | None = None,
) -> np.ndarray:
    """Decide which neurons are active in each bin.

    Parameters
    ----------
    counts:
        (n_bins, n_neurons) spike counts.
    min_spikes:
        A neuron is active only with at least this many spikes in the bin.
    rate_factor:
        If given, additionally require the count to exceed ``rate_factor``
        times the neuron's mean count per bin (its baseline), so that
        high-rate neurons are not active in every bin.
    """
    counts = np.asarray(counts)
    active = counts >= min_spikes
    if rate_factor is not None:
        baseline = counts.mean(axis=0, keepdims=True)
        active &= counts > rate_factor * baseline
    return active


def smoothed_rates(counts: np.ndarray, bin_size: float, sigma: float, segment: np.ndarray | None = None) -> np.ndarray:
    """Firing rates (Hz) from binned counts, smoothed with a Gaussian of width ``sigma`` seconds.

    Smoothing is done separately inside each segment (e.g. each lap, given by
    ``segment``, one label per bin as returned by ``interval_bins``), so
    activity does not leak across gaps.
    """
    counts = np.asarray(counts, dtype=float)
    segment = np.zeros(len(counts), dtype=int) if segment is None else np.asarray(segment)
    if sigma <= 0:
        return counts / bin_size
    r = max(1, int(np.ceil(3 * sigma / bin_size)))
    k = np.exp(-0.5 * (np.arange(-r, r + 1) * bin_size / sigma) ** 2)
    out = np.empty_like(counts)
    for seg in np.unique(segment):
        rows = np.flatnonzero(segment == seg)
        block = counts[rows]
        # normalise by the kernel mass that falls inside the segment (edge correction)
        # full convolution, then keep the centred part (np.convolve's "same"
        # mode returns the longer input's length, wrong for short segments)
        m = len(rows)
        norm = np.convolve(np.ones(m), k)[r : r + m]
        for j in range(block.shape[1]):
            out[rows, j] = np.convolve(block[:, j], k)[r : r + m] / norm
    return out / bin_size


def binarize_rates(
    rates: np.ndarray, fraction: float = 0.3, peak_percentile: float = 99.0, min_peak: float = 0.0
) -> np.ndarray:
    """Active when a neuron's smoothed rate is at least ``fraction`` of its own peak rate.

    The peak is the ``peak_percentile`` percentile of that neuron's smoothed
    rate over the analysed bins, so no stimulus or position information is
    used.  This is the time-domain analogue of defining a place field as the
    region where the rate exceeds a fraction of the peak, and an isolated
    stray spike, smeared by the kernel, stays below the threshold.
    """
    rates = np.asarray(rates, dtype=float)
    peak = np.percentile(rates, peak_percentile, axis=0)
    active = rates >= fraction * peak[None, :]
    active &= peak[None, :] > max(min_peak, 0.0)
    return active


def bin_centers(bins: np.ndarray) -> np.ndarray:
    bins = np.asarray(bins)
    return bins.mean(axis=1)


def sample_at(times: np.ndarray, values: np.ndarray, query: np.ndarray) -> np.ndarray:
    """Linear interpolation of a (possibly multi-column) time series; NaN outside its range."""
    times = np.asarray(times, dtype=float)
    values = np.asarray(values, dtype=float)
    if values.ndim == 1:
        out = np.interp(query, times, values, left=np.nan, right=np.nan)
        # do not interpolate across NaN samples
        nan_mask = np.interp(query, times, np.isnan(values).astype(float), left=1, right=1) > 0
        out[nan_mask] = np.nan
        filled = np.where(np.isnan(values), 0.0, values)
        out[~nan_mask] = np.interp(query[~nan_mask], times, filled)
        return out
    return np.column_stack([sample_at(times, values[:, k], query) for k in range(values.shape[1])])
