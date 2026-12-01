"""Place fields from position tracking: the ground truth for place-cell codes.

For place cells we can measure the receptive fields directly: the rate map of
each neuron over the environment, thresholded, *is* its receptive field
``U_i``.  The code of that cover (one codeword per location) is what the
neural-ideal machinery should recover from spikes alone, so it serves as a
ground truth for checking the pipeline.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from .code import NeuralCode


@dataclass
class RateMaps:
    """Occupancy-normalised firing-rate maps.

    ``rates`` has shape (n_neurons, *grid) in Hz; ``occupancy`` is seconds
    spent in each spatial bin; ``edges`` holds bin edges per dimension.
    """

    rates: np.ndarray
    occupancy: np.ndarray
    edges: list[np.ndarray]

    @property
    def visited(self) -> np.ndarray:
        return self.occupancy > 0

    @property
    def ndim(self) -> int:
        return len(self.edges)


def _smooth(a: np.ndarray, sigma_bins: float) -> np.ndarray:
    """Separable Gaussian smoothing with a truncated kernel (no SciPy needed)."""
    if not sigma_bins:
        return a
    r = int(np.ceil(3 * sigma_bins))
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma_bins) ** 2)
    k /= k.sum()
    out = a.astype(float)
    for ax in range(a.ndim):
        out = np.apply_along_axis(lambda v: np.convolve(v, k, mode="same"), ax, out)
    return out


def rate_maps(
    spike_counts: np.ndarray,
    positions: np.ndarray,
    bin_duration: float | np.ndarray,
    edges: Sequence[np.ndarray],
    smooth_bins: float = 1.0,
) -> RateMaps:
    """Rate maps from binned spikes and the position in each time bin.

    Parameters
    ----------
    spike_counts:
        (n_time_bins, n_neurons) counts.
    positions:
        (n_time_bins,) or (n_time_bins, d) position at each time bin; rows with
        NaN are ignored.
    bin_duration:
        Seconds per time bin.
    edges:
        One array of spatial bin edges per dimension.
    smooth_bins:
        Gaussian smoothing width in spatial bins (applied to spike and
        occupancy maps separately, the usual convention).
    """
    pos = np.asarray(positions, dtype=float)
    if pos.ndim == 1:
        pos = pos[:, None]
    ok = ~np.isnan(pos).any(axis=1)
    pos, counts = pos[ok], np.asarray(spike_counts)[ok]
    dur = np.broadcast_to(np.asarray(bin_duration, dtype=float), ok.shape)[ok]
    edges = [np.asarray(e, dtype=float) for e in edges]
    occ, _ = np.histogramdd(pos, bins=edges, weights=dur)
    rates = []
    occ_s = _smooth(occ, smooth_bins)
    for j in range(counts.shape[1]):
        spk, _ = np.histogramdd(pos, bins=edges, weights=counts[:, j])
        spk_s = _smooth(spk, smooth_bins)
        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(occ > 0, spk_s / occ_s, np.nan)
        rates.append(r)
    return RateMaps(np.array(rates), occ, edges)


def spatial_information(maps: RateMaps) -> np.ndarray:
    """Skaggs spatial information (bits per spike) for each neuron."""
    p = maps.occupancy / maps.occupancy.sum()
    out = []
    for r in maps.rates:
        r = np.nan_to_num(r)
        mean = (p * r).sum()
        if mean <= 0:
            out.append(0.0)
            continue
        ratio = r / mean
        with np.errstate(divide="ignore", invalid="ignore"):
            term = np.where(ratio > 0, p * ratio * np.log2(ratio), 0.0)
        out.append(float(term.sum()))
    return np.array(out)


def place_fields(
    maps: RateMaps,
    threshold: float = 0.2,
    min_peak_rate: float = 1.0,
    min_bins: int = 3,
) -> np.ndarray:
    """Receptive fields as boolean masks over the spatial grid.

    A neuron's field is the set of visited bins where its rate is at least
    ``threshold`` times its peak.  Neurons with peak rate below
    ``min_peak_rate`` Hz, or whose field covers fewer than ``min_bins`` bins,
    get an empty field.  Fields may have several components.
    """
    fields = np.zeros(maps.rates.shape, dtype=bool)
    for j, r in enumerate(maps.rates):
        peak = np.nanmax(r) if np.isfinite(r).any() else 0
        if peak < min_peak_rate:
            continue
        f = np.nan_to_num(r) >= threshold * peak
        f &= maps.visited
        if f.sum() >= min_bins:
            fields[j] = f
    return fields


def field_code(fields: np.ndarray, visited: np.ndarray, labels=None) -> NeuralCode:
    """The code of a cover: one codeword per visited spatial bin, weighted by occupancy count."""
    n = fields.shape[0]
    flat = fields.reshape(n, visited.size).T[visited.ravel()]
    return NeuralCode.from_binary_matrix(flat, labels=labels)


def field_overlap(fields: np.ndarray) -> np.ndarray:
    """(n, n) matrix of how many spatial bins two fields share."""
    f = fields.reshape(fields.shape[0], -1).astype(int)
    return f @ f.T
