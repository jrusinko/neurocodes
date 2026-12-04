"""Simulated place cells with known receptive fields, for testing the pipeline."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class SimulatedSession:
    """A simulated recording: spike times per cell, position samples, the true field centres and widths, and laps."""

    spike_times: list[np.ndarray]
    times: np.ndarray  # position sample times
    positions: np.ndarray  # (T,) for 1-D, (T, 2) for 2-D
    centers: np.ndarray
    widths: np.ndarray
    laps: list[tuple[float, float]]


def simulate_linear_track(
    n_cells: int = 12,
    length: float = 1.6,
    n_laps: int = 40,
    speed: float = 0.4,
    dt: float = 0.02,
    peak_rate: float = 15.0,
    width: float = 0.08,
    noise_rate: float = 0.2,
    seed: int = 0,
    lap_dropout: float = 0.0,
    shared_dropout: float = 0.0,
    widths: np.ndarray | None = None,
    centers: np.ndarray | None = None,
) -> SimulatedSession:
    """Rat running back and forth on a track; Gaussian place fields; Poisson spikes.

    ``noise_rate`` (Hz) adds spikes anywhere, as from mis-sorted units or
    out-of-field firing: this is the noise the pipeline must tolerate.
    ``lap_dropout``: each cell independently skips its field on a lap with
    this probability (lap-to-lap variability).  ``shared_dropout``: all cells
    skip their fields together on a lap with this probability.  ``centers`` and
    ``widths`` override the random field layout.
    """
    rng = np.random.default_rng(seed)
    c_rand = np.sort(rng.uniform(0.1 * length, 0.9 * length, n_cells))
    w_rand = width * rng.uniform(0.7, 1.3, n_cells)
    centers = c_rand if centers is None else np.asarray(centers, dtype=float)
    widths = w_rand if widths is None else np.asarray(widths, dtype=float)
    lap_time = length / speed
    t_lap = np.arange(0, lap_time, dt)
    times, pos, laps = [], [], []
    t0 = 0.0
    for k in range(n_laps):
        x = speed * t_lap if k % 2 == 0 else length - speed * t_lap
        times.append(t0 + t_lap)
        pos.append(x)
        laps.append((t0, t0 + lap_time))
        t0 += lap_time + 1.0  # one second pause at the reward site, no position samples
    lap_of = np.concatenate([np.full(len(t_lap), k) for k in range(n_laps)])
    times, pos = np.concatenate(times), np.concatenate(pos)
    up = np.ones((n_laps, len(centers)), dtype=bool)
    if lap_dropout > 0 or shared_dropout > 0:  # draw only when used, so default sessions are unchanged
        up = rng.random((n_laps, len(centers))) >= lap_dropout
        up &= (rng.random(n_laps) >= shared_dropout)[:, None]
    spikes = []
    for ci, (c, w) in enumerate(zip(centers, widths)):
        gain = up[lap_of, ci]
        rate = gain * peak_rate * np.exp(-0.5 * ((pos - c) / w) ** 2) + noise_rate
        k = rng.poisson(rate * dt)
        st = np.repeat(times, k) + rng.uniform(0, dt, k.sum())
        spikes.append(np.sort(st))
    return SimulatedSession(spikes, times, pos, centers, widths, laps)


def simulate_open_field(
    n_cells: int = 8,
    size: float = 1.0,
    duration: float = 1200.0,
    dt: float = 0.02,
    peak_rate: float = 15.0,
    width: float = 0.12,
    noise_rate: float = 0.2,
    seed: int = 0,
    speed_scale: float = 10.0,
) -> SimulatedSession:
    """Random walk in a square box with 2-D Gaussian place fields.

    ``speed_scale`` sets the running speed: the mean speed is about
    ``0.13 * speed_scale`` box widths per second.  The default (10) is fast,
    about 1.3 box widths/s; ``speed_scale=2`` gives about 0.25 m/s in a 1 m box,
    typical of a rat or mouse foraging.
    """
    rng = np.random.default_rng(seed)
    centers = rng.uniform(0.15 * size, 0.85 * size, (n_cells, 2))
    widths = width * rng.uniform(0.7, 1.3, n_cells)
    times = np.arange(0, duration, dt)
    pos = np.empty((len(times), 2))
    p = np.array([size / 2, size / 2])
    v = np.zeros(2)
    for t in range(len(times)):
        v = 0.95 * v + rng.normal(0, 0.03, 2)
        p = p + v * dt * speed_scale
        for d in range(2):  # reflect off the walls
            if p[d] < 0 or p[d] > size:
                v[d] = -v[d]
                p[d] = np.clip(p[d], 0, size)
        pos[t] = p
    spikes = []
    for c, w in zip(centers, widths):
        d2 = ((pos - c) ** 2).sum(axis=1)
        rate = peak_rate * np.exp(-0.5 * d2 / w**2) + noise_rate
        k = rng.poisson(rate * dt)
        st = np.repeat(times, k) + rng.uniform(0, dt, k.sum())
        spikes.append(np.sort(st))
    return SimulatedSession(spikes, times, pos, centers, widths, [(0.0, duration)])
