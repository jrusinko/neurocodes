"""Threshold sweep and persistent canonical form on a simulated linear track.

Run: python examples/threshold_sweep_simulated.py

Prints (1) the persistent canonical form of the rate maps (relations with the
threshold intervals on which they are in the canonical form), (2) the Type-1
persistence diagram, and (3) for each disjoint pair, the critical threshold
from the rate maps next to the spike-only estimate at several time scales.
"""

import numpy as np

from neurocodes.binarize import bin_centers, count_spikes, interval_bins, sample_at
from neurocodes.place import rate_maps
from neurocodes.simulate import simulate_linear_track
from neurocodes.threshold import (
    bootstrap_band,
    multiscale_spike_sweep,
    rate_map_values,
    threshold_sweep,
    type1_persistence,
)

sim = simulate_linear_track(n_cells=8, n_laps=40, seed=3)
bins, seg = interval_bins(sim.laps, 0.05, return_index=True)
counts = count_spikes(sim.spike_times, bins)
pos = sample_at(sim.times, sim.positions, bin_centers(bins))
maps = rate_maps(counts, pos, 0.05, [np.linspace(0, 1.6, 33)])
V = rate_map_values(maps)

sweep = threshold_sweep(V, max_degree=2, theta_min=0.05)
print("Persistent canonical form of the rate maps (degree <= 2), longest first:")
for row in sweep.summary(min_persistence=0.05)[:15]:
    print(f"  type {row['type']}  {row['relation']:<28} bars {row['bars']}")

band = bootstrap_band(counts, pos, 0.05, [np.linspace(0, 1.6, 33)], seg, n_boot=100)
cert = band.certified(sweep)
print(f"\nLap-bootstrap band (90%): eps = {band.eps:.3f}; certified relations: {len(cert)} of {len(sweep.bars)}")
for pm, iv in cert[:8]:
    print(f"  {pm.describe():<28} certified for theta in {[(round(a, 2), round(b, 2)) for a, b in iv]}")

print("\nType-1 persistence (thresholds decrease from 1):")
for p in type1_persistence(V, max_dim=1):
    tag = " (essential)" if p.essential else ""
    print(f"  H{p.dim}: born {p.birth:.3f}, dies {p.death:.3f}{tag}")

thetas = np.round(np.arange(0.1, 0.91, 0.05), 2)
scales = [(0.05, 0.1), (0.05, 0.2), (0.1, 0.3)]
spk = multiscale_spike_sweep(sim.spike_times, sim.laps, thetas, scales, max_degree=2)
crit = sweep.type1_critical()
print("\nDisjoint pairs: theta* from rate maps vs spike-only onset at (bin, sigma) =", scales)
for s, t in sorted(crit.items(), key=lambda kv: kv[1]):
    if len(s) == 2 and t < 0.6:
        onsets = [spk[sc].type1_onset(s) for sc in scales]
        print(f"  cells {sorted(s)}: theta* = {t:.2f}; spikes: " + ", ".join(f"{o:.2f}" for o in onsets))
