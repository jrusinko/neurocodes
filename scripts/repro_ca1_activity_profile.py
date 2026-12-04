#!/usr/bin/env python3
"""Reproduce the CA1 "boundary layer" numbers of docs/results-ca1-predictions.md (first pass, section 3).

The page quotes, pooled over cells of the 1.6 m sessions of DANDI 000044 (30% fields,
original Poisson test): P(active) 0.36 inside the field, 0.14 one 5 cm bin outside,
0.06 three bins out and 0.02 at 30-40 cm. examples/ca1_theory_predictions.py does not
print these, so this script recomputes them with neurocodes.predictions.activity_by_distance
on the same cells and laps (same session loop and analysis call as the example).

    python scripts/repro_ca1_activity_profile.py --cache cache044 --out results/repro/ca1_activity_profile.json

Reproduction tooling (ARCH); it changes no analysis.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import ca1_theory_predictions as ex  # noqa: E402

from neurocodes.pipeline import analyze_place_cells  # noqa: E402
from neurocodes.predictions import track_data  # noqa: E402


def profile_counts(data, max_dist=10):
    """hits and totals per distance bin (the sums inside activity_by_distance)."""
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
    return hits, tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default=None)
    ap.add_argument("--out", default="results/repro/ca1_activity_profile.json")
    ap.add_argument("--relation-test", default="poisson")
    a = ap.parse_args()
    cache = Path(a.cache) if a.cache else None
    runs = []
    H = {}
    for asset in ex.list_assets(ex.DANDISET):
        s = ex.get_session(asset, cache)
        if "linearized_position" not in s.position or "trials" not in s.intervals:
            continue
        trials = s.intervals["trials"]
        if "direction" not in trials:
            continue
        t, x = s.position["linearized_position"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        pyr = s.units_where("cell_type", "pyramidal cell")
        spikes = [s.spike_times[i] for i in pyr]
        labels = [int(s.unit_ids[i]) for i in pyr]
        track = ex.track_name(s.description)
        for direction in sorted(trials["direction"].unique()):
            laps = [(u, v) for u, v, d in zip(trials.start_time, trials.stop_time, trials.direction) if d == direction]
            name = f"{Path(asset.path).stem.split('_ses-')[1].split('_')[0]} {direction}"
            r = analyze_place_cells(spikes, t, x, laps, edges, labels=labels, relation_test=a.relation_test)
            if len(r.labels) < 2:
                continue
            data = track_data(r, spikes, t, x, laps)
            hits, tot = profile_counts(data)
            runs.append(dict(run=name, track=track, n_cells=len(r.labels), p_active=(hits / tot).tolist()))
            h, tt = H.setdefault(track, (np.zeros_like(hits), np.zeros_like(tot)))
            h += hits
            tt += tot
            print(f"{name:>22} [{track}] " + " ".join(f"{v:.3f}" for v in hits / tot), flush=True)
    pooled = {k: (h / tt).tolist() for k, (h, tt) in H.items()}
    for k, v in pooled.items():
        print(f"pooled over bins, {k}: " + " ".join(f"{u:.3f}" for u in v))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    unit = "5 cm spatial bins; entry 0 = inside the field; entry 10 = 10 or more"
    out = dict(runs=runs, pooled_over_bins=pooled, distance_unit=unit)
    Path(a.out).write_text(json.dumps(out, indent=1))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
