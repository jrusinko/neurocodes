"""Controls for the lap-to-lap map drift on DANDI 000044 (see time_persistence_dandi_000044.py).

Two questions about the map-drift test of ``neurocodes.timepersist``:

1. *Is it only the first laps on the novel track?*  The test is repeated with
   the first 10 laps of each direction removed.
2. *Is it running speed?*  The laps are permuted only within strata of similar
   lap duration (laps sorted by duration, strata of 4).  This tests "laps with
   the same duration are exchangeable", so a drift that speed alone explains
   would no longer be significant.

Usage::

    python examples/time_persistence_controls_000044.py --cache cache044/ \
        --out docs/results/time_persistence_controls_000044.json
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes.data.dandi import list_assets
from neurocodes.timepersist import (
    LapHistograms,
    drift_slope,
    lap_histograms,
    map_distance,
    pairwise_distances,
    window_values,
)

BIN, WINDOW, SKIP, STRATUM = 0.05, 5, 10, 4


def histograms(s, direction):
    t, x = s.position["linearized_position"]
    x = np.asarray(x, dtype=float).ravel()
    tr = s.intervals["trials"]
    laps = [(a, b) for a, b, d in zip(tr.start_time, tr.stop_time, tr.direction) if d == direction]
    edges = np.linspace(0, float(np.nanmax(x)), int(round(float(np.nanmax(x)) / BIN)) + 1)
    pyr = s.units_where("cell_type", "pyramidal cell")
    h = lap_histograms([s.spike_times[i] for i in pyr], t, x, laps, edges)
    rate = h.counts.sum(0) / np.maximum(h.occupancy.sum(0), 1e-9)[:, None]
    keep = (h.counts.sum(axis=(0, 1)) >= 50) & (np.nanmax(rate, axis=0) >= 1.0)  # same cells as the main run
    return LapHistograms(h.occupancy, h.counts[:, :, keep], edges, laps), np.array([b - a for a, b in laps])


def slope(h, order):
    return drift_slope(pairwise_distances(window_values(h, WINDOW, order=order), map_distance))


def test(h, perms):
    s0 = slope(h, np.arange(h.n_laps))
    null = np.array([slope(h, o) for o in perms])
    return float(s0), float((1 + np.sum(null >= s0)) / (1 + len(null)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("results/time_persistence_controls_000044.json"))
    ap.add_argument("--n-perm", type=int, default=999)
    a = ap.parse_args()
    rng = np.random.default_rng(3)
    rows = []
    for asset in list_assets("000044"):
        f = a.cache / (Path(asset.path).stem + ".pkl")
        if not f.exists():
            continue
        with open(f, "rb") as fh:
            s = pickle.load(fh)  # noqa: S301 - our own cache
        tr = s.intervals.get("trials")
        if tr is None or "direction" not in tr:
            continue
        name = Path(asset.path).stem.split("_ses-")[1].split("_")[0]
        for d in ("in", "out"):
            h, dur = histograms(s, d)
            L = h.n_laps
            full = test(h, [rng.permutation(L) for _ in range(a.n_perm)])
            late = LapHistograms(h.occupancy[SKIP:], h.counts[SKIP:], h.edges, h.laps[SKIP:])
            skip = test(late, [rng.permutation(late.n_laps) for _ in range(a.n_perm)])
            strata = [np.argsort(dur, kind="stable")[k : k + STRATUM] for k in range(0, L, STRATUM)]
            perms = []
            for _ in range(a.n_perm):
                o = np.arange(L)
                for st in strata:
                    o[st] = rng.permutation(st)
                perms.append(o)
            strat = test(h, perms)
            rows.append(
                dict(
                    session=name,
                    direction=d,
                    n_laps=L,
                    slope=full[0],
                    p_all=full[1],
                    slope_late=skip[0],
                    p_without_first_10=skip[1],
                    p_duration_strata=strat[1],
                )
            )
            print(name, d, rows[-1], flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(
        json.dumps(dict(window_laps=WINDOW, skip_laps=SKIP, stratum=STRATUM, n_perm=a.n_perm, rows=rows), indent=1)
    )
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
