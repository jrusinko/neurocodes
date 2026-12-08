"""Dropout-aware containment test (workstream W2): simulations and DANDI 000044.

Compares the plain relation test with the dropout-aware containment test of
:mod:`neurocodes.dropout` on pairwise containments ``U_i ⊆ U_j`` of place
fields.

1. Simulated place cells with lap-to-lap dropout (independent or shared
   across cells): recall of the true containments, precision, and how well the
   corrected ratio tracks the fields' noise-free ratio.
2. The CA1 sessions of DANDI 000044 (same selection as
   ``place_cells_dandi_000044.py``).

Usage::

    python examples/dropout_containment.py --sim            # about a minute
    python examples/dropout_containment.py --dandi          # streams 5 sessions
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from neurocodes.pipeline import analyze_place_cells, dropout_containment
from neurocodes.simulate import simulate_linear_track

KEYS = [
    "n_true_containments",
    "plain_recall",
    "dropout_recall",
    "dropout_certified_recall",
    "dropout_precision",
    "dropout_precision_near",
    "kappa_corr",
    "kappa_raw_corr",
    "median_delta",
    "median_skip",
    "median_eta",
    "median_eta_min",
    "median_eta_max",
    "median_asymmetry",
    "share_symmetric",
    "median_skew",
]


def simulations(n_seeds: int = 5) -> list[dict]:
    rows = []
    for lap, shared in [(0.0, 0.0), (0.15, 0.0), (0.3, 0.0), (0.5, 0.0), (0.0, 0.3), (0.3, 0.3)]:
        for conditional, robust in ((True, False), (False, False), (True, True), (True, "edge"), (True, "auto")):
            reps = []
            for seed in range(n_seeds):
                s = simulate_linear_track(
                    n_cells=12, n_laps=60, seed=seed, lap_dropout=lap, shared_dropout=shared, noise_rate=0.25
                )
                edges = [np.linspace(0, 1.6, 33)]
                for d in (0, 1):
                    laps = s.laps[d::2]
                    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, edges)
                    _, rep = dropout_containment(
                        r,
                        s.spike_times,
                        s.times,
                        s.positions,
                        laps,
                        conditional=conditional,
                        robust=robust,
                        paired=robust == "auto",
                    )
                    reps.append(rep)
            row = dict(lap_dropout=lap, shared_dropout=shared, conditional=conditional, robust=robust)
            keys = KEYS + [k for k in reps[0] if k.startswith("paired_")]
            row.update({k: float(np.nanmean([x[k] for x in reps])) for k in keys})
            rows.append(row)
            print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in row.items()})
    return rows


def dandi() -> list[dict]:
    from neurocodes.data.dandi import list_assets
    from neurocodes.data.nwb import load_session

    rows = []
    for asset in list_assets("000044"):
        s = load_session(asset.url)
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
        for direction in sorted(trials["direction"].unique()):
            laps = [(a, b) for a, b, d in zip(trials.start_time, trials.stop_time, trials.direction) if d == direction]
            r = analyze_place_cells(spikes, t, x, laps, edges)
            if len(r.labels) < 2:
                continue
            modes = [("activity", False), ("field", False)] + [("activity", m) for m in (True, "edge", "auto")]
            for ref, robust in modes:
                paired = ref == "activity" and robust == "auto"  # exact paired tests once per run
                table, rep = dropout_containment(r, spikes, t, x, laps, reference=ref, robust=robust, paired=paired)
                row = dict(session=Path(asset.path).stem.split("_ses-")[1].split("_")[0], direction=direction)
                row.update(reference=ref, robust=robust, n_cells=len(r.labels), n_laps=len(laps), **rep)
                rows.append(row)
                print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in row.items()})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim", action="store_true")
    ap.add_argument("--dandi", action="store_true")
    ap.add_argument("--out", default="results/dropout")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.sim:
        (out / "simulations.json").write_text(json.dumps(simulations(), indent=1))
    if a.dandi:
        (out / "dandi_000044.json").write_text(json.dumps(dandi(), indent=1))


if __name__ == "__main__":
    main()
