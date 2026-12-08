"""Ring or horseshoe? How well the co-firing complex tells them apart on simulated head-direction cells.

Four models (:func:`neurocodes.ring_gap.simulate_gap`): a ring; a ring the head never turns through over a gap
of 10°-180° (``stimulus_gap``); an arc code whose cells tile an interval (``neural_arc``); cells tuned to
cumulative rotation (``helix``).  Each is run with 10, 20 or 40 cells, 10 or 30 minutes, von Mises
concentration 4 or 8 (fields about 90° or 65° wide at the 30% level), and no dropout or 50% bin-level dropout
(each cell silent in half of the 1 s blocks).  For each run: whether the co-firing complex has one loop at two
or more neighbouring thresholds (the survey's rule (a), without the shuffle null), Theorem G's prediction from
the measured fields, and for the ring and the helix the winding statistic.

    OMP_NUM_THREADS=1 python examples/data_survey_hd_gap_simulations.py --workers 4
"""

from __future__ import annotations

import argparse
import itertools
import json
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

GAPS = (10, 20, 30, 45, 60, 90, 120, 180)
MODELS = [("ring", 0)] + [("stimulus_gap", g) for g in GAPS] + [("neural_arc", g) for g in (0, 30, 90)] + [("helix", 0)]
CELLS = (10, 20, 40)
DURATIONS = (600.0, 1800.0)
KAPPAS = (4.0, 8.0)
DROPOUTS = (0.0, 0.5)


def one(job) -> dict:
    (model, gap), n, dur, kappa, drop, rep = job
    from neurocodes.ring import RING_DEFAULTS, RING_RATIOS, betti_curve, ring_code, tuning
    from neurocodes.ring_gap import field_straddles, loop_detected, simulate_gap, winding_analysis

    seed = zlib.crc32(repr((model, gap, n, dur, kappa, drop, rep)).encode())  # deterministic across processes
    rec = simulate_gap(model, gap, n_cells=n, duration=dur, kappa=kappa, dropout=drop, seed=seed)
    p = dict(RING_DEFAULTS)
    code = ring_code(rec, p)
    tun = tuning(code, p)
    A = code.active
    alive = A.any(axis=0)
    curve = betti_curve(A[:, alive], RING_RATIOS)
    width = tun.fields.sum(1) * 360.0 / p["n_angle_bins"]
    pred = None
    if model == "stimulus_gap":
        c = 2 * np.pi - np.radians(gap) / 2
        pred = bool(field_straddles(tun.fields, c, np.radians(gap)).any())
    elif model in ("neural_arc", "helix"):
        pred = False
    elif model == "ring":
        pred = True
    row = dict(model=model, gap_deg=gap, n_cells=n, duration=dur, kappa=kappa, dropout=drop, rep=rep, seed=seed,
               loop=loop_detected(curve), predicted_loop=pred, betti="".join(str(r["b1"]) for r in curve),
               b0="".join(str(r["b0"]) for r in curve), field_width_median_deg=float(np.median(width)))  # fmt: skip
    if model in ("ring", "helix"):
        unw = np.interp(code.bins.mean(axis=1), rec.times, rec.meta["unwrapped"])
        w = winding_analysis(code, np.arange(n), n_boot=100, seed=seed, unwrapped=unw)
        row["winding"] = {k: v for k, v in w.items() if not k.startswith("per_cell")}
    return row


def summarise(rows: list[dict]) -> list[dict]:
    out = []
    keys = sorted({(r["model"], r["gap_deg"], r["n_cells"], r["duration"], r["kappa"], r["dropout"]) for r in rows})
    for k in keys:
        g = [r for r in rows if (r["model"], r["gap_deg"], r["n_cells"], r["duration"], r["kappa"], r["dropout"]) == k]
        s = dict(model=k[0], gap_deg=k[1], n_cells=k[2], duration=k[3], kappa=k[4], dropout=k[5], reps=len(g),
                 loop=sum(r["loop"] for r in g), predicted=sum(bool(r["predicted_loop"]) for r in g),
                 field_width_median_deg=float(np.median([r["field_width_median_deg"] for r in g])))  # fmt: skip
        if "winding" in g[0]:
            s["winding_ci_above_zero"] = sum(
                r["winding"]["difference_ci95"] is not None and r["winding"]["difference_ci95"][0] > 0 for r in g
            )
        out.append(s)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="docs/results/data_survey_hd_gap_simulations.json")
    ap.add_argument("--rows", default="results/hd_gap_simulations_rows.json")
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    jobs = list(itertools.product(MODELS, CELLS, DURATIONS, KAPPAS, DROPOUTS, range(a.reps)))
    print(f"{len(jobs)} runs", flush=True)
    rows = []
    with ProcessPoolExecutor(a.workers) as ex:
        for k, r in enumerate(ex.map(one, jobs, chunksize=4)):
            rows.append(r)
            if (k + 1) % 100 == 0:
                print(f"{k + 1}/{len(jobs)}", flush=True)
    Path(a.rows).parent.mkdir(parents=True, exist_ok=True)
    Path(a.rows).write_text(json.dumps(rows))
    summary = dict(models=[list(m) for m in MODELS], cells=list(CELLS), durations=list(DURATIONS),
                   kappas=list(KAPPAS), dropouts=list(DROPOUTS), reps=a.reps,
                   rule="loop = beta (1,1) at >= 2 neighbouring thresholds r in 0.1..0.9 (no shuffle null)",
                   table=summarise(rows))  # fmt: skip
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(summary, indent=1) + "\n")
    print("done", flush=True)


if __name__ == "__main__":
    main()
