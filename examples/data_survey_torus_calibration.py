"""How often does the report's ``shape`` section recover a torus that is there by construction?

Simulated grid modules (``neurocodes.report.openfield.simulate_grid_module``: hexagonal rate maps,
phases uniform on the unit cell, Poisson spikes, a 1.5 m box, 30 min) are coded and passed to
``barcode`` exactly as the report does (default pipeline parameters: 50 ms bins, 0.2 s smoothing,
active at 0.3 of peak; ``estimate_complex(max_size=4)``, alpha 1e-3).  For each number of cells and
seed the Betti numbers at each threshold r are recorded.  The output is the reference for reading the
real-data runs on Gardner et al. 2022 (``docs/surveys/grid-torus.md``).

    python examples/data_survey_torus_calibration.py --out docs/results/data_survey_torus_calibration.json
"""

from __future__ import annotations

import argparse
import json
import time

import numpy as np

from neurocodes.pipeline import DEFAULTS, spike_code
from neurocodes.report.openfield import TORUS, barcode, simulate_grid_module


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", default="40:8,60:4,80:2", help="n_cells:seeds,...")
    ap.add_argument("--ratios", default="0.2,0.3,0.4,0.5,0.6")
    ap.add_argument("--duration", type=float, default=1800.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ratios = [float(r) for r in a.ratios.split(",")]
    p = DEFAULTS
    rows = []
    for item in a.cells.split(","):
        n, seeds = (int(v) for v in item.split(":"))
        for seed in range(seeds):
            t0 = time.time()
            rec = simulate_grid_module(n_cells=n, duration=a.duration, seed=seed)
            _, _, act = spike_code(rec.spikes, rec.running, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
            bc = barcode(act, ratios, p["alpha"])
            rows.append(
                dict(
                    n_cells=n,
                    seed=seed,
                    mean_active_per_bin=round(float(act.sum(1).mean()), 2),
                    betti=[b["betti"] for b in bc],
                    undetermined=[b["undetermined"] for b in bc],
                    seconds=round(time.time() - t0, 1),
                )
            )
            print(n, seed, [tuple(b) for b in rows[-1]["betti"]], f"{rows[-1]['seconds']} s", flush=True)
    summary = {}
    for n in sorted({r["n_cells"] for r in rows}):
        rs = [r for r in rows if r["n_cells"] == n]
        summary[str(n)] = dict(
            runs=len(rs),
            torus_at_each_r=[sum(tuple(r["betti"][j]) == TORUS for r in rs) for j in range(len(ratios))],
            torus_at_some_r=sum(any(tuple(b) == TORUS for b in r["betti"]) for r in rs),
        )
    out = dict(
        what="Betti numbers of the estimated complex on simulated grid modules (torus by construction)",
        ratios=ratios,
        duration_s=a.duration,
        pipeline=dict(
            bin_size=p["bin_size"],
            smooth_sigma=p["smooth_sigma"],
            active_fraction=p["active_fraction"],
            alpha=p["alpha"],
            max_size=4,
        ),  # fmt: skip
        simulation=dict(spacing=0.5, box=1.5, peak_rate=15.0, gain=1.0, base_rate=0.2, speed=0.2),
        rows=rows,
        summary=summary,
    )
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(summary))


if __name__ == "__main__":
    np.seterr(all="ignore")
    main()
