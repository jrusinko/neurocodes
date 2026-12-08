"""Coverage of the per-cell lap-bootstrap bands on a simulated track (W6 check for ``cell_bands``).

Six cells on a 1.6 m track with peak rates 20, 15, 10, 5, 2.5 and 8 Hz; cell 2
has a second field of the same height (a tied peak, where W3's normalised band
is known to under-cover, Theorem 9).  For each simulated session the script
computes the bands and checks whether the true normalised maps lie inside them
for every cell at once (simultaneous coverage, nominal 0.90):

* ``cell_rel``, ``cell_norm``, ``cell_hybrid``: :func:`neurocodes.predictions.cell_bands`;
* ``cell_norm_untied``: the normalised per-cell band, checked on the five untied cells only;
* ``global_rel``, ``global_norm``: W3's :func:`neurocodes.threshold.bootstrap_band`.

Usage::

    python examples/ca1_cell_band_coverage.py [--laps 40 150] [--reps 200] [--out results/ca1_cell_band_coverage.json]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from neurocodes.place import rate_maps
from neurocodes.predictions import cell_bands
from neurocodes.threshold import bootstrap_band

LENGTH, SPEED, BIN = 1.6, 0.4, 0.05
CENTRES = np.array([0.2, 0.5, 0.8, 1.1, 1.4, 0.35])
WIDTHS = np.array([0.08, 0.1, 0.09, 0.1, 0.08, 0.12])
PEAKS = np.array([20, 15, 10, 5, 2.5, 8.0])
TIED = 2


def rates(pos: np.ndarray) -> np.ndarray:
    lam = PEAKS * np.exp(-0.5 * ((pos[:, None] - CENTRES) / WIDTHS) ** 2) + 0.3
    lam[:, TIED] += 10 * np.exp(-0.5 * ((pos - 1.3) / 0.08) ** 2)
    return lam


def coverage(laps: int, reps: int, n_boot: int) -> dict:
    edges = [np.linspace(0, LENGTH, 33)]
    tt = np.arange(0, LENGTH / SPEED, BIN) + BIN / 2
    pos = np.concatenate([SPEED * tt if k % 2 == 0 else LENGTH - SPEED * tt for k in range(laps)])
    seg = np.repeat(np.arange(laps), len(tt))
    mu = rates(pos) * BIN
    pop = rate_maps(mu, pos, BIN, edges, 1.0)
    truth = pop.rates.reshape(len(CENTRES), -1).T[pop.visited.ravel()]
    truth = truth / truth.max(axis=0)
    keys = ("cell_rel", "cell_norm", "cell_norm_untied", "cell_hybrid", "global_rel", "global_norm")
    hits = dict.fromkeys(keys, 0)
    eps = {k: [] for k in keys}
    hybrid_normalized = []
    for r in range(reps):
        cnt = np.random.default_rng(9000 + r).poisson(mu)
        err = None
        for m, key in (("relative", "cell_rel"), ("normalized", "cell_norm"), ("hybrid", "cell_hybrid")):
            cb = cell_bands(cnt, pos, BIN, edges, seg, n_boot=n_boot, seed=r, method=m)
            err = np.abs(cb.values - truth).max(axis=0)
            hits[key] += bool((err <= cb.eps).all())
            eps[key].append(cb.eps)
            if m == "normalized":
                hits["cell_norm_untied"] += bool(np.delete(err <= cb.eps, TIED).all())
                eps["cell_norm_untied"].append(cb.eps)
            if m == "hybrid":
                hybrid_normalized.append(cb.use_normalized)
        for m, key in (("relative", "global_rel"), ("normalized", "global_norm")):
            gb = bootstrap_band(cnt, pos, BIN, edges, seg, n_boot=n_boot, seed=r, method=m)
            hits[key] += bool(err.max() <= gb.eps)
            eps[key].append(np.full(len(CENTRES), gb.eps))
    return dict(
        laps=laps,
        reps=reps,
        n_boot=n_boot,
        coverage={k: hits[k] / reps for k in keys},
        mean_eps={k: np.mean(eps[k], axis=0).round(3).tolist() for k in keys},
        hybrid_normalized_rate=np.mean(hybrid_normalized, axis=0).round(3).tolist(),
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--laps", type=int, nargs="+", default=[40, 150])
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--boot", type=int, default=60)
    ap.add_argument("--out", type=Path, default=Path("results/ca1_cell_band_coverage.json"))
    a = ap.parse_args()
    out = [coverage(k, a.reps, a.boot) for k in a.laps]
    for o in out:
        print(json.dumps(o))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
