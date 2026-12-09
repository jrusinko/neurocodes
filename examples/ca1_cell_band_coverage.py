"""Coverage of the per-cell lap-bootstrap bands on a simulated track (W6 check for ``cell_bands``).

Six cells on a 1.6 m track with peak rates 20, 15, 10, 5, 2.5 and 8 Hz; cell 2
has a second field of the same height (a tied peak, where W3's normalised band
is known to under-cover, Theorem 9).  For each simulated session the script
computes the bands and checks whether the true normalised maps lie inside them
for every cell at once (simultaneous coverage, nominal 0.90):

* ``cell_rel``, ``cell_norm``, ``cell_hybrid``: :func:`neurocodes.predictions.cell_bands`;
* ``cell_norm_untied``: the normalised per-cell band, checked on the five untied cells only;
* ``global_rel``, ``global_norm``: W3's :func:`neurocodes.threshold.bootstrap_band`.

With ``--relations`` it checks :func:`neurocodes.predictions.relation_bands`
instead.  The error that matters there is a *false certificate*: a relation
certified in the canonical form at a threshold where its true margin is <= 0.
``false_certificate_rate`` is the share of sessions with at least one (nominal
at most 0.10).

Usage::

    python examples/ca1_cell_band_coverage.py [--laps 40 150] [--reps 200] [--out results/ca1_cell_band_coverage.json]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from neurocodes.place import rate_maps
from neurocodes.predictions import _clipped_margins, _containment_g, _pair_theta_star, cell_bands, relation_bands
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


def many_cells(n: int, seed: int = 1):
    """Rate function for ``n`` cells with random centres, widths 6-12 cm, peaks 2-20 Hz; every fifth cell
    gets a second field of the same height (tied peaks)."""
    rng = np.random.default_rng(seed)
    c = rng.uniform(0.1, 1.5, n)
    w = rng.uniform(0.06, 0.12, n)
    pk = rng.uniform(2, 20, n)
    c2 = rng.uniform(0.1, 1.5, n)
    tied = np.arange(n) % 5 == 0

    def f(pos):
        lam = pk * np.exp(-0.5 * ((pos[:, None] - c) / w) ** 2) + 0.3
        lam[:, tied] += pk[tied] * np.exp(-0.5 * ((pos[:, None] - c2[tied]) / w[tied]) ** 2)
        return lam

    return f


def relation_coverage(laps: int, reps: int, n_boot: int, n_cells: int = 0) -> dict:
    """Simultaneous coverage of :func:`relation_bands` and its widths against ``cell_bands``."""
    edges = [np.linspace(0, LENGTH, 33)]
    tt = np.arange(0, LENGTH / SPEED, BIN) + BIN / 2
    pos = np.concatenate([SPEED * tt if k % 2 == 0 else LENGTH - SPEED * tt for k in range(laps)])
    seg = np.repeat(np.arange(laps), len(tt))
    lam = many_cells(n_cells) if n_cells else rates
    mu = lam(pos) * BIN
    pop = rate_maps(mu, pos, BIN, edges, 1.0)
    truth = pop.rates.reshape(mu.shape[1], -1).T[pop.visited.ravel()]
    truth = truth / truth.max(axis=0)
    hits = false_any = 0
    n_cert = []
    w_rel, w_cell = [], []
    for r in range(reps):
        cnt = np.random.default_rng(9000 + r).poisson(mu)
        rb = relation_bands(cnt, pos, BIN, edges, seg, n_boot=n_boot, seed=r)
        t1, t2 = _clipped_margins(
            _pair_theta_star(truth, rb.pairs), _containment_g(truth, rb.ordered, rb.thetas), rb.thetas
        )
        ok1 = (np.abs(rb.c1 - t1) <= rb.eps1[:, None] + 1e-12).all()
        ok2 = (np.abs(rb.c2 - t2) <= rb.eps2[:, None] + 1e-12).all()
        hits += bool(ok1 and ok2)
        # the error that matters: a relation certified at a threshold where its true margin is <= 0
        false_any += bool((rb.certified1() & (t1 <= 0)).any() or (rb.certified2() & (t2 <= 0)).any())
        n_cert.append([int(rb.certified1().any(axis=1).sum()), int(rb.certified2().any(axis=1).sum())])
        cb = cell_bands(cnt, pos, BIN, edges, seg, n_boot=n_boot, seed=r)
        w_rel.append(rb.eps1)
        w_cell.append([max(cb.eps[i], cb.eps[j]) for i, j in rb.pairs])
    return dict(
        laps=laps,
        reps=reps,
        n_boot=n_boot,
        n_cells=mu.shape[1],
        all_margins_inside_band=hits / reps,  # stronger than needed: also counts relations never certified
        false_certificate_rate=false_any / reps,
        mean_certified_type1_type2=np.mean(n_cert, axis=0).tolist(),
        true_in_type1_type2=[int((t1 > 0).any(axis=1).sum()), int((t2 > 0).any(axis=1).sum())],
        median_eps_type1_relation=float(np.median(w_rel)),
        median_eps_type1_cell_rel=float(np.median(w_cell)),
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--laps", type=int, nargs="+", default=[40, 150])
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--boot", type=int, default=60)
    ap.add_argument("--relations", action="store_true", help="check relation_bands instead")
    ap.add_argument("--cells", type=int, default=0, help="with --relations: this many random cells instead of six")
    ap.add_argument("--out", type=Path, default=Path("results/ca1_cell_band_coverage.json"))
    a = ap.parse_args()
    if a.relations:
        out = [relation_coverage(k, a.reps, a.boot, a.cells) for k in a.laps]
    else:
        out = [coverage(k, a.reps, a.boot) for k in a.laps]
    for o in out:
        print(json.dumps(o))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
