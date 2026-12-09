"""Spikes-only screens for place cells with several fields (W8, Lemma E7), checked against the rate maps.

Data: DANDI 000552 (Huszár et al. 2022), the recordings of
``embedding_dimension_dandi_000552.py``.  For every recording and running
direction it

1. builds the code of *all* place cells (no single-field filter) and counts each
   cell's fields on its rate map (position; the reference),
2. runs the strict link test :func:`neurocodes.dimension.multi_field_cells`
   (Lemma E7) and the graded score :func:`neurocodes.dimension.link_conductance`,
   both from spikes alone,
3. compares them with the rate-map count (flags, AUC of the score), and
4. reports the held-out dimension bound (Poisson held-out tests, alternating
   30 s blocks, as in the main example) with no filter, the position filter,
   the strict link test, and dropping the cells with the lowest 20, 35 or 50%
   of scores.

Usage::

    pip install -e ".[data,viz]"
    python examples/embedding_dimension_multifield_000552.py --cache DIR --workers 4
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from embedding_dimension_dandi_000552 import (
    RATIOS,
    SESSIONS,
    _runs,
    load,
    n_components,
    running_intervals,
)

from neurocodes import NeuralCode
from neurocodes.binarize import bin_centers, sample_at
from neurocodes.dimension import (
    dimension_lower_bound,
    estimate_complex,
    link_conductance,
    multi_field_cells,
    split_code,
)
from neurocodes.pipeline import DEFAULTS, select_place_cells, spike_code
from neurocodes.place import place_fields, rate_maps

DROP = (0.2, 0.35, 0.5)


def code_with_field_counts(spikes, t, pos, intervals, edges):
    p = DEFAULTS
    bins, counts, active = spike_code(spikes, intervals, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
    x = sample_at(t, pos, bin_centers(bins))
    has = ~np.isnan(x[:, None] if x.ndim == 1 else x).any(axis=1)
    maps = rate_maps(counts, x, p["bin_size"], edges, smooth_bins=p["spatial_smooth_bins"])
    fields = place_fields(maps, threshold=p["field_threshold"], min_peak_rate=p["min_peak_rate"])
    cells = select_place_cells(maps, fields, min_info=p["min_info"], min_peak_rate=p["min_peak_rate"])
    return active[has][:, cells], np.array([n_components(fields[c]) for c in cells])


def recordings(path, cache):
    s = load(path, cache)
    pyr = s.units_where("putative_cell_type", "Pyramidal Cell")
    spikes = [s.spike_times[i] for i in pyr]
    for name, (t, pos) in s.position.items():
        env = name.split("_", 1)[1]
        if name.startswith("SpatialSeries") and env.startswith("openField"):
            ext = np.nanmax(pos, 0) - np.nanmin(pos, 0)
            iv, _, _ = running_intervals(t, pos, 0.05 * float(ext.max()))
            edges = [np.linspace(np.nanmin(pos[:, d]), np.nanmax(pos[:, d]) + 1e-9, 21) for d in range(2)]
            yield "open field", "", code_with_field_counts(spikes, t, pos, iv, edges)
        elif name.startswith("Linearized") and env.startswith("linear"):
            length = float(np.nanmax(pos))
            _, tt, v = running_intervals(t, pos, 0.05 * length)
            for sign, label in ((1, "+"), (-1, "-")):
                iv = _runs(tt, sign * v[:, 0] > 0.05 * length, 0.5)
                yield (
                    "linear track",
                    label,
                    code_with_field_counts(spikes, t, pos, iv, [np.linspace(0, length + 1e-9, 41)]),
                )


def held_out(A):
    if A.shape[1] < 3:
        return [0] * len(RATIOS)
    search, hold = split_code(A, gap=20, block=600)
    return [r.bound for r in dimension_lower_bound(search, RATIOS, holdout=hold)]


def auc_low(pos, neg):
    """P(score of a several-field cell < score of a one-field cell), ties counted half."""
    if len(pos) == 0 or len(neg) == 0:
        return None
    pos, neg = np.asarray(pos)[:, None], np.asarray(neg)[None, :]
    return float(np.mean((pos < neg) + 0.5 * (pos == neg)))


def analyse(item):
    session, kind, direction, A, ncomp = item
    A = A.astype(bool)
    several = ncomp > 1
    row = dict(session=session, kind=kind, direction=direction, n_cells=int(A.shape[1]), n_several=int(several.sum()))
    if A.shape[1] < 10:
        return row
    est = estimate_complex(NeuralCode.from_binary_matrix(A), 0.3, 1e-3, max_size=3)
    flags = multi_field_cells(est)
    flagged = np.zeros(A.shape[1], bool)
    flagged[list(flags)] = True
    score = np.array([link_conductance(A, i)[0] for i in range(A.shape[1])])
    row.update(
        strict_flagged=int(flagged.sum()),
        strict_flagged_several=int((flagged & several).sum()),
        score=[round(float(x), 4) for x in score],
        several=[bool(x) for x in several],
        auc=auc_low(score[several], score[~several]),
        bounds=dict(none=held_out(A), position=held_out(A[:, ~several]), strict=held_out(A[:, ~flagged])),
    )
    for q in DROP:
        row["bounds"][f"drop_lowest_{int(q * 100)}pct"] = held_out(A[:, score > np.quantile(score, q)])
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out", default="results/embedding_dimension_multifield_000552.json")
    ap.add_argument("--figure", default="docs/figures/embedding_dimension/link_scores_000552.png")
    args = ap.parse_args()
    items = []
    for path in SESSIONS:
        for kind, direction, (A, ncomp) in recordings(path, args.cache):
            items.append((Path(path).name.split("_ses-")[1], kind, direction, A, ncomp))
    with ProcessPoolExecutor(args.workers) as ex:
        rows = list(ex.map(analyse, items))
    for r in rows:
        if "bounds" in r:
            print(
                r["session"],
                r["kind"],
                r["direction"],
                "cells",
                r["n_cells"],
                "several",
                r["n_several"],
                "strict flags",
                r["strict_flagged"],
                f"({r['strict_flagged_several']} several)",
                "AUC",
                None if r["auc"] is None else round(r["auc"], 2),
                r["bounds"],
                flush=True,
            )
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(dict(rows=rows), indent=1))
    from neurocodes.viz import _plt, plot_link_scores

    shown = [
        (
            f"{r['session']} {'track ' + r['direction'] if r['kind'] == 'linear track' else 'open field'}",
            r["score"],
            r["several"],
        )
        for r in rows
        if "score" in r and r["n_cells"] >= 40
    ]
    plt = _plt()
    fig, ax = plt.subplots(figsize=(7, 0.45 * len(shown) + 1.4))
    plot_link_scores(shown, ax=ax)
    Path(args.figure).parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(args.figure, dpi=150)


if __name__ == "__main__":
    main()
