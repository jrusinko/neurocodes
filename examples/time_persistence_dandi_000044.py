"""Does the CA1 code of a novel track change from lap to lap?  Time-persistent homology and relations.

Data: DANDI 000044 (CA1, rats running laps on a novel 1.6 m linear track; the
sessions with a lap table, five sessions in four rats).  For each session and
running direction the script

1. bins spikes and occupancy lap by lap (5 cm bins) and groups the laps, in
   time order, into windows of 5 laps (:mod:`neurocodes.timepersist`);
2. tests whether windows further apart in time differ more than windows close
   in time, with laps permuted as the null (exact if laps are exchangeable):
   normalised-map distance, Jaccard distance of the code's Type-1 edges at
   theta = 0.3, how fragmented the edges' presence runs are, and the mean
   shift of field centres;
3. computes the time zigzag barcodes (H0, H1) at theta = 0.2, 0.3, 0.5, the
   learning (cumulative) filtration, and the presence runs of degree-2
   canonical-form relations and of codewords;
4. writes a JSON summary and figures.

Cells: pyramidal cells with at least 50 spikes in that direction's laps and a
pooled rate-map peak of at least 1 Hz.

Usage::

    pip install -e ".[data,viz]"
    python examples/time_persistence_dandi_000044.py --cache cache044/ \
        --out docs/results/time_persistence_000044.json --figures docs/figures/time-persistence
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes.data.dandi import list_assets
from neurocodes.data.nwb import load_session
from neurocodes.timepersist import (
    LapHistograms,
    betti,
    centre_slopes,
    drift_slope,
    drift_test,
    edge_fragmentation,
    field_centres,
    lap_histograms,
    lap_permutation_test,
    pairwise_distances,
    presence_runs,
    time_persistence,
    window_code,
    window_complexes,
    window_values,
)

DANDISET = "000044"
BIN = 0.05
WINDOW = 5
THETAS = (0.2, 0.3, 0.5)
THETA = 0.3


def session(asset, cache: Path | None):
    f = cache / (Path(asset.path).stem + ".pkl") if cache else None
    if f is not None and f.exists():
        with open(f, "rb") as fh:
            return pickle.load(fh)  # noqa: S301 - our own cache
    s = load_session(asset.url)
    if f is not None:
        cache.mkdir(parents=True, exist_ok=True)
        with open(f, "wb") as fh:
            pickle.dump(s, fh)
    return s


def bars_summary(bars, T):
    out = {}
    for d in (0, 1):
        b = [x for x in bars if x.dim == d]
        out[f"H{d}"] = dict(
            n=len(b),
            full_length=sum(1 for x in b if x.start == 0 and x.end == T - 1),
            mean_length_windows=float(np.mean([x.length + 1 for x in b])) if b else 0.0,
            bars=[[x.start, x.end] for x in b],
        )
    return out


def runs_summary(runs, T):
    if not runs:
        return dict(n=0)
    n_runs = np.array([len(r) for r in runs.values()])
    full = sum(1 for r in runs.values() if r == [(0, T - 1)])
    return dict(n=len(runs), all_windows=int(full), mean_runs=float(n_runs.mean()), one_run=float(np.mean(n_runs == 1)))


def analyse(s, name, direction, n_perm, figures: Path | None):
    t, x = s.position["linearized_position"]
    x = np.asarray(x, dtype=float).ravel()
    tr = s.intervals["trials"]
    laps = [(a, b) for a, b, d in zip(tr.start_time, tr.stop_time, tr.direction) if d == direction]
    length = float(np.nanmax(x))
    edges = np.linspace(0, length, int(round(length / BIN)) + 1)
    pyr = s.units_where("cell_type", "pyramidal cell")
    h = lap_histograms([s.spike_times[i] for i in pyr], t, x, laps, edges)
    occ = h.occupancy.sum(0)
    rate = h.counts.sum(0) / np.maximum(occ, 1e-9)[:, None]
    keep = (h.counts.sum(axis=(0, 1)) >= 50) & (np.nanmax(rate, axis=0) >= 1.0)
    h = LapHistograms(h.occupancy, h.counts[:, :, keep], edges, laps)
    labels = [int(s.unit_ids[pyr[j]]) for j in np.flatnonzero(keep)]
    # running direction: sign of the mean displacement over a lap
    ok = ~np.isnan(x)
    disp = []
    for a, b in laps:
        xi = x[ok & (t >= a) & (t <= b)]
        if len(xi) > 1:
            disp.append(xi[-1] - xi[0])
    sign = 1.0 if np.nanmean(disp) > 0 else -1.0
    lap_dur = np.array([b - a for a, b in laps])
    vs = window_values(h, WINDOW)
    T = len(vs)
    print(f"{name} {direction}: {len(laps)} laps, {h.n_cells} cells, {T} windows", flush=True)

    drift = drift_test(h, WINDOW, "map", n_perm=n_perm, seed=1)

    def order_stats(v):
        cx = window_complexes(v, THETA, max_size=2)
        D = pairwise_distances(cx, lambda a, b: _edge_dist(a, b))
        slopes = centre_slopes(field_centres(v))
        return [drift_slope(D), edge_fragmentation(cx), sign * np.nanmean(slopes)]

    pt = lap_permutation_test(
        h, order_stats, WINDOW, n_perm=n_perm, seed=2, alternative=["greater", "less", "two-sided"]
    )
    tp = time_persistence(vs, THETAS)
    codes = [window_code(v, THETA) for v in vs]
    com = field_centres(vs)
    slopes = centre_slopes(com) * sign * BIN * 100 / WINDOW  # cm per lap, + = with running direction
    row = dict(
        session=name,
        direction=direction,
        n_laps=len(laps),
        n_cells=int(h.n_cells),
        cells=labels,
        n_windows=T,
        window_laps=WINDOW,
        lap_duration_slope_s_per_lap=float(np.polyfit(np.arange(len(lap_dur)), lap_dur, 1)[0]),
        lap_duration_median_s=float(np.median(lap_dur)),
        p_map=drift.p_value,
        map_slope=drift.statistic,
        curve=drift.curve.tolist(),
        null_median=np.nanmedian(drift.null_curves, axis=0).tolist(),
        null_lo=drift.null_band(0.95)[0].tolist(),
        null_hi=drift.null_band(0.95)[1].tolist(),
        distances=drift.distances.round(4).tolist(),
        p_edges=float(pt.p_value[0]),
        edge_slope=float(pt.statistic[0]),
        p_fragmentation=float(pt.p_value[1]),
        fragmentation=float(pt.statistic[1]),
        fragmentation_null_median=float(np.nanmedian(pt.null[:, 1])),
        p_centre_shift=float(pt.p_value[2]),
        centre_shift_bins_per_window=float(pt.statistic[2]),
        centre_shift_cm_per_lap_median=float(np.nanmedian(slopes)),
        centre_shift_fraction_backward=float(np.nanmean(slopes[~np.isnan(slopes)] < 0)),
        n_perm=n_perm,
        zigzag={str(th): bars_summary(tp.zigzag[th], T) for th in THETAS},
        cumulative={str(th): bars_summary(tp.cumulative[th], T) for th in THETAS},
        betti_per_window={str(th): [[betti(K, 0), betti(K, 1)] for K in tp.complexes[th]] for th in THETAS},
        edges_per_window={str(th): [sum(1 for e in K if len(e) == 2) for K in tp.complexes[th]] for th in THETAS},
        edge_runs={str(th): runs_summary(tp.edge_runs[th], T) for th in THETAS},
        relation_runs={str(th): runs_summary(tp.relation_runs[th], T) for th in THETAS},
        codeword_runs=runs_summary(presence_runs(codes), T),
        codewords_per_window=[len(c) for c in codes],
    )
    if figures is not None:
        from neurocodes import viz

        plt = viz._plt()
        fig = viz.plot_time_persistence(
            tp,
            drift,
            theta=THETA,
            centres=(edges[:-1] + edges[1:]) / 2,
            window=WINDOW,
            suptitle=f"DANDI 000044 {name}, {direction}bound laps: does the code change from lap to lap?",
        )
        figures.mkdir(parents=True, exist_ok=True)
        fig.savefig(figures / f"{name}_{direction}.png", dpi=110, bbox_inches="tight")
        plt.close(fig)
    return row


def _edge_dist(a, b):
    A = {s for s in a if len(s) == 2}
    B = {s for s in b if len(s) == 2}
    U = A | B
    return 0.0 if not U else 1.0 - len(A & B) / len(U)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cache", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("results/time_persistence_000044.json"))
    ap.add_argument("--figures", type=Path, default=None)
    ap.add_argument("--n-perm", type=int, default=199)
    ap.add_argument("--only", default=None, help="substring of a session name")
    a = ap.parse_args()
    rows = []
    for asset in list_assets(DANDISET):
        if not asset.path.endswith(".nwb") or (a.only and a.only not in asset.path):
            continue
        s = session(asset, a.cache)
        tr = s.intervals.get("trials")
        if tr is None or "direction" not in tr or "linearized_position" not in s.position:
            print(f"skip {asset.path}: no lap table with directions")
            continue
        name = Path(asset.path).stem.split("_ses-")[1].split("_")[0]
        for d in ("in", "out"):
            rows.append(analyse(s, name, d, a.n_perm, a.figures))
            r = rows[-1]
            print(
                f"  p_map={r['p_map']:.3f} p_edges={r['p_edges']:.3f} p_frag={r['p_fragmentation']:.3f} "
                f"p_centre={r['p_centre_shift']:.3f} shift={r['centre_shift_cm_per_lap_median']:+.2f} cm/lap",
                flush=True,
            )
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out = dict(dataset="DANDI 000044", window_laps=WINDOW, theta=THETA, thetas=THETAS, bin_m=BIN, rows=rows)
    a.out.write_text(json.dumps(out, indent=1))
    if a.figures is not None and rows:
        from neurocodes import viz

        fig = viz.plot_drift_summary(rows)
        fig.savefig(a.figures / "drift_summary.png", dpi=130, bbox_inches="tight")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
