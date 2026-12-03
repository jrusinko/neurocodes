"""Critical thresholds from spike timing alone (W3's Gaussian pass model) against the rate maps, on CA1.

W3 (Proposition 13) fits each cell's field from spike times within passes: a
centre (from differences of mean spike times between cells in the same lap)
and a crossing time tau_i (the spread of spike times within a lap).  For
Gaussian fields the critical threshold of a pair is then
``theta*_ij = exp(-(t_i - t_j)^2 / 2 (tau_i + tau_j)^2)``, with no position,
smoothing or binarisation.  This script compares it with ``theta*_ij`` of the
measured rate maps (``max_x min(lam_i, lam_j)`` of the normalised maps) for
pairs of single-field cells.

* DANDI 000044 (1.6 m track): each direction-run, 1-D maps on 5 cm bins.
* DANDI 001958 (W-track, ``--w-track``): each rat and route, pooled over the
  day's run epochs, 2-D maps on 4 cm bins.

Usage::

    python examples/ca1_pass_model.py --cache cache/ [--w-track cache1958/] [--out results/ca1_pass_model.json]
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes.data.dandi import list_assets
from neurocodes.data.nwb import load_session
from neurocodes.pipeline import analyze_place_cells
from neurocodes.predictions import _spearman
from neurocodes.threshold import GaussianPassModel, gaussian_pass_model, rate_map_values


def n_components(field: np.ndarray) -> int:
    """Connected components of a boolean field (neighbours along each axis)."""
    field = np.asarray(field, dtype=bool)
    seen = np.zeros_like(field)
    count = 0
    for start in zip(*np.nonzero(field)):
        if seen[start]:
            continue
        count += 1
        stack = [start]
        seen[start] = True
        while stack:
            p = stack.pop()
            for ax in range(field.ndim):
                for step in (-1, 1):
                    q = list(p)
                    q[ax] += step
                    q = tuple(q)
                    if 0 <= q[ax] < field.shape[ax] and field[q] and not seen[q]:
                        seen[q] = True
                        stack.append(q)
    return count


def robust_pass_time_scales(spike_times, intervals) -> np.ndarray:
    """Like :func:`neurocodes.threshold.pass_time_scales`, but from the interquartile range.

    Deviations of spike times from each pass's median are pooled over passes,
    and tau_i = IQR / 1.349 (the standard deviation for a Gaussian).  Spikes
    outside the field (false positives, firing at the track ends) inflate the
    standard deviation but hardly move the quartiles.
    """
    out = np.full(len(spike_times), np.nan)
    for i, st in enumerate(spike_times):
        st = np.asarray(st, dtype=float)
        devs = []
        for lo, hi in intervals:
            t = st[(st >= lo) & (st < hi)]
            if len(t) >= 3:
                devs.append(t - np.median(t))
        if devs:
            q1, q3 = np.percentile(np.concatenate(devs), [25, 75])
            out[i] = (q3 - q1) / 1.349
    return out


def compare(name, spikes, t, xy, laps, edges, min_passes: int = 10) -> dict | None:
    r = analyze_place_cells(spikes, t, xy, laps, edges)
    cells = r.params["cells"]
    if len(cells) < 2:
        return None
    single = [k for k in range(len(cells)) if n_components(r.fields[k]) == 1]
    V = rate_map_values(r.maps)
    G = gaussian_pass_model([spikes[cells[k]] for k in single], laps)
    keep = [a for a in range(len(single)) if np.isfinite(G.centers[a]) and G.n_passes[a] >= min_passes]
    pairs = [(a, b) for i, a in enumerate(keep) for b in keep[i + 1 :]]
    th_map = np.array([float(np.minimum(V[:, single[a]], V[:, single[b]]).max()) for a, b in pairs])
    th_model = np.array([G.type1_critical((a, b)) for a, b in pairs])
    rtau = robust_pass_time_scales([spikes[cells[k]] for k in single], laps)
    Gr = GaussianPassModel(G.centers, rtau, G.n_passes)
    th_robust = np.array([Gr.type1_critical((a, b)) for a, b in pairs])
    return dict(
        run=name,
        n_cells=len(cells),
        n_single=len(keep),
        n_laps=len(laps),
        tau=[float(G.tau[a]) for a in keep],
        theta_map=th_map.tolist(),
        theta_model=th_model.tolist(),
        tau_robust=[float(rtau[a]) for a in keep],
        theta_model_robust=th_robust.tolist(),
    )


def summary(rows: list[dict], model: str = "theta_model", tau: str = "tau") -> dict:
    a = np.concatenate([r["theta_map"] for r in rows])
    b = np.concatenate([r[model] for r in rows])
    if not len(a):
        return dict(n_pairs=0)
    hi = (a > 0.1) | (b > 0.1)  # pairs whose fields overlap at some useful threshold
    return dict(
        n_runs=len(rows),
        n_pairs=len(a),
        spearman=_spearman(a, b),
        pearson=float(np.corrcoef(a, b)[0, 1]),
        mean_diff=float(np.mean(b - a)),
        median_abs_diff=float(np.median(np.abs(b - a))),
        n_overlapping=int(hi.sum()),
        spearman_overlapping=_spearman(a[hi], b[hi]) if hi.sum() > 2 else float("nan"),
        median_abs_diff_overlapping=float(np.median(np.abs(b - a)[hi])) if hi.any() else float("nan"),
        tau_quartiles=np.percentile(np.concatenate([r[tau] for r in rows]), [25, 50, 75]).tolist(),
    )


def linear_track(cache: Path | None):
    for asset in list_assets("000044"):
        f = cache / (Path(asset.path).stem + ".pkl") if cache else None
        if f is not None and f.exists():
            with open(f, "rb") as fh:
                s = pickle.load(fh)  # noqa: S301 - our own cache
        else:
            s = load_session(asset.url)
        if not ("1.6m Linear Maze" in s.description and "trials" in s.intervals):
            continue
        t, x = s.position["linearized_position"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        spikes = [s.spike_times[i] for i in s.units_where("cell_type", "pyramidal cell")]
        tr = s.intervals["trials"]
        name = Path(asset.path).stem.split("_ses-")[1].split("_")[0]
        for d in sorted(tr["direction"].unique()):
            laps = [(u, v) for u, v, dd in zip(tr.start_time, tr.stop_time, tr.direction) if dd == d]
            yield f"{name} {d}", spikes, t, x, laps, edges


def w_track(cache: Path):
    from neurocodes.data.trajectories import grid_edges, trajectory_laps

    for f in sorted(cache.glob("sub-*.pkl")):
        with open(f, "rb") as fh:
            s = pickle.load(fh)  # noqa: S301 - our own cache
        t, xy = s.position["head_position"]
        edges = grid_edges(xy, 4.0)
        for route in sorted(s.intervals["trials"]["direction"].unique()):
            yield f"{f.stem[4:]} {route}", s.spike_times, t, xy, trajectory_laps(s, route), edges


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=None)
    ap.add_argument(
        "--w-track", type=Path, default=None, help="cache of DANDI 001958 sessions (see ca1_pooled_epochs.py)"
    )
    ap.add_argument("--out", type=Path, default=Path("results/ca1_pass_model.json"))
    a = ap.parse_args()
    out = {}
    sources = [("000044", linear_track(a.cache))]
    if a.w_track is not None:
        sources.append(("001958", w_track(a.w_track)))
    for key, runs in sources:
        rows = []
        for args in runs:
            row = compare(*args)
            if row is not None:
                rows.append(row)
                print(f"{row['run']}: {row['n_single']} single-field cells, {len(row['theta_map'])} pairs", flush=True)
        out[key] = dict(
            summary=summary(rows), summary_robust=summary(rows, "theta_model_robust", "tau_robust"), runs=rows
        )
        print(key, "SD tau", json.dumps(out[key]["summary"], indent=1), flush=True)
        print(key, "robust tau", json.dumps(out[key]["summary_robust"], indent=1), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
