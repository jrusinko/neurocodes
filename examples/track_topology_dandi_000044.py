"""Pictures of the map CA1 builds of a linear track: nerve, barcodes, layout, reconstruction.

Data: DANDI 000044 (CA1, rats running laps on a novel 1.6 m track; see
``place_cells_dandi_000044.py``).  For each session and running direction the
script runs :func:`neurocodes.topology.track_topology` and draws
:func:`neurocodes.viz.plot_track_topology`:

(a) measured place fields with cover multiplicity and dropout along the track;
(b) pairs of cells whose co-firing beats a circular-shift null, as arcs;
(c) a layout of the co-firing nerve (Laplacian eigenmap), cells shaded by their
    true field peak;
(d) the population manifold (Isomap of time-bin population vectors);
(e) the barcode of the co-firing nerve with the shuffle threshold;
(f) the barcode of the field nerve across field thresholds (W3);
(g) position read off the manifold (arc length) vs the true position;
(h) the same on single laps.

Everything in (b)-(e), (g), (h) comes from spikes alone; position only shades
and grades.  Co-firing is scored by the lap-restricted lift, which is unchanged
by independent dropout (see the module docstring of ``neurocodes.topology``).

``--pooled`` also analyses both directions together on the *unfolded* track
(position on inbound laps, 3.2 m minus position on outbound laps), which is the
right ground truth for directional place cells: is the map of a run back and
forth a line, or a loop?

Usage::

    pip install -e ".[data,viz]"
    python examples/track_topology_dandi_000044.py --all --pooled --cache cache044/ \
        --figures docs/figures/topology --out docs/results/track_topology_000044.json
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes.data.dandi import list_assets
from neurocodes.data.nwb import load_session
from neurocodes.topology import track_topology

DANDISET = "000044"
DEFAULT = "sub-Achilles/sub-Achilles_ses-Achilles-10252013_behavior+ecephys.nwb"
LENGTH = 1.6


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


def unfolded(t: np.ndarray, x: np.ndarray, trials, length: float = LENGTH) -> np.ndarray:
    """Position on the unfolded track: x on inbound laps, 2·length − x on outbound laps, NaN between laps."""
    u = np.full(len(t), np.nan)
    for a, b, d in zip(trials.start_time, trials.stop_time, trials.direction):
        m = (t >= a) & (t <= b)
        if d in ("in", "out"):
            u[m] = x[m] if d == "in" else 2 * length - x[m]
    return u


def figure(tt, path: Path, title: str):
    from neurocodes import viz

    plt = viz._plt()
    fig = viz.plot_track_topology(tt, suptitle=title)
    fig.savefig(path, dpi=110, bbox_inches="tight")
    plt.close(fig)


def run(asset, cache, figdir: Path, pooled: bool, shuffles: int) -> list[dict]:
    s = session(asset, cache)
    if "linearized_position" not in s.position or "trials" not in s.intervals:
        print(f"skip {asset.path}: no linearised position or laps")
        return []
    t, x = s.position["linearized_position"]
    trials = s.intervals["trials"]
    if "direction" not in trials:
        return []
    pyr = s.units_where("cell_type", "pyramidal cell")
    spikes = [s.spike_times[i] for i in pyr]
    labels = [int(s.unit_ids[i]) for i in pyr]
    name = Path(asset.path).stem.split("_ses-")[1].split("_")[0]
    rows = []
    runs = [(d, x, np.linspace(0, LENGTH, 33), trials.direction == d) for d in sorted(trials.direction.unique())]
    if pooled:
        both = trials.direction.isin(["in", "out"]).to_numpy()
        runs.append(("both", unfolded(t, x, trials[both]), np.linspace(0, 2 * LENGTH, 65), both))
    for direction, pos, edges, keep in runs:
        laps = list(zip(trials.start_time[keep], trials.stop_time[keep]))
        try:
            tt = track_topology(
                spikes, t, pos, laps, edges, labels=labels, name=f"{name} {direction}", n_shuffles=shuffles
            )
        except ValueError as err:
            print(f"{name} {direction}: skipped ({err})")
            continue
        if tt.stats["n_cells"] < 4:
            continue
        rows.append(dict(session=name, direction=direction, **tt.stats))
        what = (
            "both directions, unfolded track (0 to 1.6 m inbound, 1.6 to 3.2 m outbound)"
            if direction == "both"
            else f"{direction}bound laps"
        )
        title = f"CA1 map of a 1.6 m track: {name}, {what}; {tt.stats['n_cells']} place cells, {len(laps)} laps"
        figure(tt, figdir / f"{name}_{direction}.png", title)
        s_ = tt.stats
        print(
            f"{name} {direction:>4}: {s_['n_cells']} cells | layout |rho| {s_['layout_rho']:.2f} "
            f"(null {s_['layout_rho_null_mean']:.2f}) | manifold |rho| {s_['manifold_rho']:.2f}, "
            f"error {100 * s_['manifold_median_error_m']:.0f} cm | H1 {s_['h1_longest']:.2f} "
            f"(null95 {s_['h1_longest_null_95']:.2f}) | AUC lift {s_['auc_lift_present']:.2f} / all laps "
            f"{s_['auc_lift_all']:.2f} / Jaccard {s_['auc_jaccard']:.2f}"
        )
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true", help="every session with a linearised track")
    ap.add_argument("--pooled", action="store_true", help="also both directions on the unfolded track")
    ap.add_argument("--shuffles", type=int, default=20)
    ap.add_argument("--cache", type=Path, default=None)
    ap.add_argument("--figures", type=Path, default=Path("results/track_topology"))
    ap.add_argument("--out", type=Path, default=Path("results/track_topology/summary.json"))
    a = ap.parse_args()
    a.figures.mkdir(parents=True, exist_ok=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    assets = list_assets(DANDISET)
    if not a.all:
        assets = [x for x in assets if x.path == DEFAULT]
    rows = []
    for asset in assets:
        rows += run(asset, a.cache, a.figures, a.pooled, a.shuffles)
        a.out.write_text(json.dumps(rows, indent=1, default=float))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
