"""Reproduce place-cell receptive-field structure from a real CA1 recording.

Data: DANDI 000044 (Huszár et al., Buzsáki lab; also CRCNS hc-11): silicon-probe
recordings from CA1 while rats ran laps on a novel 1.6 m linear track.  The
units table labels pyramidal cells and interneurons, and the position and laps
(with running direction) are included.

For each running direction the script

1. measures the place fields from spikes + position (the ground truth),
2. infers RF relations from spikes alone (no position) with the
   noise-tolerant statistical canonical form,
3. compares the two and tests the agreement against circularly shifted spikes,
4. writes figures and a JSON summary to ``results/``.

Usage::

    pip install -e ".[data,viz]"
    python examples/place_cells_dandi_000044.py            # default session (Buddy)
    python examples/place_cells_dandi_000044.py --all      # every linear-track session

Only the units, position and interval tables are streamed (a few MB).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from neurocodes.data.dandi import list_assets
from neurocodes.data.nwb import load_session
from neurocodes.pipeline import analyze_place_cells, shuffle_test

DANDISET = "000044"
DEFAULT = "sub-Buddy/sub-Buddy_ses-Buddy-06272013_behavior+ecephys.nwb"


def run(asset_path: str, url: str, out: Path, n_shuffles: int, plots: bool) -> list[dict]:
    s = load_session(url)
    if "linearized_position" not in s.position or "trials" not in s.intervals:
        print(f"skip {asset_path}: no linearized position or laps")
        return []
    t, x = s.position["linearized_position"]
    trials = s.intervals["trials"]
    if "direction" not in trials:
        print(f"skip {asset_path}: laps have no running direction")
        return []
    length = float(np.nanmax(x))
    edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]  # 5 cm bins
    pyr = s.units_where("cell_type", "pyramidal cell")
    spikes = [s.spike_times[i] for i in pyr]
    labels = [int(s.unit_ids[i]) for i in pyr]
    session = Path(asset_path).stem
    rows = []
    for direction in sorted(trials["direction"].unique()):
        laps = [(a, b) for a, b, d in zip(trials.start_time, trials.stop_time, trials.direction) if d == direction]
        r = analyze_place_cells(spikes, t, x, laps, edges, labels=labels)
        if len(r.labels) < 2:
            continue
        shuffle_test(r, spikes, t, x, laps, n_shuffles=n_shuffles)
        summary = dict(session=session, direction=direction, n_laps=len(laps), **r.summary())
        summary["relations"] = [
            dict(relation=q.describe(r.labels), observed=q.observed, expected=round(q.expected, 2), p=q.p_value)
            for q in r.relations
        ]
        rows.append(summary)
        print(
            f"{session} {direction:>4}: {summary['n_cells']} place cells, {len(laps)} laps | "
            f"recall {summary['relations_recall']:.2f} (null {summary['null_recall_mean']:.2f}, "
            f"p<={summary['p_recall']:.3f}) | "
            f"precision {summary['relations_precision']:.2f} (null {summary['null_precision_mean']:.2f}) | "
            f"type-1 recall {summary.get('relations_type1_recall', float('nan')):.2f}"
        )
        if plots:
            from neurocodes import viz

            plt = viz._plt()
            fig, axes = plt.subplots(
                1, 2, figsize=(13, 0.32 * len(r.labels) + 2.2), gridspec_kw=dict(width_ratios=[1.3, 1])
            )
            viz.plot_fields_1d(r, axes[0])
            viz.plot_pairwise_relations(r, axes[1])
            fig.tight_layout()
            fig.savefig(out / f"{session}_{direction}_fields.png", dpi=150)
            plt.close(fig)
            fig, ax = plt.subplots(figsize=(5.5, 2.8))
            viz.plot_null(r, ax)
            fig.tight_layout()
            fig.savefig(out / f"{session}_{direction}_null.png", dpi=150)
            plt.close(fig)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true", help="run every session in the dandiset")
    ap.add_argument("--shuffles", type=int, default=200)
    ap.add_argument("--out", default="results/dandi_000044")
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    assets = list_assets(DANDISET)
    if not a.all:
        assets = [x for x in assets if x.path == DEFAULT]
    rows = []
    for asset in assets:
        rows += run(asset.path, asset.url, out, a.shuffles, not a.no_plots)
        (out / "summary.json").write_text(json.dumps(rows, indent=1, default=float))  # keep partial results
    print(f"wrote {out / 'summary.json'}")


if __name__ == "__main__":
    main()
