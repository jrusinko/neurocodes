"""Figure for the certified-band comparison on CA1 (W6): certified disjoint pairs per run, by band.

Reads the outputs of ``ca1_certified_bands.py`` (one file per dataset, or the
merged file) and draws, for every direction-run or route, the number of pairs
certified disjoint by W3's global bands, the per-cell band and the
per-relation band, with the number of those the calibrated spike test also
accepts.  Ground truth here is the certified relation of the measured fields.

Usage::

    python examples/ca1_certified_bands_figure.py results/ca1_relation_bands_000044.json \
        results/ca1_relation_bands_001958_all.json --out docs/figures/ca1/certified_pairs.png
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("inputs", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, default=Path("docs/figures/ca1/certified_pairs.png"))
    a = ap.parse_args()
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    runs = []
    for f in a.inputs:
        for key, v in json.loads(f.read_text()).items():
            for r in v["runs"]:
                verd = {b: np.array(x["1"] if "1" in x else x[1]) for b, x in r["verdicts"].items()}
                acc = np.asarray(r.get("spike_type1", np.zeros(len(verd["relation"]))), bool)
                runs.append((f"{key} {r['run']} ({r['n_laps']} laps)", verd, acc, len(verd["relation"])))
    bands = [
        ("global_rel", "global band (W3, relative)", "#bbbbbb"),
        ("cell_rel", "per-cell band", "#6a9fd4"),
        ("relation", "per-relation band", "#1f4e8c"),
    ]
    fig, ax = plt.subplots(figsize=(9, 0.32 * len(runs) + 1.6))
    y = np.arange(len(runs))
    h = 0.26
    for k, (b, lab, col) in enumerate(bands):
        n_in = np.array([(v[b] == "in").sum() / n for _, v, _, n in runs])
        ax.barh(y + (k - 1) * h, n_in, h, color=col, label=lab)
    both = np.array([((v["relation"] == "in") & acc).sum() / n for _, v, acc, n in runs])
    ax.scatter(
        both,
        y + h,
        marker="|",
        color="#d95f02",
        s=80,
        zorder=3,
        label="per-relation certified and accepted by the calibrated spike test",
    )
    ax.set_yticks(y, [r[0] for r in runs], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("share of cell pairs certified disjoint (fields of the measured rate maps, 90% lap bootstrap)")
    ax.legend(fontsize=7, loc="lower right")
    ax.set_title(
        "CA1: pairs of place fields certified disjoint, by band (no dropout model: maps from all spikes)", fontsize=9
    )
    fig.tight_layout()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=150)


if __name__ == "__main__":
    main()
