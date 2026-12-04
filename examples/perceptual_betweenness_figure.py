"""Figure for W10 analysis B: cross-camp noise correlations against the trial-shuffle null.

Usage::

    python examples/perceptual_betweenness_figure.py results/w10/betweenness_002009.json OUT.png
"""

from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

BLUE, GREY, INK, INK2 = "#257de0", "#b3b3b3", "#191919", "#666666"

PANELS = [
    (
        "Camps around sucrose\n(fields toward NaCl vs toward citric acid)",
        [
            ("sucrose trials (test)", "primary: sucrose, all mice"),
            ("NaCl trials", "specificity: sucrose camps on NaCl trials"),
            ("citric acid trials", "specificity: sucrose camps on citric acid trials"),
            ("quinine trials", "specificity: sucrose camps on quinine trials"),
            ("before delivery", "specificity: sucrose camps, baseline window"),
        ],
    ),
    (
        "Camps around citric acid\n(fields toward sucrose vs toward quinine)",
        [
            ("citric acid trials (test)", "secondary: citric, all mice"),
            ("sucrose trials", "specificity: citric camps on sucrose trials"),
            ("NaCl trials", "specificity: citric camps on NaCl trials"),
            ("quinine trials", "specificity: citric camps on quinine trials"),
        ],
    ),
]


def main(src, out):
    d = json.load(open(src))["analyses"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharex=True)
    rng = np.random.default_rng(0)  # jitter of the session dots only
    for ax, (title, rows) in zip(axes, PANELS):
        for k, (_label, key) in enumerate(rows):
            r = d[key]
            y = -k
            lo, hi = r["null_q025_q975"]
            ax.fill_betweenx([y - 0.32, y + 0.32], lo, hi, color="#e6e6e6", lw=0, zorder=1)
            xs = np.array(r["cross_per_session"])
            ax.scatter(xs, y + rng.uniform(-0.18, 0.18, len(xs)), s=12, color=GREY, lw=0, zorder=2)
            c_lo, c_hi = r["cross_ci95"]
            ax.plot([c_lo, c_hi], [y, y], color=BLUE, lw=2, solid_capstyle="round", zorder=3)
            ax.scatter([r["cross_mean"]], [y], s=64, color=BLUE, edgecolor="white", lw=2, zorder=4)
        ax.axvline(0, color=INK2, lw=1, zorder=0)
        ax.set_yticks([-k for k in range(len(rows))], [lab for lab, _ in rows], color=INK)
        ax.set_title(title, fontsize=10, color=INK, loc="left")
        ax.set_xlim(-0.25, 0.4)
        ax.tick_params(colors=INK2, labelsize=9)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_xlabel("mean cross-camp noise correlation", color=INK2, fontsize=9)
        ax.text(0.01, 0.99, "map model:\ntest row < 0", transform=ax.transAxes, va="top", fontsize=8, color=INK2)
    fig.text(
        0.01,
        0.01,
        "Grey dots: sessions (26). Blue: mean over sessions with 95% session-bootstrap interval. "
        "Shaded: 95% band of the trial-shuffle null for the mean. DANDI 002009, calcium-late window.",
        fontsize=8,
        color=INK2,
    )
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:])
