"""Figure and small JSON for W10 analysis A2 (held-out holes).

Usage::

    python examples/perceptual_holdout_figure.py results/w10/holdout_holes_mixture_002009.json \
        results/w10/holdout_holes_sucrose_002009.json docs/figures/perceptual docs/results
"""

from __future__ import annotations

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COL = {"member": "#257de0", "gap": "#f47230", "out": "#9c9c9c"}
LAB = {"member": "field members (detected)", "gap": "holes (not detected, inside the span)", "out": "outside the field"}


def main():
    mix_p, suc_p, figdir, resdir = sys.argv[1:5]
    runs = [json.load(open(p)) for p in (mix_p, suc_p)]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True, sharey=True)
    for ax, o in zip(axes, runs):
        r = o["result"]
        for k, c in enumerate(("member", "gap", "out")):
            v = r["category_mean_effect"][c]
            ax.bar(k, v, color=COL[c], width=0.6)
            ax.text(k, v + 0.02, f"{v:.2f}", ha="center", fontsize=9)
        ax.set_xticks(range(3), [LAB[c] for c in ("member", "gap", "out")], fontsize=8, rotation=12)
        m = r["main"]
        lo, hi = m["mouse_ci95"]
        ax.set_title(f"{o['series']} ({len(o['files'])} sessions): gap fill F = {m['F']:.2f} "
                     f"(mouse 95% {lo:.2f}–{hi:.2f})", fontsize=10)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("held-out response (mean / SD), other half of trials")
    os.makedirs(figdir, exist_ok=True)
    fig.savefig(os.path.join(figdir, "holdout_holes_002009.png"), dpi=150)
    keep = {o["series"]: {k: o[k] for k in ("stimuli", "files", "subjects", "n_neurons", "seed", "splits", "result")}
            for o in runs}
    with open(os.path.join(resdir, "perceptual_holdout_holes_002009.json"), "w") as f:
        json.dump(keep, f, indent=1)


if __name__ == "__main__":
    main()
