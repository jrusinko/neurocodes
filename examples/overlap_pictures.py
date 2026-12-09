"""Overlap pictures: draw neural codes as overlapping convex receptive fields (1-D, 2-D, 3-D).

Worked examples for ``neurocodes.overlap.realize_code`` and ``neurocodes.viz.plot_realization``:

1. The five-neuron whisker code of Figure 14 in Boucher's 2022 honors thesis (DANDI 000005): proved not drawable
   on a line, drawn in the plane, and as prisms in space.
2. The "hollow tetrahedron" code on four neurons (every word but 1111): proved not drawable in the plane (Leray
   number 3), drawn in space with thin slabs.
3. A simulated open field (five place cells with disc-shaped fields): the code of the true fields beside the
   picture drawn from the spikes alone, after dropping rare words.

    python examples/overlap_pictures.py --out docs/figures/overlap --json docs/results/overlap_pictures.json
"""

from __future__ import annotations

import argparse
import json
import time
from itertools import combinations
from pathlib import Path

import numpy as np

from neurocodes import NeuralCode, simulate_open_field
from neurocodes.binarize import binarize, count_spikes
from neurocodes.overlap import realize_code, word_string

THESIS_FIG14 = (
    "00000 00010 00011 00110 00111 10111 01011 01010 01110 01000 00100 10110 11111 01111 01100 01101 11110 "
    "11100 10100 10000"
).split()


def open_field_codes(seed: int = 4, n_pick: int = 5, bin_size: float = 0.25, min_fraction: float = 0.002):
    """True-field code and spike code of five neighbouring simulated place cells.

    A cell's true field is the disc where its rate is above half its peak (radius ``1.18 w``).  Spikes: a cell
    is active in a bin with at least 2 spikes; words seen in fewer than ``min_fraction`` of bins are dropped.
    """
    s = simulate_open_field(n_cells=14, duration=1800.0, width=0.11, seed=seed, speed_scale=2.0)
    # the five cells whose centres are closest to the most crowded cell
    D = np.linalg.norm(s.centers[:, None] - s.centers[None], axis=2)
    hub = int(np.argmin(np.sort(D, axis=1)[:, n_pick - 1]))
    pick = list(np.argsort(D[hub])[:n_pick])
    radius = 1.1774 * s.widths[pick]  # rate above half the peak
    g = np.linspace(0, 1, 600)
    X = np.stack(np.meshgrid(g, g), axis=-1).reshape(-1, 2)
    inside = np.linalg.norm(X[:, None] - s.centers[pick][None], axis=2) < radius
    true_words = {frozenset(np.nonzero(r)[0]) for r in inside}
    true_code = NeuralCode(true_words, n=n_pick)
    edges = np.arange(0, s.times[-1], bin_size)
    bins = np.stack([edges[:-1], edges[1:]], axis=1)
    active = binarize(count_spikes([s.spike_times[i] for i in pick], bins), min_spikes=2)
    spike_code = NeuralCode.from_binary_matrix(active.astype(int))
    kept = spike_code.filter(min_fraction=min_fraction)
    info = {
        "seed": seed,
        "cells": [int(i) for i in pick],
        "centers": s.centers[pick].round(4).tolist(),
        "half_peak_radius": radius.round(4).tolist(),
        "bins": len(bins),
        "bin_size_s": bin_size,
        "min_fraction": min_fraction,
        "spike_words_seen": len(spike_code),
        "spike_words_kept": len(kept),
        "true_words": sorted(word_string(w, n_pick) for w in true_code.codewords),
        "kept_words": sorted(word_string(w, n_pick) for w in kept.codewords),
        "true_not_kept": sorted(word_string(w, n_pick) for w in true_code.codewords - kept.codewords),
        "kept_not_true": sorted(word_string(w, n_pick) for w in kept.codewords - true_code.codewords),
    }
    return true_code, kept, s.centers[pick], radius, info


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default="docs/figures/overlap")
    ap.add_argument("--json", default="docs/results/overlap_pictures.json")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    from neurocodes import viz

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    doc: dict = {"seed": a.seed, "examples": {}}

    def run(name, code, dim, **kw):
        t = time.time()
        R = realize_code(code, dim, seed=a.seed, **kw)
        d = R.as_dict()
        d["seconds"] = round(time.time() - t, 1)
        doc["examples"].setdefault(name, {})[str(dim)] = {
            k: d[k] for k in ("status", "check", "summary", "reasons", "missing", "extra", "tries", "lifted_from")
        } | {"words": len(R.target), "seconds": d["seconds"]}
        print(f"{name} dim {dim}: {R.status} ({d['seconds']} s)")
        return R

    def save(R, path, title=None):
        ax = viz.plot_realization(R, title=title)
        ax.figure.savefig(out / path, dpi=150, bbox_inches="tight")
        plt.close(ax.figure)

    # 1. the thesis code
    for dim in (1, 2, 3):
        R = run("thesis_fig14", THESIS_FIG14, dim, labels=[f"{i}" for i in range(5)])
        save(R, f"thesis_fig14_{dim}d.png")

    # 2. the hollow tetrahedron: every nonempty word on 4 neurons except 1111
    hollow = [set(s) for k in (1, 2, 3) for s in combinations(range(4), k)]
    for dim in (2, 3):
        R = run("hollow_tetrahedron", hollow, dim, n=4)
        save(R, f"hollow_tetrahedron_{dim}d.png")

    # 3. simulated open field: true fields beside the picture drawn from spikes
    true_code, kept, centers, radius, info = open_field_codes()
    doc["open_field"] = info
    Rt = run("open_field_true", true_code, 2)
    Rs = run("open_field_spikes", kept, 2)
    fig = plt.figure(figsize=(14, 5.4))
    ax0 = fig.add_subplot(1, 3, 1)
    for k, (c, r) in enumerate(zip(centers, radius)):
        col = viz.SERIES[k]
        ax0.add_patch(Circle(c, r, facecolor=col, alpha=0.16, edgecolor="none"))
        ax0.add_patch(Circle(c, r, fill=False, edgecolor=col, lw=2))
        ax0.text(*c, f"{k}", ha="center", va="center", fontsize=8, color=viz.INK)
    pad = radius.max() * 1.3
    ax0.set_xlim(centers[:, 0].min() - pad, centers[:, 0].max() + pad)
    ax0.set_ylim(centers[:, 1].min() - pad, centers[:, 1].max() + pad)
    ax0.set_aspect("equal")
    ax0.set_title("ground truth: fields above half the peak rate", color=viz.INK, fontsize=10)
    ax0.set_xlabel("arena x (box widths)")
    ax0.set_ylabel("arena y")
    viz.plot_realization(Rt, ax=fig.add_subplot(1, 3, 2), legend=False,
                         title=f"drawn from the true code ({len(Rt.target)} words)")
    viz.plot_realization(Rs, ax=fig.add_subplot(1, 3, 3),
                         title=f"drawn from spikes ({len(Rs.target)} words seen in ≥ "
                               f"{100 * info['min_fraction']:.1f}% of bins)")
    fig.savefig(out / "open_field_true_vs_spikes.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    Path(a.json).parent.mkdir(parents=True, exist_ok=True)
    Path(a.json).write_text(json.dumps(doc, indent=1, ensure_ascii=False))
    print(f"figures in {out}/, numbers in {a.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
