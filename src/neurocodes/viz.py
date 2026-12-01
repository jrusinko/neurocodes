"""Figures for place-cell analyses (matplotlib; ``pip install neurocodes[viz]``).

Colours follow a fixed, colour-blind-checked categorical order and a single
blue ramp for magnitudes; text stays in neutral inks.
"""

from __future__ import annotations

import numpy as np

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK_2, GRID, OVERLAP = "#191919", "#666666", "#e6e6e6", "#d9d9d9"


def _plt():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "axes.edgecolor": INK_2,
            "axes.labelcolor": INK,
            "xtick.color": INK_2,
            "ytick.color": INK_2,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 9,
        }
    )
    return plt


def _order(result):
    """Cells sorted by the position of their rate-map peak."""
    peaks = [np.nanargmax(np.nan_to_num(r.ravel())) for r in result.maps.rates]
    return np.argsort(peaks, kind="stable")


def plot_fields_1d(result, ax=None, title="Place fields: the receptive-field cover of the track"):
    """Rate maps (blue ramp) with each cell's place field drawn as a bar beneath its row.

    On a line, the fields themselves are the realization of the code, so this
    is the 1-D version of the Venn diagram.
    """
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 0.35 * len(result.labels) + 1.2))
    order = _order(result)
    edges = result.maps.edges[0]
    rates = np.nan_to_num(result.maps.rates[order])
    norm = rates / np.maximum(rates.max(axis=1, keepdims=True), 1e-9)
    ax.imshow(
        norm,
        aspect="auto",
        cmap="Blues",
        extent=[edges[0], edges[-1], len(order) - 0.5, -0.5],
        interpolation="nearest",
        vmin=0,
        vmax=1,
    )
    width = np.diff(edges)
    for row, j in enumerate(order):
        f = result.fields[j]
        for b in np.flatnonzero(f):
            ax.add_patch(plt.Rectangle((edges[b], row + 0.28), width[b], 0.16, color=ORANGE, lw=0))
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([str(result.labels[j]) for j in order])
    ax.set_xlabel("position on track (m)")
    ax.set_ylabel("unit (sorted by peak)")
    ax.set_title(title, loc="left", color=INK)
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=BLUE, label="rate (normalised per cell)"),
        plt.Rectangle((0, 0), 1, 1, color=ORANGE, label="place field"),
    ]
    ax.legend(handles=handles, loc="upper center", fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.12), ncol=2)
    return ax


def plot_pairwise_relations(result, ax=None, title="Disjoint fields (U_i ∩ U_j = ∅): measured vs inferred"):
    """Grid over cell pairs: which Type-1 relations hold for the fields, and which were inferred from spikes."""
    plt = _plt()
    from matplotlib.colors import ListedColormap

    if ax is None:
        _, ax = plt.subplots(figsize=(5.2, 4.6))
    order = _order(result)
    n = len(order)
    truth = {tuple(sorted(p.sigma)) for p in result.cf_truth if p.relation_type == 1 and p.degree == 2}
    inferred = {tuple(sorted(r.pm.sigma)) for r in result.relations if r.pm.relation_type == 1 and r.pm.degree == 2}
    grid = np.zeros((n, n))  # 0 fields overlap, 1 both, 2 missed, 3 spurious
    for i in range(n):
        for j in range(n):
            if i == j:
                grid[i, j] = np.nan
                continue
            key = tuple(sorted((order[i], order[j])))
            t, s = key in truth, key in inferred
            grid[i, j] = 1 if (t and s) else 2 if t else 3 if s else 0
    cmap = ListedColormap([OVERLAP, BLUE, YELLOW, ORANGE])
    cmap.set_bad("white")
    ax.imshow(np.ma.masked_invalid(grid), cmap=cmap, vmin=-0.5, vmax=3.5)
    ticks = [str(result.labels[j]) for j in order]
    ax.set_xticks(range(n))
    ax.set_xticklabels(ticks, rotation=90, fontsize=7)
    ax.set_yticks(range(n))
    ax.set_yticklabels(ticks, fontsize=7)
    ax.set_xticks(np.arange(-0.5, n), minor=True)
    ax.set_yticks(np.arange(-0.5, n), minor=True)
    ax.grid(which="minor", color="white", lw=2)
    ax.tick_params(which="minor", length=0)
    ax.spines[:].set_visible(False)
    labels = ["fields overlap, none inferred", "disjoint: recovered", "disjoint: missed", "inferred, fields overlap"]
    colors = [OVERLAP, BLUE, YELLOW, ORANGE]
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, label=lab) for c, lab in zip(colors, labels)]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=8)
    ax.set_title(title, loc="left", color=INK)
    return ax


def plot_null(result, ax=None, title="Recovered relations vs shuffled spikes"):
    """Recall of the true relations: observed value against the circular-shift null."""
    plt = _plt()
    if not result.null:
        raise ValueError("run neurocodes.pipeline.shuffle_test first")
    if ax is None:
        _, ax = plt.subplots(figsize=(5, 2.6))
    null = result.null["recall"]
    ax.hist(null, bins=np.linspace(0, 1, 41), color=OVERLAP, edgecolor="white", linewidth=1, label="shuffled spikes")
    obs = result.comparison.recall
    ax.axvline(obs, color=BLUE, lw=2, label=f"observed ({obs:.2f})")
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of true relations recovered")
    ax.set_ylabel("shuffles")
    ax.set_title(title + f"  (p ≤ {result.null['p_recall']:.3f})", loc="left", color=INK)
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_fields_2d(result, ax=None, title="Place fields in the arena"):
    """Outline of each 2-D place field, one colour per cell in fixed order (first 8), labelled."""
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(4.8, 4.8))
    colors = [BLUE, ORANGE, AQUA, YELLOW, "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
    ex, ey = result.maps.edges
    cx, cy = (ex[:-1] + ex[1:]) / 2, (ey[:-1] + ey[1:]) / 2
    for k, f in enumerate(result.fields):
        c = colors[k % len(colors)] if k < len(colors) else INK_2
        ax.contour(cx, cy, f.T.astype(float), levels=[0.5], colors=[c], linewidths=2)
        if f.any():
            ii, jj = np.nonzero(f)
            ax.text(
                cx[int(ii.mean())],
                cy[int(jj.mean())],
                str(result.labels[k]),
                color=INK,
                ha="center",
                va="center",
                fontsize=8,
            )
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(title, loc="left", color=INK)
    return ax
