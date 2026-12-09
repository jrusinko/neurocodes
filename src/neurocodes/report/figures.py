"""Figures of a report.  Existing plots of ``neurocodes.viz`` are reused; the dimension plot is new.

Every function returns the path of the file it wrote, relative to the report folder,
or ``None`` when the result has nothing to draw.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .. import viz
from .analyses import SectionResult
from .config import ReportConfig
from .sources import Run, TrackRecording


def _save(fig, out: Path, rel: str, cfg: ReportConfig) -> str:
    path = out / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=cfg.dpi, bbox_inches="tight")
    viz._plt().close(fig)
    return rel


def map_figure(res: SectionResult, rec: TrackRecording, run: Run, cfg: ReportConfig, out: Path) -> str | None:
    """The eight-panel track-map figure of :func:`neurocodes.viz.plot_track_topology`."""
    if res.status != "ok":
        return None
    s = res.data
    title = (
        f"{rec.name}, {run.label}: {s['n_cells']} place cells, {s['n_laps']} laps. "
        "Panels b-e, g, h use spikes only; position shades and grades."
    )
    fig = viz.plot_track_topology(res.objects["tt"], suptitle=title)
    return _save(fig, out, f"figures/map_{run.name}.{cfg.figure_format}", cfg)


def relations_figures(res: SectionResult, run: Run, cfg: ReportConfig, out: Path) -> list[str]:
    """Measured fields with inferred relations, and the shuffle null of the recall."""
    if res.status != "ok":
        return []
    r = res.objects["result"]
    plt = viz._plt()
    files = []
    fig, axes = plt.subplots(1, 2, figsize=(13, 0.32 * len(r.labels) + 2.2), gridspec_kw=dict(width_ratios=[1.3, 1]))
    viz.plot_fields_1d(r, axes[0])
    viz.plot_pairwise_relations(r, axes[1])
    fig.tight_layout()
    files.append(_save(fig, out, f"figures/relations_{run.name}_{res.key}.{cfg.figure_format}", cfg))
    if r.null:
        fig, ax = plt.subplots(figsize=(5.5, 2.8))
        viz.plot_null(r, ax)
        fig.tight_layout()
        files.append(_save(fig, out, f"figures/relations_null_{run.name}_{res.key}.{cfg.figure_format}", cfg))
    return files


def dimension_figure(
    results: list[tuple[Run, SectionResult]], dimension: int | None, cfg: ReportConfig, out: Path
) -> str | None:
    """Lower bound on the embedding dimension against the threshold r, one panel per run."""
    ok = [(run, res) for run, res in results if res.status == "ok"]
    if not ok:
        return None
    plt = viz._plt()
    fig, axes = plt.subplots(1, len(ok), figsize=(3.6 * len(ok) + 0.6, 3.4), squeeze=False, sharey=True)
    series = [
        ("plain", "found and tested on the same bins", viz.ORANGE, "o"),
        ("holdout", "confirmed on held-out bins (Poisson)", viz.AQUA, "s"),
        ("calibrated", "confirmed on held-out bins (calibrated tests)", viz.BLUE, "D"),
    ]
    top = 1
    for ax, (run, res) in zip(axes[0], ok):
        d = res.data
        r = d["ratios"]
        for k, (key, label, color, marker) in enumerate(series):
            y = [row["bound"] for row in d[key]]
            top = max(top, max(y))
            ax.plot(r, np.array(y) + 0.04 * (k - 1), marker + "-", color=color, label=label, ms=5, lw=1.2)
        if dimension is not None:
            ax.axhline(dimension, color=viz.INK_2, ls="--", lw=1)
            ax.text(r[-1], dimension + 0.12, "known geometry (convex)", color=viz.INK_2, fontsize=8, ha="right")
        ax.set_title(run.label, fontsize=9)
        ax.set_xlabel("threshold r")
        ax.set_xticks(r)
        ax.grid(axis="y", color=viz.GRID)
    axes[0][0].set_ylabel("lower bound on dimension")
    for ax in axes[0]:
        ax.set_yticks(range(0, int(top) + 2))
        ax.set_ylim(-0.2, top + 0.8)
    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    return _save(fig, out, f"figures/dimension.{cfg.figure_format}", cfg)


def _count(c, p) -> str:
    return f"≥{c}, ≤{'?' if p is None else p}"


def loop_bands_figure(bands, title: str, cfg: ReportConfig, out: Path, rel: str) -> str | None:
    """H1 barcode with both loop-count options of the theory note (T4): the co-firing ratio filtration, or for
    ``bands.score == "lift"`` the map's own barcode (flag complex of the lap-conditioned lift, down to its floor).

    Each bar runs from its birth to its death as the ratio falls. The two scale bars at the top have length
    ``2 eta`` for each option: a bar longer than that is matched to a bar of the population barcode (Corollary B1').
    For the longest bars the yellow stretch marks the levels ``s > t`` at which both options give certified and
    possible counts, written at the right.
    """
    if bands is None or bands.status != "ok":
        return None
    plt = viz._plt()
    show = bands.h1_bars[:15]
    examined = {(round(r["birth"], 9), round(r["death"], 9)): r for r in bands.intervals}
    rows = max(len(show), 1)
    fig, ax = plt.subplots(figsize=(8.6, 2.3 + 0.36 * rows))
    lift = getattr(bands, "score", "ratio") == "lift"
    lo_lim, hi_lim = np.log(getattr(bands, "bar_floor", bands.floor)), np.log(bands.cap)
    span = hi_lim - lo_lim
    for k, (eta, col, name) in enumerate(
        ((bands.boot_eta, viz.BLUE, f"{bands.unit} bootstrap, approximate"),
         (bands.kl_eta, viz.ORANGE, f"exact {bands.unit} box, valid but needs ~10^4 {bands.unit}s" if lift
          else "exact, if bins were independent"))
    ):  # fmt: skip
        y = -1.6 + 0.55 * k
        width = min(2 * eta, span)
        ax.plot([hi_lim, hi_lim - width], [y, y], color=col, lw=4, solid_capstyle="butt")
        more = "" if 2 * eta <= span else " (wider than the axis)"
        ax.text(hi_lim - width - 0.05, y, f"  2η = {2 * eta:.2f}: {name}{more}", va="center", fontsize=7.5, color=col)
    for row, (b, d) in enumerate(show):
        ax.plot([d, b], [row, row], color=viz.INK, lw=2.5, solid_capstyle="round")
        r = examined.get((round(b, 9), round(d, 9)))
        if r is not None:
            ax.plot([r["t"], r["s"]], [row + 0.3, row + 0.3], color=viz.YELLOW, lw=3)
            ax.text(
                lo_lim - 0.05, row,
                f"  exact {_count(r['kl_certified'], r['kl_possible'])}{', matched' if r.get('kl_matched') else ''}"
                f"   {bands.unit} bootstrap {_count(r['boot_certified'], r['boot_possible'])}"
                f"{', matched' if r.get('boot_matched') else ''}",
                va="center", ha="left", fontsize=7.5, color=viz.INK,
            )  # fmt: skip
    if not show:
        ax.text((hi_lim + lo_lim) / 2, 0, "no loop (H1 bar) in the estimated barcode", ha="center", va="center")
    ticks = [r for r in (0.2, 0.5, 1, 2, 5, 10, 20) if np.exp(lo_lim) <= r <= bands.cap]
    ax.set_xticks(np.log(ticks))
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_xlim(hi_lim + 0.1, lo_lim - 0.05)  # the ratio falls from left to right, as in the map's barcode
    ax.set_ylim(rows - 0.3, -2.1)
    ax.set_yticks([])
    ax.set_xlabel(f"lap-conditioned lift λ (log scale, falls →); the map's barcode stops at λ = {bands.bar_floor:g}" if lift
                  else "co-firing ratio ν (log scale, falls →); ν = 1 is independence")
    what = (f"Bars: the map figure's barcode (flag complex of the lift, prior-free, down to lift {bands.bar_floor:g})."
            if lift
            else "Bars: ratio filtration of groups of up to 3 cells (not the lift barcode of the map figure).")
    ax.set_title(
        f"{title}: loops (H1) with {bands.level:.0%} confidence, both options. PROVISIONAL (theory note T4; proofs not "
        f"yet reviewed).\n{what} "
        "Yellow: levels s → t where loops are counted;\n≥ certified, ≤ possible ('?' = no upper bound). 'matched': the bar is "
        "longer than 2η, so a real bar of the population barcode exists.",
        loc="left", fontsize=8, color=viz.INK,
    )  # fmt: skip
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    return _save(fig, out, rel, cfg)
