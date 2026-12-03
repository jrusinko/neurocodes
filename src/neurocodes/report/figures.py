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
            ax.text(r[-1], dimension + 0.12, "known dimension", color=viz.INK_2, fontsize=8, ha="right")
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
