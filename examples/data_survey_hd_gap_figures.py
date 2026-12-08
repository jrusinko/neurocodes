"""Figures for docs/results/ring-or-arc.md, drawn from the two summaries (no computation).

python examples/data_survey_hd_gap_figures.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def g3(n: int, width_deg: float, gap_deg: np.ndarray) -> np.ndarray:
    """Corollary G3: P(loop) = min(1, n (L - g)+) for n equal evenly spaced arcs of width L."""
    return np.minimum(1.0, n * np.clip(width_deg - gap_deg, 0, None) / 360.0)


def field_width(kappa: float, level: float) -> float:
    """Width (degrees) of the arc where a von Mises tuning curve exp(kappa (cos d - 1)) is >= level x peak."""
    return float(2 * np.degrees(np.arccos(1 + np.log(level) / kappa)))


def simulations_figure(sim: dict, path: Path) -> None:
    from neurocodes import viz

    plt = viz._plt()
    t = sim["table"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    colors = {10: viz.BLUE, 20: viz.ORANGE, 40: viz.AQUA}
    panels = [(4.0, 1800.0, 0.0, "a. κ = 4 (fields 91° at 30% of peak), 30 min"),
              (8.0, 1800.0, 0.0, "b. κ = 8 (fields 64°), 30 min"),
              (8.0, 600.0, 0.5, "c. κ = 8, 10 min, 50% dropout")]  # fmt: skip
    for ax, (kappa, dur, drop, title) in zip(axes, panels):
        for n, col in colors.items():
            rows = sorted(
                [r for r in t if r["model"] in ("ring", "stimulus_gap") and r["n_cells"] == n
                 and r["kappa"] == kappa and r["duration"] == dur and r["dropout"] == drop],
                key=lambda r: r["gap_deg"],
            )  # fmt: skip
            gx = np.array([r["gap_deg"] for r in rows])
            ax.plot(gx, [r["loop"] / r["reps"] for r in rows], "o-", color=col, lw=2, ms=5, label=f"{n} cells")
            w = field_width(kappa, 0.3)
            gg = np.linspace(0, 180, 181)
            ax.plot(gg, g3(n, w, gg), "--", color=col, lw=1)
            for model, marker in (("neural_arc", "s"), ("helix", "^")):
                arc = [r for r in t if r["model"] == model and r["n_cells"] == n and r["kappa"] == kappa
                       and r["duration"] == dur and r["dropout"] == drop]  # fmt: skip
                for r in arc:
                    x = r["gap_deg"] if model == "neural_arc" else 0
                    ax.plot([x], [r["loop"] / r["reps"]], marker, color=col, mfc="white", ms=7, mew=1.5)
        ax.set_title(title, fontsize=9, loc="left")
        ax.set_xlabel("gap the head never enters (°)")
        ax.set_xlim(-5, 185)
        ax.set_ylim(-0.05, 1.05)
    axes[0].set_ylabel("share of runs with one loop")
    axes[0].plot([], [], "k--", lw=1, label="Corollary G3, fields at 30% of peak")
    axes[0].plot([], [], "s", color="k", mfc="white", label="neural arc")
    axes[0].plot([], [], "^", color="k", mfc="white", label="helix")
    fig.tight_layout()
    fig.legend(*axes[0].get_legend_handles_labels(), fontsize=8, frameon=False, loc="lower center", ncol=6,
               bbox_to_anchor=(0.5, -0.06))  # fmt: skip
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight")


def data_figure(survey: dict, path: Path, sham: dict | None = None) -> None:
    from neurocodes import viz

    plt = viz._plt()
    widths = [w for w in survey["widths_deg"] if w > 0]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    for ax, ds in zip(axes[:2], ("000939", "000056")):
        tot = survey["totals"].get(ds)
        if not tot:
            continue
        for key, style, lab in (("gap_sweep", "o--", "bins in the gap deleted"),
                                ("gap_sweep_margin", "o-", "… and bins within 0.5 s of it")):  # fmt: skip
            sw = tot[key]
            share = [sw[str(w)]["loop_given_baseline"] / max(sw[str(w)]["cases_given_baseline"], 1) for w in widths]
            ax.plot(widths, share, style, color=viz.BLUE, lw=2 if key.endswith("margin") else 1, ms=5, label=lab)
        sw = tot["gap_sweep_margin"]
        pred = [sw[str(w)]["predicted_given_baseline"] / max(sw[str(w)]["cases_given_baseline"], 1) for w in widths]
        ax.plot(widths, pred, "s:", color=viz.ORANGE, lw=1.5, ms=5, label="Theorem G from measured arcs")
        if sham and sham.get("dandiset") == ds:
            sh = [sham["totals"][str(w)]["loop_given_baseline"] / sham["totals"][str(w)]["cases_given_baseline"]
                  for w in widths]  # fmt: skip
            ax.plot(widths, sh, "^-", color=viz.INK_2, lw=1, ms=5, label="sham: same time deleted, any direction")
        n_base = tot["loop_without_gap"]
        ax.set_title(f"{'ab'[ds == '000056']}. DANDI {ds}: {n_base} of {tot['sessions']} sessions with the loop",
                     fontsize=9, loc="left")  # fmt: skip
        ax.set_xlabel("width of the deleted arc of directions (°)")
        ax.set_ylim(-0.05, 1.05)
    axes[0].set_ylabel("share of (session, position) with one loop")
    axes[0].legend(fontsize=7, frameon=False, loc="upper right")
    # winding
    ax = axes[2]
    for ds, col in (("000939", viz.BLUE), ("000056", viz.ORANGE)):
        pts = [s["winding"] for s in survey["sessions"] if s["dandiset"] == ds and s.get("status") == "ok"
               and s["winding"].get("dissimilarity_winding_median") is not None]  # fmt: skip
        ax.scatter([p["dissimilarity_time_median"] for p in pts], [p["dissimilarity_winding_median"] for p in pts],
                   s=22, color=col, label=f"{ds} ({len(pts)} sessions)")  # fmt: skip
    lim = ax.get_xlim()[1], ax.get_ylim()[1]
    m = max(lim)
    ax.plot([0, m], [0, m], color=viz.INK_2, lw=0.8)
    ax.set_xlabel("tuning change, first vs second half of the session")
    ax.set_ylabel("tuning change, turned further left vs right")
    ax.set_title("c. Winding: same tuning after net turns?", fontsize=9, loc="left")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, bbox_inches="tight")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--survey", default="docs/results/data_survey_hd_gap.json")
    ap.add_argument("--simulations", default="docs/results/data_survey_hd_gap_simulations.json")
    ap.add_argument("--sham", default="docs/results/data_survey_hd_gap_sham.json")
    ap.add_argument("--out", default="docs/figures/head_direction")
    a = ap.parse_args()
    out = Path(a.out)
    if Path(a.simulations).exists():
        simulations_figure(json.loads(Path(a.simulations).read_text()), out / "ring_or_arc_simulations.png")
    if Path(a.survey).exists():
        sham = json.loads(Path(a.sham).read_text()) if Path(a.sham).exists() else None
        data_figure(json.loads(Path(a.survey).read_text()), out / "ring_or_arc_data.png", sham)


if __name__ == "__main__":
    main()
