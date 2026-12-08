"""The report for a circular variable (head direction): is the ring recovered from spikes alone?

``run_ring_report(cfg)`` is what :func:`neurocodes.report.run_report` calls when the
recording measures head direction (``variable="head_direction"``, set by the
known datasets DANDI 000939 and 000056).  It runs :func:`neurocodes.ring.ring_analysis`
on each cell set in ``cfg.cell_sets`` and writes the same folder as the track
report: ``report.md``, ``results.json``, ``config.json``, ``provenance.json``,
``figures/``.  Sections: ``map`` (Betti curve of the co-firing complex, window
check, barcode, layouts) and ``dimension`` (on the first cell set); the
receptive-field relation scan assumes interval fields on a line and is not
run for a circle.

Every statement in the report carries one of three labels:

* **proved**: a theorem of the project (informal proof, awaiting independent
  review) or a cited theorem; these are statements about models, not about this recording;
* **numerical**: a computation on this recording (with its shuffle control or interval);
* **conjectured**: an interpretation the numbers do not establish.
"""

from __future__ import annotations

import json
import math
import time
import traceback
from pathlib import Path

import numpy as np

from .. import viz
from ..ring import RING_DEFAULTS, RingError, is_ring, recording_from_session, ring_analysis
from .bands import lift_bands, loop_bands
from .config import ReportConfig
from .figures import loop_bands_figure
from .provenance import command_line, data_identity, git_info, sha256, software, utc_now
from .render import loop_bands_lines, loop_bands_sentence, nan_to_none, num, table
from .sources import SourceError, _cached_session, dandi_records, parse_dataset, resolve_dandi, spec_for

#: rules behind the yes/no readings (printed in the report)
RING_RULES = dict(
    min_consecutive=2,  # β = (1, 1) at this many consecutive thresholds r of the grid
    max_error_share=0.5,  # manifold error at most this share of chance (90°)
)

RING_RULE_TEXT = [
    f"**Loop in the co-firing complex.** The complex estimated from spikes (W8's estimator, sets of up to 3 cells) "
    f"has Betti numbers β = (1, 1), one piece and one loop, at {RING_RULES['min_consecutive']} or more consecutive "
    "thresholds r of the grid, and shuffled spikes never give (1, 1) at those thresholds.",
    f"**Ring coordinate.** The angle read off the population manifold (Isomap of population vectors, spikes only) "
    f"matches head direction with a median error at most {RING_RULES['max_error_share']:.0%} of chance (90°), the "
    "upper end of its 95% block-bootstrap interval included, and below every shuffled value.",
    "**Verdict.** *Recovered* when both readings hold, *partly* when one holds, *not recovered* when neither does. "
    "Head direction is used to choose the cells (sharp tuning) and to grade, never by the two readings.",
]


def load_circular(cfg: ReportConfig, progress=print):
    """The :class:`~neurocodes.ring.CircularRecording` of the configured session, with data provenance."""
    kind, ident = parse_dataset(cfg.dataset)
    spec = spec_for(cfg)
    try:
        if kind == "dandi":
            asset = resolve_dandi(cfg)
            progress(f"  streaming {asset.path} ({asset.size_gb:.1f} GB file; only the tables are read)")
            s = _cached_session(asset.url, cfg.cache, f"{ident}/{asset.path}")
            name = Path(asset.path).stem.split("_ses-")[-1].split("_behavior")[0]
            meta = dict(source="DANDI", dandiset=ident, asset_path=asset.path, asset_url=asset.url,
                        asset_bytes=asset.size, **dandi_records(ident, asset))  # fmt: skip
        elif kind == "file":
            path = Path(ident)
            if not path.exists():
                raise SourceError(f"file not found: {path}")
            s = _cached_session(str(path), cfg.cache, str(path.resolve()))
            name = path.stem
            meta = dict(source="NWB file", path=str(path), asset_bytes=path.stat().st_size)
        else:
            from ..ring import simulate_head_direction

            try:
                sim = simulate_head_direction(**{"seed": cfg.seed, **cfg.sim})
            except TypeError as err:
                raise SourceError(f"--sim: {err}") from err
            return sim, None
    except ImportError as err:
        raise SourceError(f"reading NWB files needs the data extras: pip install 'neurocodes[data]' ({err})") from err
    try:
        rec = recording_from_session(s, name, cfg.angle_series or (spec.position_series if spec else None), cfg.epoch)
    except RingError as err:
        raise SourceError(str(err)) from err
    rec.meta.update(meta)
    return rec, spec


# --------------------------------------------------------------------------- readings
def verdict(d: dict) -> dict:
    """Apply :data:`RING_RULES` to one cell set's results."""
    curve = d["betti_curve"]
    null_ok = {float(k): (v or 0.0) == 0.0 for k, v in d["betti_null_ring_fraction"].items()}
    hits = [is_ring(row) and null_ok.get(row["r"], True) for row in curve]
    run = best = 0
    for h in hits:
        run = run + 1 if h else 0
        best = max(best, run)
    complex_ok = best >= RING_RULES["min_consecutive"]
    m = d["manifold"]
    limit = RING_RULES["max_error_share"] * m["chance_deg"]
    coord_ok = m["ci95_deg"][1] <= limit and all(m["median_error_deg"] < v for v in m["null_median_error_deg"])
    word = "recovered" if complex_ok and coord_ok else "partly" if complex_ok or coord_ok else "not recovered"
    return dict(verdict=word, loop_in_complex=complex_ok, longest_ring_run=best, ring_coordinate=coord_ok,
                ring_ratios=[row["r"] for row, h in zip(curve, hits) if h])  # fmt: skip


def _deg(x) -> str:
    return "n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.0f}°"


def _ratios(rs) -> str:
    return ", ".join(f"{r:g}" for r in rs) if rs else "none"


# --------------------------------------------------------------------------- figures
def ring_figure(rec, res, title: str, cfg: ReportConfig, out: Path, rel: str) -> str:
    plt = viz._plt()
    d, o = res.data, res.objects
    tun, idx, code, man = o["tuning"], o["idx"], o["code"], o["manifold"]
    pref = tun.preferred[idx]
    order = np.argsort(pref)
    cmap = plt.get_cmap("twilight")
    fig = plt.figure(figsize=(13, 7.6))
    gs = fig.add_gridspec(2, 4, hspace=0.45, wspace=0.38)

    ax = fig.add_subplot(gs[0, 0])  # a: tuning curves
    C = tun.curves[idx][order]
    C = (C - C.min(1, keepdims=True)) / np.maximum(np.ptp(C, 1, keepdims=True), 1e-12)
    ax.imshow(C, aspect="auto", cmap="Greys", extent=(0, 360, len(idx), 0), interpolation="nearest")
    F = tun.fields[idx][order]
    for k, f in enumerate(F):
        xs = np.flatnonzero(f) * 360 / F.shape[1]
        ax.plot(xs + 5, np.full(len(xs), k + 0.5), "|", color=viz.ORANGE, ms=3, alpha=0.7)
    ax.set_xlabel("head direction (°)")
    ax.set_ylabel("cell (by preferred direction)")
    ax.set_title("a. Tuning curves; orange = field arc", fontsize=9)

    ax = fig.add_subplot(gs[0, 1], projection="polar")  # b: arcs on the circle
    for k, f in enumerate(F):
        th = (np.flatnonzero(f) + 0.5) * 2 * np.pi / F.shape[1]
        ax.plot(th, np.full(len(th), 1 + k), ".", ms=2.5, color=cmap(pref[order][k] / (2 * np.pi)))
    ax.set_yticks([])
    ax.set_title("b. Field arcs cover the circle", fontsize=9)

    ax = fig.add_subplot(gs[0, 2])  # c: Betti curve
    r = [row["r"] for row in d["betti_curve"]]
    b1 = [row["b1"] for row in d["betti_curve"]]
    b0 = [row["b0"] for row in d["betti_curve"]]
    nulls = np.array([[row["b1"] for row in c] for c in d["betti_null"]]) if d["betti_null"] else None
    ax.plot(r, b1, "o-", color=viz.BLUE, label="β1 (loops), spikes")
    ax.plot(r, b0, "s--", color=viz.INK_2, ms=4, lw=1, label="β0 (pieces), spikes")
    if nulls is not None:
        ax.plot(r, nulls.max(0), "x:", color=viz.ORANGE, label="β1, shuffled (max)")
    for rr in res.data["verdict"]["ring_ratios"]:
        ax.axvspan(rr - 0.05, rr + 0.05, color=viz.AQUA, alpha=0.15, lw=0)
    ax.axhline(1, color=viz.GRID, lw=0.8)
    ax.set_xlabel("threshold r")
    ax.set_ylabel("Betti number")
    ax.set_title("c. Co-firing complex: shaded r give a ring (1, 1)", fontsize=9)
    ax.legend(fontsize=7, frameon=False)

    ax = fig.add_subplot(gs[0, 3])  # d: barcode vs null
    bars = sorted([b.birth - (0.0 if b.essential else b.death) for b in o["bars"] if b.dim == 1], reverse=True)[:8]
    ax.barh(range(len(bars)), bars, color=viz.BLUE)
    if d["barcode"]["h1_null_95"] is not None:
        ax.axvline(d["barcode"]["h1_null_95"], color=viz.ORANGE, ls="--", label="shuffled, 95th pct")
        ax.legend(fontsize=7, frameon=False)
    ax.set_yticks(range(len(bars)))
    ax.set_yticklabels([str(k + 1) for k in range(len(bars))])
    ax.set_ylim(len(bars) - 0.5 if bars else 0.5, -0.5)
    ax.set_ylabel("bar (longest first)")
    ax.set_xlabel("H1 bar length (co-firing lift)")
    ax.set_title("d. Loop-like bars of the lift nerve", fontsize=9)

    ax = fig.add_subplot(gs[1, 0])  # e: cell layout
    lay = o["layout"]
    ok = lay.kept
    ax.scatter(lay.coords[ok, 0], lay.coords[ok, 1], c=pref[ok], cmap=cmap, vmin=0, vmax=2 * np.pi, s=40,
               edgecolor=viz.INK_2, lw=0.4)  # fmt: skip
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(
        f"e. Cells laid out by co-firing ({d['cell_layout']['kept']} of {d['n_cells']} connected);\n"
        f"colour = preferred direction (error {_deg(d['cell_layout']['median_error_deg'])})",
        fontsize=9,
    )

    ax = fig.add_subplot(gs[1, 1])  # f: population manifold
    Y = man["coords"]
    hd = code.angle[man["idx"]]
    ax.scatter(Y[:, 0], Y[:, 1], c=hd, cmap=cmap, vmin=0, vmax=2 * np.pi, s=3, alpha=0.6, lw=0)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("f. Population activity (Isomap);\ncolour = true head direction", fontsize=9)

    ax = fig.add_subplot(gs[1, 2])  # g: decoded vs true
    s, dec = man["reflection"], man["decoded"]
    off = np.angle(np.nanmean(np.exp(1j * (hd - s * dec))))
    al = np.mod(s * dec + off, 2 * np.pi)
    ax.plot(np.degrees(hd), np.degrees(al), ".", ms=2, alpha=0.4, color=viz.BLUE)
    ax.plot([0, 360], [0, 360], color=viz.INK_2, lw=0.8)
    ax.set_xlim(0, 360)
    ax.set_ylim(0, 360)
    ax.set_xlabel("true head direction (°)")
    ax.set_ylabel("angle on the manifold (°)")
    m = d["manifold"]
    ax.set_title(f"g. Read off the ring: median error {_deg(m['median_error_deg'])}\n(chance 90°, shuffled "
                 f"{_deg(min(m['null_median_error_deg'], default=float('nan')))}+)", fontsize=9)  # fmt: skip

    ax = fig.add_subplot(gs[1, 3])  # h: window
    t1 = d["t1_conditions"]
    w = d["window"]
    rows = [
        ("field nerve β", str(tuple(w["field_nerve_betti"]))),
        ("arcs ≤ 180° (L1)", "yes" if d["tuning"]["n_fields_over_half_circle"] == 0 else "no"),
        ("window ν̂ (Lemma W)", f"({w['nu_out']:.2f}, {w['nu_in']:.2f})"),
        ("open?", "yes" if w["open"] else "no"),
        ("(i),(ii) give r in", f"({t1['r_lo']:.2f}, {t1['r_hi']:.2f})"),
        ("median ε̂, δ̂", f"{t1['median_false_positive']:.3f}, {t1['median_dropout']:.2f}"),
    ]
    ax.axis("off")
    for k, (a, b) in enumerate(rows):
        ax.text(0.0, 1 - k * 0.15, a, fontsize=8.5, color=viz.INK_2, transform=ax.transAxes)
        ax.text(1.0, 1 - k * 0.15, b, fontsize=8.5, ha="right", transform=ax.transAxes)
    ax.set_title("h. Conditions of Theorem T1 (estimated)", fontsize=9)
    fig.suptitle(title, fontsize=10)
    path = out / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=cfg.dpi, bbox_inches="tight")
    plt.close(fig)
    return rel


def dimension_ring_figure(d: dict, cfg: ReportConfig, out: Path, rel: str) -> str:
    plt = viz._plt()
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    r = d["ratios"]
    ax.plot(r, [x["bound"] for x in d["plain"]], "o-", color=viz.ORANGE, label="same bins")
    ax.plot(r, [x["bound"] + 0.05 for x in d["holdout"]], "s-", color=viz.AQUA, label="confirmed on held-out bins")
    if d.get("null_plain_consensus"):
        ax.axhline(np.mean(d["null_plain_consensus"]), color=viz.INK_2, ls=":", label="shuffled (mean)")
    ax.axhline(2, color=viz.INK_2, ls="--", lw=0.8)
    ax.set_xlabel("threshold r")
    ax.set_ylabel("lower bound on dimension")
    ax.set_ylim(-0.2, 4.5)
    ax.legend(fontsize=7, frameon=False)
    ax.set_title("Dimension of convex fields (ring: 2)", fontsize=9)
    path = out / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=cfg.dpi, bbox_inches="tight")
    plt.close(fig)
    return rel


# --------------------------------------------------------------------------- text
def summary_lines(rec, spec, cfg, results: dict) -> list[str]:
    L = [
        f"This report analyses one recording ({rec.name}): neurons recorded while a mouse explored, with its head "
        f"direction tracked ({rec.meta.get('epoch_label', 'chosen epoch')}, {results_seconds(results):.0f} s "
        "analysed). Head-direction cells fire when the head points one way, so their joint activity should trace a "
        "**ring**. The report asks whether that ring can be found from the spikes alone, and how sure we can be.",
        "",
    ]
    for name, res in results.items():
        if isinstance(res, str):
            L.append(f"- **{name} cells:** not analysed ({res}).")
            continue
        d, v = res.data, res.data["verdict"]
        m = d["manifold"]
        L.append(
            f"- **{name.capitalize()} cells** ({d['n_cells']}; {d['cell_selection']}): ring **{v['verdict']}** "
            f"(numerical). The co-firing complex has one loop at thresholds r = {_ratios(v['ring_ratios'])} "
            f"(shuffled spikes: never). Reading head direction off the population's activity is off by "
            f"{_deg(m['median_error_deg'])} (median; 95% interval {_deg(m['ci95_deg'][0])}–{_deg(m['ci95_deg'][1])}), "
            f"against 90° for a guess and {_deg(min(m['null_median_error_deg'], default=float('nan')))} or more for "
            "shuffled spikes."
        )
        for key in ("loop_bands", "lift_bands"):
            if (sentence := loop_bands_sentence(d.get(key))) is not None:
                L.append(f"  {sentence}")
    first = next((r for r in results.values() if not isinstance(r, str)), None)
    if first is not None:
        d = first.data
        t1, w = d["t1_conditions"], d["window"]
        L += [
            "",
            "**What the theory says, and whether it applies here.** Theorem T1 (`docs/theory/loop-recovery.md`; "
            "*proved*, informal project proof awaiting independent review) says the co-firing complex recovers the "
            "loop for long enough recordings if (G) the fields are single arcs of at most half the circle that cover "
            "it, and (W) the threshold r lies in a window set by how much overlapping cells co-fire and how often "
            "cells fire outside their fields.",
            f"- (G) for the {list(results)[0]} cells: arcs of median width {d['tuning']['field_width_deg_median']:.0f}° "
            f"(widest {d['tuning']['field_width_deg_max']:.0f}°), "
            f"{'none' if d['tuning']['n_fields_over_half_circle'] == 0 else d['tuning']['n_fields_over_half_circle']} "
            f"over half the circle, {d['tuning']['uncovered_deg']:.0f}° of the circle uncovered; the nerve of the "
            f"measured arcs has β = {tuple(w['field_nerve_betti'])} (numerical).",
            f"- (W): the window estimated from the measured arcs is ({w['nu_out']:.2f}, {w['nu_in']:.2f}), "
            f"{'open' if w['open'] else '**closed**'}; the sufficient conditions (i) and (ii) would need r between "
            f"{t1['r_lo']:.2f} and {t1['r_hi']:.2f} "
            f"({'possible' if t1['holds_somewhere'] else '**impossible**'}) (numerical). Cells fire outside their arcs "
            f"in {100 * t1['median_false_positive']:.1f}% of bins and are silent inside them in "
            f"{100 * t1['median_dropout']:.0f}% of bins (medians).",
            "- So the theorem's conditions are "
            + ("met" if w["open"] else "**not met**")
            + " in this recording: "
            + (
                "the loop found is what T1 predicts."
                if w["open"]
                else "real tuning curves are graded, not arcs, so the complex found is not the nerve of the measured arcs. "
                "When the loop is found anyway, it is found by a complex with the same loop but different faces; T1 does "
                "not guarantee it, and the readings above are numerical evidence only."
            ),  # fmt: skip
        ]
        if "dimension" in d:
            dd = d["dimension"]
            null = dd["null_plain_consensus"]
            if not null:
                tail = "No shuffle control was run."
            elif min(null) > dd["plain_consensus"]:
                tail = (f"Shuffled spikes give {', '.join(str(x) for x in sorted(set(null)))}: random co-firing needs more "
                        "dimensions, so the bound says the data are simpler than chance, not that the ring is two-dimensional.")  # fmt: skip
            else:
                tail = (f"Shuffled spikes give {', '.join(str(x) for x in sorted(set(null)))}, as high as the data, so this "
                        "bound does not separate the ring from chance co-firing.")  # fmt: skip
            L += [
                "",
                f"**How many dimensions?** The lower bound on the dimension of convex receptive fields is "
                f"**{dd['holdout_consensus']}** when confirmed on held-out bins and {dd['plain_consensus']} on the "
                "bins it was found on (numerical). For a ring the expected value is 2: arcs of a circle are convex sets "
                "of the plane, and a loop in the nerve rules out intervals of a line (*proved*: intervals form a good "
                "cover of their union, which has no loops, so by the nerve theorem their nerve has none; W8 note). "
                + tail,
            ]
    L += [
        "",
        "**What this does not show.**",
        "",
        "- Cells are chosen by their head-direction tuning, and every result is graded against head direction; only "
        "the two ring readings themselves use spikes alone.",
        "- One session. Whether the ring is found in other sessions is in `docs/results/head-direction.md`.",
        "- That the brain *uses* a ring attractor is an interpretation (*conjectured* here), not something these "
        "numbers show.",
    ]
    return L


def results_seconds(results: dict) -> float:
    for r in results.values():
        if not isinstance(r, str):
            return r.data["seconds_analysed"]
    return 0.0


def technical_lines(results: dict, figures: dict) -> list[str]:
    L = ["## Technical details", ""]
    for name, res in results.items():
        if isinstance(res, str):
            continue
        d = res.data
        L += [f"### {name.capitalize()} cells", ""]
        if (name, "ring") in figures:
            L += [f"![ring figure, {name} cells]({figures[(name, 'ring')]})", ""]
        rows = [
            ["cells", d["n_cells"], d["cell_selection"]],
            ["time bins", d["n_bins"], f"{d['params']['bin_size']} s bins in tracked stretches"],
            ["mean active cells per bin", num(d["mean_active_cells"]), "binary code from smoothed rates (spikes only)"],
            ["median tuning vector length", num(d["tuning"]["median_mvl"]), "1 = all spikes in one direction"],
            ["largest gap between preferred directions", _deg(d["tuning"]["largest_gap_between_preferred_deg"]), "coverage of the circle"],
            ["fields with side lobes", d["tuning"]["n_fields_with_side_lobes"], "the main arc is kept"],
            ["Betti (β0, β1) by r", "; ".join(f"{row['r']:g}: ({row['b0']}, {row['b1']})" for row in d["betti_curve"]), "co-firing complex, sets ≤ 3"],
            ["shuffles giving (1, 1)", ", ".join(f"{k}: {v:.0%}" for k, v in d["betti_null_ring_fraction"].items() if v is not None), f"{len(d['betti_null'])} circular shifts"],
            ["quarters of the session giving (1, 1)", ", ".join(f"{row['r']:g}: {sum(is_ring(q[k]) for q in d['betti_quarters'])}/4" for k, row in enumerate(d["betti_curve"])), "stability over time"],
            ["window (ν̂_out, ν̂_in)", f"({d['window']['nu_out']:.2f}, {d['window']['nu_in']:.2f})", "Lemma W on the nerve of the measured arcs"],
            ["face ν̂ 5% / median", f"{num(d['window']['face_q05'])} / {num(d['window']['face_median'])}", "co-firing of overlapping arcs"],
            ["non-face ν̂ median / 95%", f"{num(d['window']['nonface_median'])} / {num(d['window']['nonface_q95'])}", "co-firing of non-overlapping arcs"],
            ["(i)/(ii) interval for r", f"({d['t1_conditions']['r_lo']:.2f}, {d['t1_conditions']['r_hi']:.2f})", "sufficient conditions, plug-in"],
            ["longest / second H1 bar", f"{num(d['barcode']['h1_longest'])} / {num(d['barcode']['h1_second'])}", "lift nerve (flag complex)"],
            ["H1 bar, shuffled 95%", num(d["barcode"]["h1_null_95"]), f"{len(d['barcode']['h1_null'])} shuffles; weak null"],
            ["cell layout error", _deg(d["cell_layout"]["median_error_deg"]), "angle of each cell in the co-firing layout vs its preferred direction"],
            ["manifold error (95% interval)", f"{_deg(d['manifold']['median_error_deg'])} ({_deg(d['manifold']['ci95_deg'][0])}–{_deg(d['manifold']['ci95_deg'][1])})", "block bootstrap over 60 s blocks"],
            ["manifold error, shuffled", ", ".join(_deg(v) for v in d["manifold"]["null_median_error_deg"]), "each cell's rate shifted in time"],
            ["Isomap eigenvalue ratios λ2/λ1, λ3/λ2", f"{num(d['manifold']['eig_ratio_2_1'])}, {num(d['manifold']['eig_ratio_3_2'])}", "a ring has two comparable top eigenvalues"],
        ]  # fmt: skip
        L += table(["quantity", "value", "meaning"], rows) + [""]
        if "dimension" in d:
            dd = d["dimension"]
            rows = [[f"{x['max_ratio']:g}", x["bound"], h["bound"], x.get("n_chordless_cycles", ""), x.get("n_octahedra", "")]
                    for x, h in zip(dd["plain"], dd["holdout"])]  # fmt: skip
            L += ["Dimension lower bound (numerical):", ""]
            L += table(["r", "bound (same bins)", "bound (held out)", "chordless cycles", "octahedra"], rows)
            L += ["", f"Shuffled spikes (consensus over r): {dd['null_plain_consensus']}.", ""]
            if ("dimension", "") in figures:
                L += [f"![dimension]({figures[('dimension', '')]})", ""]
        L += loop_bands_lines(d.get("loop_bands"), figures.get((name, "loops")), heading="####")
        if "lift_bands" in d:
            L += loop_bands_lines(d["lift_bands"], figures.get((name, "loops_lift")), heading="####")
    return L


# --------------------------------------------------------------------------- run
def run_ring_report(cfg: ReportConfig, argv=None, progress=print) -> tuple[Path, bool]:
    t_start = time.time()
    out = Path(cfg.out)
    out.mkdir(parents=True, exist_ok=True)
    progress(f"loading {cfg.dataset} ...")
    rec, spec = load_circular(cfg, progress)
    progress(f"  {len(rec.spikes)} units; epoch {rec.meta['epoch_label']!r}; cell sets: {', '.join(cfg.cell_sets)}")
    params = {**RING_DEFAULTS, **cfg.ring_params}
    results: dict = {}
    timings, errors = {}, {}
    code = None
    for k, cells in enumerate(cfg.cell_sets):
        t0 = time.time()
        try:
            res = ring_analysis(
                rec, cells=cells, params=params, ratios=cfg.ring_ratios, n_shuffles=cfg.shuffles,
                dimension=("dimension" in cfg.sections and k == 0), dimension_ratios=cfg.ratios,
                dimension_max_size=cfg.dimension_max_size, dimension_shuffles=cfg.dimension_shuffles,
                seed=cfg.seed, code=code, progress=progress,
            )  # fmt: skip
            code = res.objects["code"]
            res.data["verdict"] = verdict(res.data)
            bands = loop_bands(
                code.active[:, res.objects["idx"]], code.blocks, level=cfg.band_level,
                resamples=cfg.band_resamples, max_cells=cfg.band_max_cells, unit="block", seed=cfg.seed,
            )  # fmt: skip
            res.data["loop_bands"] = bands.as_dict()
            res.objects["bands"] = bands
            lb = lift_bands(
                code.active[:, res.objects["idx"]], code.blocks, level=cfg.band_level,
                resamples=cfg.band_resamples, max_cells=cfg.band_max_cells, unit="block", seed=cfg.seed,
            )  # fmt: skip
            res.data["lift_bands"] = lb.as_dict()
            res.objects["lift_bands"] = lb
            results[cells] = res
            progress(f"  {cells}: ring {res.data['verdict']['verdict']}, {time.time() - t0:.0f} s")
        except RingError as err:
            results[cells] = str(err)
            progress(f"  {cells}: skipped ({err})")
        except Exception as err:  # noqa: BLE001 - keep the other cell sets
            results[cells] = f"{type(err).__name__}: {err}"
            errors[cells] = traceback.format_exc(limit=3)
            progress(f"  {cells}: error ({err})")
        timings[cells] = round(time.time() - t0, 1)

    figures: dict = {}
    if cfg.figures != "none":
        for name, res in results.items():
            if isinstance(res, str):
                continue
            title = f"{rec.name}, {name} cells ({res.data['n_cells']}): ring {res.data['verdict']['verdict']}"
            figures[(name, "ring")] = ring_figure(rec, res, title, cfg, out, f"figures/ring_{name}.{cfg.figure_format}")
            if res.objects["bands"].status == "ok":
                figures[(name, "loops")] = loop_bands_figure(
                    res.objects["bands"], f"{rec.name}, {name} cells", cfg, out,
                    f"figures/loops_{name}.{cfg.figure_format}",
                )  # fmt: skip
            if res.objects["lift_bands"].status == "ok":
                figures[(name, "loops_lift")] = loop_bands_figure(
                    res.objects["lift_bands"], f"{rec.name}, {name} cells", cfg, out,
                    f"figures/loops_lift_{name}.{cfg.figure_format}",
                )  # fmt: skip
            if "dimension" in res.data:
                figures[("dimension", "")] = dimension_ring_figure(
                    res.data["dimension"], cfg, out, f"figures/dimension.{cfg.figure_format}"
                )

    prov = dict(
        command=command_line(argv), generated_utc=utc_now(), seconds_total=time.time() - t_start,
        software=software(), git=git_info(),
        data={**data_identity(rec.meta), **{k: rec.meta.get(k) for k in ("angle_series", "angle_unit", "epoch_label", "epoch")}},
        warnings=[], timings=timings, errors=errors,
    )  # fmt: skip
    lines = [f"# Ring report: {rec.name}", ""]
    if spec is not None:
        lines += [f"*{spec.summary}* Known geometry: {spec.geometry}.", ""]
    lines += ["## Summary", ""] + summary_lines(rec, spec, cfg, results) + [""]
    lines += ["### How to read the summary", ""] + [f"- {t}" for t in RING_RULE_TEXT] + [""]
    if "relations" in cfg.sections:
        lines += ["*The receptive-field relation scan (section `relations`) assumes interval fields on a line and is "
                  "not run for a circle.*", ""]  # fmt: skip
    lines += technical_lines(results, figures)
    lines += ["## Options and provenance", "",
              f"Options: `config.json` (repeat with `neurocodes report --config config.json`). Ring parameters: "
              f"`{json.dumps(params)}`.", "",
              f"Data: {json.dumps(prov['data'])}", "",
              f"Software: {json.dumps(prov['software'])}; code commit {(prov['git'] or {}).get('commit', 'unknown')}.", ""]  # fmt: skip
    (out / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    payload = dict(
        variable="head_direction",
        recording=dict(name=rec.name, **{k: v for k, v in rec.meta.items() if k not in ("asset_url",)}),
        results={k: (v if isinstance(v, str) else v.data) for k, v in results.items()},
        rules=RING_RULES,
    )
    (out / "results.json").write_text(json.dumps(nan_to_none(payload), indent=1, default=str) + "\n", encoding="utf-8")
    cfg.save(out / "config.json")
    prov["outputs"] = {str(p.relative_to(out)): sha256(p) for p in sorted(out.rglob("*"))
                       if p.is_file() and p.name != "provenance.json"}  # fmt: skip
    (out / "provenance.json").write_text(json.dumps(nan_to_none(prov), indent=1, default=str) + "\n", encoding="utf-8")
    return out, not errors
