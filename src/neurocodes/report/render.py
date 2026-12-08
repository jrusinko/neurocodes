"""Assemble ``report.md``: plain-language summary first, then technical details, uncertainty, options and provenance."""

from __future__ import annotations

import math

from .analyses import SectionResult
from .config import SECTIONS, ReportConfig
from .sources import Run, TrackRecording
from .summary import RULE_TEXT, build_summary, find, map_readout

#: what the numbers of the map section mean (neurocodes.topology.track_topology)
MAP_STATS = [
    ("n_cells", "place cells used", "cells with a measured place field, enough peak rate and spatial information"),
    ("n_laps", "laps", "laps analysed in this run"),
    ("n_time_bins", "time bins", "50 ms bins inside the laps (the pipeline default)"),
    (
        "null_threshold",
        "co-firing threshold",
        "score above which a pair of cells co-fires beyond chance: the 99th percentile of shuffled pairs",
    ),
    (
        "edges_beyond_chance",
        "pairs beyond chance",
        "number of cell pairs above that threshold (the edges of the co-firing nerve)",
    ),
    (
        "edge_precision",
        "share of those that overlap",
        "fraction of those pairs whose measured fields overlap (grading; uses position)",
    ),
    (
        "edge_recall",
        "share of overlapping pairs found",
        "fraction of overlapping field pairs that are above the threshold",
    ),
    (
        "auc_lift_present",
        "AUC of the lift score",
        "how well the co-firing score separates overlapping from non-overlapping pairs (0.5 = chance, 1 = perfect)",
    ),
    (
        "components_beyond_chance",
        "pieces (H0) at the threshold",
        "connected pieces of the co-firing nerve at the threshold",
    ),
    ("loops_beyond_chance", "loops (H1) at the threshold", "loops alive in the co-firing nerve at the threshold"),
    ("h1_longest", "longest H1 bar", "persistence of the longest loop-like feature of the co-firing nerve"),
    (
        "h1_longest_null_95",
        "same, shuffled data (95th percentile)",
        "what shuffled spikes give; a weak null (see the summary rules)",
    ),
    (
        "field_components_at_0_3",
        "pieces of the field nerve (30%)",
        "connected pieces of the nerve of the measured fields at the 30% field threshold",
    ),
    (
        "field_loops_at_0_3",
        "loops of the field nerve (30%)",
        "loops of that nerve; short ones come from cells with two fields",
    ),
    (
        "layout_rho",
        "layout order vs field order, |ρ|",
        "Spearman correlation between the cell order from co-firing alone and the order of the field peaks",
    ),
    ("layout_rho_null_mean", "same, shuffled spikes (mean)", "chance level of the previous row"),
    (
        "decoded_rho",
        "cell-order decoding, |ρ|",
        "correlation between position read from the cell layout and true position",
    ),
    ("decoded_rho_null_mean", "same, shuffled spikes (mean)", "chance level of the previous row"),
    ("decoded_median_error_m", "cell-order decoding error (m)", "median error of that reading, on the track's scale"),
    (
        "manifold_rho",
        "population manifold vs position, |ρ|",
        "correlation between arc length along the population manifold and true position",
    ),
    (
        "manifold_median_error_m",
        "manifold reconstruction error (m)",
        "median error of position read off the manifold, on the track's scale",
    ),
    ("chance_error_m", "error of a random guess (m)", "a quarter of the axis length"),
    (
        "median_bin_dropout",
        "dropout, per bin",
        "median share of 50 ms bins inside its own field in which a cell is silent",
    ),
    ("median_pass_dropout", "dropout, per pass", "median share of passes through its field that a cell skips entirely"),
]

GLOSSARY = [
    ("Place cell", "a neuron that fires when the animal is in one stretch of the track (its *field*)."),
    (
        "Co-firing nerve",
        "a graph with one vertex per cell and an edge between cells that fire together more than chance. If fields are intervals on a line, the nerve has the shape of the line.",
    ),
    (
        "Lift",
        "observed co-firing divided by the co-firing expected if two cells were independent, computed on laps where both fired; independent dropout leaves it unchanged.",
    ),
    (
        "Barcode, H0 and H1",
        "a record of which pieces (H0) and loops (H1) of the nerve appear and disappear as the co-firing threshold is lowered; long bars are features, short bars are noise.",
    ),
    (
        "Certified and possible loop counts",
        "for two co-firing levels s > t: at least (certified) and at most (possible) this many loops of the population's barcode live from s down to t, with the stated confidence. Two options are shown: exact for independent time bins, and an approximate lap bootstrap. Provisional (theory note T4, proofs not yet reviewed).",
    ),
    (
        "Population manifold",
        "the cloud of population activity vectors, one point per time bin. If it is a curve, the population is drawing a line.",
    ),
    (
        "Shuffled spikes (null)",
        "each cell's spikes circularly shifted by its own random amount: every cell keeps its firing statistics, and all alignment between cells is destroyed. It shows what chance looks like.",
    ),
    (
        "Dimension lower bound",
        "if the receptive fields are convex sets in d-dimensional space, the structure of the co-firing complex forces d to be at least some number. The tool reports the largest bound it can *confirm*.",
    ),
    (
        "Confirmed on held-out bins",
        "witnesses of the bound are searched on one half of the time blocks and tested on the other half, so that picking the best-looking witness cannot create the evidence.",
    ),
    (
        "Calibrated test",
        "a significance test that stays valid when activity comes in bursts (neighbouring time bins are not independent).",
    ),
    (
        "Relation",
        "a statement about receptive fields read from a code: for example 'cell i is active only if cell j is' (field i inside field j), or 'cells i and j are never active together' (disjoint fields).",
    ),
]


def nan_to_none(x):
    """Replace NaN/inf by None, recursively, so that the JSON is valid."""
    if isinstance(x, float):
        return x if math.isfinite(x) else None
    if isinstance(x, dict):
        return {k: nan_to_none(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [nan_to_none(v) for v in x]
    try:
        import numpy as np

        if isinstance(x, np.generic):
            return nan_to_none(x.item())
        if isinstance(x, np.ndarray):
            return nan_to_none(x.tolist())
    except ImportError:  # pragma: no cover
        pass
    return x


def num(x, nd=2) -> str:
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "n/a"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, int):
        return str(x)
    return f"{x:.{nd}f}"


def table(header: list[str], rows: list[list]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return out


def key_numbers(rec: TrackRecording, cfg: ReportConfig, runs: list[Run], results: list[SectionResult]) -> list[str]:
    header = ["Run", "Place cells", "Laps"]
    if "map" in cfg.sections:
        header += ["Reconstruction error (random guess)", "Layout \\|ρ\\| (shuffled)", "Longest H1 (shuffled 95%)"]
    if "dimension" in cfg.sections:
        header += ["Dimension bound: confirmed (unconfirmed)"]
    if "relations" in cfg.sections:
        header += ["Relations recalled (shuffled)"]
    rows = []
    for run in runs:
        m = find(results, "map", run.name)
        d = find(results, "dimension", run.name)
        rels = find(results, "relations", run.name)
        m = m[0] if m and m[0].status == "ok" else None
        d = d[0] if d and d[0].status == "ok" else None
        rel_ok = next((r for r in rels if r.status == "ok"), None)
        cells = m.data["n_cells"] if m else rel_ok.data["n_cells"] if rel_ok else d.data["n_cells"] if d else "n/a"
        laps = len(run.laps)
        row = [run.name, cells, laps]
        if "map" in cfg.sections:
            if m:
                s = m.data
                row += [
                    f"{100 * s['manifold_median_error_m']:.0f} cm ({100 * s['chance_error_m']:.0f} cm)",
                    f"{num(s['layout_rho'])} ({num(s['layout_rho_null_mean'])})",
                    f"{num(s['h1_longest'])} ({num(s['h1_longest_null_95'])})",
                ]
            else:
                row += ["not computed"] * 3
        if "dimension" in cfg.sections:
            row += [f"{d.data['calibrated_consensus']} ({d.data['plain_consensus']})" if d else "not computed"]
        if "relations" in cfg.sections:
            parts = []
            for r in rels:
                if r.status == "ok":
                    s = r.data
                    nul = f" ({num(100 * s['null_recall_mean'], 0)}%)" if "null_recall_mean" in s else ""
                    parts.append(f"{r.key}: {num(100 * s['relations_recall'], 0)}%{nul}")
            row += ["; ".join(parts) if parts else "not computed"]
        rows.append(row)
    return table(header, rows)


def _cp(c, p) -> str:
    return f"at least {c}, at most {'?' if p is None else p}"


def loop_bands_lines(d: dict | None, figure: str | None, heading: str = "####") -> list[str]:
    """Technical text for both loop-count options (``neurocodes.report.bands``); ``d`` is ``LoopBands.as_dict()``."""
    lift = bool(d) and d.get("score") == "lift"
    title = "Loops of the map's own barcode, with confidence (provisional)" if lift else "Loops with confidence (provisional)"
    L = [f"{heading} {title}", ""]
    if not d:
        return L + ["Not computed.", ""]
    if d["status"] != "ok":
        return L + [f"Not computed: {d['reason']}.", ""]
    if lift:
        return L + _lift_lines(d, figure)
    L += [
        f"How many loops of the co-firing barcode are real? Both options of `docs/theory/barcode-band.md` (T4) are "
        f"shown, at confidence {d['level']:.0%}, as decided on 7 December 2026 until their mathematics is better "
        "understood. They are computed for the filtration the note covers: the co-firing ratio ν of every group of up "
        f"to {d['max_size']} cells over all {d['n_bins']} bins, log scale clipped to [{d['floor']:g}, {d['cap']:g}]. "
        "This is not the lift barcode drawn in the map figure, so the bars differ; that barcode has its own bands "
        "(next subsection).",
        "",
        f"- **Exact counts** (Theorem B2): a box for every group's ratio, valid simultaneously at any recording length "
        f"*if time bins are independent*. Here they are not (smoothing, {d['unit']}s), so these counts are optimistic. "
        f"Uniform width implied by the box: ±{num(d['kl_eta'])} (log scale).",
        f"- **{d['unit'].capitalize()} bootstrap** (Proposition B3): {d['resamples']} resamples of the {d['n_units']} "
        f"{d['unit']}s; band ±{num(d['boot_eta'])} (log scale). It allows for dependence within a {d['unit']} and is "
        "approximate (coverage 0.86 to 0.91 at nominal 0.90 on simulated rings); with few "
        f"{d['unit']}s it is less reliable.",
        "",
    ]
    if figure:
        L += [f"![Loops with confidence]({figure})", ""]
    if not d["intervals"]:
        L += ["The estimated ratio barcode has **no loop** (no H1 bar), so there is nothing to count.", ""]
    else:
        rows = _bands_rows(d, lambda r: _cp(r["kl_certified"], r["kl_possible"]))
        L += table(
            ["H1 bar (ratio, birth → death)", "counted from s → t", "exact (independent bins)",
             f"{d['unit']} bootstrap (approximate)", "matched to a real loop (bar longer than 2η)"],
            rows,
        ) + [""]  # fmt: skip
        L += [
            f"{len(d['h1_bars'])} H1 bar(s) in all; the longest {len(d['intervals'])} are examined at the inner third "
            "of each bar. 'At least a' (certified): with the stated confidence, at least a loops of the population "
            "barcode live from s down to t. 'At most b' (possible): at most b do; '?' means the box is too wide for an "
            "upper bound. A bar longer than 2η is matched to a real bar of the population barcode, alive at least over "
            "the stated range of ratios (Corollary B1′); that range is narrower than the bar, so a matched bar can "
            "still have a certified count of 0 from s to t.",
            "",
        ]
    L += [
        "Read with care: a certified loop is a loop of **these cells' co-firing**, not necessarily of the stimulus "
        "space. Fields that are intervals on a line can produce a long, certified loop (Proposition P5); the count "
        "equals the space's loops only when s and t lie in the window of Theorem T1 (Theorem B4), which the barcode "
        "does not show. The proofs are the project's informal proofs and await independent review.",
        "",
    ]
    return L


def _bands_rows(d: dict, exact_cell) -> list[list]:
    rows = []
    for r in d["intervals"]:
        rows.append([
            f"{num(math.exp(r['birth']))} → {num(math.exp(r['death']))}",
            f"{num(r['s_ratio'])} → {num(r['t_ratio'])}",
            exact_cell(r),
            _cp(r["boot_certified"], r["boot_possible"]),
            _match(r.get("kl_matched"), "exact") + "; " + _match(r.get("boot_matched"), "bootstrap"),
        ])  # fmt: skip
    return rows


def _lift_exact(unit: str):
    def cell(r) -> str:
        if r["kl_certified"] == 0 and r["kl_possible"] is None:
            return f"not certified (valid, but needs of order 10^4 {unit}s: Proposition L)"
        return _cp(r["kl_certified"], r["kl_possible"])

    return cell


def _lift_lines(d: dict, figure: str | None) -> list[str]:
    """Text for the bands of the lap-conditioned lift (note, Section 10)."""
    u = d["unit"]
    f = d.get("bar_floor", 1.0)
    fl = "log-lift 0 (lift 1, independence)" if f >= 1 else f"lift {f:g} (log-lift {math.log(f):.2f}; below independence)"
    never = d.get("never_cofire_above_floor", 0)
    L = [
        f"The same two options for the barcode drawn in the map figure: the flag complex of the lap-conditioned lift, "
        f"filtered down to {fl} (`docs/theory/barcode-band.md`, Section 10). The bands are computed for the "
        f"prior-free lift; the report's score adds a prior of {d['prior']:g}, which moves each co-firing pair above the "
        f"floor by at most {num(d['prior_gap'])} on the log scale (Lemma of 10.4), so the bars here can differ slightly "
        "from the figure's."
        + (f" The prior also lifts {never} pair(s) that **never co-fire** above the floor (score log(1/(E+1)) with "
           "expected count E small); they are edges of the figure's barcode but not of this one."
           if never else ""),
        "",
        f"- **Exact lap box** (Theorem B6): KL intervals for four per-{u} sums of every pair, valid for independent "
        f"{u}s of at most {d['lap_max']} bins. It is valid but cannot certify anything until there are of order 10^4 "
        f"{u}s (Proposition L: pairs that never co-fire cannot be bounded below the floor sooner); here there are "
        f"{d['n_units']}. Uniform width implied: ±{num(d['kl_eta'])} (log scale).",
        f"- **{u.capitalize()} bootstrap** (Proposition B7): {d['resamples']} resamples of the {d['n_units']} {u}s; "
        f"band ±{num(d['boot_eta'])} (log scale). Approximate: on a simulated ring with 444 laps its coverage was 0.865 to "
        f"0.900 at nominal 0.90 and it pinned the loop in every run; with few {u}s it is less reliable.",
        "",
    ]
    if figure:
        L += [f"![Loops of the map's barcode]({figure})", ""]
    if not d["intervals"]:
        L += [f"The lift barcode has **no loop** above lift {f:g}, so there is nothing to count.", ""]
    else:
        L += table(
            ["H1 bar (lift, birth → death)", "counted from s → t", "exact lap box", f"{u} bootstrap (approximate)",
             "matched to a real loop (bar longer than 2η)"],
            _bands_rows(d, _lift_exact(u)),
        ) + [""]  # fmt: skip
        L += [f"{len(d['h1_bars'])} H1 bar(s) above lift {f:g}; the longest {len(d['intervals'])} are examined at the "
              "inner third of each bar, as above.", ""]  # fmt: skip
    L += [
        "Two conditions, beyond the caveats above, before a counted loop is a loop of the space (Theorem B4-F):",
        "",
        f"- **The floor.** The barcode stops at lift {f:g}. It shows the space's loop only if every pair of truly "
        f"overlapping fields has lift above {f:g}, and only at levels above every non-overlapping pair (the pair window "
        "of Theorem B4-F). Weakly overlapping fields can fall below the floor, and then the complex above it is not the "
        "nerve of the fields; its loop may still be right, but no theorem says so. A floor below 1 (the default 0.2) "
        "lets weak overlaps enter, at the price of more short bars near the floor.",
        "- **The flag complex.** A group enters as soon as all its pairs have, so it can fill a real loop: three arcs "
        "that pairwise overlap and together cover a circle give a filled triangle and no loop (Lemma F; worked example 1 "
        "of the note). For arcs that never cover the circle in this way the complex is right (Corollary F1).",
        f"- The lift conditions on {u}s where both cells fired; when {u}s do not cross every field it is its own "
        "quantity, not the per-bin lift (Proposition P6).",
        "",
    ]
    return L


def _match(m, name: str) -> str:
    return f"{name}: no" if not m else f"{name}: yes, alive {num(m[0])} → {num(m[1])}"


def _plain(c, p) -> str:
    up = f" and at most {p}" if p is not None else ", with no upper bound from this much data"
    return f"at least {c} loop{'s' if c != 1 else ''}{up}"


def loop_bands_sentence(d: dict | None) -> str | None:
    """One plain-language line for the summary, or None."""
    if not d or d.get("status") != "ok":
        return None
    level = f"{d['level']:.0%}"
    if d.get("score") == "lift":
        if not d["intervals"]:
            return f"The map's own barcode has no loop above lift {d.get('bar_floor', 1.0):g} to count ({level}, provisional)."
        r = d["intervals"][0]
        exact = ("certifies nothing at this number of " + d["unit"] + "s (it is valid but needs of order 10^4)"
                 if r["kl_certified"] == 0 and r["kl_possible"] is None
                 else "gives " + _plain(r["kl_certified"], r["kl_possible"]))  # fmt: skip
        return (
            f"For the map figure's own barcode ({level}, provisional), the {d['unit']} bootstrap gives "
            f"{_plain(r['boot_certified'], r['boot_possible'])} from lift {num(r['s_ratio'])} down to "
            f"{num(r['t_ratio'])}; the exact {d['unit']} box {exact}. These are loops of the space only if every true "
            f"overlap has lift above {d.get('bar_floor', 1.0):g} and no group of fields covers the space without a common point."
        )
    if not d["intervals"]:
        return f"Loop counts ({level}, provisional): the co-firing ratio barcode has no loop to count."
    r = d["intervals"][0]
    m = r.get("boot_matched")
    matched = (
        f"The bar is longer than the bootstrap band, so a real co-firing loop lives at least from ratio {num(m[0])} "
        f"down to {num(m[1])}. "
        if m and r["boot_certified"] == 0
        else ""
    )
    return (
        f"Loop counts ({level}, provisional; two options): for the longest loop-like bar, from co-firing ratio "
        f"{num(r['s_ratio'])} down to {num(r['t_ratio'])}, the exact count gives "
        f"{_plain(r['kl_certified'], r['kl_possible'])}, but it assumes independent time bins, which these are not; "
        f"the {d['unit']} bootstrap, which allows for that, gives {_plain(r['boot_certified'], r['boot_possible'])}. "
        + matched
        + "A counted loop is a loop of these cells' co-firing, not necessarily of the space."
    )


def map_section(rec, runs, results, figures) -> list[str]:
    L = ["## 1. The map", "", SECTIONS["map"], ""]
    for run in runs:
        res = find(results, "map", run.name)
        if not res:
            continue
        res = res[0]
        L += [f"### {run.label.capitalize()}", ""]
        if res.status != "ok":
            L += [f"Not computed: {res.reason}.", ""]
            continue
        if figures.get(("map", run.name)):
            L += [f"![Map, {run.label}]({figures[('map', run.name)]})", ""]
            L += [
                "*Panels: (a) measured place fields and how many cover each point; (b) pairs of cells that co-fire beyond "
                "chance, drawn over the track; (c) layout of the co-firing nerve; (d) population manifold; (e) barcode of "
                "the nerve against the shuffle threshold; (f) barcode of the field nerve across field thresholds; (g) "
                "position read off the manifold against true position; (h) the same on single laps. Position is used only "
                "to shade, grade and select place cells.*",
                "",
            ]
        L += [f"Known geometry of this run: {run.expected}.", ""]
        rows = [[label, num(res.data.get(key)), meaning] for key, label, meaning in MAP_STATS if key in res.data]
        L += table(["Quantity", "Value", "Meaning"], rows) + [""]
        rd = map_readout(res)
        L += [f"Reading by the stated rules: **{rd['reading']}** ({rd['reason']}).", ""]
        L += loop_bands_lines(res.data.get("loop_bands"), figures.get(("loops", run.name)))
        if "lift_bands" in res.data:
            L += loop_bands_lines(res.data["lift_bands"], figures.get(("loops_lift", run.name)))
    return L


def relations_section(rec, cfg, runs, results, figures) -> list[str]:
    L = ["## 2. Relations", "", SECTIONS["relations"], ""]
    L += [
        f"Relation test(s): {', '.join(f'`{t}`' for t in cfg.relation_tests)}. `poisson` treats time bins as independent "
        "(valid only then, and anti-conservative under clumping); `thinned`, `episodes` and `shift` are the calibrated "
        "tests of `neurocodes.calibrated`. Acceptance: violations at most "
        f"{cfg.pipeline_params()['max_ratio']} of the number expected under independence and tail probability at most "
        f"{cfg.pipeline_params()['alpha']}; relations up to degree {cfg.pipeline_params()['max_degree']}.",
        "",
    ]
    for run in runs:
        rs = find(results, "relations", run.name)
        if not rs:
            continue
        L += [f"### {run.label.capitalize()}", ""]
        rows = []
        for res in rs:
            if res.status != "ok":
                rows.append([res.key, "not computed", res.reason] + [""] * 5)
                continue
            s = res.data
            rows.append(
                [
                    res.key,
                    s["relations_n_inferred"],
                    s["relations_n_truth"],
                    num(s["relations_recall"]),
                    num(s["relations_precision"]),
                    num(s.get("null_recall_mean")),
                    num(s.get("p_recall"), 3),
                    num(s.get("relations_detectable_recall")),
                ]
            )
        L += table(
            [
                "Test",
                "Relations found",
                "Implied by measured fields",
                "Recall",
                "Precision",
                "Recall, shuffled (mean)",
                "p (recall)",
                "Recall of detectable",
            ],
            rows,
        ) + [""]
        for res in rs:
            if res.status == "ok":
                for f in figures.get(("relations", run.name, res.key), []):
                    L += [f"![Relations, {run.label}, {res.key}]({f})", ""]
        for res in rs:
            if res.status == "ok" and res.data["strongest_relations"]:
                L += [f"Strongest relations found with the `{res.key}` test (smallest p):", ""]
                L += table(
                    ["Relation", "Violations seen", "Expected if independent", "p"],
                    [
                        [q["relation"], f"{q['observed']:.0f}", f"{q['expected']:.0f}", f"{q['p']:.2g}"]
                        for q in res.data["strongest_relations"][:5]
                    ],
                ) + [""]
    return L


def dimension_section(rec, cfg, runs, results, figures) -> list[str]:
    L = ["## 3. Dimension", "", SECTIONS["dimension"], ""]
    if figures.get("dimension"):
        L += [f"![Dimension lower bound]({figures['dimension']})", ""]
    L += [
        "Convex receptive fields in d dimensions force the co-firing complex to have no homology above degree d−1, so any "
        "witness of higher homology (an empty simplex, a chordless cycle, an octahedron) is a lower bound on d "
        "(`docs/theory/embedding-dimension.md`). *Unconfirmed* means witnesses found and tested on the same bins, which "
        "overstates; *confirmed* means found on one half of the time blocks and tested on the other.",
        "",
    ]
    for run in runs:
        ds = find(results, "dimension", run.name)
        if not ds:
            continue
        res = ds[0]
        L += [f"### {run.label.capitalize()}", ""]
        if res.status != "ok":
            L += [f"Not computed: {res.reason}.", ""]
            continue
        d = res.data
        L += [
            f"{d['n_cells']} cells ({d['n_place_cells']} place cells; "
            + (
                "cells whose field has several pieces were dropped"
                if d["single_field_only"]
                else "all place cells kept"
            )
            + f"), {d['n_bins']} time bins, spacing {d['spacing']} bins for the calibrated tests, sets of up to {d['max_size']} cells.",
            "",
        ]
        rows = []
        for i, r in enumerate(d["ratios"]):
            ex = d["calibrated"][i]["examples"]
            rows.append(
                [
                    r,
                    d["plain"][i]["bound"],
                    d["holdout"][i]["bound"],
                    d["calibrated"][i]["bound"],
                    ex[0] if ex else "none",
                ]
            )
        L += table(
            ["r", "Unconfirmed", "Confirmed (Poisson)", "Confirmed (calibrated)", "Strongest confirmed witness"], rows
        ) + [""]
        L += [
            f"Consensus over r: unconfirmed {d['plain_consensus']}, confirmed (Poisson) {d['holdout_consensus']}, "
            f"confirmed (calibrated) **{d['calibrated_consensus']}**. Pooled evidence that some witness of dimension 2 is real: "
            f"p = {d['evidence_dim2_p']:.3g} ({d['evidence_dim2_n_tested']} witnesses tested, Bonferroni).",
            "",
        ]
    return L


def uncertainty_section(cfg, runs, results) -> list[str]:
    L = [
        "## 4. How sure are we?",
        "",
        "Every headline number is set beside what *shuffled spikes* give (each cell's spikes shifted by its own random "
        "amount, laps joined end to end, so each cell keeps its firing statistics and all alignment is destroyed). "
        "With N shuffles the smallest empirical p-value is 1/(N+1).",
        "",
    ]
    rows = []
    for run in runs:
        for res in find(results, "map", run.name):
            if res.status == "ok":
                s = res.data
                rows += [
                    [
                        run.name,
                        "layout order vs field order, \\|ρ\\|",
                        num(s["layout_rho"]),
                        f"{num(s['layout_rho_null_mean'])} (mean)",
                        s["n_shuffles"],
                    ],
                    [
                        run.name,
                        "cell-order decoding, \\|ρ\\|",
                        num(s["decoded_rho"]),
                        f"{num(s['decoded_rho_null_mean'])} (mean)",
                        s["n_shuffles"],
                    ],
                    [
                        run.name,
                        "longest H1 bar",
                        num(s["h1_longest"]),
                        f"{num(s['h1_longest_null_95'])} (95th pct)",
                        s["n_shuffles"],
                    ],
                ]
        for res in find(results, "relations", run.name):
            if res.status == "ok":
                s = res.data
                if "null_recall_mean" in s:
                    rows.append(
                        [
                            run.name,
                            f"relation recall ({res.key})",
                            num(s["relations_recall"]),
                            f"{num(s['null_recall_mean'])} (mean); empirical p = {num(s['p_recall'], 3)}",
                            s["n_shuffles"],
                        ]
                    )
        for res in find(results, "dimension", run.name):
            if res.status == "ok":
                s = res.data
                if s.get("null_calibrated_consensus"):
                    rows.append(
                        [
                            run.name,
                            "dimension bound, confirmed",
                            s["calibrated_consensus"],
                            f"max {max(s['null_calibrated_consensus'])}",
                            s["n_shuffles"],
                        ]
                    )
                    rows.append(
                        [
                            run.name,
                            "dimension bound, unconfirmed",
                            s["plain_consensus"],
                            f"max {max(s['null_plain_consensus'])}",
                            s["n_shuffles"],
                        ]
                    )
                rows.append(
                    [
                        run.name,
                        "evidence for dimension ≥ 2 (p)",
                        f"{s['evidence_dim2_p']:.3g}",
                        "Bonferroni over tested witnesses",
                        "n/a",
                    ]
                )
    L += table(["Run", "Quantity", "Estimate", "Shuffled spikes", "Shuffles"], rows) + [""]
    L += [
        "Loops have their own confidence statements in section 1 (provisional), both for the co-firing ratio barcode "
        "and for the map figure's own barcode, each with an exact option and a lap bootstrap. What this does **not** include yet: confidence intervals from "
        "resampling laps for the other numbers, and a null for loops that keeps the track's structure (the H1 shuffle "
        f"null is weak). Single numbers are from one session and one seed (seed {cfg.seed}).",
        "",
    ]
    return L


def options_section(rec, cfg, prov) -> list[str]:
    p = cfg.pipeline_params()
    from ..pipeline import DEFAULTS

    L = ["## 5. What was run, and how to repeat it", ""]
    L += ["```", prov["command"], "```", ""]
    L += [
        "Exactly these options (also saved as `config.json`; repeat with `neurocodes report --config config.json`):",
        "",
    ]

    def show(v):
        if v is None:
            return "(default)"
        return "`" + (", ".join(map(str, v)) if isinstance(v, list) else str(v)) + "`"

    skip = {"params", "sim"} if cfg.dataset != "simulated" else {"params"}
    rows = [[k, show(v)] for k, v in cfg.to_dict().items() if k not in skip]
    L += table(["Option", "Value"], rows) + [""]
    L += [
        "Pipeline parameters (`neurocodes.pipeline.DEFAULTS`; changed ones marked; the relation test is the option `relation_tests` above):",
        "",
    ]
    L += table(
        ["Parameter", "Value", ""],
        [[k, f"`{v}`", "changed" if v != DEFAULTS[k] else ""] for k, v in p.items() if k != "relation_test"],
    ) + [""]
    L += ["Data:", ""]
    L += table(["Item", "Value"], [[k, f"`{v}`"] for k, v in prov["data"].items() if v is not None]) + [""]
    L += ["Software:", ""]
    L += table(["Package", "Version"], [[k, v] for k, v in prov["software"].items()]) + [""]
    if prov.get("git"):
        g = prov["git"]
        L += [f"Code: git commit `{g['commit']}`" + (" (with uncommitted changes)" if g.get("dirty") else "") + ".", ""]
    L += [f"Wall time: {prov['seconds_total']:.0f} s. Generated {prov['generated_utc']}.", ""]
    return L


def glossary_section() -> list[str]:
    return ["## Glossary", ""] + [f"- **{t}.** {d}" for t, d in GLOSSARY] + [""]


def render_report(
    rec: TrackRecording,
    cfg: ReportConfig,
    runs: list[Run],
    results: list[SectionResult],
    figures: dict,
    warnings: list[str],
    prov: dict,
) -> str:
    meta = rec.meta
    title = f"Neural-code report: {meta.get('dandiset_name') or rec.name}"
    L = [f"# {title}", ""]
    ident = (
        f"DANDI {meta['dandiset']}, `{meta['asset_path']}`"
        if meta.get("source") == "DANDI"
        else str(meta.get("source"))
    )
    L += [
        f"*Data: {ident}. Software: neurocodes {prov['software'].get('neurocodes', '?')}. Sections: {', '.join(cfg.sections)}.*",
        "",
    ]
    if meta.get("dandiset_citation"):
        L += [f"*Dataset citation (from DANDI): {meta['dandiset_citation']}*", ""]
    L += ["## Summary in plain language", ""] + build_summary(rec, cfg, runs, results, warnings) + [""]
    L += ["### Key numbers", ""] + key_numbers(rec, cfg, runs, results) + [""]
    L += ["### How to read the summary", ""] + [f"- {t}" for t in RULE_TEXT] + [""]
    L += ["---", "", "# Technical details", ""]
    if "map" in cfg.sections:
        L += map_section(rec, runs, results, figures)
    if "relations" in cfg.sections:
        L += relations_section(rec, cfg, runs, results, figures)
    if "dimension" in cfg.sections:
        L += dimension_section(rec, cfg, runs, results, figures)
    L += uncertainty_section(cfg, runs, results)
    L += options_section(rec, cfg, prov)
    L += glossary_section()
    return "\n".join(L).rstrip() + "\n"
