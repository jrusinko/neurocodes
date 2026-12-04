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
        "What this does **not** include yet: confidence intervals from resampling laps, and a null for loops that keeps "
        "the track's structure (the H1 shuffle null is weak). Single numbers are from one session and one seed "
        f"(seed {cfg.seed}).",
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
