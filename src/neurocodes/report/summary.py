"""The plain-language summary: fixed sentences filled with numbers from the results, by stated rules.

Nothing here computes a statistic.  Every sentence is a template whose numbers
are copied from the section results, and the few yes/no readings use the rules
in :data:`RULES`, which the report prints under "How to read the summary".
The wording follows ``docs/results/track-topology.md``: the reliable readouts
today are the reconstruction and the layout; the H1 bar against a shuffle null
is weak evidence and is never turned into a claim that the map "is a loop".
"""

from __future__ import annotations

import math

from .analyses import SectionResult
from .config import ReportConfig
from .sources import Run, TrackRecording

#: the rules behind the yes/no readings, printed in the report
RULES = {
    "min_cells_map": 40,  # docs/results/track-topology.md, point 5: "about 40 or more cells seem to be needed"
    "alpha_relations": 0.05,  # recall counts as above chance when the shuffle p-value is at most this
    "good_error_share": 0.5,  # reconstruction error at most this share of the error of guessing
}

RULE_TEXT = [
    f"**Enough cells.** A run with at least {RULES['min_cells_map']} place cells is read as a map; with fewer, the "
    "population picture is usually too sparse to read (results page, point 5), and the summary says so.",
    f"**Better than guessing.** Position is reconstructed from the spikes' shape alone. It counts as clearly better "
    f"than guessing when the median error is at most {RULES['good_error_share']:.0%} of the error of a random guess "
    "(a quarter of the axis length).",
    "**Loops.** A loop-like feature is reported when the longest H1 bar of the co-firing nerve is longer than the 95th "
    "percentile of the same bar in shuffled data. The shuffle destroys all structure, so this is a weak test: it is "
    "shown, never used to call the map a loop.",
    f"**Relations.** The recovered share counts as above chance when its empirical p-value against shuffled spikes is at most {RULES['alpha_relations']}. "
    "Recall is dominated by relations that sparse firing makes easy (for example, far-apart fields never co-fire), so a "
    "recall close to the shuffled value means the test cannot tell the real structure from sparsity.",
    "**Dimension.** The reported number is the *confirmed* lower bound (found on one half of the bins, confirmed on the "
    "other with calibrated tests), at the largest value reached at half or more of the thresholds r. It is a lower bound "
    "for convex receptive fields, not an estimate of the map's true dimension.",
]


def _f(x, nd=2) -> str:
    return "n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{nd}f}"


def _cm(m) -> str:
    return f"{100 * m:.0f} cm"


def find(results: list[SectionResult], section: str, run: str, key: str | None = None) -> list[SectionResult]:
    return [r for r in results if r.section == section and r.run == run and (key is None or r.key == key)]


def map_readout(res: SectionResult) -> dict:
    """The reading of one map result: 'curve', 'inconclusive' or 'none', with the reason."""
    if res.status != "ok":
        return dict(reading="none", reason=res.reason)
    d = res.data
    ratio = d["manifold_median_error_m"] / d["chance_error_m"] if d["chance_error_m"] else float("nan")
    few = d["n_cells"] < RULES["min_cells_map"]
    good = ratio <= RULES["good_error_share"]
    loop = d["h1_longest"] > d["h1_longest_null_95"]
    if good and not few:
        reading, reason = "curve", "the population manifold reconstructs position much better than guessing"
    elif few:
        reading = "inconclusive"
        reason = f"only {d['n_cells']} place cells (the map needs about {RULES['min_cells_map']} or more)"
        if good:
            reason += ", although the reconstruction is better than guessing"
    else:
        reading, reason = "inconclusive", "the reconstruction is not clearly better than guessing"
    return dict(reading=reading, reason=reason, error_vs_guess=ratio, loop_beyond_shuffle=bool(loop), few_cells=few)


def _map_text(run: Run, res: SectionResult) -> list[str]:
    if res.status != "ok":
        return [f"- **{run.label.capitalize()}:** map not computed ({res.reason})."]
    d, rd = res.data, map_readout(res)
    lines = [f"- **{run.label.capitalize()}** ({d['n_cells']} place cells, {d['n_laps']} laps)."]
    err, chance = _cm(d["manifold_median_error_m"]), _cm(d["chance_error_m"])
    if rd["reading"] == "curve":
        lines.append(
            f"  The population's activity lies along a curve: reading position off that curve, with no use of "
            f"position or time order, is off by {err} (median), against about {chance} for a random guess."
        )
    elif rd["reading"] == "inconclusive":
        lines.append(
            f"  The map is not conclusive here: {rd['reason']}. The median reconstruction error is {err} "
            f"(a random guess gives about {chance})."
        )
    lines.append(
        f"  Ordering the cells by co-firing alone matches the order of their fields (|ρ| = {_f(d['layout_rho'])}; "
        f"shuffled spikes: {_f(d['layout_rho_null_mean'])})."
    )
    if rd["loop_beyond_shuffle"]:
        lines.append(
            f"  A loop-like feature in the co-firing nerve is longer than in shuffled data ({_f(d['h1_longest'])} against "
            f"{_f(d['h1_longest_null_95'])}). Because the shuffle null is weak, this is a prompt to look, not evidence of a loop."
        )
    else:
        lines.append("  No loop-like feature is longer than in shuffled data.")
    from .render import loop_bands_sentence  # render imports this module

    for key in ("loop_bands", "lift_bands"):
        if (sentence := loop_bands_sentence(res.data.get(key))) is not None:
            lines.append("  " + sentence)
    if run.name == "both":
        lines.append(
            "  For the two directions together, whether the map closes into a loop depends on the scale; see "
            "`docs/results/track-topology.md`."
        )
    return lines


def _dimension_text(rec: TrackRecording, run: Run, res: SectionResult) -> list[str]:
    if res.status != "ok":
        return [f"- **{run.label.capitalize()}:** dimension bound not computed ({res.reason})."]
    d = res.data
    b = d["calibrated_consensus"]
    line = (
        f"- **{run.label.capitalize()}:** the confirmed lower bound on the dimension is **{b}** "
        f"(from {d['n_cells']} cells); the same cells without confirmation on held-out data give {d['plain_consensus']}."
    )
    if d.get("null_calibrated_consensus"):
        top = max(d["null_calibrated_consensus"])
        line += f" On shuffled spikes the confirmed bound never exceeds {top} in {d['n_shuffles']} shuffles."
    if rec.convex_dimension is not None:
        if b <= rec.convex_dimension:
            line += (
                f" This is consistent with the known geometry, which needs {rec.convex_dimension} dimension"
                f"{'s' if rec.convex_dimension != 1 else ''} for convex fields."
            )
        else:
            line += (
                f" This is *above* what the known geometry needs for convex fields ({rec.convex_dimension}); "
                "check for cells with several fields, noise or too short a session before reading anything into it."
            )
    return [line]


def _relations_text(run: Run, results: list[SectionResult]) -> list[str]:
    out = []
    for res in results:
        label = f"{run.label.capitalize()}, {res.key} test"
        if res.status != "ok":
            out.append(f"- **{label}:** not computed ({res.reason}).")
            continue
        d = res.data
        s = (
            f"- **{label}:** from spikes alone the method recovers {_f(100 * d['relations_recall'], 0)}% of the "
            f"receptive-field relations implied by the measured fields, and {_f(100 * d['relations_precision'], 0)}% of "
            f"the relations it reports are correct"
        )
        if "null_recall_mean" in d:
            s += f"; with shuffled spikes the recovered share is {_f(100 * d['null_recall_mean'], 0)}% on average"
            if d["p_recall"] <= RULES["alpha_relations"]:
                s += f" (empirical p = {_f(d['p_recall'], 3)}: above chance)"
            else:
                s += f" (empirical p = {_f(d['p_recall'], 3)}: not clearly above chance)"
        out.append(s + ".")
    return out


def build_summary(
    rec: TrackRecording,
    cfg: ReportConfig,
    runs: list[Run],
    results: list[SectionResult],
    warnings: list[str],
) -> list[str]:
    """Markdown lines of the plain-language summary."""
    L: list[str] = []
    meta = rec.meta
    L.append(
        f"This report analyses one recording ({rec.name}): {meta.get('units_used', len(rec.spikes))} neurons "
        f"({meta.get('cell_selection', 'all units')}) recorded while an animal ran laps on a track of "
        f"{rec.track_length:g} m. It asks what *shape* the population's activity draws, how many dimensions that "
        "shape needs, and how sure we can be."
    )
    if rec.geometry:
        L.append(
            f"For this dataset the true geometry is known: {rec.geometry}. The report checks the answer against it."
        )
    else:
        L.append("The geometry of this dataset is not known to the tool, so nothing here is graded against a truth.")
    if "map" in cfg.sections:
        L += ["", "**What shape does the population draw?**", ""]
        for run in runs:
            for res in find(results, "map", run.name):
                L += _map_text(run, res)
    if "dimension" in cfg.sections:
        L += ["", "**How many dimensions?**", ""]
        for run in runs:
            for res in find(results, "dimension", run.name):
                L += _dimension_text(rec, run, res)
    if "relations" in cfg.sections:
        L += ["", "**Can the receptive-field structure be recovered from spikes alone?**", ""]
        for run in runs:
            L += _relations_text(run, find(results, "relations", run.name))
        tests = list(cfg.relation_tests)
        if tests == ["poisson"]:
            L.append(
                "- The relation test used is the package default, `poisson`, which treats time bins as independent and "
                "can accept too many relations when activity comes in bursts. The calibrated alternative (`thinned`) is "
                "available with `--relation-test thinned` (or both: `--relation-test poisson,thinned`); which one "
                "should be the default is an open decision (`research/DECISIONS.md`, Q-1)."
            )
    L += ["", "**What this does not show.**", ""]
    L += [
        "- The dimension is a *lower bound* that assumes convex receptive fields; it does not prove the map is a line "
        "or a loop.",
        "- Cells are chosen as place cells using position, and the results are graded against position. The map "
        "readouts themselves use spikes only.",
        "- This is one session. Nothing here says the result holds for other animals or sessions.",
    ]
    for w in warnings:
        L.append(f"- Note: {w}.")
    return L
