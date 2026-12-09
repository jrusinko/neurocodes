"""One call from options to a report folder.

``run_report(cfg)`` loads the recording, builds the runs, runs the chosen
sections, draws the figures and writes::

    <out>/report.md         the report: plain-language summary, then technical details
    <out>/results.json      every number, machine-readable
    <out>/config.json       the resolved options (feed back with --config to repeat)
    <out>/provenance.json   command, software versions, data identity, code commit, timings, file hashes
    <out>/figures/*         the figures

A section that fails on one run (too few cells, a numerical error) is recorded
as skipped or failed in the report and the other results are kept.
"""

from __future__ import annotations

import json
import time
import traceback
from importlib.util import find_spec
from pathlib import Path

from .analyses import SectionResult, run_dimension, run_map, run_relations
from .config import ConfigError, ReportConfig
from .figures import dimension_figure, loop_bands_figure, map_figure, relations_figures
from .provenance import command_line, data_identity, git_info, sha256, software, utc_now
from .render import nan_to_none, render_report
from .sources import SourceError, build_runs, load_recording, parse_dataset, resolve_dandi, spec_for, variable_of
from .summary import map_readout


def missing_extras(cfg: ReportConfig) -> list[str]:
    """Optional dependencies this run needs but are not installed, each with the command that installs them.

    Checked before anything is loaded or computed, so a bare ``pip install neurocodes`` fails at once with the fix
    instead of after the analysis.
    """
    kind, _ = parse_dataset(cfg.dataset)
    missing = []
    need = ["pynwb", "h5py"] + (["remfile"] if kind == "dandi" else [])
    absent = [m for m in need if find_spec(m) is None] if kind in ("dandi", "file") else []
    if absent:
        missing.append(
            f"reading NWB files needs {', '.join(absent)}: pip install 'neurocodes[data]' (or 'neurocodes[report]')"
        )
    if cfg.figures != "none" and find_spec("matplotlib") is None:
        missing.append(
            "figures need matplotlib: pip install 'neurocodes[viz]' (or 'neurocodes[report]'), "
            "or run without figures (--figures none)"
        )
    return missing


def plan(cfg: ReportConfig) -> list[str]:
    """What a run would do, without loading the recording (for ``--dry-run``)."""
    kind, ident = parse_dataset(cfg.dataset)
    lines = [f"dataset:   {cfg.dataset}"]
    if kind == "dandi":
        asset = resolve_dandi(cfg)
        spec = spec_for(cfg)
        lines.append(f"session:   {asset.path} ({asset.size_gb:.1f} GB; only the tables are streamed)")
        lines.append(
            "known:     "
            + (
                spec.summary
                if spec
                else "no (give --cell-column, --position-series, --intervals-table if the defaults fail)"
            )
        )
    elif kind == "file":
        lines.append(f"file:      {ident}")
    elif kind in ("figshare", "simulated-torus"):
        from .openfield import FIGSHARE_DATASETS

        if kind == "figshare":
            known = FIGSHARE_DATASETS.get(ident)
            lines.append(
                f"figshare:  article {ident}" + (f": {known['summary']}" if known else " (not known to the tool)")
            )
            lines.append(f"session:   {cfg.session or (known or {}).get('default_session', '?')}")
            lines.append(
                f"data dir:  {cfg.data_dir or f'data/figshare-{ident}'}"
                + (" (download if missing)" if cfg.download else "")
            )
        else:
            lines.append("source:    simulated grid module on a torus (no download)")
        lines += [
            "sections:  shape",
            f"thresholds: {', '.join(f'{r:g}' for r in cfg.ratios)}; subsets of at most {cfg.max_cells} cells, {cfg.subsets} subset(s)",
            f"shuffles:  {cfg.shuffles}",
            f"output:    {cfg.out}/",
        ]
        return lines
    else:
        lines.append("source:    simulated linear track (no download)")
    if variable_of(cfg) == "head_direction":
        return lines + [
            "variable:  head direction (a circle): ring report",
            f"cell sets: {', '.join(cfg.cell_sets)} (dimension on the first)",
            f"epoch:     {cfg.epoch or 'the awake epoch with most tracked samples'}",
            f"sections:  {', '.join(s for s in cfg.sections if s != 'relations')}",
            f"shuffles:  map {cfg.shuffles}, dimension {cfg.dimension_shuffles}",
            f"figures:   {cfg.figures} ({cfg.figure_format})",
            f"output:    {cfg.out}/",
        ]
    lines += [
        f"sections:  {', '.join(cfg.sections)}",
        f"runs:      {', '.join(cfg.directions)}",
        f"relation tests: {', '.join(cfg.relation_tests)}",
        f"shuffles:  map {cfg.shuffles}, relations {cfg.relation_shuffles}, dimension {cfg.dimension_shuffles}",
        f"figures:   {cfg.figures} ({cfg.figure_format})",
        f"output:    {cfg.out}/",
    ]
    lines += [f"missing:   {m}" for m in missing_extras(cfg)]
    return lines


def run_report(cfg: ReportConfig, argv: list[str] | None = None, progress=print) -> tuple[Path, bool]:
    """Run the analysis and write the report folder.  Returns (folder, all_sections_ok)."""
    if parse_dataset(cfg.dataset)[0] in ("figshare", "simulated-torus"):
        from .openfield import run_openfield_report

        if cfg.figures != "none" and find_spec("matplotlib") is None:
            raise ConfigError("figures need matplotlib: pip install 'neurocodes[viz]', or run with --figures none")
        return run_openfield_report(cfg, argv, progress)
    if variable_of(cfg) == "head_direction":
        from .ring_report import run_ring_report

        return run_ring_report(cfg, argv, progress)
    t_start = time.time()
    missing = missing_extras(cfg)
    if missing:
        raise ConfigError("; ".join(missing))
    out = Path(cfg.out)
    out.mkdir(parents=True, exist_ok=True)
    progress(f"loading {cfg.dataset} ...")
    rec = load_recording(cfg, progress)
    runs, warnings = build_runs(rec, cfg)
    if "shape" in cfg.sections:
        warnings.append("section 'shape' is for open-field data (figshare:16764508, simulated-torus); skipped here")
    if not runs:
        raise SourceError("no run can be built from this recording: " + "; ".join(warnings))
    for w in warnings:
        progress(f"  note: {w}")
    progress(
        f"  {len(rec.spikes)} cells, {len(rec.laps)} laps, runs: {', '.join(r.name for r in runs)}; sections: {', '.join(cfg.sections)}"
    )

    results: list[SectionResult] = []
    for run in runs:
        jobs = []
        if "map" in cfg.sections:
            jobs.append(("map", "", lambda run=run: run_map(rec, run, cfg)))
        if "relations" in cfg.sections:
            jobs += [("relations", t, lambda run=run, t=t: run_relations(rec, run, cfg, t)) for t in cfg.relation_tests]
        if "dimension" in cfg.sections:
            jobs.append(("dimension", "", lambda run=run: run_dimension(rec, run, cfg)))
        for section, key, job in jobs:
            t0 = time.time()
            try:
                res = job()
            except Exception as err:  # noqa: BLE001 - keep the other results; the failure is in the report
                tb = traceback.format_exc(limit=3)
                res = SectionResult(section, run.name, "error", f"{type(err).__name__}: {err}", key=key)
                res.data = dict(traceback=tb)
            res.seconds = res.seconds or (time.time() - t0)
            label = f"{section}{'/' + key if key else ''} [{run.name}]"
            progress(f"  {label}: {res.status}" + (f" ({res.reason})" if res.reason else "") + f", {res.seconds:.0f} s")
            results.append(res)

    figures: dict = {}
    if cfg.figures != "none":
        dim_results = []
        for run in runs:
            for res in results:
                if res.run != run.name:
                    continue
                if res.section == "map":
                    figures[("map", run.name)] = map_figure(res, rec, run, cfg, out)
                    if res.status == "ok":
                        figures[("loops", run.name)] = loop_bands_figure(
                            res.objects.get("bands"), f"{rec.name}, {run.label}", cfg, out,
                            f"figures/loops_{run.name}.{cfg.figure_format}",
                        )  # fmt: skip
                        figures[("loops_lift", run.name)] = loop_bands_figure(
                            res.objects.get("lift_bands"), f"{rec.name}, {run.label}", cfg, out,
                            f"figures/loops_lift_{run.name}.{cfg.figure_format}",
                        )  # fmt: skip
                elif res.section == "relations" and cfg.figures == "all":
                    figures[("relations", run.name, res.key)] = relations_figures(res, run, cfg, out)
                elif res.section == "dimension":
                    dim_results.append((run, res))
        if dim_results:
            figures["dimension"] = dimension_figure(dim_results, rec.convex_dimension, cfg, out)

    ok = all(r.status != "error" for r in results)
    prov = dict(
        command=command_line(argv),
        generated_utc=utc_now(),
        seconds_total=time.time() - t_start,
        software=software(),
        git=git_info(),
        data=data_identity(rec.meta),
        warnings=warnings,
        timings={f"{r.section}{'/' + r.key if r.key else ''}/{r.run}": round(r.seconds, 1) for r in results},
        errors={f"{r.section}/{r.run}": r.data.get("traceback", r.reason) for r in results if r.status == "error"},
    )
    (out / "report.md").write_text(render_report(rec, cfg, runs, results, figures, warnings, prov), encoding="utf-8")
    payload = dict(
        runs=[
            dict(name=r.name, label=r.label, n_laps=len(r.laps), axis_length_m=r.length, expected=r.expected)
            for r in runs
        ],
        results=[r.to_json() for r in results],
        readouts={r.run: map_readout(r) for r in results if r.section == "map"},
    )
    (out / "results.json").write_text(json.dumps(nan_to_none(payload), indent=1) + "\n", encoding="utf-8")
    cfg.save(out / "config.json")
    prov["outputs"] = {
        p.relative_to(out).as_posix(): sha256(p)
        for p in sorted(out.rglob("*"))
        if p.is_file() and p.name != "provenance.json"
    }
    (out / "provenance.json").write_text(json.dumps(nan_to_none(prov), indent=1) + "\n", encoding="utf-8")
    return out, ok
