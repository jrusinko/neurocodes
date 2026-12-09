"""The ``neurocodes`` command: one run, one report.

::

    neurocodes report dandi:000044 --out report/
    neurocodes report simulated --quick --out demo/
    neurocodes sections          # what can be run
    neurocodes datasets          # datasets the tool knows by name
    neurocodes overlap 000 100 110 010 011 --out pics/   # draw a small code as overlapping convex fields

Exit status: 0 on success, 1 if a section failed (the report is still written), 2 for a usage, option or data
problem (nothing is written).
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence

from . import __version__
from .pipeline import DEFAULTS
from .report.config import (
    CELL_SETS,
    DIRECTIONS,
    FIGURE_FORMATS,
    FIGURE_LEVELS,
    RELATION_TESTS,
    SECTIONS,
    TRACK_SECTIONS,
    ConfigError,
    ReportConfig,
    parse_param,
)
from .report.sources import KNOWN, SourceError, parse_sim

EXAMPLES = """\
examples:
  neurocodes report dandi:000044 --out report/                 # default session, all sections
  neurocodes report dandi:000044 --session Buddy --sections map --directions in
  neurocodes report dandi:000044 --relation-test poisson,thinned   # compare the two relation tests
  neurocodes report simulated --quick --out demo/              # no download, about a minute
  neurocodes report session.nwb --cell-column cell_type --cell-value "pyramidal cell" \\
      --position-series linearized_position --intervals-table trials
  neurocodes report --config report/config.json --out again/   # repeat a run
  neurocodes report dandi:000939 --out hd/                      # head direction: is the ring recovered?
  neurocodes report dandi:000056 --session Mouse12-120806 --cell-sets sharp,flagged
  neurocodes report hd.nwb --variable head_direction --angle-series head-direction
"""

OVERLAP_EXAMPLES = """\
examples:
  neurocodes overlap 0000 1000 0100 1100 0110 0010 --out pics/    # draw a 4-neuron code in 1-D, 2-D and 3-D
  neurocodes overlap --file code.txt --dims 2 --out pics/          # one word per line, optionally "word count"
  neurocodes overlap --file code.txt --min-count 5 --neurons 0,3,4,7   # drop rare words, keep four neurons
"""


def _csv(text: str) -> list[str]:
    return [t.strip() for t in text.split(",") if t.strip()]


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="neurocodes", description=__doc__.split("\n\n")[0])
    ap.add_argument("--version", action="version", version=f"neurocodes {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    r = sub.add_parser(
        "report",
        help="analyse one recording and write a report folder",
        description="Analyse one recording (a DANDI session, an NWB file or a simulation) and write a report folder: "
        "summary in plain language, technical details, uncertainty, figures, options and software versions.",
        epilog=EXAMPLES,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    S = (
        argparse.SUPPRESS
    )  # absent options stay out of the namespace, so a --config file is only overridden by what was typed
    r.add_argument(
        "dataset",
        nargs="?",
        default=S,
        help="dandi:<id>, figshare:16764508 (grid cells), a path to an .nwb file, simulated or simulated-torus "
        "(default dandi:000044)",
    )
    r.add_argument(
        "--config", help="options from a config.json written by an earlier run; options typed here override it"
    )
    r.add_argument(
        "--session",
        default=S,
        help="part of the session's path (DANDI), or a grid module such as R1-day1 or Q2 (figshare:16764508); "
        "default: the dataset's default session",
    )
    g = r.add_argument_group("what to run")
    g.add_argument(
        "--sections",
        default=S,
        help=f"comma list or 'all'; from {', '.join(SECTIONS)} (default and 'all': "
        f"{','.join(TRACK_SECTIONS)}; open-field data runs shape)",
    )
    g.add_argument(
        "--directions",
        default=S,
        help=f"comma list from {', '.join(DIRECTIONS)} (default in,out,both); 'both' is the unfolded track",
    )
    g.add_argument(
        "--relation-test",
        dest="relation_tests",
        default=S,
        help=f"comma list from {', '.join(RELATION_TESTS)} (default {DEFAULTS['relation_test']}); several are compared side by side",
    )
    g.add_argument("--ratios", default=S, help="thresholds r of the dimension bound (default 0.1,0.2,0.3,0.5)")
    g.add_argument(
        "--dimension-max-size",
        type=int,
        default=S,
        help="largest co-active set tested for the dimension bound (default 4)",
    )
    g.add_argument(
        "--all-cells",
        dest="single_field_only",
        action="store_false",
        default=S,
        help="dimension: keep cells whose field has several pieces",
    )
    g = r.add_argument_group("head direction (a circle; set by dandi:000939 and dandi:000056)")
    g.add_argument("--variable", choices=("track", "head_direction"), default=S,
                   help="what the recording measures (default: the known dataset's, else track)")  # fmt: skip
    g.add_argument("--cell-sets", default=S,
                   help=f"comma list from {', '.join(CELL_SETS)} (default sharp,flagged; all is slow); the first is primary")  # fmt: skip
    g.add_argument(
        "--epoch", default=S, help="part of the epoch label to analyse (default: awake epoch with most tracking)"
    )
    g.add_argument("--angle-series", default=S, help="name of the head-direction series (default: found by name)")
    g.add_argument("--ring-param", action="append", default=S, metavar="NAME=VALUE",
                   help="override a ring parameter (neurocodes.ring.RING_DEFAULTS, e.g. bin_size=0.05); repeatable")  # fmt: skip
    g = r.add_argument_group("statistics")
    g.add_argument("--shuffles", type=int, default=S, help="shuffles for the map null (default 20)")
    g.add_argument("--relation-shuffles", type=int, default=S, help="shuffles for the relations null (default 20)")
    g.add_argument("--dimension-shuffles", type=int, default=S, help="shuffles for the dimension null (default 20)")
    g.add_argument("--quick", action="store_true", help="5 shuffles everywhere: a fast look, not a result to quote")
    g.add_argument(
        "--band-level", type=float, default=S, help="confidence level of the loop counts on the barcode (default 0.95)"
    )
    g.add_argument(
        "--band-resamples", type=int, default=S, help="lap/block bootstrap resamples for the loop counts (default 400)"
    )
    g.add_argument(
        "--band-max-cells",
        type=int,
        default=S,
        help="compute loop counts only for runs with at most this many cells (default 60; cost grows as cells^3)",
    )
    g.add_argument(
        "--barcode-floor",
        type=float,
        default=S,
        help="the map's co-firing barcode runs down to this lift (co-firing ratio); 1 stops at independence "
        "(default 0.2)",
    )
    g.add_argument("--seed", type=int, default=S, help="random seed (default 0)")
    g.add_argument(
        "--param",
        action="append",
        default=S,
        metavar="NAME=VALUE",
        help=f"override a pipeline parameter ({', '.join(sorted(p for p in DEFAULTS if p != 'relation_test'))}); repeatable",
    )
    g = r.add_argument_group("reading the recording")
    g.add_argument("--cell-column", default=S, help="units-table column that marks the cells to analyse")
    g.add_argument("--cell-value", default=S, help="value of that column to keep")
    g.add_argument("--position-series", default=S, help="name of the 1-D position series")
    g.add_argument("--intervals-table", default=S, help="name of the table of laps or trials")
    g.add_argument("--direction-column", default=S, help="column of that table with the running direction")
    g.add_argument(
        "--track-length",
        type=float,
        default=S,
        help="track length in metres (default: the dataset's, else the largest position)",
    )
    g.add_argument("--n-spatial-bins", type=int, default=S, help="spatial bins of the rate maps (default 32)")
    g.add_argument("--min-cells", type=int, default=S, help="runs with fewer place cells are skipped (default 4)")
    g.add_argument(
        "--sim",
        action="append",
        default=S,
        metavar="NAME=VALUE",
        help="for 'simulated': an argument of neurocodes.simulate.simulate_linear_track (e.g. n_cells=60); repeatable",
    )
    g = r.add_argument_group("open-field data (figshare:16764508, simulated-torus)")
    g.add_argument(
        "--data-dir", default=S, help="folder holding the downloaded Figshare files (default data/figshare-<id>)"
    )
    g.add_argument(
        "--download",
        action="store_true",
        default=S,
        help="download the files into --data-dir (a new or empty folder) when they are missing; checked by MD5",
    )
    g.add_argument(
        "--min-speed", type=float, default=S, help="m/s; analyse only running faster than this (default 0.025)"
    )
    g.add_argument("--max-cells", type=int, default=S, help="shape: cells per subset (default 60)")
    g.add_argument(
        "--subsets", type=int, default=S, help="shape: random cell subsets when there are more cells (default 3)"
    )
    g = r.add_argument_group("output")
    g.add_argument("--out", default=S, help="report folder (default report/)")
    g.add_argument(
        "--figures", choices=FIGURE_LEVELS, default=S, help="all, main (map and dimension only) or none (default all)"
    )
    g.add_argument("--figure-format", choices=FIGURE_FORMATS, default=S)
    g.add_argument("--dpi", type=int, default=S)
    g.add_argument(
        "--cache",
        default=S,
        help="folder for downloaded sessions, reused on later runs (pickles: use only a folder you made)",
    )
    g.add_argument(
        "--dry-run", action="store_true", help="resolve the options and the session, print the plan, run nothing"
    )
    g.add_argument("--quiet", action="store_true", help="print only the report folder")

    o = sub.add_parser(
        "overlap",
        help="draw a small code as overlapping convex receptive fields in 1-D, 2-D or 3-D",
        description="Search for open convex sets (intervals, polygons, polytopes) whose code is the given code, "
        "draw them with each region labelled by its codeword, and say what was shown: realized, impossible "
        "(with the proof) or not found (no proof either way).",
        epilog=OVERLAP_EXAMPLES,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    o.add_argument("words", nargs="*", help="codewords as 0/1 strings, neuron 0 first (the empty word is added)")
    o.add_argument("--file", help='file with one codeword per line, optionally followed by a count ("01101 37")')
    o.add_argument("--dims", default="1,2,3", help="dimensions to try, from 1,2,3 (default all three)")
    o.add_argument("--min-count", type=int, default=1, help="keep words seen at least this often (needs counts)")
    o.add_argument("--neurons", help="keep only these neurons (comma-separated indices), e.g. the most active")
    o.add_argument("--labels", help="names for the neurons kept, comma-separated")
    o.add_argument("--tries", type=int, default=6, help="restarts of the search (default 6)")
    o.add_argument("--seed", type=int, default=0, help="seed of the search (default 0)")
    o.add_argument("--out", default="overlap", help="output folder (default ./overlap)")
    o.add_argument("--format", default="png", choices=["png", "svg", "pdf"], help="figure format (default png)")
    o.add_argument("--no-figures", action="store_true", help="write only overlap.json (no matplotlib needed)")

    sub.add_parser("sections", help="list the analyses a report can run")
    sub.add_parser("datasets", help="list the datasets the tool knows by name")
    return ap


def config_from_args(a: argparse.Namespace) -> ReportConfig:
    base: dict = {}
    if getattr(a, "config", None):
        base = ReportConfig.load(a.config).to_dict()
    given = {
        k: v
        for k, v in vars(a).items()
        if k not in ("command", "config", "dry_run", "quiet", "quick", "param", "sim", "ring_param")
    }
    for k in ("sections", "directions", "relation_tests", "ratios", "cell_sets"):
        if k in given:
            given[k] = _csv(given[k])
    if "sections" in given and given["sections"] == ["all"]:
        given["sections"] = list(TRACK_SECTIONS)
    if "ratios" in given:
        try:
            given["ratios"] = [float(x) for x in given["ratios"]]
        except ValueError as err:
            raise ConfigError(f"--ratios: {err}") from err
    if getattr(a, "quick", False):
        for k in ("shuffles", "relation_shuffles", "dimension_shuffles"):
            given.setdefault(k, 5)
    if "param" in vars(a):
        params = dict(base.get("params", {}))
        params.update(parse_param(t) for t in a.param)
        given["params"] = params
    if "ring_param" in vars(a):
        from .ring import RING_DEFAULTS

        rp = dict(base.get("ring_params", {}))
        for t in a.ring_param:
            if "=" not in t:
                raise ConfigError(f"--ring-param expects name=value, got {t!r}")
            k, v = t.split("=", 1)
            if k not in RING_DEFAULTS:
                raise ConfigError(f"--ring-param: unknown {k!r}; choose from {', '.join(sorted(RING_DEFAULTS))}")
            try:
                rp[k] = type(RING_DEFAULTS[k])(v)
            except ValueError as err:
                raise ConfigError(f"--ring-param {k}: {v!r} is not a number") from err
        given["ring_params"] = rp
    if "sim" in vars(a):
        given["sim"] = {**base.get("sim", {}), **parse_sim(a.sim)}
    cfg = {**base, **given}
    if "dataset" not in cfg and not base:
        cfg["dataset"] = "dandi:000044"
    return ReportConfig.from_dict(cfg)


def cmd_report(a: argparse.Namespace, argv: Sequence[str] | None = None) -> int:
    from .report.runner import plan, run_report

    cfg = config_from_args(a)
    if a.dry_run:
        print("\n".join(plan(cfg)))
        return 0
    say = (lambda *_: None) if a.quiet else print
    folder, ok = run_report(cfg, list(argv) if argv is not None else sys.argv[1:], progress=say)
    print(f"{folder}/report.md" if a.quiet else f"report written to {folder}/ (start with report.md)")
    return 0 if ok else 1


def _read_code(a: argparse.Namespace):
    from .code import NeuralCode

    counts: dict = {}
    lines = list(a.words)
    if a.file:
        try:
            with open(a.file, encoding="utf-8") as fh:
                lines += [ln for ln in fh.read().splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
        except OSError as err:
            raise ConfigError(f"--file: {err}") from err
    for ln in lines:
        parts = ln.replace(",", " ").split()
        word = parts[0]
        try:
            k = int(parts[1]) if len(parts) > 1 else 1
        except ValueError as err:
            raise ConfigError(f"count after {word!r} is not a whole number") from err
        counts[word] = counts.get(word, 0) + k
    if not counts:
        raise ConfigError("no codewords given (list them, or use --file)")
    try:
        code = NeuralCode(counts)
    except ValueError as err:
        raise ConfigError(str(err)) from err
    if a.min_count > 1:
        code = code.filter(min_count=a.min_count)
    if a.neurons:
        try:
            keep = [int(t) for t in _csv(a.neurons)]
        except ValueError as err:
            raise ConfigError(f"--neurons: {err}") from err
        if any(i < 0 or i >= code.n for i in keep):
            raise ConfigError(f"--neurons: indices must be in 0..{code.n - 1}")
        code = code.restrict(keep)
    return code


def cmd_overlap(a: argparse.Namespace) -> int:
    import json
    from pathlib import Path

    from .overlap import MAX_NEURONS, realize_code

    code = _read_code(a)
    try:
        dims = sorted({int(t) for t in _csv(a.dims)})
    except ValueError as err:
        raise ConfigError(f"--dims: {err}") from err
    if not dims or any(d not in (1, 2, 3) for d in dims):
        raise ConfigError("--dims: choose from 1, 2, 3 (a picture needs at most three dimensions)")
    if code.n > MAX_NEURONS:
        raise ConfigError(f"{code.n} neurons: at most {MAX_NEURONS} can be drawn; choose some with --neurons")
    labels = _csv(a.labels) if a.labels else None
    if labels is not None and len(labels) != code.n:
        raise ConfigError(f"--labels: give {code.n} names, one per neuron kept")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for d in dims:
        R = realize_code(code, d, labels=labels, tries=a.tries, seed=a.seed)
        results[str(d)] = R.as_dict()
        print(f"dim {d}: {R.summary()}")
        if not a.no_figures:
            from . import viz

            ax = viz.plot_realization(R)
            path = out / f"overlap_{d}d.{a.format}"
            ax.figure.savefig(path, dpi=150, bbox_inches="tight")
            import matplotlib.pyplot as plt

            plt.close(ax.figure)
            print(f"        figure {path}")
    from .overlap import word_string

    counts = {word_string(w, code.n): int(k) for w, k in sorted(code.counts.items(), key=lambda t: sorted(t[0]))}
    doc = {"labels": [str(x) for x in code.labels], "counts": counts, "seed": a.seed, "tries": a.tries,
           "results": results}
    (out / "overlap.json").write_text(json.dumps(doc, indent=1))
    print(f"results written to {out}/overlap.json")
    return 0


def cmd_sections(_: argparse.Namespace) -> int:
    for name, text in SECTIONS.items():
        print(f"{name:<10} {text}")
    print("\nrelation tests (--relation-test):")
    notes = {
        "poisson": "bin-level Poisson test; valid only for independent bins (the package default)",
        "thinned": "bins thinned beyond the autocorrelation time, exact conditional p-values (calibrated)",
        "episodes": "counts violation episodes instead of bins (calibrated)",
        "shift": "circular-shift null for the observed violations (calibrated)",
    }
    for t in RELATION_TESTS:
        print(f"  {t:<9} {notes[t]}")
    return 0


def cmd_datasets(_: argparse.Namespace) -> int:
    for ident, d in KNOWN.items():
        print(f"dandi:{ident}  {d.summary}")
        print(f"             geometry: {d.geometry}")
        print(f"             default session: {d.default_session}")
    from .report.openfield import FIGSHARE_DATASETS

    for ident, d in FIGSHARE_DATASETS.items():
        print(f"figshare:{ident}  {d['summary']}")
        print(f"             geometry: {d['geometry']}")
        print(f"             sessions: {d['sessions']}; default {d['default_session']}")
    print("simulated-torus  a simulated grid module (torus by construction; no download)")
    print(
        "\nAny other DANDI NWB session or local .nwb file works if you name its tables (see 'neurocodes report --help')."
    )
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    ap = build_parser()
    a = ap.parse_args(argv)
    try:
        if a.command == "report":
            return cmd_report(a, argv)
        if a.command == "overlap":
            return cmd_overlap(a)
        if a.command == "sections":
            return cmd_sections(a)
        return cmd_datasets(a)
    except (ConfigError, SourceError) as err:
        print(f"neurocodes: {err}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
