"""Options of one report run, in one place, validated, and saved with the report.

Every choice the tool makes is a field of :class:`ReportConfig`.  The resolved
configuration is written next to the report (``config.json``) and can be fed
back with ``--config`` to repeat the run.  Defaults that the rest of the package
already fixes (``neurocodes.pipeline.DEFAULTS``) are read from there, never
copied, so the tool cannot drift from the package.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

from ..pipeline import DEFAULTS

#: analyses the report can run, in the order they appear in the report
SECTIONS = {
    "map": "Shape of the population map: co-firing nerve, barcodes, layout, manifold, reconstruction (neurocodes.topology).",
    "relations": "Receptive-field relations inferred from spikes alone, compared with the measured fields (neurocodes.pipeline).",
    "dimension": "Lower bound on the embedding dimension of convex receptive fields, with held-out confirmation (neurocodes.dimension).",
    "shape": "Open-field data (grid modules): Betti numbers of the co-firing complex across thresholds, against a torus (neurocodes.report.openfield).",
}

#: sections run on linear-track data by default; open-field data runs ``shape``
TRACK_SECTIONS = ("map", "relations", "dimension")

#: values of ``relation_test`` (see ``neurocodes.pipeline.DEFAULTS`` and ``neurocodes.calibrated.relation_tests``)
RELATION_TESTS = ("poisson", "thinned", "episodes", "shift")

FIGURE_LEVELS = ("all", "main", "none")
FIGURE_FORMATS = ("png", "svg")
DIRECTIONS = ("in", "out", "both", "all")
VARIABLES = ("track", "head_direction")
#: cell sets of a head-direction report (see neurocodes.ring.select_cells)
CELL_SETS = ("sharp", "flagged", "tuned", "all")


class ConfigError(ValueError):
    """An option has a value the tool cannot use; the message says which and what is allowed."""


def _tuple(x) -> tuple:
    return tuple(x) if isinstance(x, (list, tuple)) else (x,)


@dataclass
class ReportConfig:
    """All options of one report run (see the user guide for what each one does)."""

    # --- what to analyse ------------------------------------------------------
    dataset: str = (
        "dandi:000044"  # "dandi:<id>", "figshare:<id>", a path to an .nwb file, "simulated", "simulated-torus"
    )
    session: str | None = None  # substring of the asset path (dandi) or None for the dataset's default
    sections: tuple = TRACK_SECTIONS
    variable: str | None = None  # "track" or "head_direction"; None = the known dataset's (else "track")
    directions: tuple = ("in", "out", "both")  # runs: each lap direction, "both" = unfolded track, "all" = every lap

    # --- how to read the recording (defaults suit DANDI 000044) -----------------
    cell_column: str | None = None  # units-table column that marks the cells to analyse
    cell_value: str | None = None  # value of that column to keep (e.g. "pyramidal cell")
    position_series: str | None = None  # name of the 1-D position series (e.g. "linearized_position")
    intervals_table: str | None = None  # name of the table of laps or trials
    direction_column: str | None = None  # column of that table with the running direction
    track_length: float | None = None  # metres; None = the dataset's known length, else the largest position
    n_spatial_bins: int = 32  # spatial bins of the rate maps
    min_cells: int = 4  # runs with fewer place cells are reported as skipped

    # --- open-field data (figshare:16764508, simulated-torus) ---------------------
    data_dir: str | None = None  # folder holding the downloaded Figshare files (default data/figshare-<id>)
    download: bool = False  # download into data_dir (new or empty) when the files are missing
    min_speed: float = 0.025  # m/s; only running periods faster than this are analysed
    max_cells: int = 60  # shape: cells per subset (40 cells are too few for the hollow; larger complexes are slow)
    subsets: int = 3  # shape: random subsets of max_cells cells when there are more cells

    # --- head direction (variable = "head_direction"; see neurocodes.ring) --------
    cell_sets: tuple = (
        "sharp",
        "flagged",
    )  # "all" is slow (every unit); the first is the primary set; dimension runs on it only
    epoch: str | None = None  # part of the epoch label to analyse (default: the awake epoch with most tracking)
    angle_series: str | None = None  # name of the head-direction series (default: found by name)
    ring_params: dict = field(default_factory=dict)  # overrides of neurocodes.ring.RING_DEFAULTS
    ring_ratios: tuple = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)  # thresholds r of the Betti curve

    # --- statistics -----------------------------------------------------------
    params: dict = field(default_factory=dict)  # overrides of neurocodes.pipeline.DEFAULTS
    relation_tests: tuple = (DEFAULTS["relation_test"],)  # one or more of RELATION_TESTS, compared side by side
    shuffles: int = 20  # circular-shift nulls for the map
    relation_shuffles: int = 20  # circular-shift nulls for the relations
    dimension_shuffles: int = 20  # circular-shift nulls for the dimension bound
    ratios: tuple = (0.1, 0.2, 0.3, 0.5)  # thresholds r of the dimension bound
    dimension_max_size: int = 4  # largest co-active set tested for the dimension bound
    single_field_only: bool = True  # dimension: keep cells whose field has one connected piece
    band_level: float = 0.95  # confidence level of both loop-count options (docs/theory/barcode-band.md)
    band_resamples: int = 400  # lap (or block) bootstrap resamples for the approximate option
    band_max_cells: int = 60  # loop counts are computed for runs with at most this many cells (cost of triples)
    barcode_floor: float = 0.2  # the map's barcode runs down to this co-firing ratio (lift); 1 = stop at independence
    seed: int = 0

    # --- output ---------------------------------------------------------------
    out: str = "report"
    figures: str = "all"  # all | main | none
    figure_format: str = "png"
    dpi: int = 110
    cache: str | None = None  # folder for downloaded sessions (pickles; point it only at folders you made)

    # --- simulated data -------------------------------------------------------
    sim: dict = field(default_factory=dict)  # keyword arguments of neurocodes.simulate.simulate_linear_track

    # ------------------------------------------------------------------------
    def __post_init__(self):
        self.sections = _tuple(self.sections)
        self.directions = _tuple(self.directions)
        self.relation_tests = _tuple(self.relation_tests)
        self.ratios = tuple(float(r) for r in _tuple(self.ratios))
        self.cell_sets = _tuple(self.cell_sets)
        self.ring_ratios = tuple(float(r) for r in _tuple(self.ring_ratios))
        self.ring_params = dict(self.ring_params or {})
        self.params = dict(self.params or {})
        self.sim = dict(self.sim or {})
        self.validate()

    def validate(self) -> None:
        bad = [s for s in self.sections if s not in SECTIONS]
        if bad or not self.sections:
            raise ConfigError(f"sections: {bad or 'empty'}; choose from {', '.join(SECTIONS)}")
        if self.variable is not None and self.variable not in VARIABLES:
            raise ConfigError(f"variable: {self.variable!r}; choose from {', '.join(VARIABLES)}")
        bad = [c for c in self.cell_sets if c not in CELL_SETS]
        if bad or not self.cell_sets:
            raise ConfigError(f"cell_sets: {bad or 'empty'}; choose from {', '.join(CELL_SETS)}")
        if not all(0 < r < 1 for r in self.ring_ratios):
            raise ConfigError("ring_ratios must be numbers strictly between 0 and 1")
        from ..ring import RING_DEFAULTS

        unknown = sorted(set(self.ring_params) - set(RING_DEFAULTS))
        if unknown:
            raise ConfigError(
                f"ring_params: unknown {unknown}; the ring parameters are {', '.join(sorted(RING_DEFAULTS))}"
            )
        bad = [d for d in self.directions if d not in DIRECTIONS]
        if bad or not self.directions:
            raise ConfigError(f"directions: {bad or 'empty'}; choose from {', '.join(DIRECTIONS)}")
        bad = [t for t in self.relation_tests if t not in RELATION_TESTS]
        if bad or not self.relation_tests:
            raise ConfigError(f"relation_tests: {bad or 'empty'}; choose from {', '.join(RELATION_TESTS)}")
        if self.figures not in FIGURE_LEVELS:
            raise ConfigError(f"figures: {self.figures!r}; choose from {', '.join(FIGURE_LEVELS)}")
        if self.figure_format not in FIGURE_FORMATS:
            raise ConfigError(f"figure_format: {self.figure_format!r}; choose from {', '.join(FIGURE_FORMATS)}")
        unknown = sorted(set(self.params) - set(DEFAULTS))
        if unknown:
            raise ConfigError(f"params: unknown {unknown}; the pipeline parameters are {', '.join(sorted(DEFAULTS))}")
        if "relation_test" in self.params:
            raise ConfigError("params: set the relation test with relation_tests (--relation-test), not params")
        for name in ("shuffles", "relation_shuffles", "dimension_shuffles"):
            if getattr(self, name) < 0:
                raise ConfigError(f"{name} must be 0 or more")
        if self.n_spatial_bins < 4 or self.min_cells < 3 or self.dimension_max_size < 2 or self.dpi < 30:
            raise ConfigError("n_spatial_bins >= 4, min_cells >= 3, dimension_max_size >= 2 and dpi >= 30 are required")
        if not self.ratios or not all(0 < r < 1 for r in self.ratios):
            raise ConfigError("ratios must be numbers strictly between 0 and 1")
        if self.max_cells < 4 or self.subsets < 1 or self.min_speed < 0:
            raise ConfigError("max_cells >= 4, subsets >= 1 and min_speed >= 0 are required")
        if self.track_length is not None and self.track_length <= 0:
            raise ConfigError("track_length must be positive")
        if not 0.5 <= self.band_level < 1 or self.band_resamples < 20 or self.band_max_cells < 3:
            raise ConfigError("band_level in [0.5, 1), band_resamples >= 20 and band_max_cells >= 3 are required")
        if not 0.2 <= self.barcode_floor <= 1:
            raise ConfigError("barcode_floor must be between 0.2 (the bands' clip c) and 1 (independence)")

    # ------------------------------------------------------------------------
    def pipeline_params(self) -> dict:
        """The pipeline parameters actually used: ``DEFAULTS`` with the overrides in ``params`` applied."""
        return {**DEFAULTS, **self.params}

    def to_dict(self) -> dict:
        d = asdict(self)
        for k in ("sections", "directions", "relation_tests", "ratios", "cell_sets", "ring_ratios"):
            d[k] = list(d[k])
        return d

    def save(self, path: Path) -> None:
        Path(path).write_text(json.dumps(self.to_dict(), indent=1, sort_keys=True) + "\n", encoding="utf-8")

    @classmethod
    def from_dict(cls, d: dict) -> ReportConfig:
        known = {f.name for f in fields(cls)}
        unknown = sorted(set(d) - known)
        if unknown:
            raise ConfigError(f"unknown option(s) in config: {unknown}")
        return cls(**d)

    @classmethod
    def load(cls, path: Path) -> ReportConfig:
        try:
            d = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as err:
            raise ConfigError(f"cannot read config {path}: {err}") from err
        return cls.from_dict(d)


def parse_param(text: str) -> tuple[str, object]:
    """``"max_degree=2"`` -> ``("max_degree", 2)``, typed like the pipeline default of that name."""
    if "=" not in text:
        raise ConfigError(f"--param expects name=value, got {text!r}")
    name, raw = text.split("=", 1)
    name = name.strip()
    if name not in DEFAULTS:
        raise ConfigError(f"--param: unknown parameter {name!r}; choose from {', '.join(sorted(DEFAULTS))}")
    kind = type(DEFAULTS[name])
    try:
        value = int(raw) if kind is int else float(raw) if kind is float else raw
    except ValueError as err:
        raise ConfigError(f"--param {name}: {raw!r} is not a {kind.__name__}") from err
    return name, value
