"""The three analyses a report can run on one :class:`~neurocodes.report.sources.Run`.

Each function calls the package's existing methods with the package's own
defaults (``neurocodes.pipeline.DEFAULTS`` plus the user's overrides) and
returns a :class:`SectionResult`: numbers for ``results.json``, and the
objects the figures are drawn from.  Nothing here is a new statistic: the
loop counts implement the definitions of the theory note
``docs/theory/barcode-band.md`` (T4).

* ``map``       -> :func:`neurocodes.topology.track_topology`, plus both loop-count options of
  ``docs/theory/barcode-band.md`` (:func:`neurocodes.report.bands.loop_bands`)
* ``relations`` -> :func:`neurocodes.pipeline.analyze_place_cells` and ``shuffle_test``
* ``dimension`` -> :func:`neurocodes.dimension.dimension_lower_bound` as in
  ``examples/embedding_dimension_dandi_000552.py`` (found on one half of the
  bins, confirmed on the other, with W1's calibrated tests), plus the pooled
  evidence p-value of :func:`neurocodes.dimension.session_evidence`.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field

import numpy as np

from ..binarize import bin_centers, sample_at
from ..calibrated import autocorrelation_times
from ..code import NeuralCode
from ..compare import circular_shift
from ..dimension import dimension_lower_bound, session_evidence, split_code
from ..pipeline import analyze_place_cells, select_place_cells, shuffle_test, spike_code
from ..place import place_fields, rate_maps
from ..topology import track_topology
from .bands import lift_bands, loop_bands
from .config import ReportConfig
from .sources import Run, TrackRecording


@dataclass
class SectionResult:
    """What one analysis of one run produced."""

    section: str
    run: str
    status: str = "ok"  # ok | skipped | error
    reason: str = ""
    data: dict = field(default_factory=dict)  # numbers, JSON-able
    objects: dict = field(default_factory=dict)  # for figures; not saved
    seconds: float = 0.0
    key: str = ""  # distinguishes several results of one section and run (e.g. the relation test)

    def to_json(self) -> dict:
        return dict(
            section=self.section, run=self.run, key=self.key, status=self.status, reason=self.reason,
            seconds=round(self.seconds, 2), data=self.data,
        )  # fmt: skip


def skipped(section: str, run: Run, reason: str, key: str = "") -> SectionResult:
    return SectionResult(section, run.name, "skipped", reason, key=key)


@dataclass
class PlaceCode:
    """Binary code of every cell for a run, with the place cells selected the way the pipeline selects them."""

    active: np.ndarray  # (time bins, cells), all cells
    has_pos: np.ndarray  # time bins with a known position
    fields: np.ndarray  # (cells, spatial bins)
    cells: np.ndarray  # indices of the place cells


def place_code(rec: TrackRecording, run: Run, cfg: ReportConfig) -> PlaceCode:
    """Spikes -> binary code -> rate maps -> fields -> place cells, as :func:`analyze_place_cells` does it."""
    p = cfg.pipeline_params()
    bins, counts, active = spike_code(rec.spikes, run.laps, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
    x = sample_at(rec.pos_times, run.positions, bin_centers(bins))
    maps = rate_maps(counts, x, p["bin_size"], [run.edges], smooth_bins=p["spatial_smooth_bins"])
    fields = place_fields(maps, threshold=p["field_threshold"], min_peak_rate=p["min_peak_rate"])
    cells = select_place_cells(maps, fields, min_info=p["min_info"], min_peak_rate=p["min_peak_rate"])
    return PlaceCode(active, ~np.isnan(x), fields, cells)


def too_few(section: str, run: Run, n: int, cfg: ReportConfig, key: str = "") -> SectionResult | None:
    if n < cfg.min_cells:
        return skipped(section, run, f"only {n} place cells (min_cells = {cfg.min_cells})", key)
    return None


# --------------------------------------------------------------------------- map
def run_map(rec: TrackRecording, run: Run, cfg: ReportConfig) -> SectionResult:
    t0 = time.time()
    if (early := too_few("map", run, len(place_code(rec, run, cfg).cells), cfg)) is not None:
        return early
    try:
        tt = track_topology(
            rec.spikes,
            rec.pos_times,
            run.positions,
            run.laps,
            run.edges,
            labels=rec.labels,
            name=f"{rec.name} {run.name}",
            n_shuffles=cfg.shuffles,
            seed=cfg.seed,
            floor=math.log(cfg.barcode_floor),
            **cfg.params,
        )
    except ValueError as err:  # too few place cells for a map
        return skipped("map", run, str(err))
    if tt.stats["n_cells"] < cfg.min_cells:
        return skipped("map", run, f"only {tt.stats['n_cells']} place cells (min_cells = {cfg.min_cells})")
    data = dict(tt.stats)
    data.update(
        n_shuffles=cfg.shuffles,
        axis_length_m=run.length,
        chance_error_m=run.length / 4,  # a random guess of position on an axis of this length
    )
    bands = loop_bands(
        tt.active, tt.segments, level=cfg.band_level, resamples=cfg.band_resamples, max_cells=cfg.band_max_cells,
        unit="lap", seed=cfg.seed,
    )  # fmt: skip
    data["loop_bands"] = bands.as_dict()
    lbands = lift_bands(
        tt.active, tt.segments, bar_floor=cfg.barcode_floor, level=cfg.band_level, resamples=cfg.band_resamples, max_cells=cfg.band_max_cells,
        unit="lap", seed=cfg.seed,
    )  # fmt: skip
    data["lift_bands"] = lbands.as_dict()
    objects = dict(tt=tt, bands=bands, lift_bands=lbands)
    return SectionResult("map", run.name, data=data, objects=objects, seconds=time.time() - t0)


# --------------------------------------------------------------------------- relations
def run_relations(rec: TrackRecording, run: Run, cfg: ReportConfig, test: str) -> SectionResult:
    t0 = time.time()
    if (early := too_few("relations", run, len(place_code(rec, run, cfg).cells), cfg, test)) is not None:
        return early
    params = {**cfg.params, "relation_test": test}
    r = analyze_place_cells(
        rec.spikes, rec.pos_times, run.positions, run.laps, [run.edges], labels=rec.labels, **params
    )
    if len(r.labels) < cfg.min_cells:
        return skipped("relations", run, f"only {len(r.labels)} place cells (min_cells = {cfg.min_cells})", key=test)
    null = None
    if cfg.relation_shuffles > 0:
        null = shuffle_test(
            r, rec.spikes, rec.pos_times, run.positions, run.laps, n_shuffles=cfg.relation_shuffles, seed=cfg.seed
        )
    data = dict(r.summary())
    data.update(
        relation_test=test,
        max_degree=r.params["max_degree"],
        max_ratio=r.params["max_ratio"],
        alpha=r.params["alpha"],
        n_shuffles=cfg.relation_shuffles,
    )
    if null is not None:
        data.update(
            null_recall=[float(v) for v in null["recall"]],
            null_precision=[None if np.isnan(v) else float(v) for v in null["precision"]],
            null_n_relations_mean=float(np.mean(null["n_relations"])),
        )
    top = sorted(r.relations, key=lambda q: q.p_value)[:10]
    data["strongest_relations"] = [
        dict(relation=q.describe(r.labels), observed=float(q.observed), expected=round(float(q.expected), 2), p=float(q.p_value))
        for q in top
    ]  # fmt: skip
    return SectionResult("relations", run.name, data=data, objects=dict(result=r), seconds=time.time() - t0, key=test)


# --------------------------------------------------------------------------- dimension
def field_pieces(mask: np.ndarray) -> int:
    """Number of connected pieces of a 1-D boolean field (runs of True)."""
    m = np.asarray(mask, dtype=int)
    return int(np.count_nonzero(np.diff(np.r_[0, m]) == 1))


def shift_within_laps(spikes, laps, rng: np.random.Generator):
    """Circularly shift each cell's spikes by its own random offset, with the laps joined end to end.

    The scheme of :func:`neurocodes.pipeline.shuffle_test`: spikes stay inside laps, each cell keeps its
    firing statistics, and the alignment between cells is destroyed.
    """
    starts = np.array([a for a, _ in laps], dtype=float)
    lens = np.array([b - a for a, b in laps], dtype=float)
    offsets = np.concatenate([[0.0], np.cumsum(lens)[:-1]])

    def to_concat(st):
        st = np.asarray(st, dtype=float)
        parts = [st[(st >= a) & (st < a + n)] - a + o for a, n, o in zip(starts, lens, offsets)]
        return np.concatenate(parts) if parts else np.array([])

    def from_concat(st):
        idx = np.clip(np.searchsorted(offsets, st, side="right") - 1, 0, len(offsets) - 1)
        return st - offsets[idx] + starts[idx]

    shifted = circular_shift([to_concat(s) for s in spikes], 0.0, float(lens.sum()), rng)
    return [from_concat(s) for s in shifted]


def consensus(bounds) -> int:
    """The largest bound reached at at least half of the thresholds ``r``."""
    b = sorted(bounds, reverse=True)
    return int(b[(len(b) - 1) // 2])


def run_dimension(rec: TrackRecording, run: Run, cfg: ReportConfig) -> SectionResult:
    t0 = time.time()
    p = cfg.pipeline_params()
    pc = place_code(rec, run, cfg)
    active, has, fields, cells = pc.active, pc.has_pos, pc.fields, pc.cells
    n_selected = len(cells)
    if cfg.single_field_only:  # convex fields on a line have one piece; cells with two fields make cycles
        cells = np.array([c for c in cells if field_pieces(fields[c]) == 1], dtype=int)
    if len(cells) < cfg.min_cells:
        return skipped(
            "dimension", run, f"only {len(cells)} usable place cells of {n_selected} (min_cells = {cfg.min_cells})"
        )
    A = active[has][:, cells]
    labels = [rec.labels[c] for c in cells]
    gap = 20
    block = 600 if len(A) >= 4 * 600 else max(2 * gap, len(A) // 4)  # the example's 30 s blocks, shorter for short runs
    spacing = max(1, int(np.median(autocorrelation_times(A)))) if A.shape[1] else 1

    code = NeuralCode.from_binary_matrix(A, labels=labels)
    plain = dimension_lower_bound(code, cfg.ratios, max_size=cfg.dimension_max_size)
    search, hold = split_code(A, gap=gap, labels=labels, block=block)
    held = dimension_lower_bound(search, cfg.ratios, max_size=cfg.dimension_max_size, holdout=hold)
    search_m, hold_m = split_code(A, gap=gap, labels=labels, block=block, holdout_matrix=True)
    calibrated = dimension_lower_bound(
        search_m,
        cfg.ratios,
        max_size=cfg.dimension_max_size,
        holdout=hold_m,
        holdout_alpha=0.05,
        holdout_spacing=spacing,
    )
    ev = session_evidence(A, bound=2, max_ratio=0.3, spacing=spacing, labels=labels, block=block, gap=gap)

    data = dict(
        n_place_cells=int(n_selected),
        n_cells=int(len(cells)),
        single_field_only=cfg.single_field_only,
        n_bins=int(has.sum()),
        mean_active=round(float(A.sum(1).mean()), 2),
        ratios=list(cfg.ratios),
        max_size=cfg.dimension_max_size,
        block=block,
        spacing=spacing,
        plain=[r.as_dict() for r in plain],
        plain_consensus=consensus([r.bound for r in plain]),
        holdout=[r.as_dict() for r in held],
        holdout_consensus=consensus([r.bound for r in held]),
        calibrated=[r.as_dict() for r in calibrated],
        calibrated_consensus=consensus([r.bound for r in calibrated]),
        evidence_dim2_p=float(ev.p_value),
        evidence_dim2_n_tested=int(ev.n_tested),
        n_shuffles=cfg.dimension_shuffles,
    )
    if cfg.dimension_shuffles > 0:
        rng = np.random.default_rng(cfg.seed)
        spikes = [rec.spikes[c] for c in cells]
        null_plain, null_cal = [], []
        for _ in range(cfg.dimension_shuffles):
            sh = shift_within_laps(spikes, run.laps, rng)
            _, _, a = spike_code(sh, run.laps, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
            a = a[has]
            null_plain.append(
                consensus(
                    [
                        r.bound
                        for r in dimension_lower_bound(
                            NeuralCode.from_binary_matrix(a), cfg.ratios, max_size=cfg.dimension_max_size
                        )
                    ]
                )
            )
            s_m, h_m = split_code(a, gap=gap, block=block, holdout_matrix=True)
            sp = max(1, int(np.median(autocorrelation_times(a)))) if a.shape[1] else 1
            null_cal.append(
                consensus(
                    [
                        r.bound
                        for r in dimension_lower_bound(
                            s_m,
                            cfg.ratios,
                            max_size=cfg.dimension_max_size,
                            holdout=h_m,
                            holdout_alpha=0.05,
                            holdout_spacing=sp,
                        )
                    ]
                )
            )
        data.update(null_plain_consensus=null_plain, null_calibrated_consensus=null_cal)
    return SectionResult("dimension", run.name, data=data, seconds=time.time() - t0)
