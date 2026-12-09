"""Where a report's recording comes from: DANDI, an NWB file on disk, or a simulation.

Every source ends as a :class:`TrackRecording`: spike times of the cells to
analyse, one position coordinate along a track, and the laps (with their
running direction).  Everything after this module sees only that object, so a
new kind of dataset needs only a new loader here.

Known datasets (:data:`KNOWN`) carry the names of their tables and their known
geometry, so that one word (``dandi:000044``) is enough.  For any other NWB
file the same names are given as options.
"""

from __future__ import annotations

import ast
import hashlib
import pickle
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .config import ConfigError, ReportConfig


class SourceError(RuntimeError):
    """The recording cannot be found or does not have what the analysis needs; the message says what to change."""


@dataclass(frozen=True)
class KnownDataset:
    """What the tool knows about a dataset: table names, known geometry, a default session."""

    dandiset: str
    summary: str
    geometry: str  # the ground truth the report grades against
    convex_dimension: int  # convex embedding dimension of that geometry (2 for a ring); the witness bound estimates it
    cell_column: str | None
    cell_value: str | None
    position_series: str
    intervals_table: str
    direction_column: str | None
    track_length: float | None
    default_session: str
    variable: str = "track"  # "track" (1-D position, laps) or "head_direction" (a circle)
    citation_hint: str = ""
    intrinsic_dimension: int | None = None  # dimension of the stimulus space itself (1 for a track or a ring)

    @property
    def dimension(self) -> int:
        """Deprecated alias of ``convex_dimension`` (removed in 0.4)."""
        warnings.warn("KnownDataset.dimension is deprecated; use convex_dimension", DeprecationWarning, stacklevel=2)
        return self.convex_dimension


KNOWN: dict[str, KnownDataset] = {
    "000044": KnownDataset(
        dandiset="000044",
        summary="Rat CA1 silicon-probe recordings on a 1.6 m linear track, with laps and running direction.",
        geometry="a straight track (a line, dimension 1); both directions together unfold to a line twice as long",
        convex_dimension=1,
        intrinsic_dimension=1,
        cell_column="cell_type",
        cell_value="pyramidal cell",
        position_series="linearized_position",
        intervals_table="trials",
        direction_column="direction",
        track_length=1.6,
        default_session="sub-Achilles/sub-Achilles_ses-Achilles-10252013_behavior+ecephys.nwb",
    ),
    "000939": KnownDataset(
        dandiset="000939",
        summary="Mouse postsubiculum silicon-probe recordings, open field and sleep, head direction tracked "
        "(Duszkiewicz, Skromne Carrasco, Peyrache); authors' flag is_head_direction.",
        geometry="a ring (the circle of head directions; arcs of a circle need the plane, dimension 2, as convex sets)",
        convex_dimension=2,
        intrinsic_dimension=1,
        cell_column="is_head_direction",
        cell_value=None,
        position_series="head-direction",
        intervals_table="epochs",
        direction_column=None,
        track_length=None,
        default_session="sub-A5801/sub-A5801_ses-200924_behavior+ecephys.nwb",
        variable="head_direction",
    ),
    "000056": KnownDataset(
        dandiset="000056",
        summary="Mouse anterodorsal thalamus and postsubiculum recordings, open field and sleep, head direction "
        "tracked (Peyrache et al.); authors' flag is_hd_cell.",
        geometry="a ring (the circle of head directions; arcs of a circle need the plane, dimension 2, as convex sets)",
        convex_dimension=2,
        intrinsic_dimension=1,
        cell_column="is_hd_cell",
        cell_value=None,
        position_series="head_direction",
        intervals_table="epochs",
        direction_column=None,
        track_length=None,
        default_session="sub-Mouse28/sub-Mouse28_ses-Mouse28-140312_behavior+ecephys.nwb",
        variable="head_direction",
    ),
}


@dataclass
class TrackRecording:
    """Spikes, position along a track, and laps of one session."""

    name: str
    spikes: list  # one array of spike times (s) per cell
    labels: list  # cell identifiers (unit ids)
    pos_times: np.ndarray
    position: np.ndarray  # 1-D coordinate along the track (m)
    laps: list  # (start, stop, direction or None)
    track_length: float
    geometry: str | None = None  # known ground truth, for grading and for the report text
    convex_dimension: int | None = None  # convex embedding dimension of the known geometry (2 for a ring)
    meta: dict = field(default_factory=dict)  # provenance of the data (source, asset, digest, citation, ...)
    intrinsic_dimension: int | None = None  # dimension of the stimulus space itself (1 for a track or a ring)

    @property
    def dimension(self) -> int | None:
        """Deprecated alias of ``convex_dimension`` (removed in 0.4)."""
        warnings.warn("TrackRecording.dimension is deprecated; use convex_dimension", DeprecationWarning, stacklevel=2)
        return self.convex_dimension

    @property
    def directions(self) -> list[str]:
        return sorted({d for _, _, d in self.laps if d})


@dataclass
class Run:
    """One analysis target: a set of laps on one axis (a running direction, or both directions unfolded)."""

    name: str  # "in", "out", "both" or "all"
    label: str  # for text and figure titles
    positions: np.ndarray  # coordinate of each position sample on this run's axis
    laps: list  # (start, stop)
    edges: np.ndarray  # spatial bin edges on this run's axis
    length: float  # extent of the axis (m)
    expected: str  # ground-truth geometry in words


# --------------------------------------------------------------------------- DANDI
def select_asset(assets, pattern: str | None, default: str | None, dandiset: str = ""):
    """The one asset to analyse: ``pattern`` is a substring of its path, ``default`` a full path (or None)."""
    nwb = [a for a in assets if a.path.endswith(".nwb")]
    if not nwb:
        raise SourceError(f"dandiset {dandiset} has no .nwb assets")
    if pattern is None:
        if default is not None:
            hit = [a for a in nwb if a.path == default]
            if hit:
                return hit[0]
        if len(nwb) == 1:
            return nwb[0]
        raise SourceError(
            f"dandiset {dandiset} has {len(nwb)} sessions and no default: choose one with --session "
            f"(a part of its path), for example {nwb[0].path!r}"
        )
    hits = [a for a in nwb if pattern.lower() in a.path.lower()]
    if len(hits) == 1:
        return hits[0]
    if not hits:
        shown = ", ".join(a.path for a in nwb[:8])
        raise SourceError(f"no session of dandiset {dandiset} contains {pattern!r}; sessions include: {shown}")
    shown = ", ".join(a.path for a in hits[:8])
    raise SourceError(f"{len(hits)} sessions of dandiset {dandiset} contain {pattern!r}; be more specific: {shown}")


def parse_dataset(text: str) -> tuple[str, str]:
    """``"dandi:000044"`` -> ``("dandi", "000044")``; a path to an ``.nwb`` file -> ``("file", path)``; ``"simulated"``.

    Open-field sources: ``"figshare:16764508"`` (alias ``"gardner2022"``) -> ``("figshare", "16764508")``;
    ``"simulated-torus"`` -> ``("simulated-torus", "")``.
    """
    if text == "simulated-torus":
        return "simulated-torus", ""
    if text == "simulated" or text.startswith("simulated:"):
        return "simulated", ""
    if text.lower() == "gardner2022":
        return "figshare", "16764508"
    if text.startswith("figshare:"):
        ident = text.split(":", 1)[1].strip()
        if not ident.isdigit():
            raise ConfigError(f"dataset {text!r}: a Figshare article identifier is a number such as figshare:16764508")
        return "figshare", ident
    if text.startswith("dandi:"):
        ident = text.split(":", 1)[1].strip()
        if not ident.isdigit():
            raise ConfigError(f"dataset {text!r}: a dandiset identifier is a number such as dandi:000044")
        return "dandi", ident.zfill(6)
    if text.lower().endswith(".nwb"):
        return "file", text
    raise ConfigError(
        f"dataset {text!r}: use dandi:<id>, figshare:<id>, a path to an .nwb file, simulated or simulated-torus"
    )


def spec_for(cfg: ReportConfig) -> KnownDataset | None:
    kind, ident = parse_dataset(cfg.dataset)
    return KNOWN.get(ident) if kind == "dandi" else None


def variable_of(cfg: ReportConfig) -> str:
    """What the recording measures: the option ``variable`` if given, else the known dataset's, else ``track``."""
    if cfg.variable:
        return cfg.variable
    spec = spec_for(cfg)
    return spec.variable if spec else "track"


def resolve_dandi(cfg: ReportConfig):
    """The asset the report would analyse (reads only the dandiset's public asset manifest)."""
    from ..data.dandi import list_assets

    kind, ident = parse_dataset(cfg.dataset)
    spec = KNOWN.get(ident)
    try:
        assets = list_assets(ident)
    except Exception as err:  # noqa: BLE001 - any network or format problem
        raise SourceError(f"cannot read the asset list of dandiset {ident} from DANDI: {err}") from err
    return select_asset(assets, cfg.session, spec.default_session if spec else None, ident)


def dandi_records(dandiset: str, asset) -> dict:
    """Citation, licence, digest and identifier of the dandiset and asset (best effort: empty if offline)."""
    from ..data.dandi import S3, _get_json

    out: dict = {}
    try:
        meta = _get_json(f"{S3}dandisets/{dandiset}/draft/dandiset.jsonld")
        out.update(
            dandiset_name=meta.get("name"),
            dandiset_citation=meta.get("citation"),
            dandiset_license=meta.get("license"),
            dandiset_version=meta.get("version"),
        )
    except Exception:  # noqa: BLE001
        out["dandiset_metadata"] = "unavailable"
    try:
        items = _get_json(f"{S3}dandisets/{dandiset}/draft/assets.jsonld")
        items = items if isinstance(items, list) else items.get("@graph", [])
        rec = next((a for a in items if a.get("path") == asset.path), {})
        out.update(
            asset_id=rec.get("identifier"),
            asset_sha256=(rec.get("digest") or {}).get("dandi:sha2-256"),
            asset_modified=rec.get("dateModified"),
        )
    except Exception:  # noqa: BLE001
        out["asset_metadata"] = "unavailable"
    return out


def _cached_session(url: str, cache: str | None, key: str):
    from ..data.nwb import load_session

    if not cache:
        return load_session(url)
    f = Path(cache) / (hashlib.sha1(key.encode()).hexdigest()[:12] + "_" + Path(key).stem[:60] + ".pkl")
    if f.exists():
        with open(f, "rb") as fh:
            return pickle.load(fh)  # noqa: S301 - the user's own cache folder
    s = load_session(url)
    f.parent.mkdir(parents=True, exist_ok=True)
    with open(f, "wb") as fh:
        pickle.dump(s, fh)
    return s


# --------------------------------------------------------------------------- NWB session -> recording
def recording_from_session(s, name: str, cfg: ReportConfig, spec: KnownDataset | None) -> TrackRecording:
    """Pick the cells, the 1-D position series and the laps out of a loaded NWB session."""
    col = cfg.cell_column if cfg.cell_column is not None else (spec.cell_column if spec else None)
    val = cfg.cell_value if cfg.cell_value is not None else (spec.cell_value if spec else None)
    if col is not None:
        if col not in s.unit_info:
            raise SourceError(f"the units table has no column {col!r}; its columns are {sorted(s.unit_info)}")
        idx = s.units_where(col, val)
        if not idx:
            seen = sorted({str(v) for v in s.unit_info[col]})[:12]
            raise SourceError(f"no unit has {col} = {val!r}; values of {col}: {seen}")
    else:
        idx = list(range(len(s.spike_times)))
    spikes = [np.asarray(s.spike_times[i], dtype=float) for i in idx]
    labels = [s.unit_ids[i] for i in idx]

    pname = cfg.position_series or (spec.position_series if spec else None)
    if pname is None:
        one_d = [k for k, (_, d) in s.position.items() if np.ndim(d) == 1]
        if len(one_d) != 1:
            raise SourceError(f"name the position series with --position-series; 1-D series: {one_d or 'none'}")
        pname = one_d[0]
    if pname not in s.position:
        raise SourceError(f"no position series {pname!r}; the file has {sorted(s.position)}")
    t, x = s.position[pname]
    if np.ndim(x) != 1:
        raise SourceError(
            f"position series {pname!r} is {np.ndim(x)}-dimensional; this report needs a 1-D track coordinate"
        )
    x = np.asarray(x, dtype=float)

    tname = cfg.intervals_table or (spec.intervals_table if spec else None)
    if tname is None:
        tname = "trials" if "trials" in s.intervals else None
    if tname is None or tname not in s.intervals:
        raise SourceError(f"name the table of laps with --intervals-table; tables in the file: {sorted(s.intervals)}")
    df = s.intervals[tname]
    dcol = cfg.direction_column or (spec.direction_column if spec else None)
    if dcol is None and "direction" in df:
        dcol = "direction"
    if dcol is not None and dcol not in df:
        raise SourceError(f"table {tname!r} has no column {dcol!r}; columns: {list(df.columns)}")
    dirs = [str(d) for d in df[dcol]] if dcol else [None] * len(df)
    laps = [(float(a), float(b), d) for a, b, d in zip(df["start_time"], df["stop_time"], dirs)]

    length = cfg.track_length or (spec.track_length if spec else None) or float(np.nanmax(x))
    return TrackRecording(
        name=name,
        spikes=spikes,
        labels=labels,
        pos_times=np.asarray(t, dtype=float),
        position=x,
        laps=laps,
        track_length=float(length),
        geometry=spec.geometry if spec else None,
        convex_dimension=spec.convex_dimension if spec else None,
        intrinsic_dimension=spec.intrinsic_dimension if spec else None,
        meta=dict(
            units_total=len(s.spike_times),
            units_used=len(idx),
            cell_selection=f"{col} == {val!r}" if col else "all units",
            position_series=pname,
            intervals_table=tname,
            direction_column=dcol,
            n_laps=len(laps),
        ),
    )


def load_recording(cfg: ReportConfig, progress=print) -> TrackRecording:
    kind, ident = parse_dataset(cfg.dataset)
    if kind == "simulated":
        return simulated_recording(cfg)
    spec = spec_for(cfg)
    try:
        if kind == "dandi":
            asset = resolve_dandi(cfg)
            progress(f"  streaming {asset.path} ({asset.size_gb:.1f} GB file; only the tables are read)")
            s = _cached_session(asset.url, cfg.cache, f"{ident}/{asset.path}")
            name = Path(asset.path).stem.split("_ses-")[-1].split("_behavior")[0]
            rec = recording_from_session(s, name, cfg, spec)
            rec.meta.update(
                source="DANDI",
                dandiset=ident,
                asset_path=asset.path,
                asset_url=asset.url,
                asset_bytes=asset.size,
                **dandi_records(ident, asset),
            )
            return rec
        path = Path(ident)
        if not path.exists():
            raise SourceError(f"file not found: {path}")
        from ..data.nwb import load_session

        s = _cached_session(str(path), cfg.cache, str(path.resolve())) if cfg.cache else load_session(str(path))
        rec = recording_from_session(s, path.stem, cfg, None)
        rec.meta.update(source="NWB file", path=str(path), asset_bytes=path.stat().st_size)
        return rec
    except ImportError as err:
        raise SourceError(f"reading NWB files needs the data extras: pip install 'neurocodes[data]' ({err})") from err


# --------------------------------------------------------------------------- simulation
def parse_sim(items) -> dict:
    """``["n_cells=30", "seed=2"]`` -> ``{"n_cells": 30, "seed": 2}`` (values read as Python literals)."""
    out = {}
    for item in items or []:
        if "=" not in item:
            raise ConfigError(f"--sim expects name=value, got {item!r}")
        k, v = item.split("=", 1)
        try:
            out[k.strip()] = ast.literal_eval(v)
        except (ValueError, SyntaxError) as err:
            raise ConfigError(f"--sim {k}: cannot read {v!r} as a number") from err
    return out


def simulated_recording(cfg: ReportConfig) -> TrackRecording:
    """A simulated linear-track session with known fields (no download; for trying the tool and for tests)."""
    from ..simulate import simulate_linear_track

    kw = {"n_cells": 40, "n_laps": 40, "lap_dropout": 0.3, "seed": cfg.seed, **cfg.sim}
    try:
        sim = simulate_linear_track(**kw)
    except TypeError as err:
        raise ConfigError(f"--sim: {err}") from err
    length = float(kw.get("length", 1.6))
    laps = [(a, b, "in" if k % 2 == 0 else "out") for k, (a, b) in enumerate(sim.laps)]  # even laps run 0 -> length
    return TrackRecording(
        name="simulated",
        spikes=list(sim.spike_times),
        labels=list(range(len(sim.spike_times))),
        pos_times=np.asarray(sim.times, dtype=float),
        position=np.asarray(sim.positions, dtype=float),
        laps=laps,
        track_length=length,
        geometry="a straight track (a line, dimension 1), by construction",
        convex_dimension=1,
        intrinsic_dimension=1,
        meta=dict(source="simulation", simulation=kw, units_total=len(sim.spike_times), n_laps=len(laps)),
    )


# --------------------------------------------------------------------------- runs
def unfolded(rec: TrackRecording) -> np.ndarray:
    """Position on the unfolded track: x on "in" laps, 2L - x on "out" laps, NaN between laps."""
    u = np.full(len(rec.pos_times), np.nan)
    for a, b, d in rec.laps:
        if d in ("in", "out"):
            m = (rec.pos_times >= a) & (rec.pos_times <= b)
            u[m] = rec.position[m] if d == "in" else 2 * rec.track_length - rec.position[m]
    return u


def build_runs(rec: TrackRecording, cfg: ReportConfig) -> tuple[list[Run], list[str]]:
    """The runs the report analyses, and warnings for requested runs the recording cannot supply."""
    L, nb = rec.track_length, cfg.n_spatial_bins
    line = "a straight track (a line)" if rec.geometry else "not specified for this dataset"
    runs: list[Run] = []
    warnings: list[str] = []
    have = rec.directions
    want = list(cfg.directions)
    if not have:
        if want != ["all"]:
            warnings.append("the laps have no running direction; analysing all laps together as one run")
        want = ["all"]
    for d in want:
        if d == "all":
            laps = [(a, b) for a, b, _ in rec.laps]
            runs.append(Run("all", "all laps", rec.position, laps, np.linspace(0, L, nb + 1), L, line))
        elif d in ("in", "out"):
            laps = [(a, b) for a, b, k in rec.laps if k == d]
            if not laps:
                warnings.append(f"no laps with direction {d!r} (directions present: {have})")
                continue
            runs.append(Run(d, f"{d}bound laps", rec.position, laps, np.linspace(0, L, nb + 1), L, line))
        elif d == "both":
            if rec.meta.get("source") == "simulation":
                warnings.append(
                    "'both' skipped for simulated data: the simulated cells fire at the same place in both directions, "
                    "so the unfolded axis is not a line"
                )
                continue
            if not {"in", "out"} <= set(have):
                warnings.append("'both' (the unfolded track) needs laps labelled 'in' and 'out'; skipped")
                continue
            laps = [(a, b) for a, b, k in sorted(rec.laps) if k in ("in", "out")]
            runs.append(
                Run(
                    "both",
                    "both directions on the unfolded track",
                    unfolded(rec),
                    laps,
                    np.linspace(0, 2 * L, 2 * nb + 1),
                    2 * L,
                    "a folded line (the run there and back); whether it closes into a loop depends on the scale",
                )
            )
    return runs, warnings
