"""Open-field recordings whose population should map a torus (grid modules): the ``shape`` section.

A grid module's cells fire on a hexagonal lattice in the arena, but in the space of grid *phases* each
cell has one field, and the phases form a torus.  The project's loop-recovery theorem (T1,
``docs/theory/loop-recovery.md``) says when the co-firing complex estimated from spikes alone has the
Betti numbers of that torus, (1, 2, 1): the fields form a good cover of the visited phases (G), and the
threshold ``r`` lies in the window between the ratios of non-faces and of faces (W).  This module runs
that estimator on one module and reports what it finds, with the checks the theorem asks for:

* the **barcode across thresholds**: Betti numbers (b0, b1, b2) of the estimated complex at each ``r``
  (``estimate_complex(max_size=4)``; b2 needs sets of 4 cells), on random subsets of ``max_cells``
  cells (all cells when there are fewer), because the complex of 100 or more cells is too large to
  reduce exactly;
* a **circular-shift null** (each cell's spikes shifted within the running periods): what Betti numbers
  chance co-firing gives;
* **window diagnostics**: how many sets the data could not decide, and how many pair ratios lie near
  ``r`` (thin overlaps push true faces below the window and make false loops);
* a **false-positive proxy**: the share of each cell's active bins spent outside its own fields in the
  arena (false positives push non-faces above the window and fill loops);
* **coverage**: the share of the arena visited while running.

Position is used only for the two diagnostics and the figures, never for the complex.

Sources: ``figshare:16764508`` (Gardner et al. 2022, read by :mod:`neurocodes.data.gardner2022`) and
``simulated-torus`` (a simulated grid module with known torus, for trying the tool and for tests).
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..binarize import bin_centers, sample_at
from ..code import NeuralCode
from ..dimension import estimate_complex, reduced_betti
from ..pipeline import spike_code
from .analyses import shift_within_laps
from .config import ConfigError, ReportConfig
from .provenance import command_line, git_info, sha256, software, utc_now
from .render import nan_to_none, num, table

TORUS = (1, 2, 1)
FIGSHARE_DATASETS = {
    "16764508": dict(
        summary="Rat medial entorhinal grid modules, Neuropixels, open field (Gardner et al. 2022, Figshare).",
        geometry="a torus (grid phases): Betti numbers (1, 2, 1)",
        default_session="R1-day1",
        sessions="R1-day1, R2-day1, R3-day1, R1-day2, R2-day2, R3-day2, Q1, Q2, S1 (open field; add -WW for the wagon wheel)",
    )
}


@dataclass
class OpenFieldRecording:
    """Spikes of one population in an open field, with 2-D position and running periods."""

    name: str
    spikes: list
    labels: list
    pos_times: np.ndarray
    position: np.ndarray  # (T, 2) metres
    running: list  # (start, stop)
    geometry: str | None = None
    expected_betti: tuple | None = None
    meta: dict = field(default_factory=dict)


# --------------------------------------------------------------------------- sources
def simulate_grid_module(
    n_cells: int = 40,
    duration: float = 1800.0,
    spacing: float = 0.5,
    box: float = 1.5,
    peak_rate: float = 15.0,
    gain: float = 1.0,
    base_rate: float = 0.2,
    speed: float = 0.2,
    dt: float = 0.02,
    seed: int = 0,
) -> OpenFieldRecording:
    """A grid module in a square box: hexagonal rate maps ``base + peak exp(gain (g - 3))``, Poisson spikes.

    ``g`` is the sum of three plane waves at 60 degrees (peak 3 at the cell's phase), phases uniform on
    the unit cell, so the population's phases tile a torus.  ``gain`` sets field width (larger is
    narrower).  The trajectory is a random walk at constant ``speed`` that turns back at the walls.
    """
    rng = np.random.default_rng(seed)
    nt = int(duration / dt)
    heading = np.cumsum(rng.normal(0, 0.3, nt))
    xy = np.empty((nt, 2))
    xy[0] = box / 2
    flip = 0.0
    for k in range(1, nt):
        h = heading[k] + flip
        p = xy[k - 1] + speed * dt * np.array([np.cos(h), np.sin(h)])
        if not (0 < p[0] < box and 0 < p[1] < box):
            flip += np.pi
            p = xy[k - 1]
        xy[k] = p
    t = np.arange(nt) * dt
    k0 = 4 * np.pi / (np.sqrt(3) * spacing)
    waves = np.array([[np.cos(a), np.sin(a)] for a in (0, np.pi / 3, 2 * np.pi / 3)]) * k0
    basis = np.array([[spacing, 0.0], [spacing / 2, spacing * np.sqrt(3) / 2]])
    phases = rng.uniform(0, 1, (n_cells, 2)) @ basis
    spikes = []
    for i in range(n_cells):
        g = sum(np.cos((xy - phases[i]) @ w) for w in waves)
        rate = base_rate + peak_rate * np.exp(gain * (g - 3))
        c = rng.poisson(rate * dt)
        spikes.append(np.sort(np.repeat(t, c) + rng.uniform(0, dt, c.sum())))
    kw = dict(n_cells=n_cells, duration=duration, spacing=spacing, box=box, peak_rate=peak_rate, gain=gain,
              base_rate=base_rate, speed=speed, dt=dt, seed=seed)  # fmt: skip
    return OpenFieldRecording(
        name="simulated-torus",
        spikes=spikes,
        labels=list(range(n_cells)),
        pos_times=t,
        position=xy,
        running=[(0.0, float(t[-1]))],
        geometry="a torus (grid phases), by construction: Betti numbers (1, 2, 1)",
        expected_betti=TORUS,
        meta=dict(source="simulation", simulation=kw, units_total=n_cells, units_used=n_cells),
    )


def load_openfield(cfg: ReportConfig, progress=print) -> OpenFieldRecording:
    from .sources import SourceError, parse_dataset

    kind, ident = parse_dataset(cfg.dataset)
    if kind == "simulated-torus":
        kw = {"seed": cfg.seed, **cfg.sim}
        try:
            return simulate_grid_module(**kw)
        except TypeError as err:
            raise ConfigError(f"--sim: {err}") from err
    if ident not in FIGSHARE_DATASETS:
        raise SourceError(f"figshare:{ident} is not a dataset the tool knows; known: {', '.join(FIGSHARE_DATASETS)}")
    from ..data import gardner2022 as g
    from ..data.figshare import FigshareError, download_article

    folder = Path(cfg.data_dir or f"data/figshare-{ident}")
    if not (folder / g.ZIP_NAME).is_file():
        if not cfg.download:
            raise SourceError(
                f"{folder / g.ZIP_NAME} not found: give the folder that holds it with --data-dir, or add --download "
                f"to fetch it ({g.ZIP_BYTES / 1e6:.0f} MB) into {folder} (a new or empty folder)"
            )
        progress(f"  downloading Figshare article {ident} v{g.VERSION} into {folder}")
        try:
            download_article(int(ident), folder, g.VERSION, expect={"doi": g.DOI, "files": {g.ZIP_NAME: g.ZIP_MD5}},
                             progress=progress)  # fmt: skip
        except FigshareError as err:
            raise SourceError(str(err)) from err
    try:
        progress(f"  checking {g.ZIP_NAME} against the Figshare record (MD5) and reading {cfg.session or 'R1-day1'}")
        s = g.load_grid_module(folder, cfg.session, min_speed=cfg.min_speed)
    except (FigshareError, ValueError) as err:
        raise SourceError(str(err)) from err
    s.meta["data_dir"] = str(folder)
    return OpenFieldRecording(
        name=s.name,
        spikes=s.spikes,
        labels=s.labels,
        pos_times=s.pos_times,
        position=s.position,
        running=s.running,
        geometry=FIGSHARE_DATASETS[ident]["geometry"],
        expected_betti=TORUS,
        meta=s.meta,
    )


# --------------------------------------------------------------------------- analysis
def betti(faces) -> tuple[int, int, int]:
    """(b0, b1, b2) over GF(2) of a complex given as a set of faces (frozensets)."""
    b = reduced_betti(faces, max_degree=2)
    return (b.get(0, 0) + 1, b.get(1, 0), b.get(2, 0))


def cell_subsets(n: int, max_cells: int, n_subsets: int, seed: int) -> list[np.ndarray]:
    """All cells if ``n <= max_cells``, else ``n_subsets`` random subsets of ``max_cells`` cells (sorted)."""
    if n <= max_cells:
        return [np.arange(n)]
    rng = np.random.default_rng(seed)
    return [np.sort(rng.choice(n, max_cells, replace=False)) for _ in range(n_subsets)]


def barcode(active: np.ndarray, ratios, alpha: float, max_size: int = 4) -> list[dict]:
    """Betti numbers and counts of the estimated complex at each threshold."""
    code = NeuralCode.from_binary_matrix(active)
    out = []
    for r in ratios:
        est = estimate_complex(code, max_ratio=r, alpha=alpha, max_size=max_size)
        out.append(
            dict(
                r=float(r),
                betti=list(betti(est.faces)),
                f_vector=est.f_vector(),
                undetermined=len(est.undetermined),
                certified_nonfaces=len(est.nonfaces),
            )
        )
    return out


def pair_ratios(active: np.ndarray) -> np.ndarray:
    """Lift ``q_ij / (p_i p_j)`` of every pair of cells (the pair ratio ν of the theory note)."""
    A = active.astype(float)
    T = len(A)
    p = A.mean(0)
    q = (A.T @ A) / T
    with np.errstate(divide="ignore", invalid="ignore"):
        L = q / np.outer(p, p)
    iu = np.triu_indices(A.shape[1], 1)
    return L[iu]


def field_diagnostics(rec: OpenFieldRecording, bins, active, cells, field_threshold: float, bin_m: float = 0.05):
    """Arena coverage while running, and each cell's share of active bins outside its fields (false-positive proxy)."""
    centers = bin_centers(bins)
    x = sample_at(rec.pos_times, rec.position[:, 0], centers)
    y = sample_at(rec.pos_times, rec.position[:, 1], centers)
    ok = np.isfinite(x) & np.isfinite(y)
    lo = np.nanmin(rec.position, axis=0)
    hi = np.nanmax(rec.position, axis=0)
    nx = max(2, int(np.ceil((hi[0] - lo[0]) / bin_m)))
    ny = max(2, int(np.ceil((hi[1] - lo[1]) / bin_m)))
    ix = np.clip(((x[ok] - lo[0]) / bin_m).astype(int), 0, nx - 1)
    iy = np.clip(((y[ok] - lo[1]) / bin_m).astype(int), 0, ny - 1)
    occ = np.zeros((nx, ny))
    np.add.at(occ, (ix, iy), 1)
    visited = occ > 0
    A = active[ok]
    outside = []
    maps = []
    for c in cells:
        hits = np.zeros((nx, ny))
        np.add.at(hits, (ix, iy), A[:, c])
        with np.errstate(invalid="ignore", divide="ignore"):
            m = np.where(visited, hits / occ, np.nan)
        peak = np.nanmax(m) if np.any(np.isfinite(m)) else 0.0
        fld = m >= field_threshold * peak if peak > 0 else np.zeros_like(visited)
        act = A[:, c]
        n_act = act.sum()
        outside.append(float((act & ~fld[ix, iy]).sum() / n_act) if n_act else np.nan)
        maps.append(m)
    return dict(
        arena_bins_visited=float(visited.mean()),
        arena_bin_m=bin_m,
        outside_field_share_median=float(np.nanmedian(outside)) if outside else None,
        outside_field_share_q90=float(np.nanpercentile(outside, 90)) if outside else None,
    ), maps


def run_shape(rec: OpenFieldRecording, cfg: ReportConfig, progress=print) -> dict:
    """The ``shape`` section: barcode across thresholds on cell subsets, null, diagnostics."""
    t0 = time.time()
    p = cfg.pipeline_params()
    bins, counts, active = spike_code(rec.spikes, rec.running, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
    keep = np.flatnonzero(active.mean(0) > 0)
    if len(keep) < cfg.min_cells:
        return dict(status="skipped", reason=f"only {len(keep)} cells are ever active (min_cells = {cfg.min_cells})")
    subsets = [keep[s] for s in cell_subsets(len(keep), cfg.max_cells, cfg.subsets, cfg.seed)]
    out = dict(
        status="ok",
        n_cells=len(rec.spikes),
        n_active_cells=int(len(keep)),
        n_bins=int(len(active)),
        running_s=round(float(len(active) * p["bin_size"]), 1),
        mean_active_per_bin=round(float(active[:, keep].sum(1).mean()), 2),
        bin_size=p["bin_size"],
        smooth_sigma=p["smooth_sigma"],
        active_fraction=p["active_fraction"],
        alpha=p["alpha"],
        ratios=list(cfg.ratios),
        max_size=4,
        max_cells=cfg.max_cells,
        subsets=[],
    )
    rng = np.random.default_rng(cfg.seed)
    for k, cells in enumerate(subsets):
        A = active[:, cells]
        progress(f"  shape: subset {k + 1}/{len(subsets)} ({len(cells)} cells), {len(cfg.ratios)} thresholds")
        bc = barcode(A, cfg.ratios, p["alpha"])
        lifts = pair_ratios(A)
        near = {f"{r:g}": float(np.mean((lifts > r / 1.5) & (lifts < r * 1.5))) for r in cfg.ratios}
        sub = dict(
            cells=[int(c) for c in cells],
            barcode=bc,
            torus_at=[b["r"] for b in bc if tuple(b["betti"]) == TORUS],
            pair_ratio_quantiles=[float(v) for v in np.nanpercentile(lifts, [10, 25, 50, 75, 90])],
            pairs_near_r=near,
        )
        if cfg.shuffles > 0:
            nulls = []
            spikes = [rec.spikes[c] for c in cells]
            for s in range(cfg.shuffles):
                sh = shift_within_laps(spikes, rec.running, rng)
                _, _, a = spike_code(sh, rec.running, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
                nulls.append([b["betti"] for b in barcode(a, cfg.ratios, p["alpha"])])
                progress(f"    null {s + 1}/{cfg.shuffles}") if (s + 1) % 5 == 0 else None
            sub["null_betti"] = nulls
            sub["null_torus_count"] = [sum(tuple(n[j]) == TORUS for n in nulls) for j in range(len(cfg.ratios))]
        out["subsets"].append(sub)
    diag, maps = field_diagnostics(rec, bins, active, keep, p["field_threshold"])
    out.update(diag)
    out["torus_counts"] = [sum(r in s["torus_at"] for s in out["subsets"]) for r in cfg.ratios]
    out["two_loop_counts"] = [
        sum(tuple(s["barcode"][j]["betti"][:2]) == TORUS[:2] for s in out["subsets"]) for j in range(len(cfg.ratios))
    ]
    out["seconds"] = round(time.time() - t0, 1)
    out["_maps"] = maps[: min(len(maps), 12)]
    return out


# --------------------------------------------------------------------------- report
def verdict(res: dict) -> tuple[str, str]:
    """(one-word verdict, plain sentence) from the barcode: recovered at a threshold in every subset, some, or none."""
    if res.get("status") != "ok":
        return "skipped", res.get("reason", "")
    n = len(res["subsets"])
    counts = res["torus_counts"]
    best = max(counts) if counts else 0
    rs = [r for r, c in zip(res["ratios"], counts) if c == best and best > 0]
    if best == n:
        return "recovered", (
            f"the torus's Betti numbers (1, 2, 1) appear at r = {', '.join(f'{r:g}' for r in rs)} in every one of the "
            f"{n} cell subset(s)"
        )
    if best > 0:
        return "partly", (
            f"the torus's Betti numbers (1, 2, 1) appear in only {best} of {n} cell subsets, at r = "
            f"{', '.join(f'{r:g}' for r in rs)}; the other subsets and thresholds show other numbers"
        )
    loops = res.get("two_loop_counts") or []
    lb = max(loops) if loops else 0
    if lb > 0:
        lr = [r for r, c in zip(res["ratios"], loops) if c == lb]
        return "not recovered", (
            f"no tested threshold gives the torus's Betti numbers (1, 2, 1) in any of the {n} cell subset(s); "
            f"the torus's one piece and two loops, without its hollow, appear in {lb} of {n} subset(s) at r = "
            f"{', '.join(f'{r:g}' for r in lr)}"
        )
    return (
        "not recovered",
        f"no tested threshold gives the torus's Betti numbers (1, 2, 1) in any of the {n} cell subset(s)",
    )


def _figures(rec: OpenFieldRecording, res: dict, cfg: ReportConfig, out: Path) -> dict:
    if cfg.figures == "none" or res.get("status") != "ok":
        return {}
    from .. import viz

    plt = viz._plt()
    figs = {}
    fig, axes = plt.subplots(1, 3, figsize=(10, 3), sharex=True)
    for j, ax in enumerate(axes):
        for s in res["subsets"]:
            ax.plot(res["ratios"], [b["betti"][j] for b in s["barcode"]], "o-", color="#3b6ea5", alpha=0.6, lw=1)
            if "null_betti" in s:
                med = np.median([[n[i][j] for i in range(len(res["ratios"]))] for n in s["null_betti"]], axis=0)
                ax.plot(res["ratios"], med, "x--", color="#999999", lw=1)
        ax.axhline(TORUS[j], color="#c0504d", ls=":", lw=1.5)
        ax.set_title(f"b{j}", fontsize=10)
        ax.set_xlabel("threshold r")
    axes[0].set_ylabel("Betti number")
    fig.suptitle(
        f"{rec.name}: Betti numbers across thresholds (blue: cell subsets; grey: shifted null median; red: torus)",
        fontsize=9,
    )
    path = out / f"figures/shape_barcode.{cfg.figure_format}"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=cfg.dpi, bbox_inches="tight")
    plt.close(fig)
    figs["barcode"] = path.relative_to(out).as_posix()
    maps = res.get("_maps", [])
    if maps:
        k = len(maps)
        cols = min(6, k)
        rows = int(np.ceil(k / cols))
        fig, axes = plt.subplots(rows, cols, figsize=(1.7 * cols, 1.7 * rows), squeeze=False)
        for i, ax in enumerate(axes.flat):
            ax.axis("off")
            if i < k:
                ax.imshow(maps[i].T, origin="lower", cmap="viridis")
                ax.set_title(f"cell {i}", fontsize=7)
        fig.suptitle("Share of time active, by arena position (first cells; used only for diagnostics)", fontsize=8)
        path = out / f"figures/shape_ratemaps.{cfg.figure_format}"
        fig.savefig(path, dpi=cfg.dpi, bbox_inches="tight")
        plt.close(fig)
        figs["ratemaps"] = path.relative_to(out).as_posix()
    return figs


def render(rec: OpenFieldRecording, cfg: ReportConfig, res: dict, figs: dict, warnings: list, prov: dict) -> str:
    word, sentence = verdict(res)
    L = [f"# neurocodes report: {rec.name}", ""]
    L += ["## Summary in plain language", ""]
    exp = rec.geometry or "not specified"
    L.append(
        f"**Question.** Do the cells of this recording, read from their spikes alone, describe a doughnut-shaped "
        f"space (a torus: one piece, two independent loops, one enclosed hollow, Betti numbers (1, 2, 1))? "
        f"Known geometry: {exp}."
    )
    L.append("")
    if res.get("status") != "ok":
        L += [f"**Result.** Not run: {res.get('reason')}", ""]
    else:
        L.append(
            f"**Result: {word}.** Using {res['n_active_cells']} cells over {num(res['running_s'], 0)} s of running, {sentence}."
        )
        L.append("")
        L.append(
            "**How to read it.** The project's loop-recovery theorem (T1; proof reviewed in the project by an independent AI "
            "session, research/EVIDENCE.md) says this method returns (1, 2, 1) for a long enough recording *if* (G) the cells' fields on "
            "the torus are blobs that overlap generously and cover it, and (W) the threshold r sits in a window that "
            "the data do not reveal directly. Too few cells or thin overlaps give extra loops; cells firing outside "
            "their fields fill loops in. So a miss is not evidence against a torus, and a hit at one threshold is "
            "numerical evidence, not a proof."
        )
        L.append("")
    L += ["## Barcode across thresholds", ""]
    if res.get("status") == "ok":
        L.append(
            f"Binary code: bins of {res['bin_size']} s, rates smoothed over {res['smooth_sigma']} s, a cell active "
            f"when its rate is at least {res['active_fraction']} of its own peak; only running periods. "
            f"Complex: `estimate_complex(max_ratio=r, alpha={res['alpha']}, max_size=4)`; Betti numbers over GF(2). "
            f"Subsets of at most {res['max_cells']} cells (random, seed {cfg.seed})."
        )
        L.append("")
        header = ["subset", "cells"] + [f"r = {r:g}" for r in res["ratios"]]
        rows = []
        for k, s in enumerate(res["subsets"]):
            rows.append([k + 1, len(s["cells"])] + ["({}, {}, {})".format(*b["betti"]) for b in s["barcode"]])
            if "null_betti" in s:
                rows.append(
                    ["null", f"{len(s['null_betti'])} shifts"]
                    + [f"torus in {c}/{len(s['null_betti'])}" for c in s["null_torus_count"]]
                )
        L += table(header, rows)
        L.append("")
        if "barcode" in figs:
            L += [f"![Betti numbers across thresholds]({figs['barcode']})", ""]
        L += ["## Window and noise diagnostics", ""]
        rows = []
        for k, s in enumerate(res["subsets"]):
            und = ", ".join(str(b["undetermined"]) for b in s["barcode"])
            q = ", ".join(num(v, 2) for v in s["pair_ratio_quantiles"])
            near = ", ".join(num(v, 2) for v in s["pairs_near_r"].values())
            rows.append([k + 1, und, q, near])
        L += table(
            [
                "subset",
                "undecided sets at each r",
                "pair ratio quantiles (10, 25, 50, 75, 90%)",
                "share of pairs within ×1.5 of each r",
            ],
            rows,
        )
        L.append("")
        L.append(
            f"Arena visited while running: {num(100 * res['arena_bins_visited'], 0)}% of {res['arena_bin_m'] * 100:.0f} cm "
            f"bins of the bounding box. Share of a cell's active bins outside its own fields (false-positive proxy; "
            f"fields = at least {cfg.pipeline_params()['field_threshold']} of the cell's peak in the arena): median "
            f"{num(res['outside_field_share_median'], 2)}, 90th percentile {num(res['outside_field_share_q90'], 2)}."
        )
        L.append("")
        if "ratemaps" in figs:
            L += [f"![Activity by position]({figs['ratemaps']})", ""]
    L += ["## Claims and their status", ""]
    L += table(
        ["Claim", "Status"],
        [
            ["T1: the estimated complex recovers the torus's Betti numbers under (G) and (W)", "proof-reviewed (in-project AI review, research/EVIDENCE.md)"],
            ["The Betti numbers in this report, at each r and subset", "numerical (this run)"],
            ["The recorded cells' phases form a good cover of the torus and r is in the window", "conjectured (not checked by this report)"],
        ],
    )  # fmt: skip
    L.append("")
    if warnings:
        L += ["## Notes", ""] + [f"- {w}" for w in warnings] + [""]
    L += ["## Data and provenance", ""]
    for k, v in prov.get("data", {}).items():
        L.append(f"- {k}: {v}")
    L.append(f"- command: `{prov.get('command')}`")
    L.append(f"- generated: {prov.get('generated_utc')}, {num(prov.get('seconds_total'), 0)} s")
    g = prov.get("git") or {}
    if g:
        L.append(f"- neurocodes commit: {g.get('commit')}{' (uncommitted changes)' if g.get('dirty') else ''}")
    L.append("")
    return "\n".join(L)


def run_openfield_report(cfg: ReportConfig, argv=None, progress=print) -> tuple[Path, bool]:
    t_start = time.time()
    out = Path(cfg.out)
    out.mkdir(parents=True, exist_ok=True)
    progress(f"loading {cfg.dataset} ...")
    rec = load_openfield(cfg, progress)
    warnings = []
    other = [s for s in cfg.sections if s != "shape"]
    if other and list(cfg.sections) != ["map", "relations", "dimension"]:
        warnings.append(
            f"sections {', '.join(other)} are for linear-track data; this open-field recording runs 'shape'"
        )
    progress(f"  {len(rec.spikes)} cells, {len(rec.running)} running periods; section: shape")
    try:
        res = run_shape(rec, cfg, progress)
    except Exception as err:  # noqa: BLE001 - keep the report; the failure is in it
        res = dict(status="error", reason=f"{type(err).__name__}: {err}")
    figs = _figures(rec, res, cfg, out)
    from .provenance import data_identity

    data = data_identity(rec.meta)
    data.update({k: rec.meta[k] for k in rec.meta if k.startswith("figshare") or k in (
        "archive", "archive_key", "citation", "paper_doi", "session_window", "excluded", "window_source",
        "min_speed_m_per_s", "running_s", "n_running_periods", "arena_extent_m", "data_dir")})  # fmt: skip
    prov = dict(
        command=command_line(argv),
        generated_utc=utc_now(),
        seconds_total=time.time() - t_start,
        software=software(),
        git=git_info(),
        data=data,
        warnings=warnings,
    )
    (out / "report.md").write_text(render(rec, cfg, res, figs, warnings, prov), encoding="utf-8")
    payload = {k: v for k, v in res.items() if not k.startswith("_")}
    payload["verdict"] = verdict(res)[0]
    payload["expected_betti"] = list(rec.expected_betti) if rec.expected_betti else None
    (out / "results.json").write_text(json.dumps(nan_to_none(dict(shape=payload)), indent=1) + "\n", encoding="utf-8")
    cfg.save(out / "config.json")
    prov["outputs"] = {
        q.relative_to(out).as_posix(): sha256(q)
        for q in sorted(out.rglob("*"))
        if q.is_file() and q.name != "provenance.json"
    }
    (out / "provenance.json").write_text(json.dumps(nan_to_none(prov), indent=1) + "\n", encoding="utf-8")
    return out, res.get("status") != "error"
