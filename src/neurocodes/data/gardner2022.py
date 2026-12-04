"""Grid-cell recordings of Gardner et al. 2022 (Figshare article 16764508), read without extracting or unpickling code.

Gardner, Hermansen, Pachitariu, Burak, Baas, Dunn, Moser and Moser, "Toroidal topology of population
activity in grid cells", Nature 602, 123-128 (2022), doi:10.1038/s41586-021-04268-7.  The data are one
zip file on Figshare (article 16764508, version 6, DOI 10.6084/m9.figshare.16764508.v6) holding one
NumPy ``.npz`` archive per rat (and day, for rat R).  Each archive holds the sorted spikes of each grid
module (``spikes_mod1`` ...), and the tracked position (``t``, ``x``, ``y``, in seconds and metres) of
the whole recording day.

What this module adds beyond reading arrays:

* the **session windows** (open field ``OF``, wagon wheel ``WW``, sleep) and the one excluded stretch of
  rat R day 1 are copied from the authors' analysis code (``utils.py`` of
  https://github.com/erikher/GridCellTorus, dictionary ``times_all``), because the archives do not
  contain them; they are listed in :data:`WINDOWS` and recorded in every result;
* **running periods** (speed above 2.5 cm/s, the authors' threshold, on position smoothed over 1 s);
* a **pinned record** of the Figshare file (:data:`ARTICLE`), so a download or a folder filled by hand
  is checked byte for byte (MD5 and size) before anything is read.

The ``.npz`` archives hold pickled object arrays.  They are opened with
:func:`neurocodes.data.figshare.load_npz_safely`, which builds NumPy arrays only and refuses any other
Python object, so the downloaded file cannot run code.
"""

from __future__ import annotations

import io
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .figshare import FigshareArticle, FigshareError, FigshareFile, load_npz_safely, verify_folder

ARTICLE_ID = 16764508
VERSION = 6
DOI = "10.6084/m9.figshare.16764508.v6"
ZIP_NAME = "Toroidal_topology_grid_cell_data.zip"
ZIP_MD5 = "379bfdca61cd54d5f58cab9d3ba477de"
ZIP_BYTES = 319902753
PAPER_DOI = "10.1038/s41586-021-04268-7"
CITATION = (
    "Gardner RJ, Hermansen E, Pachitariu M, Burak Y, Baas NA, Dunn BA, Moser M-B, Moser EI. "
    "Toroidal topology of population activity in grid cells. Nature 602, 123-128 (2022). "
    "Data: Figshare article 16764508 v6, doi:10.6084/m9.figshare.16764508.v6"
)

#: the Figshare record as checked on 2026-12-04 (API ``articles/16764508``): one zip file
ARTICLE = FigshareArticle(
    article_id=ARTICLE_ID,
    version=VERSION,
    title="Toroidal topology of population activity in grid cells",
    doi=DOI,
    license=None,  # the API lists no licence for this article
    published="2022-05-10T21:39:09Z",
    url="https://figshare.com/articles/dataset/Toroidal_topology_of_population_activity_in_grid_cells/16764508",
    files=[
        FigshareFile(
            name=ZIP_NAME,
            size=ZIP_BYTES,
            md5=ZIP_MD5,
            url="https://ndownloader.figshare.com/files/35078602",
            file_id=35078602,
        )
    ],  # fmt: skip
)

#: archive per rat (and day): the names the authors' code opens
ARCHIVES = {
    ("R", "day1"): "rat_r_day1_grid_modules_1_2_3.npz",
    ("R", "day2"): "rat_r_day2_grid_modules_1_2_3.npz",
    ("Q", ""): "rat_q_grid_modules_1_2.npz",
    ("S", ""): "rat_s_grid_modules_1.npz",
}
MODULES = {"R": (1, 2, 3), "Q": (1, 2), "S": (1,)}

#: (start, stop) in seconds of each session, from ``times_all`` in the authors' utils.py
WINDOWS = {
    ("R", "day1", "OF"): (7457.0, 16045.0),
    ("R", "day1", "WW"): (16925.0, 20704.0),
    ("R", "day2", "OF"): (10617.0, 13004.0),
    ("Q", "", "OF"): (27826.0, 31223.0),
    ("Q", "", "WW"): (18977.0, 25355.0),
    ("S", "", "OF"): (9939.0, 12363.0),
    ("S", "", "WW"): (13670.0, 14847.0),
}
#: stretches the authors exclude (rat R day 1; in utils.py ``non_valid_times``)
EXCLUDED = {("R", "day1", "OF"): [(14778.0, 14890.0)], ("R", "day1", "WW"): [(18026.0, 18183.0)]}

MIN_SPEED = 0.025  # m/s, the authors' 2.5 cm/s


@dataclass
class GridModuleSession:
    """Spikes of one grid module in one session, with position and running periods."""

    name: str  # e.g. "R1-day1-OF"
    spikes: list  # one array of spike times (s) per cell, inside the session window
    labels: list
    pos_times: np.ndarray
    position: np.ndarray  # (T, 2) metres
    running: list  # (start, stop) periods with speed above min_speed, outside excluded stretches
    window: tuple
    meta: dict = field(default_factory=dict)


def parse_session(text: str | None) -> tuple[str, int, str, str]:
    """``"R1-day1"`` or ``"r2_day2_of"`` or ``"Q1"`` -> ``(rat, module, day, epoch)``; default R1 day 1 open field."""
    t = (text or "R1-day1").replace("_", "-").replace(" ", "-").strip("-")
    parts = [p for p in t.split("-") if p]
    head = parts[0].upper()
    if len(head) < 2 or head[0] not in MODULES or not head[1:].isdigit():
        raise ValueError(f"session {text!r}: start with rat and module, e.g. R1-day1, R2-day2, Q1, Q2, S1")
    rat, mod = head[0], int(head[1:])
    if mod not in MODULES[rat]:
        raise ValueError(f"rat {rat} has modules {MODULES[rat]}, not {mod}")
    day, epoch = "", "OF"
    for p in parts[1:]:
        pl = p.lower()
        if pl.startswith("day"):
            day = pl
        elif p.upper() in ("OF", "WW"):
            epoch = p.upper()
        else:
            raise ValueError(f"session {text!r}: unknown part {p!r} (use dayN, OF or WW)")
    if rat == "R" and day not in ("day1", "day2"):
        raise ValueError("rat R was recorded on two days: add day1 or day2, e.g. R1-day1")
    if rat != "R" and day:
        raise ValueError(f"rat {rat} has one day; drop {day!r}")
    if (rat, day, epoch) not in WINDOWS:
        raise ValueError(f"no {epoch} session for rat {rat} {day}".strip())
    return rat, mod, day, epoch


def session_name(rat: str, module: int, day: str, epoch: str) -> str:
    return f"{rat}{module}" + (f"-{day}" if day else "") + f"-{epoch}"


def check_download(folder) -> FigshareArticle:
    """Check the zip in ``folder`` against the pinned record (size and MD5); writes the record file if absent."""
    folder = Path(folder)
    if not (folder / ZIP_NAME).is_file():
        raise FigshareError(
            f"{folder} has no {ZIP_NAME}; download it with neurocodes.data.figshare.download_article("
            f"{ARTICLE_ID}, folder) or by hand from {ARTICLE.files[0].url}"
        )
    rec = FigshareArticle.from_dict(ARTICLE.to_dict())
    return verify_folder(folder, rec)


def _archive_bytes(folder: Path, name: str) -> bytes:
    """Bytes of one ``.npz`` inside the zip, found by its file name in any sub-folder; nothing is extracted."""
    with zipfile.ZipFile(folder / ZIP_NAME) as z:
        hits = [i for i in z.infolist() if Path(i.filename).name == name and not i.is_dir()]
        if len(hits) != 1:
            names = sorted(Path(i.filename).name for i in z.infolist() if i.filename.endswith(".npz"))
            raise FigshareError(f"{ZIP_NAME} holds {len(hits)} copies of {name}; .npz files in it: {names}")
        return z.read(hits[0])


def archive_contents(folder) -> list[str]:
    """Names (with paths) of the files in the downloaded zip."""
    with zipfile.ZipFile(Path(folder) / ZIP_NAME) as z:
        return [i.filename for i in z.infolist() if not i.is_dir()]


def _spike_list(obj) -> list[np.ndarray]:
    """``spikes_modN`` as stored (0-d object array holding a dict or a list, or an object array) -> list of arrays."""
    if isinstance(obj, np.ndarray) and obj.dtype == object and obj.ndim == 0:
        obj = obj[()]
    if isinstance(obj, dict):
        keys = sorted(obj)
        return [np.asarray(obj[k], dtype=float).ravel() for k in keys]
    return [np.asarray(s, dtype=float).ravel() for s in obj]


def running_periods(t, xy, min_speed: float = MIN_SPEED, smooth_s: float = 1.0, min_len: float = 0.5, excluded=()):
    """Periods (start, stop) where the speed of position smoothed over ``smooth_s`` s exceeds ``min_speed`` m/s."""
    t = np.asarray(t, dtype=float)
    xy = np.asarray(xy, dtype=float)
    if len(t) < 3:
        return []
    dt = float(np.median(np.diff(t)))
    w = max(1, int(round(smooth_s / dt)))
    k = np.ones(w) / w
    sm = np.column_stack([np.convolve(xy[:, j], k, mode="same") for j in range(xy.shape[1])])
    v = np.r_[0.0, np.hypot(*np.diff(sm, axis=0).T) / np.diff(t)]
    fast = v > min_speed
    for a, b in excluded:
        fast &= ~((t >= a) & (t < b))
    edges = np.diff(np.r_[0, fast.astype(int), 0])
    starts, stops = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1) - 1
    return [(float(t[a]), float(t[b])) for a, b in zip(starts, stops) if t[b] - t[a] >= min_len]


def load_grid_module(folder, session: str | None = None, min_speed: float = MIN_SPEED, check: bool = True):
    """One grid module in one session from the downloaded zip in ``folder`` (checked against the pinned MD5 first)."""
    folder = Path(folder)
    rec = check_download(folder) if check else None
    rat, mod, day, epoch = parse_session(session)
    arch = ARCHIVES[(rat, day)]
    arrays = load_npz_safely(io.BytesIO(_archive_bytes(folder, arch)), keys={f"spikes_mod{mod}", "t", "x", "y"})
    key = f"spikes_mod{mod}"
    if key not in arrays:
        raise FigshareError(f"{arch} has no {key}")
    t = np.asarray(arrays["t"], dtype=float).ravel()
    xy = np.column_stack([np.asarray(arrays["x"], dtype=float).ravel(), np.asarray(arrays["y"], dtype=float).ravel()])
    a, b = WINDOWS[(rat, day, epoch)]
    excl = EXCLUDED.get((rat, day, epoch), [])
    m = (t >= a) & (t < b)
    t, xy = t[m], xy[m]
    ok = np.all(np.isfinite(xy), axis=1)
    t, xy = t[ok], xy[ok]
    spikes_all = _spike_list(arrays[key])
    spikes = []
    for s in spikes_all:
        s = s[(s >= a) & (s < b)]
        for c, d in excl:
            s = s[(s < c) | (s >= d)]
        spikes.append(s)
    running = running_periods(t, xy, min_speed=min_speed, excluded=excl)
    name = session_name(rat, mod, day, epoch)
    meta = dict(
        source="Figshare",
        figshare_article=ARTICLE_ID,
        figshare_version=VERSION,
        figshare_doi=DOI,
        figshare_license=ARTICLE.license or "none listed in the Figshare record",
        figshare_file=ZIP_NAME,
        figshare_md5=ZIP_MD5,
        figshare_sha256=rec.files[0].sha256 if rec else None,
        archive=arch,
        archive_key=key,
        citation=CITATION,
        paper_doi=PAPER_DOI,
        session_window=[a, b],
        excluded=excl,
        window_source="times_all in utils.py of github.com/erikher/GridCellTorus (authors' code)",
        min_speed_m_per_s=min_speed,
        units_total=len(spikes_all),
        units_used=len(spikes),
        cell_selection=f"all cells of module {mod} as stored (the authors' conjunctive-cell labels are not applied)",
        running_s=round(float(sum(d - c for c, d in running)), 1),
        n_running_periods=len(running),
        arena_extent_m=[float(np.ptp(xy[:, 0])) if len(xy) else 0.0, float(np.ptp(xy[:, 1])) if len(xy) else 0.0],
    )
    return GridModuleSession(name, spikes, list(range(len(spikes))), t, xy, running, (a, b), meta)
