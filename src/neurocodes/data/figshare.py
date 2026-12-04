"""Figshare: read a public article's record, download its files into an empty folder, check them.

Figshare (https://figshare.com) hosts datasets that are not on DANDI, for example the grid-cell
recordings of Gardner et al. 2022 (article 16764508).  This module needs only the standard
library and numpy:

* :func:`article` reads the public record of an article (title, DOI, version, licence, files with
  their MD5 checksums) from the Figshare API;
* :func:`download_article` downloads every file of one version into a folder that must be new or
  empty, checks each file's size and MD5 against the record, adds its SHA-256, and writes the record
  next to the files (``figshare-record.json``), so a later run can prove which bytes it read;
* :func:`verify_folder` repeats the checks on a folder downloaded earlier (or by hand, for example on
  a computer from which the API is reachable);
* :func:`load_npz_safely` opens a NumPy ``.npz`` archive whose arrays may hold Python objects without
  running arbitrary code: object arrays are unpickled with an allow-list of NumPy constructors only.

Downloaded files are data from the internet.  Nothing here extracts archives to disk, imports
downloaded code, or calls ``numpy.load(..., allow_pickle=True)``.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import io
import json
import pickle
import shutil
import urllib.request
import zipfile
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

API = "https://api.figshare.com/v2/"
RECORD = "figshare-record.json"
USER_AGENT = "neurocodes (https://github.com/jrusinko/neurocodes)"


class FigshareError(RuntimeError):
    """A Figshare record or file cannot be read, or a file does not match its record."""


@dataclass
class FigshareFile:
    name: str
    size: int
    md5: str
    url: str
    file_id: int | None = None
    sha256: str | None = None  # filled in after download


@dataclass
class FigshareArticle:
    """The public record of one version of a Figshare article."""

    article_id: int
    version: int | None
    title: str
    doi: str
    license: str | None
    published: str | None
    url: str
    files: list[FigshareFile] = field(default_factory=list)
    retrieved_utc: str | None = None

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> FigshareArticle:
        d = dict(d)
        d["files"] = [FigshareFile(**f) for f in d.get("files", [])]
        return cls(**d)


def _get_json(url: str, timeout: float = 60) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:  # noqa: S310 - fixed https host
            return json.loads(resp.read().decode("utf-8"))
    except Exception as err:  # noqa: BLE001 - network, HTTP or JSON problem
        raise FigshareError(f"cannot read {url}: {err}") from err


def parse_article(d: dict) -> FigshareArticle:
    """A :class:`FigshareArticle` from the JSON the API returns for ``articles/<id>[/versions/<v>]``."""
    lic = d.get("license")
    lic = lic.get("name") if isinstance(lic, dict) else lic
    files = [
        FigshareFile(
            name=f["name"],
            size=int(f["size"]),
            md5=(f.get("computed_md5") or f.get("supplied_md5") or "").lower(),
            url=f["download_url"],
            file_id=f.get("id"),
        )
        for f in d.get("files", [])
    ]
    return FigshareArticle(
        article_id=int(d["id"]),
        version=d.get("version"),
        title=d.get("title", ""),
        doi=d.get("doi", ""),
        license=lic,
        published=d.get("published_date"),
        url=d.get("url_public_html") or d.get("figshare_url") or "",
        files=files,
        retrieved_utc=_now(),
    )


def article(article_id: int, version: int | None = None) -> FigshareArticle:
    """The public record of an article (the latest version, or ``version``)."""
    url = f"{API}articles/{int(article_id)}" + (f"/versions/{int(version)}" if version else "")
    return parse_article(_get_json(url))


def file_digests(path: Path) -> tuple[str, str]:
    """(MD5, SHA-256) of a file, read in 1 MB chunks."""
    md5, sha = hashlib.md5(), hashlib.sha256()  # noqa: S324 - MD5 only to compare with Figshare's checksum
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            md5.update(chunk)
            sha.update(chunk)
    return md5.hexdigest(), sha.hexdigest()


def check_file(path: Path, f: FigshareFile) -> str:
    """Check size and MD5 of a downloaded file against its record; return its SHA-256."""
    path = Path(path)
    if not path.is_file():
        raise FigshareError(f"missing file {path}")
    size = path.stat().st_size
    if size != f.size:
        raise FigshareError(f"{path.name}: {size} bytes, the record says {f.size}")
    md5, sha = file_digests(path)
    if f.md5 and md5 != f.md5:
        raise FigshareError(f"{path.name}: MD5 {md5} does not match the record's {f.md5}")
    if f.sha256 and sha != f.sha256:
        raise FigshareError(f"{path.name}: SHA-256 {sha} does not match the recorded {f.sha256}")
    return sha


def download_article(
    article_id: int, dest, version: int | None = None, expect: dict | None = None, progress=print
) -> FigshareArticle:
    """Download every file of an article into ``dest`` (new or empty), check it, and write the record.

    ``expect`` (optional) pins the record: e.g. ``{"doi": ..., "files": {name: md5}}``; a mismatch
    stops before anything is downloaded.  Returns the record with each file's SHA-256 filled in.
    """
    dest = Path(dest)
    if dest.exists() and any(dest.iterdir()):
        raise FigshareError(f"{dest} is not empty: download into a new or empty folder")
    rec = article(article_id, version)
    _check_expected(rec, expect)
    dest.mkdir(parents=True, exist_ok=True)
    for f in rec.files:
        target = dest / Path(f.name).name
        progress(f"  downloading {f.name} ({f.size / 1e6:.0f} MB) from Figshare")
        req = urllib.request.Request(f.url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=120) as resp, open(target, "wb") as out:  # noqa: S310
                shutil.copyfileobj(resp, out, 1 << 20)
        except Exception as err:  # noqa: BLE001
            raise FigshareError(f"download of {f.name} failed: {err}") from err
        f.sha256 = check_file(target, f)
    write_record(rec, dest)
    return rec


def _check_expected(rec: FigshareArticle, expect: dict | None) -> None:
    if not expect:
        return
    if expect.get("doi") and rec.doi.lower() != expect["doi"].lower():
        raise FigshareError(f"article DOI is {rec.doi}, expected {expect['doi']}")
    want = expect.get("files") or {}
    have = {f.name: f.md5 for f in rec.files}
    for name, md5 in want.items():
        if have.get(name) != md5.lower():
            raise FigshareError(f"record lists {name} with MD5 {have.get(name)}, expected {md5}")


def write_record(rec: FigshareArticle, folder) -> Path:
    path = Path(folder) / RECORD
    path.write_text(json.dumps(rec.to_dict(), indent=1) + "\n", encoding="utf-8")
    return path


def verify_folder(folder, rec: FigshareArticle | None = None) -> FigshareArticle:
    """Check the files in ``folder`` against ``rec`` (or the ``figshare-record.json`` there).

    Use this for a folder filled by hand: pass the expected record (for a known dataset, the pinned
    one) and the record file is written after the check passes.
    """
    folder = Path(folder)
    if rec is None:
        path = folder / RECORD
        if not path.is_file():
            raise FigshareError(f"{folder} has no {RECORD}; pass the expected record")
        rec = FigshareArticle.from_dict(json.loads(path.read_text(encoding="utf-8")))
    for f in rec.files:
        f.sha256 = check_file(folder / Path(f.name).name, f)
    if not (folder / RECORD).exists():
        rec.retrieved_utc = rec.retrieved_utc or _now()
        write_record(rec, folder)
    return rec


def _now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")  # noqa: UP017 (3.10 target)


# --------------------------------------------------------------------------- safe .npz
_ALLOWED = {
    ("numpy.core.multiarray", "_reconstruct"),
    ("numpy._core.multiarray", "_reconstruct"),
    ("numpy.core.multiarray", "scalar"),
    ("numpy._core.multiarray", "scalar"),
    ("numpy", "ndarray"),
    ("numpy", "dtype"),
    ("collections", "OrderedDict"),
}


class _NumpyOnlyUnpickler(pickle.Unpickler):
    """Unpickler that builds NumPy arrays, scalars and plain containers, and nothing else."""

    def find_class(self, module, name):
        if (module, name) in _ALLOWED:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"refusing to load {module}.{name} from a data file")


def _read_npy(fh) -> np.ndarray:
    version = np.lib.format.read_magic(fh)
    if version == (1, 0):
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(fh)
    elif version in ((2, 0), (3, 0)):
        shape, fortran, dtype = np.lib.format.read_array_header_2_0(fh)
    else:
        raise FigshareError(f"unsupported .npy version {version}")
    if dtype.hasobject:
        arr = _NumpyOnlyUnpickler(fh).load()
        if not isinstance(arr, np.ndarray):
            raise FigshareError("object array did not unpickle to an array")
        return arr
    count = int(np.prod(shape)) if shape else 1
    data = np.frombuffer(fh.read(count * dtype.itemsize), dtype=dtype, count=count)
    order = "F" if fortran else "C"
    return data.reshape(shape, order=order).copy()


def load_npz_safely(source, keys=None) -> dict[str, np.ndarray]:
    """Arrays of an ``.npz`` archive (a path, bytes or a binary file object), object arrays included.

    ``keys`` limits which arrays are read.  Object arrays are unpickled with an allow-list (NumPy array
    and scalar constructors only), so a data file cannot run code when it is opened.
    """
    if isinstance(source, (bytes, bytearray)):
        source = io.BytesIO(source)
    out: dict[str, np.ndarray] = {}
    with zipfile.ZipFile(source) as z:
        for info in z.infolist():
            if not info.filename.endswith(".npy"):
                continue
            key = info.filename[: -len(".npy")]
            if keys is not None and key not in keys:
                continue
            with z.open(info) as fh:
                out[key] = _read_npy(io.BufferedReader(fh))
    return out
