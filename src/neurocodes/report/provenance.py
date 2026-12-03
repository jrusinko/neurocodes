"""What is needed to repeat a report: options, software versions, the data's identity, the code's commit."""

from __future__ import annotations

import datetime as dt
import hashlib
import platform
import shlex
import subprocess
import sys
from importlib import metadata
from pathlib import Path

PACKAGES = ["numpy", "pynwb", "h5py", "remfile", "matplotlib", "neurocodes"]


def software() -> dict:
    out = {"python": platform.python_version(), "platform": platform.platform()}
    for pkg in PACKAGES:
        try:
            out[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            pass
    return out


def git_info() -> dict | None:
    """Commit of the neurocodes source tree if it runs from a git checkout, else None."""
    here = Path(__file__).resolve().parent
    try:
        top = subprocess.run(
            ["git", "-C", str(here), "rev-parse", "--show-toplevel"],
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        ).stdout.strip()
        commit = subprocess.run(
            ["git", "-C", top, "rev-parse", "HEAD"], capture_output=True, text=True, timeout=10, check=True
        ).stdout.strip()
        dirty = bool(
            subprocess.run(
                ["git", "-C", top, "status", "--porcelain", "--untracked-files=no"],
                capture_output=True, text=True, timeout=10, check=True,
            ).stdout.strip()
        )  # fmt: skip
    except (OSError, subprocess.SubprocessError):
        return None
    return dict(commit=commit, dirty=dirty)


def command_line(argv: list[str] | None = None) -> str:
    args = argv if argv is not None else sys.argv[1:]
    return "neurocodes " + " ".join(shlex.quote(a) for a in args)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")  # noqa: UP017 (3.10 target)


def data_identity(meta: dict) -> dict:
    """The part of a recording's metadata that identifies the data (not the analysis choices)."""
    keys = [
        "source", "dandiset", "dandiset_name", "dandiset_version", "dandiset_license", "asset_path", "asset_id",
        "asset_sha256", "asset_modified", "asset_url", "asset_bytes", "path", "units_total", "units_used",
        "cell_selection", "position_series", "intervals_table", "direction_column", "n_laps", "simulation",
    ]  # fmt: skip
    return {k: meta.get(k) for k in keys if meta.get(k) is not None}
