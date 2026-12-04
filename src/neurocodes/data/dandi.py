"""Find and stream datasets from the DANDI Archive (https://dandiarchive.org).

Two routes are provided.  The REST API (``api.dandiarchive.org``) is the
official one.  The public S3 bucket also holds every dandiset's metadata and
asset manifest, which is handy where the API is unreachable (some firewalled
or sandboxed networks); both routes give the same S3 URLs for streaming.
"""

from __future__ import annotations

import json
import re
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

S3 = "https://dandiarchive.s3.amazonaws.com/"
API = "https://api.dandiarchive.org/api/"


def _get_json(url: str, timeout: float = 60):
    with urllib.request.urlopen(url, timeout=timeout) as r:  # noqa: S310 (fixed https hosts)
        return json.loads(r.read())


@dataclass
class Asset:
    """One file of a dandiset: its path inside the dandiset, size in bytes and a direct, streamable S3 URL."""

    dandiset: str
    path: str
    size: int
    url: str  # direct S3 URL, streamable with remfile/fsspec

    @property
    def size_gb(self) -> float:
        return self.size / 1e9


def list_assets(dandiset: str, version: str = "draft") -> list[Asset]:
    """All assets of a dandiset with their S3 URLs, read from the public manifest."""
    data = _get_json(f"{S3}dandisets/{dandiset}/{version}/assets.jsonld")
    items = data if isinstance(data, list) else data.get("@graph", [])
    out = []
    for a in items:
        urls = [u for u in a.get("contentUrl", []) if "s3" in u]
        if urls:
            out.append(Asset(dandiset, a["path"], int(a.get("contentSize", 0)), urls[0]))
    return sorted(out, key=lambda a: a.size)


def asset_url(dandiset: str, path: str, version: str = "draft") -> str:
    """The streamable S3 URL of one file of a dandiset (``KeyError`` if the path is not in it)."""
    for a in list_assets(dandiset, version):
        if a.path == path:
            return a.url
    raise KeyError(f"{path} not found in dandiset {dandiset}")


def list_dandisets() -> list[str]:
    """Identifiers of all dandisets, from the S3 bucket listing."""
    ids, token = [], None
    while True:
        url = f"{S3}?list-type=2&prefix=dandisets/&delimiter=/"
        if token:
            url += "&continuation-token=" + urllib.parse.quote(token)
        with urllib.request.urlopen(url, timeout=60) as r:  # noqa: S310
            xml = r.read().decode()
        ids += re.findall(r"<Prefix>dandisets/(\d+)/</Prefix>", xml)
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", xml)
        if not m:
            return ids
        token = m.group(1)


def dandiset_metadata(dandiset: str, version: str = "draft") -> dict | None:
    """A dandiset's metadata (name, citation, contributors ...) from the public bucket, or None if it has none."""
    try:
        return _get_json(f"{S3}dandisets/{dandiset}/{version}/dandiset.jsonld")
    except Exception:  # noqa: BLE001 - embargoed or empty dandisets have no metadata file
        return None


def search_dandisets(pattern: str, ids: list[str] | None = None, workers: int = 16) -> list[dict]:
    """Dandisets whose name, description or keywords match a regular expression.

    Example: ``search_dandisets(r"gustat|taste")``.  Scans every dandiset's
    metadata (about a thousand small files), so it takes a minute; pass
    ``ids`` to restrict the scan.
    """
    ids = list_dandisets() if ids is None else ids
    rx = re.compile(pattern, re.I)
    with ThreadPoolExecutor(workers) as ex:
        metas = list(ex.map(dandiset_metadata, ids))
    hits = []
    for i, m in zip(ids, metas):
        if not m:
            continue
        text = " ".join([m.get("name", ""), m.get("description", ""), " ".join(m.get("keywords") or [])])
        if rx.search(text):
            summary = m.get("assetsSummary") or {}
            hits.append(
                dict(
                    id=i,
                    name=m.get("name", ""),
                    n_files=summary.get("numberOfFiles"),
                    size_gb=(summary.get("numberOfBytes") or 0) / 1e9,
                    measured=[
                        v.get("name") if isinstance(v, dict) else v for v in summary.get("variableMeasured") or []
                    ],
                )
            )
    return hits
