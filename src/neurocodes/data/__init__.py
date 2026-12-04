"""Data access: find sessions on the DANDI Archive and read spikes, position and intervals from NWB files.

Listing DANDI needs only the standard library.  Reading NWB files (local or streamed) needs the optional
dependencies: ``pip install "neurocodes[data]"``.  Readers for particular datasets (``neurocodes.data.taste``,
``neurocodes.data.trajectories``) belong to research workstreams and may change between minor versions.
"""

from .dandi import Asset, asset_url, dandiset_metadata, list_assets, list_dandisets, search_dandisets
from .nwb import Session, load_session

__all__ = [
    "Asset",
    "Session",
    "asset_url",
    "dandiset_metadata",
    "list_assets",
    "list_dandisets",
    "load_session",
    "search_dandisets",
]
