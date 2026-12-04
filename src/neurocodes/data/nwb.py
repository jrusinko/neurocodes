"""Read spikes, position and intervals from NWB files, local or streamed.

Requires the optional dependencies ``pynwb``, ``h5py`` and (for URLs)
``remfile``: ``pip install neurocodes[data]``.  Only the tables needed are
read, so streaming a multi-gigabyte file costs a few megabytes.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Session:
    """Spikes, unit columns, position series and interval tables read from one NWB file by :func:`load_session`."""

    spike_times: list[np.ndarray]
    unit_ids: list
    unit_info: dict = field(default_factory=dict)  # column name -> list of values (e.g. cell_type)
    position: dict = field(default_factory=dict)  # name -> (times, data)
    intervals: dict = field(default_factory=dict)  # name -> pandas DataFrame
    description: str = ""

    def units_where(self, column: str, value) -> list[int]:
        return [i for i, v in enumerate(self.unit_info.get(column, [])) if v == value]


def _open(source):
    import h5py
    from pynwb import NWBHDF5IO

    if isinstance(source, str) and source.startswith(("http://", "https://")):
        import remfile

        f = h5py.File(remfile.File(source), "r")
    else:
        f = h5py.File(source, "r")
    io = NWBHDF5IO(file=f, mode="r", load_namespaces=True)
    return io, io.read()


def _series_times(s) -> np.ndarray:
    if s.timestamps is not None:
        return np.asarray(s.timestamps[:])
    return s.starting_time + np.arange(s.data.shape[0]) / s.rate


def load_session(source: str, skip_columns=("waveform_mean", "waveform_sd", "waveforms")) -> Session:
    """Load units, every SpatialSeries under ``processing/behavior``, and all interval tables."""
    io, nwb = _open(source)
    try:
        units = nwb.units
        spikes, ids, info = [], [], {}
        if units is not None:
            cols = [
                c for c in units.colnames if c not in ("spike_times", "electrodes", "electrode_group", *skip_columns)
            ]
            ids = list(units.id[:])
            spikes = [np.asarray(units["spike_times"][i]) for i in range(len(units))]
            for c in cols:
                try:
                    info[c] = list(units[c][:])
                except Exception:  # noqa: BLE001 - ragged or object columns we do not need
                    pass
        position = {}
        if "behavior" in nwb.processing:
            for di in nwb.processing["behavior"].data_interfaces.values():
                for name, s in getattr(di, "spatial_series", {}).items():
                    position[name] = (_series_times(s), np.asarray(s.data[:]))
        intervals = {}
        for name, table in (nwb.intervals or {}).items():
            intervals[name] = table.to_dataframe()
        return Session(spikes, ids, info, position, intervals, nwb.session_description or "")
    finally:
        io.close()
