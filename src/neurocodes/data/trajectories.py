"""Read Frank-lab style NWB sessions: many run epochs on one maze, with units sorted across the day.

DANDI 001958 (Lee et al., "A cognitive representation in primary visual
cortex modulated by vision", CC-BY-4.0, open access) records rats running a
W-track in 4–7 run epochs on one day, with sleep epochs in between.  Units
(CA1 and V1) are spike-sorted over the whole day, so the *same cells* are
seen in every run epoch: laps can be pooled across epochs, which DANDI 000044
does not allow (one session per rat, sorted per session).

Only the tables needed are streamed (units of one region, head position,
epochs and trajectory times), so a 200–400 GB file costs a few hundred MB.

The result is a :class:`neurocodes.data.nwb.Session`, so the place-cell
pipeline runs on it unchanged:

* ``position["head_position"]`` -- (times, (T, 2) xy in cm);
* ``intervals["epochs"]`` -- epoch table with a ``tag`` column (``"02_r1"``, ...);
* ``intervals["trials"]`` -- one row per traversal with ``start_time``,
  ``stop_time``, ``epoch`` (tag) and ``direction`` (the trajectory type, e.g.
  ``"center_to_left"``), the analogue of laps and running direction.

Note: the run epochs differ in condition (light, dark, visual stimulation;
see ``processing/associated_files`` in the file), which matters for place
fields.  :func:`trajectory_laps` lets the caller choose the epochs to pool.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .nwb import Session


def _decode(a):
    return [x.decode() if isinstance(x, bytes) else x for x in a]


def _open(source):
    import h5py

    if isinstance(source, str) and source.startswith(("http://", "https://")):
        import remfile

        return h5py.File(remfile.File(source), "r")
    return h5py.File(source, "r")


def _ragged(f, name: str, rows: Sequence[int]) -> list[np.ndarray]:
    data, index = f[f"units/{name}"], f[f"units/{name}_index"][:]
    starts = np.concatenate([[0], index[:-1]])
    return [np.asarray(data[int(starts[r]) : int(index[r])]) for r in rows]


def load_trajectory_session(source: str, region: str | None = "ca1") -> Session:
    """Units of one brain region (all units if ``region`` is None), head position, epochs and traversals."""
    import pandas as pd

    f = _open(source)
    try:
        regions = _decode(f["units/region"][:]) if "units/region" in f else []
        ids = f["units/id"][:]
        rows = [i for i, r in enumerate(regions) if region is None or r == region] if regions else list(range(len(ids)))
        spikes = _ragged(f, "spike_times", rows)
        info = {"region": [regions[i] for i in rows]} if regions else {}
        position = {}
        pos = f.get("processing/behavior/position/head_position")
        if pos is not None:
            position["head_position"] = (np.asarray(pos["timestamps"][:]), np.asarray(pos["data"][:]))
        intervals = {}
        ep = f["intervals/epochs"]
        tags = _decode(ep["tags"][:])
        intervals["epochs"] = pd.DataFrame(dict(start_time=ep["start_time"][:], stop_time=ep["stop_time"][:], tag=tags))
        if "intervals/trajectory_times" in f:
            tt = f["intervals/trajectory_times"]
            intervals["trials"] = pd.DataFrame(
                dict(
                    start_time=tt["start_time"][:],
                    stop_time=tt["stop_time"][:],
                    epoch=_decode(tt["epoch"][:]),
                    direction=_decode(tt["trajectory_type"][:]),
                )
            )
        desc = f["session_description"][()]
        desc = desc.decode() if isinstance(desc, bytes) else str(desc)
        return Session(spikes, [int(ids[i]) for i in rows], info, position, intervals, desc)
    finally:
        f.close()


def trajectory_laps(
    session: Session, trajectory: str, epochs: Sequence[str] | None = None
) -> list[tuple[float, float]]:
    """(start, stop) of every traversal of one trajectory type, optionally only in the given epochs (tags)."""
    tr = session.intervals["trials"]
    m = tr["direction"] == trajectory
    if epochs is not None:
        m &= tr["epoch"].isin(list(epochs))
    return list(zip(tr.loc[m, "start_time"].astype(float), tr.loc[m, "stop_time"].astype(float)))


def run_epochs(session: Session) -> list[str]:
    """Tags of the epochs that contain traversals, in time order."""
    tr = session.intervals["trials"]
    first = tr.groupby("epoch")["start_time"].min().sort_values()
    return list(first.index)


def grid_edges(xy: np.ndarray, bin_cm: float = 4.0) -> list[np.ndarray]:
    """Square spatial bins covering the tracked positions (for 2-D rate maps of the maze)."""
    xy = np.asarray(xy, dtype=float)
    ok = ~np.isnan(xy).any(axis=1)
    lo, hi = xy[ok].min(axis=0), xy[ok].max(axis=0)
    return [np.arange(lo[d], hi[d] + bin_cm, bin_cm) for d in range(xy.shape[1])]
