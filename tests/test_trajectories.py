import numpy as np
import pytest

from neurocodes.data.trajectories import grid_edges, load_trajectory_session, run_epochs, trajectory_laps

h5py = pytest.importorskip("h5py")


def make_file(path):
    """A tiny file with the layout of DANDI 001958: ragged units, head position, epochs, trajectory times."""
    spikes = [np.array([1.0, 2.0]), np.array([3.0]), np.array([4.0, 5.0, 6.0])]
    with h5py.File(path, "w") as f:
        f["session_description"] = b"W-track day"
        f["units/id"] = np.array([10, 11, 12])
        f["units/region"] = np.array([b"ca1", b"v1", b"ca1"])
        f["units/spike_times"] = np.concatenate(spikes)
        f["units/spike_times_index"] = np.cumsum([len(s) for s in spikes])
        p = f.create_group("processing/behavior/position/head_position")
        p["timestamps"] = np.arange(5.0)
        p["data"] = np.c_[np.linspace(0, 40, 5), np.linspace(10, 30, 5)]
        ep = f.create_group("intervals/epochs")
        ep["start_time"], ep["stop_time"] = [0.0, 10.0, 20.0], [10.0, 20.0, 30.0]
        ep["tags"] = [b"02_r1", b"03_s2", b"04_r2"]
        tt = f.create_group("intervals/trajectory_times")
        tt["start_time"], tt["stop_time"] = [21.0, 1.0, 5.0, 25.0], [24.0, 4.0, 8.0, 28.0]
        tt["epoch"] = [b"04_r2", b"02_r1", b"02_r1", b"04_r2"]
        tt["trajectory_type"] = [b"center_to_left", b"center_to_left", b"left_to_center", b"left_to_center"]


def test_load_trajectory_session(tmp_path):
    path = str(tmp_path / "day.nwb")
    make_file(path)
    s = load_trajectory_session(path)
    assert s.unit_ids == [10, 12]
    assert [list(x) for x in s.spike_times] == [[1.0, 2.0], [4.0, 5.0, 6.0]]
    assert s.description == "W-track day"
    t, xy = s.position["head_position"]
    assert xy.shape == (5, 2)
    assert list(s.intervals["epochs"]["tag"]) == ["02_r1", "03_s2", "04_r2"]
    assert len(load_trajectory_session(path, region=None).spike_times) == 3

    assert trajectory_laps(s, "center_to_left") == [(21.0, 24.0), (1.0, 4.0)]
    assert trajectory_laps(s, "center_to_left", epochs=["02_r1"]) == [(1.0, 4.0)]
    assert run_epochs(s) == ["02_r1", "04_r2"]

    edges = grid_edges(xy, bin_cm=10.0)
    assert edges[0][0] == 0 and edges[0][-1] >= 40 and edges[1][-1] >= 30
