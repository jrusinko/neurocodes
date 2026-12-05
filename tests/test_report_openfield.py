"""Figshare adapter, Gardner et al. 2022 reader, and the open-field ``shape`` section of the report."""

from __future__ import annotations

import io
import json
import pickle
import zipfile

import numpy as np
import pytest

from neurocodes.data import figshare, gardner2022
from neurocodes.report import ReportConfig, SourceError, plan, run_report
from neurocodes.report.openfield import betti, cell_subsets, simulate_grid_module, verdict
from neurocodes.report.sources import parse_dataset


# --------------------------------------------------------------------------- safe .npz
def _npz_bytes(**arrays) -> bytes:
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    return buf.getvalue()


def test_load_npz_safely_reads_object_arrays():
    spikes = np.array({0: np.array([1.0, 2.0]), 1: np.array([3.0])}, dtype=object)
    data = _npz_bytes(spikes_mod1=spikes, t=np.arange(3.0))
    out = figshare.load_npz_safely(data)
    assert set(out) == {"spikes_mod1", "t"}
    d = out["spikes_mod1"][()]
    assert list(d) == [0, 1] and np.allclose(d[0], [1, 2])
    assert np.allclose(out["t"], [0, 1, 2])
    assert set(figshare.load_npz_safely(data, keys={"t"})) == {"t"}


class _Evil:
    def __reduce__(self):
        import os

        return (os.getcwd, ())


def test_load_npz_safely_refuses_code():
    arr = np.empty(1, dtype=object)
    arr[0] = _Evil()
    buf = io.BytesIO()
    np.lib.format.write_array(buf, arr, allow_pickle=True)
    zbuf = io.BytesIO()
    with zipfile.ZipFile(zbuf, "w") as z:
        z.writestr("bad.npy", buf.getvalue())
    with pytest.raises(pickle.UnpicklingError, match="refusing"):
        figshare.load_npz_safely(zbuf.getvalue())


# --------------------------------------------------------------------------- Figshare record and checks
def test_parse_article_and_check_file(tmp_path):
    rec = figshare.parse_article(
        {
            "id": 1,
            "version": 2,
            "title": "x",
            "doi": "10.1/x.v2",
            "license": {"name": "CC BY 4.0"},
            "files": [{"name": "a.bin", "size": 3, "computed_md5": "", "download_url": "https://example.org/a"}],
        }
    )
    assert rec.license == "CC BY 4.0" and rec.files[0].name == "a.bin"
    (tmp_path / "a.bin").write_bytes(b"abc")
    rec.files[0].md5 = figshare.file_digests(tmp_path / "a.bin")[0]
    sha = figshare.check_file(tmp_path / "a.bin", rec.files[0])
    assert len(sha) == 64
    rec.files[0].md5 = "0" * 32
    with pytest.raises(figshare.FigshareError, match="MD5"):
        figshare.check_file(tmp_path / "a.bin", rec.files[0])
    with pytest.raises(figshare.FigshareError, match="not empty"):
        figshare.download_article(1, tmp_path)


def test_pinned_gardner_record():
    f = gardner2022.ARTICLE.files[0]
    assert gardner2022.ARTICLE.doi == "10.6084/m9.figshare.16764508.v6"
    assert (f.name, f.size, f.md5) == (gardner2022.ZIP_NAME, 319902753, "379bfdca61cd54d5f58cab9d3ba477de")


# --------------------------------------------------------------------------- Gardner 2022 reader
def test_parse_session():
    assert gardner2022.parse_session(None) == ("R", 1, "day1", "OF")
    assert gardner2022.parse_session("r2_day2") == ("R", 2, "day2", "OF")
    assert gardner2022.parse_session("Q2") == ("Q", 2, "", "OF")
    assert gardner2022.parse_session("S1-WW") == ("S", 1, "", "WW")
    for bad in ("R1", "Q3", "S1-day1", "X1", "R1-day1-foo"):
        with pytest.raises(ValueError):
            gardner2022.parse_session(bad)


def _fake_download(folder):
    """A zip shaped like the Figshare file, holding a small rat S archive."""
    a, b = gardner2022.WINDOWS[("S", "", "OF")]
    t = np.arange(a - 10, b + 10, 0.01)
    x = 0.75 + 0.5 * np.cos(t / 20)
    y = 0.75 + 0.5 * np.sin(t / 13)
    x[(t > a + 100) & (t < a + 110)] = 0.75  # pauses: no running there
    y[(t > a + 100) & (t < a + 110)] = 0.75
    sp = {i: np.sort(np.random.default_rng(i).uniform(a - 5, b + 5, 500)) for i in range(5)}
    npz = _npz_bytes(spikes_mod1=np.array(sp, dtype=object), t=t, x=x, y=y)
    folder.mkdir()
    with zipfile.ZipFile(folder / gardner2022.ZIP_NAME, "w") as z:
        z.writestr("data/" + gardner2022.ARCHIVES[("S", "")], npz)
    return a, b


def test_load_grid_module_from_fake_zip(tmp_path):
    folder = tmp_path / "dl"
    a, b = _fake_download(folder)
    with pytest.raises(figshare.FigshareError):  # the fake zip does not match the pinned record
        gardner2022.load_grid_module(folder, "S1")
    s = gardner2022.load_grid_module(folder, "S1", check=False)
    assert s.name == "S1-OF" and len(s.spikes) == 5
    assert all(sp.min() >= a and sp.max() < b for sp in s.spikes)
    assert s.position.shape[1] == 2 and s.pos_times.min() >= a
    assert s.running and all(not (a + 101 < c < a + 109) for c, _ in s.running)
    assert s.meta["figshare_doi"] == gardner2022.DOI and "GridCellTorus" in s.meta["window_source"]
    assert gardner2022.archive_contents(folder) == ["data/rat_s_grid_modules_1.npz"]


# --------------------------------------------------------------------------- shape section
def test_betti_of_a_hollow_tetrahedron_and_subsets():
    from neurocodes.dimension import closure

    faces = closure([{0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3}])
    assert betti(faces) == (1, 0, 1)
    assert [len(s) for s in cell_subsets(10, 4, 3, 0)] == [4, 4, 4]
    assert len(cell_subsets(3, 4, 3, 0)) == 1


def test_parse_dataset_open_field():
    assert parse_dataset("figshare:16764508") == ("figshare", "16764508")
    assert parse_dataset("gardner2022") == ("figshare", "16764508")
    assert parse_dataset("simulated-torus") == ("simulated-torus", "")


def test_figshare_report_without_data_says_how(tmp_path):
    cfg = ReportConfig(dataset="figshare:16764508", data_dir=str(tmp_path / "none"), out=str(tmp_path / "r"))
    assert any("figshare" in line for line in plan(cfg))
    with pytest.raises(SourceError, match="--download"):
        run_report(cfg, progress=lambda *_: None)


def test_simulated_torus_report(tmp_path):
    cfg = ReportConfig(
        dataset="simulated-torus",
        sim=dict(n_cells=14, duration=240.0),
        ratios=(0.3,),
        shuffles=1,
        figures="none",
        out=str(tmp_path / "r"),
    )
    folder, ok = run_report(cfg, ["report", "simulated-torus"], progress=lambda *_: None)
    assert ok
    res = json.loads((folder / "results.json").read_text())["shape"]
    assert res["status"] == "ok" and res["expected_betti"] == [1, 2, 1]
    assert len(res["subsets"]) == 1 and len(res["subsets"][0]["barcode"]) == 1
    assert res["verdict"] in ("recovered", "partly", "not recovered")
    text = (folder / "report.md").read_text()
    assert "Summary in plain language" in text and "proof-reviewed" in text
    prov = json.loads((folder / "provenance.json").read_text())
    assert prov["data"]["source"] == "simulation"


def test_verdict_words():
    base = dict(status="ok", ratios=[0.3, 0.5])
    assert verdict({**base, "subsets": [{}, {}], "torus_counts": [2, 0]})[0] == "recovered"
    assert verdict({**base, "subsets": [{}, {}], "torus_counts": [1, 0]})[0] == "partly"
    assert verdict({**base, "subsets": [{}], "torus_counts": [0, 0]})[0] == "not recovered"


def test_simulation_is_seeded():
    a = simulate_grid_module(n_cells=3, duration=20.0, seed=4)
    b = simulate_grid_module(n_cells=3, duration=20.0, seed=4)
    assert all(np.array_equal(x, y) for x, y in zip(a.spikes, b.spikes))
