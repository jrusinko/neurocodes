"""The head-direction (ring) report end to end on a simulated ring, and its options."""

from __future__ import annotations

import json

import pytest

from neurocodes.cli import main
from neurocodes.report import ReportConfig
from neurocodes.report.config import ConfigError
from neurocodes.report.ring_report import verdict
from neurocodes.report.sources import KNOWN, variable_of


def test_known_head_direction_datasets():
    for ident in ("000939", "000056"):
        assert KNOWN[ident].variable == "head_direction"
        assert variable_of(ReportConfig(dataset=f"dandi:{ident}")) == "head_direction"
    assert variable_of(ReportConfig(dataset="dandi:000044")) == "track"
    assert variable_of(ReportConfig(dataset="simulated", variable="head_direction")) == "head_direction"


@pytest.mark.parametrize(
    "kw", [dict(variable="sphere"), dict(cell_sets=("odd",)), dict(ring_params={"nope": 1}), dict(ring_ratios=(1.2,))]
)
def test_ring_options_are_checked(kw):
    with pytest.raises(ConfigError):
        ReportConfig(**kw)


def test_verdict_rules():
    curve = [dict(r=r, b0=1, b1=b) for r, b in [(0.1, 0), (0.2, 1), (0.3, 1), (0.4, 2)]]
    d = dict(
        betti_curve=curve,
        betti_null_ring_fraction={"0.1": 0.0, "0.2": 0.0, "0.3": 0.0, "0.4": 0.0},
        manifold=dict(median_error_deg=20.0, ci95_deg=[18.0, 22.0], chance_deg=90.0, null_median_error_deg=[80.0]),
    )
    assert verdict(d)["verdict"] == "recovered" and verdict(d)["ring_ratios"] == [0.2, 0.3]
    d["betti_null_ring_fraction"]["0.3"] = 0.1  # shuffled data give a ring at 0.3: only one threshold left
    assert verdict(d)["verdict"] == "partly"
    d["manifold"]["ci95_deg"] = [40.0, 50.0]
    assert verdict(d)["verdict"] == "not recovered"


def test_ring_report_end_to_end(tmp_path, capsys):
    out = tmp_path / "hd"
    argv = ["report", "simulated", "--variable", "head_direction", "--out", str(out), "--cell-sets", "sharp",
            "--shuffles", "2", "--dimension-shuffles", "1", "--sim", "n_cells=12", "--sim", "duration=200",
            "--ring-param", "bin_size=0.1", "--figures", "main", "--quiet"]  # fmt: skip
    assert main(argv) == 0
    for name in ("report.md", "results.json", "config.json", "provenance.json", "figures/ring_sharp.png"):
        assert (out / name).exists(), name
    res = json.loads((out / "results.json").read_text())
    d = res["results"]["sharp"]
    assert res["variable"] == "head_direction" and d["n_cells"] == 12
    assert d["verdict"]["verdict"] == "recovered"
    text = (out / "report.md").read_text()
    assert "ring **recovered**" in text and "(numerical)" in text and "*proved*" in text
    # both loop-count options of the barcode-band note, per block of time (provisional)
    assert d["loop_bands"]["status"] == "ok" and d["loop_bands"]["unit"] == "block"
    assert "Loops with confidence (provisional)" in text and "block bootstrap (approximate)" in text
    assert (out / "figures/loops_sharp.png").exists()
    assert d["lift_bands"]["score"] == "lift" and d["lift_bands"]["unit"] == "block"
    assert "Loops of the map's own barcode, with confidence (provisional)" in text
    cfg = json.loads((out / "config.json").read_text())
    assert cfg["ring_params"] == {"bin_size": 0.1} and cfg["cell_sets"] == ["sharp"]
