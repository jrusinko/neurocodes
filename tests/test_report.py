"""The one-command report tool: options, sources, the plain-language rules, the command line, an end-to-end run.

Everything runs offline on simulated data (no DANDI, no pynwb).
"""

from __future__ import annotations

import json
from dataclasses import dataclass

import numpy as np
import pytest

from neurocodes.cli import build_parser, config_from_args, main
from neurocodes.pipeline import DEFAULTS
from neurocodes.report import ConfigError, ReportConfig, SourceError, run_report
from neurocodes.report.analyses import SectionResult, consensus, field_pieces, shift_within_laps
from neurocodes.report.config import parse_param
from neurocodes.report.sources import build_runs, parse_dataset, select_asset, simulated_recording
from neurocodes.report.summary import RULES, map_readout

SMALL = [
    "--sim",
    "n_cells=20",
    "--sim",
    "n_laps=24",
    "--shuffles",
    "2",
    "--relation-shuffles",
    "2",
    "--dimension-shuffles",
    "2",
]


# ----------------------------------------------------------------------------- options
def test_config_defaults_follow_the_package():
    cfg = ReportConfig()
    assert cfg.relation_tests == (
        DEFAULTS["relation_test"],
    )  # the pending Poisson/thinned decision stays with the package
    assert cfg.pipeline_params() == DEFAULTS
    assert set(cfg.sections) == {"map", "relations", "dimension"}


@pytest.mark.parametrize(
    "kw",
    [
        dict(sections=("nope",)),
        dict(directions=("sideways",)),
        dict(relation_tests=("magic",)),
        dict(figures="some"),
        dict(params={"not_a_parameter": 1}),
        dict(params={"relation_test": "thinned"}),
        dict(shuffles=-1),
        dict(ratios=(0.0, 0.5)),
        dict(track_length=-1.0),
    ],
)
def test_config_rejects_bad_options(kw):
    with pytest.raises(ConfigError):
        ReportConfig(**kw)


def test_config_roundtrip(tmp_path):
    cfg = ReportConfig(
        dataset="simulated", sections=("map",), relation_tests=("poisson", "thinned"), params={"max_degree": 2}
    )
    cfg.save(tmp_path / "c.json")
    assert ReportConfig.load(tmp_path / "c.json") == cfg


def test_config_unknown_key_in_file(tmp_path):
    (tmp_path / "c.json").write_text(json.dumps({"dataset": "simulated", "colour": "red"}))
    with pytest.raises(ConfigError):
        ReportConfig.load(tmp_path / "c.json")


def test_parse_param_is_typed_like_the_default():
    assert parse_param("max_degree=2") == ("max_degree", 2)
    assert parse_param("alpha=0.01") == ("alpha", 0.01)
    with pytest.raises(ConfigError):
        parse_param("max_degree=two")
    with pytest.raises(ConfigError):
        parse_param("nope=1")
    with pytest.raises(ConfigError):
        parse_param("alpha")


# ----------------------------------------------------------------------------- sources
@dataclass
class FakeAsset:
    path: str
    size: int = 1
    url: str = ""


def test_select_asset():
    assets = [
        FakeAsset("sub-A/a_ses-1.nwb"),
        FakeAsset("sub-A/a_ses-2.nwb"),
        FakeAsset("sub-B/b_ses-1.nwb"),
        FakeAsset("x.json"),
    ]
    assert select_asset(assets, None, "sub-B/b_ses-1.nwb").path == "sub-B/b_ses-1.nwb"
    assert select_asset(assets, "ses-2", None).path == "sub-A/a_ses-2.nwb"
    with pytest.raises(SourceError, match="no default"):
        select_asset(assets, None, None)
    with pytest.raises(SourceError, match="be more specific"):
        select_asset(assets, "ses-1", None)
    with pytest.raises(SourceError, match="no session"):
        select_asset(assets, "zzz", None)
    assert select_asset(assets[:1], None, None).path == "sub-A/a_ses-1.nwb"


def test_parse_dataset():
    assert parse_dataset("dandi:44") == ("dandi", "000044")
    assert parse_dataset("dandi:000044") == ("dandi", "000044")
    assert parse_dataset("simulated")[0] == "simulated"
    assert parse_dataset("some/file.nwb") == ("file", "some/file.nwb")
    with pytest.raises(ConfigError):
        parse_dataset("dandi:abc")
    with pytest.raises(ConfigError):
        parse_dataset("session.csv")


def test_runs_from_simulation_skip_unfolding():
    cfg = ReportConfig(dataset="simulated", sim={"n_cells": 6, "n_laps": 8})
    rec = simulated_recording(cfg)
    runs, warnings = build_runs(rec, cfg)
    assert [r.name for r in runs] == ["in", "out"]
    assert any("'both' skipped" in w for w in warnings)
    assert all(len(r.laps) == 4 for r in runs)


def test_runs_without_directions_fall_back_to_all():
    cfg = ReportConfig(dataset="simulated", sim={"n_cells": 6, "n_laps": 8})
    rec = simulated_recording(cfg)
    rec.laps = [(a, b, None) for a, b, _ in rec.laps]
    runs, warnings = build_runs(rec, cfg)
    assert [r.name for r in runs] == ["all"] and len(runs[0].laps) == 8
    assert any("no running direction" in w for w in warnings)


# ----------------------------------------------------------------------------- analysis helpers
def test_shift_within_laps_keeps_spikes_in_laps():
    rng = np.random.default_rng(1)
    laps = [(0.0, 10.0), (20.0, 25.0), (40.0, 60.0)]
    spikes = [np.sort(rng.uniform(0, 60, 300)) for _ in range(3)]
    inside = [s[[any(a <= t < b for a, b in laps) for t in s]] for s in spikes]
    out = shift_within_laps(spikes, laps, np.random.default_rng(2))
    for before, after in zip(inside, out):
        assert len(after) == len(before)
        assert all(any(a <= t <= b for a, b in laps) for t in after)
        assert not np.allclose(np.sort(before), after)


def test_field_pieces_and_consensus():
    assert field_pieces(np.array([0, 1, 1, 0, 0, 1, 0], bool)) == 2
    assert field_pieces(np.zeros(5, bool)) == 0
    assert consensus([1, 2, 2, 3]) == 2  # the largest value reached at half or more of the thresholds
    assert consensus([1, 1, 1, 2]) == 1


def _map_result(n_cells=50, err=0.08, h1=0.1, h1_null=0.5, length=1.6):
    data = dict(
        n_cells=n_cells,
        manifold_median_error_m=err,
        chance_error_m=length / 4,
        h1_longest=h1,
        h1_longest_null_95=h1_null,
    )
    return SectionResult("map", "in", data=data)


def test_map_readout_rules():
    assert map_readout(_map_result())["reading"] == "curve"
    few = map_readout(_map_result(n_cells=RULES["min_cells_map"] - 1))
    assert few["reading"] == "inconclusive" and few["few_cells"]
    assert map_readout(_map_result(err=0.35))["reading"] == "inconclusive"  # near the error of guessing
    assert map_readout(_map_result(h1=0.9))["loop_beyond_shuffle"] is True
    assert map_readout(SectionResult("map", "in", "skipped", "too few"))["reading"] == "none"


# ----------------------------------------------------------------------------- command line
def test_cli_sections_datasets_and_errors(capsys):
    assert main(["sections"]) == 0
    assert "poisson" in capsys.readouterr().out
    assert main(["datasets"]) == 0
    assert "000044" in capsys.readouterr().out
    assert main(["report", "simulated", "--sections", "nope"]) == 2
    assert "sections" in capsys.readouterr().err
    assert main(["report", "dandi:abc"]) == 2


def test_cli_dry_run_writes_nothing(tmp_path, capsys):
    out = tmp_path / "r"
    assert main(["report", "simulated", "--dry-run", "--out", str(out)]) == 0
    assert "simulated" in capsys.readouterr().out
    assert not out.exists()


def test_cli_config_file_is_overridden_by_typed_options(tmp_path):
    ReportConfig(dataset="simulated", shuffles=7, sections=("map",), seed=3).save(tmp_path / "c.json")
    a = build_parser().parse_args(
        ["report", "--config", str(tmp_path / "c.json"), "--shuffles", "9", "--param", "max_degree=2"]
    )
    cfg = config_from_args(a)
    assert (cfg.dataset, cfg.sections, cfg.seed, cfg.shuffles, cfg.params) == (
        "simulated",
        ("map",),
        3,
        9,
        {"max_degree": 2},
    )
    a = build_parser().parse_args(
        ["report", "simulated", "--quick", "--relation-test", "poisson,thinned", "--sections", "all"]
    )
    cfg = config_from_args(a)
    assert (cfg.shuffles, cfg.relation_tests, cfg.sections) == (
        5,
        ("poisson", "thinned"),
        ("map", "relations", "dimension"),
    )
    a = build_parser().parse_args(["report", "simulated", "--quick", "--shuffles", "11"])
    assert config_from_args(a).shuffles == 11 and config_from_args(a).relation_shuffles == 5


# ----------------------------------------------------------------------------- end to end
def _strict_json(path):
    def bad(x):
        raise AssertionError(f"non-finite number {x} in {path}")

    return json.loads(path.read_text(), parse_constant=bad)


def test_report_end_to_end_and_deterministic(tmp_path, capsys):
    out = tmp_path / "rep"
    args = ["report", "simulated", "--directions", "in", "--figures", "main", "--out", str(out), "--quiet", *SMALL]
    assert main(args) == 0
    for name in (
        "report.md",
        "results.json",
        "config.json",
        "provenance.json",
        "figures/map_in.png",
        "figures/dimension.png",
    ):
        assert (out / name).exists(), name
    md = (out / "report.md").read_text()
    # plain-language summary first, technical details after, provenance last
    order = [
        md.index(h)
        for h in (
            "## Summary in plain language",
            "### Key numbers",
            "# Technical details",
            "## 1. The map",
            "## 4. How sure",
            "## 5. What was run",
        )
    ]
    assert order == sorted(order)
    assert "not graded" not in md and "reconstruct" in md
    res = _strict_json(out / "results.json")
    assert {r["section"] for r in res["results"]} == {"map", "relations", "dimension"}
    assert all(r["status"] == "ok" for r in res["results"]), [r["reason"] for r in res["results"]]
    assert res["readouts"]["in"]["reading"] in ("curve", "inconclusive")
    prov = _strict_json(out / "provenance.json")
    assert prov["command"].startswith("neurocodes report simulated") and prov["software"]["numpy"]
    assert prov["data"]["source"] == "simulation" and "results.json" in prov["outputs"]
    # the saved config repeats the run, and the numbers agree
    out2 = tmp_path / "rep2"
    assert main(["report", "--config", str(out / "config.json"), "--out", str(out2), "--quiet"]) == 0
    res2 = _strict_json(out2 / "results.json")
    strip = lambda r: [{k: v for k, v in x.items() if k != "seconds"} for x in r["results"]]  # noqa: E731
    assert strip(res) == strip(res2)
    assert ReportConfig.load(out2 / "config.json").to_dict() == {
        **ReportConfig.load(out / "config.json").to_dict(),
        "out": str(out2),
    }


def test_report_skips_a_run_with_too_few_cells(tmp_path):
    cfg = ReportConfig(
        dataset="simulated", sections=("map", "dimension"), directions=("in",), shuffles=1, dimension_shuffles=0,
        figures="none", out=str(tmp_path / "r"), sim={"n_cells": 3, "n_laps": 10},
    )  # fmt: skip
    folder, ok = run_report(cfg, [], progress=lambda *_: None)
    assert ok
    res = _strict_json(folder / "results.json")
    assert [r["status"] for r in res["results"]] == ["skipped", "skipped"]
    assert "not computed" in (folder / "report.md").read_text()
