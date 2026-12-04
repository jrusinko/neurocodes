"""The package as other labs see it: version, public API, documentation examples, missing extras.

The Python examples in ``docs/tool/README.md`` and ``docs/tool/api.md`` are run here and their printed output is
compared with the ``text`` block that follows each one, so the documentation cannot drift from the code.  A block
whose first line contains "Not run by the tests" is skipped (it needs a download).
"""

from __future__ import annotations

import builtins
import contextlib
import importlib
import io
import re
import subprocess
import sys
from importlib import metadata
from pathlib import Path

import pytest

import neurocodes
import neurocodes.data
import neurocodes.report
from neurocodes.report import ConfigError, ReportConfig, run_report
from neurocodes.report.runner import missing_extras, plan

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "tool"
sys.path.insert(0, str(DOCS))
import api_reference  # noqa: E402  (docs/tool/api_reference.py)


def test_version_has_one_source():
    assert re.fullmatch(r"\d+\.\d+\.\d+(\.dev\d+|rc\d+)?", neurocodes.__version__)
    try:
        assert metadata.version("neurocodes") == neurocodes.__version__
    except metadata.PackageNotFoundError:  # running from a checkout without installing
        pytest.skip("neurocodes is not installed")
    assert not re.search(r'^version = "', (ROOT / "pyproject.toml").read_text(encoding="utf-8"), re.M)


@pytest.mark.parametrize("module", [neurocodes, neurocodes.report, neurocodes.data])
def test_public_names_exist_and_are_documented(module):
    api = (DOCS / "api.md").read_text(encoding="utf-8")
    assert len(module.__all__) == len(set(module.__all__))
    for name in module.__all__:
        assert hasattr(module, name), f"{module.__name__}.{name} is in __all__ but not importable"
        assert f"#### `{module.__name__}.{name}`" in api, (
            f"{module.__name__}.{name} is not in docs/tool/api.md: run python docs/tool/api_reference.py"
        )


def test_api_reference_is_current():
    text = (DOCS / "api.md").read_text(encoding="utf-8")
    assert api_reference.updated(text) == text, "docs/tool/api.md is out of date: run python docs/tool/api_reference.py"


def test_every_module_imports_without_extras_installed(monkeypatch):
    """Importing never needs an optional dependency; only calling the functions that use one does."""
    blocked = ("matplotlib", "pynwb", "h5py", "remfile", "pandas")
    real_import = builtins.__import__

    def guarded(name, *args, **kwargs):
        if name.split(".")[0] in blocked:
            raise ImportError(f"blocked for the test: {name}")
        return real_import(name, *args, **kwargs)

    names = [m for m in sys.modules if m == "neurocodes" or m.startswith("neurocodes.")]
    saved = {m: sys.modules[m] for m in names}
    for m in names:
        monkeypatch.delitem(sys.modules, m)
    monkeypatch.setattr(builtins, "__import__", guarded)
    try:
        import pkgutil

        pkg = importlib.import_module("neurocodes")
        for info in pkgutil.walk_packages(pkg.__path__, "neurocodes."):
            if info.name != "neurocodes.__main__":
                importlib.import_module(info.name)
    finally:
        monkeypatch.setattr(builtins, "__import__", real_import)
        for m in [m for m in sys.modules if m == "neurocodes" or m.startswith("neurocodes.")]:
            del sys.modules[m]
        sys.modules.update(saved)


def _doc_examples(path: Path):
    """Examples in the hand-written part of a page; the generated reference shows signatures, not examples."""
    text = path.read_text(encoding="utf-8").split(api_reference.START)[0]
    for m in re.finditer(r"```python\n(.*?)```\n(?:\n```text\n(.*?)```)?", text, re.S):
        code, expected = m.group(1), m.group(2)
        if "Not run by the tests" in code.splitlines()[0]:
            continue
        yield pytest.param(code, expected, id=f"{path.name}:{text[: m.start()].count(chr(10)) + 1}")


EXAMPLES = [p for doc in ("README.md", "api.md") for p in _doc_examples(DOCS / doc)]


@pytest.mark.parametrize("code,expected", EXAMPLES)
def test_documentation_example_runs_and_prints_what_the_page_says(code, expected, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(code, "<docs example>", "exec"), {"__name__": "__docs__"})
    if expected is not None:
        assert buf.getvalue().strip() == expected.strip()


def test_examples_were_found():
    assert len([p for p in EXAMPLES if p.id.startswith("README.md")]) >= 1
    assert len([p for p in EXAMPLES if p.id.startswith("api.md")]) >= 3


def _hide(monkeypatch, *modules):
    import neurocodes.report.runner as runner

    real = runner.find_spec
    monkeypatch.setattr(runner, "find_spec", lambda name, *a: None if name in modules else real(name, *a))


def test_missing_matplotlib_stops_before_any_work(monkeypatch, tmp_path):
    _hide(monkeypatch, "matplotlib")
    out = tmp_path / "rep"
    cfg = ReportConfig(dataset="simulated", out=str(out))
    with pytest.raises(ConfigError, match=r"neurocodes\[viz\].*--figures none"):
        run_report(cfg, progress=lambda *_: None)
    assert not out.exists()
    assert missing_extras(ReportConfig(dataset="simulated", figures="none")) == []
    assert any(line.startswith("missing:") and "matplotlib" in line for line in plan(cfg))


def test_missing_data_extras_named_for_nwb_and_dandi(monkeypatch):
    _hide(monkeypatch, "pynwb", "h5py", "remfile")
    msg = missing_extras(ReportConfig(dataset="dandi:000044", figures="none"))
    assert len(msg) == 1 and "pynwb, h5py, remfile" in msg[0] and "neurocodes[data]" in msg[0]
    msg = missing_extras(ReportConfig(dataset="session.nwb", figures="none"))
    assert len(msg) == 1 and "pynwb" in msg[0] and "remfile" not in msg[0]
    assert missing_extras(ReportConfig(dataset="simulated", figures="none")) == []


def test_command_line_exit_status_for_a_missing_extra(monkeypatch, tmp_path, capsys):
    from neurocodes import cli

    _hide(monkeypatch, "matplotlib")
    assert cli.main(["report", "simulated", "--quick", "--out", str(tmp_path / "r")]) == 2
    assert "neurocodes[viz]" in capsys.readouterr().err
    assert not (tmp_path / "r").exists()


def test_python_dash_m_and_version_flag():
    p = subprocess.run([sys.executable, "-m", "neurocodes", "--version"], capture_output=True, text=True, timeout=60)
    assert p.returncode == 0 and p.stdout.strip() == f"neurocodes {neurocodes.__version__}"


def test_install_check_script_fast_mode():
    p = subprocess.run(
        [sys.executable, str(DOCS / "check_install.py"), "--fast"], capture_output=True, text=True, timeout=300
    )
    assert p.returncode == 0, p.stdout + p.stderr
    assert "all checks passed" in p.stdout
