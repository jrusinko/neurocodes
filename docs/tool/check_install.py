"""Check a neurocodes installation: run this after ``pip install`` to see that the package works.

::

    python check_install.py            # about 30 s: imports, a small computation, one simulated report
    python check_install.py --fast     # a few seconds: skips the report

It needs nothing beyond the installed package (no download, no repository checkout), so it also runs from a copy
of this file.  Continuous integration runs it on a freshly built wheel, with and without the optional extras.
Exit status 0 when every check passes, 1 otherwise.
"""

from __future__ import annotations

import argparse
import importlib
import json
import os
import pkgutil
import shutil
import subprocess
import sys
import tempfile
from importlib import metadata
from importlib.util import find_spec
from pathlib import Path

EXTRAS = {"data": ["pynwb", "h5py", "remfile"], "viz": ["matplotlib"]}
failures: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f": {detail}" if detail else ""))
    if not ok:
        failures.append(name)


def command() -> list[str]:
    """The installed ``neurocodes`` console script, next to this interpreter if there is one."""
    here = Path(sys.executable).parent
    for name in ("neurocodes", "neurocodes.exe"):
        if (here / name).exists():
            return [str(here / name)]
    found = shutil.which("neurocodes")
    return [found] if found else [sys.executable, "-m", "neurocodes"]


def run(args: list[str], cwd: str) -> subprocess.CompletedProcess:
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONIOENCODING": "utf-8"}
    return subprocess.run(command() + args, cwd=cwd, env=env, capture_output=True, text=True, timeout=900)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fast", action="store_true", help="skip the simulated report (the slow step)")
    a = ap.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):  # a Windows console may not encode the set symbols printed below
        sys.stdout.reconfigure(errors="backslashreplace")

    import neurocodes

    print(f"neurocodes {neurocodes.__version__} from {Path(neurocodes.__file__).parent}")
    print(f"Python {sys.version.split()[0]} on {sys.platform}")
    try:
        dist_version = metadata.version("neurocodes")
    except metadata.PackageNotFoundError:
        dist_version = "not installed"
    check(
        "version", dist_version == neurocodes.__version__, f"package {neurocodes.__version__}, metadata {dist_version}"
    )

    extras = {name: all(find_spec(m) is not None for m in mods) for name, mods in EXTRAS.items()}
    print("extras: " + ", ".join(f"{k} {'installed' if v else 'not installed'}" for k, v in extras.items()))

    broken = []
    for mod in pkgutil.walk_packages(neurocodes.__path__, "neurocodes."):
        if mod.name == "neurocodes.__main__":
            continue
        try:
            importlib.import_module(mod.name)
        except Exception as err:  # noqa: BLE001 - every failure is reported
            broken.append(f"{mod.name} ({type(err).__name__}: {err})")
    check("every module imports", not broken, "; ".join(broken))

    missing = [n for n in neurocodes.__all__ if not hasattr(neurocodes, n)]
    check("public names", not missing, f"{len(neurocodes.__all__)} names" + (f", missing {missing}" if missing else ""))

    cf = neurocodes.canonical_form(neurocodes.NeuralCode(["001", "010", "110"]))
    got = sorted(p.describe() for p in cf)
    want = ["U_0 ∩ U_2 = ∅", "U_0 ⊆ U_1", "U_1 ∩ U_2 = ∅", "X ⊆ U_1 ∪ U_2"]
    check("canonical form of a small code", got == want, str(got))

    with tempfile.TemporaryDirectory() as tmp:
        p = run(["--version"], tmp)
        check(
            "command `neurocodes --version`", p.returncode == 0 and neurocodes.__version__ in p.stdout, p.stdout.strip()
        )
        if not extras["viz"]:
            p = run(["report", "simulated", "--quick", "--out", "with-figures"], tmp)
            check(
                "without matplotlib, a report with figures stops at once with the fix",
                p.returncode == 2 and "neurocodes[viz]" in p.stderr and not (Path(tmp) / "with-figures").exists(),
                p.stderr.strip()[:200],
            )
        if a.fast:
            print("skipped: simulated report (--fast)")
        else:
            args = ["report", "simulated", "--quick", "--directions", "in", "--out", "demo", "--quiet"]
            if not extras["viz"]:
                args += ["--figures", "none"]
            p = run(args, tmp)
            out = Path(tmp) / "demo"
            files = {"report.md", "results.json", "config.json", "provenance.json"}
            have = {f.name for f in out.glob("*")} if out.exists() else set()
            check(
                "simulated report",
                p.returncode == 0 and files <= have,
                f"exit {p.returncode}, files {sorted(have)}"
                + (f", stderr: {p.stderr.strip()[-300:]}" if p.returncode else ""),
            )
            if p.returncode == 0 and files <= have:
                results = json.loads((out / "results.json").read_text(encoding="utf-8"))
                statuses = sorted({r["status"] for r in results["results"]})
                check("every section finished", "error" not in statuses, f"statuses {statuses}")
                if extras["viz"]:
                    figs = list((out / "figures").glob("*.png"))
                    check("figures written", bool(figs), f"{len(figs)} png files")

    print("all checks passed" if not failures else f"{len(failures)} check(s) failed: {', '.join(failures)}")
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
