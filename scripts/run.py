#!/usr/bin/env python3
"""Run an experiment with provenance, keep its output on disk, print only a short summary.

    python scripts/run.py start --name w6-threshold-free --data "DANDI 000044" \\
        --outputs "results/ca1_threshold_free*" -- python examples/ca1_threshold_free.py --cache cache/
    python scripts/run.py verify RUN_ID            # re-hash the outputs on disk against the record
    python scripts/run.py reproduce RUN_ID         # run the same command again at the recorded commit's code
                                                   # and compare output hashes (overwrites the outputs at
                                                   # their recorded paths: use a separate git worktree)
    python scripts/run.py list

`start` writes logs to results/runs/RUN_ID/ (git-ignored: large) and a small
record to research/runs/RUN_ID.json (committed with the results page that
quotes the run). A results page cites a number as "run RUN_ID". The record holds:
command, git commit and whether the tree was dirty, Python and package versions,
host, wall time, exit code, data named with --data, and sha256 of every output.
Only the last lines of the log are printed.
"""

from __future__ import annotations

import argparse
import datetime as dt
import glob
import hashlib
import json
import platform
import re
import shlex
import subprocess
import sys
import time
from importlib import metadata
from pathlib import Path

from nclib import ROOT, git

RECORDS = ROOT / "research" / "runs"
LOGS = ROOT / "results" / "runs"
PACKAGES = ["numpy", "scipy", "pynwb", "h5py", "remfile", "matplotlib", "neurocodes"]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def versions() -> dict:
    out = {"python": platform.python_version()}
    for pkg in PACKAGES:
        try:
            out[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            pass
    return out


def hash_outputs(patterns: list[str]) -> dict:
    out = {}
    for pat in patterns:
        for f in sorted(glob.glob(str(ROOT / pat), recursive=True)):
            p = Path(f)
            if p.is_file():
                out[str(p.relative_to(ROOT))] = {"sha256": sha256(p), "bytes": p.stat().st_size}
    return out


def tail(path: Path, n: int = 15) -> str:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    return "\n".join(lines[-n:])


def execute(cmd: list[str], logdir: Path) -> tuple[int, float]:
    logdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with open(logdir / "stdout.log", "w") as out, open(logdir / "stderr.log", "w") as err:
        rc = subprocess.run(cmd, cwd=ROOT, stdout=out, stderr=err).returncode
    return rc, time.time() - t0


def cmd_start(a) -> int:
    if not a.cmd:
        print("give the command after --")
        return 2
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"{stamp}-{re.sub(r'[^a-z0-9-]+', '-', a.name.lower())}"
    k = 2
    while (RECORDS / f"{run_id}.json").exists() or (LOGS / run_id).exists():
        run_id = f"{stamp}-{re.sub(r'[^a-z0-9-]+', '-', a.name.lower())}-{k}"
        k += 1
    dirty = bool(git("status", "--porcelain", "--untracked-files=no"))
    rec = {
        "run_id": run_id,
        "name": a.name,
        "command": shlex.join(a.cmd),
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty": dirty,
        "diff_sha256": hashlib.sha256(git("diff", "HEAD").encode()).hexdigest() if dirty else None,
        "versions": versions(),
        "host": platform.platform(),
        "data": a.data,
        "seed": a.seed,
        "started_utc": stamp,
        "output_patterns": a.outputs,
        "notes": a.notes,
    }
    logdir = LOGS / run_id
    rc, secs = execute(a.cmd, logdir)
    rec.update(
        exit_code=rc, seconds=round(secs, 1), outputs=hash_outputs(a.outputs), log_dir=str(logdir.relative_to(ROOT))
    )
    RECORDS.mkdir(parents=True, exist_ok=True)
    (RECORDS / f"{run_id}.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    print(f"run {run_id}: exit {rc}, {secs:.0f}s, {len(rec['outputs'])} output file(s), dirty tree: {dirty}")
    print(f"record research/runs/{run_id}.json; logs {rec['log_dir']}/ (read with scripts/peek.py log)")
    print("--- last lines of stdout ---")
    print(tail(logdir / "stdout.log"))
    if rc:
        print("--- last lines of stderr ---")
        print(tail(logdir / "stderr.log"))
    return rc


def load(run_id: str) -> dict:
    hits = sorted(RECORDS.glob(f"{run_id}*.json"))
    if len(hits) != 1:
        raise SystemExit(f"{len(hits)} records match {run_id!r}")
    return json.loads(hits[0].read_text(encoding="utf-8"))


def compare(old: dict, new: dict) -> list[str]:
    diffs = []
    for f, meta in old.items():
        if f not in new:
            diffs.append(f"missing: {f}")
        elif new[f]["sha256"] != meta["sha256"]:
            diffs.append(f"different: {f}")
    return diffs


def cmd_verify(a) -> int:
    rec = load(a.run_id)
    now = {f: {"sha256": sha256(ROOT / f)} for f in rec["outputs"] if (ROOT / f).exists()}
    d = compare(rec["outputs"], now)
    print(f"{rec['run_id']}: {len(rec['outputs']) - len(d)} of {len(rec['outputs'])} outputs match the record")
    for x in d:
        print("  " + x)
    return 1 if d else 0


def cmd_reproduce(a) -> int:
    rec = load(a.run_id)
    if git("rev-parse", "HEAD") != rec["git_commit"]:
        print(
            f"note: HEAD differs from the recorded commit {rec['git_commit'][:10]}; "
            "check out that commit in a worktree for an exact reproduction"
        )
    if rec.get("git_dirty"):
        print("note: the original run had uncommitted changes; an exact reproduction may be impossible")
    logdir = LOGS / f"{rec['run_id']}-repro-{dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')}"
    rc, secs = execute(shlex.split(rec["command"]), logdir)
    after = hash_outputs(rec["output_patterns"])
    d = compare(rec["outputs"], after)
    print(
        f"reproduce {rec['run_id']}: exit {rc}, {secs:.0f}s; {len(rec['outputs']) - len(d)} of "
        f"{len(rec['outputs'])} outputs byte-identical; logs {logdir.relative_to(ROOT)}"
    )
    for x in d:
        print(
            "  " + x + "  (compare the numbers quoted on the results page; float output can differ in the last digits)"
        )
    return 1 if (rc or d) else 0


def cmd_list(a) -> int:
    for p in sorted(RECORDS.glob("*.json")):
        r = json.loads(p.read_text(encoding="utf-8"))
        print(
            f"{r['run_id']}  exit {r.get('exit_code')}  {r.get('seconds')}s  {r['git_commit'][:8]}"
            f"{'+dirty' if r.get('git_dirty') else ''}  {r['command'][:80]}"
        )
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="sub", required=True)
    s = sub.add_parser("start")
    s.add_argument("--name", required=True)
    s.add_argument("--outputs", nargs="*", default=[], help="globs, relative to the repo root")
    s.add_argument("--data", nargs="*", default=[], help="datasets/assets used, e.g. 'DANDI 000044 sub-Achilles'")
    s.add_argument("--seed", default=None)
    s.add_argument("--notes", default="")
    s.add_argument("cmd", nargs=argparse.REMAINDER)
    v = sub.add_parser("verify")
    v.add_argument("run_id")
    r = sub.add_parser("reproduce")
    r.add_argument("run_id")
    sub.add_parser("list")
    a = ap.parse_args(argv)
    if a.sub == "start":
        a.cmd = a.cmd[1:] if a.cmd and a.cmd[0] == "--" else a.cmd
        return cmd_start(a)
    return {"verify": cmd_verify, "reproduce": cmd_reproduce, "list": cmd_list}[a.sub](a)


if __name__ == "__main__":
    sys.exit(main())
