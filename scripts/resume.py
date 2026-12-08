#!/usr/bin/env python3
"""Resume brief: everything a new thread needs to start, in about 100 lines.

    python scripts/resume.py                 # whole project
    python scripts/resume.py --ws W2         # one workstream: state row, open plan items, claims, files, checkpoints
    python scripts/resume.py --prs           # also list open pull requests (needs `gh`; network)

It reads research/STATE.md, docs/plan.md, the claim register, research/ownership.json,
research/checkpoints/ and git history. It never edits anything. What it prints
is the checkpoint procedure's step 1 (research/CHECKPOINTS.md).
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys

from nclib import OWNERSHIP, PLAN, ROOT, STATE, git, sections

CHECKPOINTS = ROOT / "research" / "checkpoints"


def short(s: str, n: int = 150) -> str:
    s = re.sub(r"\s+", " ", s).strip()
    return s if len(s) <= n else s[: n - 1] + "…"


def plan_items(ws: str | None):
    text = PLAN.read_text(encoding="utf-8")
    lines = text.splitlines()
    out = {}
    for h, _lv, s, e in sections(text, level=2):
        m = re.match(r"([A-Z][A-Z0-9]*)\.\s", h)
        if not m or (ws and m.group(1) != ws):
            continue
        body = lines[s:e]
        status = next((x for x in body if x.startswith("*Status")), "")
        open_items = [x[6:] for x in body if x.startswith("- [ ]")]
        done = sum(1 for x in body if x.startswith("- [x]"))
        out[m.group(1)] = dict(title=h, status=status.strip("*"), open=open_items, done=done)
    return out


def reconciled_commit() -> str | None:
    if not STATE.exists():
        return None
    m = re.search(r"Last reconciled:.*?commit `?([0-9a-f]{7,40})`?", STATE.read_text(encoding="utf-8"))
    return m.group(1) if m else None


def state_table(ws: str | None) -> list[str]:
    if not STATE.exists():
        return ["research/STATE.md missing"]
    lines = STATE.read_text(encoding="utf-8").splitlines()
    rows = [x for x in lines if x.startswith("|")]
    if ws:
        rows = rows[:2] + [x for x in rows[2:] if re.match(rf"^\|\s*{ws}\b", x)]
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ws", help="workstream id, e.g. W2")
    ap.add_argument("--prs", action="store_true")
    a = ap.parse_args(argv)
    ws = a.ws.upper() if a.ws else None

    head = git("log", "-1", "--format=%h %cs %s")
    print(f"# Resume brief ({'workstream ' + ws if ws else 'project'})")
    print(f"HEAD {head}  branch {git('rev-parse', '--abbrev-ref', 'HEAD')}")
    base = reconciled_commit()
    if base:
        merged = git("log", "--merges", "--first-parent", "--format=%h %cs %s", f"{base}..origin/main")
        if not merged:
            merged = git("log", "--merges", "--first-parent", "--format=%h %cs %s", f"{base}..HEAD")
        lines = merged.splitlines()
        print(f"STATE.md reconciled at {base}; merges to main since then: {len(lines)}")
        for x in lines[:12]:
            print("  " + short(x, 110))
        if lines:
            print("  -> STATE.md may be stale for these; trust the merged files, then update the row you own.")
    print()
    print("## State (research/STATE.md)")
    for x in state_table(ws):
        print(short(x, 400))
    print()
    print("## Open plan items (docs/plan.md)")
    for w, d in plan_items(ws).items():
        print(f"{w}: {d['done']} done, {len(d['open'])} open. {short(d['status'], 160)}")
        for item in d["open"][: (8 if ws else 2)]:
            print("   - " + short(item, 160))
    if ws and OWNERSHIP.exists():
        own = json.loads(OWNERSHIP.read_text(encoding="utf-8")).get("workstreams", {}).get(ws)
        if own:
            print()
            print(f"## Files {ws} owns (research/ownership.json)")
            for g in own.get("owns", []):
                print("   " + g)
            if own.get("claims"):
                print(f'   claims: python scripts/claims.py list --section "{own["claims"]}"')
    print()
    print("## Latest checkpoints (research/checkpoints/)")
    cps = (
        sorted((p for p in CHECKPOINTS.glob("*.md") if p.name != "TEMPLATE.md"), reverse=True)
        if CHECKPOINTS.exists()
        else []
    )
    if ws:
        cps = [p for p in cps if f"-{ws.lower()}-" in p.name.lower() or p.name.lower().endswith(f"-{ws.lower()}.md")]
    for p in cps[:5]:
        first = next((x for x in p.read_text(encoding="utf-8").splitlines() if x.startswith("# ")), p.name)
        print(f"   {p.name}: {short(first[2:], 100)}")
    if not cps:
        print("   none yet")
    if a.prs:
        print()
        print("## Open pull requests")
        try:
            out = subprocess.run(
                [
                    "gh",
                    "api",
                    "repos/{owner}/{repo}/pulls?state=open&per_page=50",
                    "--jq",
                    '.[] | "#\\(.number) \\(.head.ref) \\(.title)"',
                ],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=30,
            )
            print(out.stdout.strip() or f"   (none, or gh failed: {short(out.stderr, 120)})")
        except (OSError, subprocess.TimeoutExpired) as exc:
            print(f"   gh unavailable: {exc}")
    print()
    print("Next: read only the files your task names (python scripts/peek.py toc|section ...).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
