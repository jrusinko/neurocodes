#!/usr/bin/env python3
"""Token use of Claude Code sessions, from their transcript files (*.jsonl). Read-only, local.

    python scripts/token_report.py ~/.claude/projects/                 # every session found below a folder
    python scripts/token_report.py SESSION.jsonl --top 10              # one session, 10 largest tool results
    python scripts/token_report.py DIR --csv research/token-baseline.csv   # one row per session, to compare later

Per session it reports: model requests; the context size of the first request
(fixed start-up overhead: system prompt, tools, skill and MCP listings, memory);
peak context; total input tokens split into uncached / cache-write / cache-read;
output tokens; characters returned by each tool; and the largest single tool
results with what produced them (file path or command). Requests are counted
once per message id (a streamed message appears several times in a transcript).
The CSV columns are the metrics in research/TOKENS.md.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path


def text_len(content) -> int:
    if isinstance(content, str):
        return len(content)
    if isinstance(content, list):
        return sum(text_len(c.get("text", "")) if isinstance(c, dict) else len(str(c)) for c in content)
    return len(str(content))


def describe_input(name: str, inp: dict) -> str:
    for key in ("file_path", "path", "command", "pattern", "query", "skill", "url", "prompt"):
        if isinstance(inp, dict) and key in inp:
            return f"{name}: {str(inp[key])[:90]}"
    return name


def analyse(path: Path) -> dict:
    seen, reqs = set(), []
    tool_use: dict[str, str] = {}
    tool_name: dict[str, str] = {}
    by_tool: Counter = Counter()
    results = []
    skills: Counter = Counter()
    sidechain = 0
    for line in path.open(encoding="utf-8", errors="ignore"):
        try:
            d = json.loads(line)
        except json.JSONDecodeError:
            continue
        if d.get("isSidechain"):
            sidechain += 1
        msg = d.get("message") or {}
        if d.get("type") == "assistant":
            for c in msg.get("content") or []:
                if isinstance(c, dict) and c.get("type") == "tool_use":
                    tool_use[c["id"]] = describe_input(c.get("name", "?"), c.get("input") or {})
                    tool_name[c["id"]] = c.get("name", "?")
                    if c.get("name") == "Skill":
                        skills[(c.get("input") or {}).get("skill", "?")] += 1
            mid, u = msg.get("id"), msg.get("usage")
            if u and mid not in seen:
                seen.add(mid)
                reqs.append(u)
        elif d.get("type") == "user" and isinstance(msg.get("content"), list):
            for c in msg["content"]:
                if isinstance(c, dict) and c.get("type") == "tool_result":
                    n = text_len(c.get("content"))
                    tid = c.get("tool_use_id", "")
                    by_tool[tool_name.get(tid, "?")] += n
                    results.append((n, tool_use.get(tid, "?")))

    def ctx(u):
        return u.get("input_tokens", 0) + u.get("cache_creation_input_tokens", 0) + u.get("cache_read_input_tokens", 0)

    return dict(
        session=path.stem,
        requests=len(reqs),
        startup_context=ctx(reqs[0]) if reqs else 0,
        peak_context=max((ctx(u) for u in reqs), default=0),
        input_uncached=sum(u.get("input_tokens", 0) for u in reqs),
        cache_write=sum(u.get("cache_creation_input_tokens", 0) for u in reqs),
        cache_read=sum(u.get("cache_read_input_tokens", 0) for u in reqs),
        output=sum(u.get("output_tokens", 0) for u in reqs),
        tool_result_chars=sum(by_tool.values()),
        by_tool=dict(by_tool.most_common()),
        largest=sorted(results, reverse=True),
        skills=dict(skills),
        subagent_lines=sidechain,
    )


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="+", type=Path)
    ap.add_argument("--top", type=int, default=5)
    ap.add_argument("--csv", type=Path)
    a = ap.parse_args(argv)
    files = []
    for p in a.paths:
        p = p.expanduser()
        files += sorted(p.rglob("*.jsonl")) if p.is_dir() else [p]
    rows = [analyse(f) for f in files]
    rows = [r for r in rows if r["requests"]]
    tot = defaultdict(int)
    for r in rows:
        print(
            f"== {r['session']}: {r['requests']} requests; start-up context {r['startup_context']:,}; "
            f"peak {r['peak_context']:,}; output {r['output']:,}"
        )
        print(
            f"   input: uncached {r['input_uncached']:,}, cache write {r['cache_write']:,}, "
            f"cache read {r['cache_read']:,}; tool results {r['tool_result_chars']:,} chars "
            f"(~{r['tool_result_chars'] // 4:,} tok)"
        )
        print("   by tool (chars): " + ", ".join(f"{k} {v:,}" for k, v in list(r["by_tool"].items())[:8]))
        for n, what in r["largest"][: a.top]:
            print(f"   {n:>8,}  {what}")
        if r["skills"]:
            print("   skills loaded: " + ", ".join(f"{k}×{v}" for k, v in r["skills"].items()))
        for k in (
            "requests",
            "startup_context",
            "input_uncached",
            "cache_write",
            "cache_read",
            "output",
            "tool_result_chars",
        ):
            tot[k] += r[k]
    if len(rows) > 1:
        print(f"== total over {len(rows)} sessions: " + ", ".join(f"{k} {v:,}" for k, v in tot.items()))
    if a.csv:
        keys = [
            "session",
            "requests",
            "startup_context",
            "peak_context",
            "input_uncached",
            "cache_write",
            "cache_read",
            "output",
            "tool_result_chars",
        ]
        a.csv.parent.mkdir(parents=True, exist_ok=True)
        with open(a.csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(keys)
            for r in rows:
                w.writerow([r[k] for k in keys])
        print(f"wrote {a.csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
