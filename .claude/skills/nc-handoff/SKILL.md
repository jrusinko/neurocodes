---
name: nc-handoff
description: Checkpoint a neurocodes work session so a new thread can resume from research/STATE.md and one checkpoint record, or resume from them at the start of a thread.
---

# Checkpoint and resume (neurocodes)

Use at the start of a thread (resume), and at the end of a session, before a long pause, when a PR opens, or when another thread will continue the work (checkpoint). The full procedure is `research/CHECKPOINTS.md`.

## Resume

1. `python scripts/resume.py --ws <WS>` (project-wide work: no `--ws`).
2. Read the newest record in `research/checkpoints/` for the workstream.
3. Read only the sections the task needs (`scripts/peek.py`, `scripts/claims.py`). Do not read whole notes, the whole plan, or old transcripts.

## Checkpoint

1. Copy `research/checkpoints/TEMPLATE.md` to `research/checkpoints/YYYY-MM-DD-<ws>-<slug>.md` and fill it in under 60 lines: outcome with evidence tiers and locations, what failed, files changed and files on disk only, runs still going, one next bounded action with success and failure criteria, questions for Joe.
2. Update your row of `research/STATE.md` and your section of `docs/plan.md`.
3. If a claim changed, send the manuscript thread the register row to add (claim, label, source).
4. `python scripts/ownership.py --as <WS>` and `scripts/verify.sh fast`; the PR description carries `Workstream: <WS>` and names any core file edited.
5. Project memory: at most one pointer line for the workstream ("<WS>: see research/STATE.md and research/checkpoints/*-<ws>-*"). No numbers or to-do lists in memory.
6. Messages to dependent threads (plan, "How the workstreams fit together") name the PR and the checkpoint file, not a summary of the result.

## Evals

- Should trigger: "hand this off", "write a checkpoint", "resume W5".
- Should not trigger: a status question that `research/STATE.md` answers directly.
- Behaviour check: after a checkpoint, `python scripts/resume.py --ws <WS>` shows the new record and the updated row, and `ownership.py` reports 0 conflicts.
