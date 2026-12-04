# Checkpoints: how a thread stops and how a new one resumes

Goal: a new thread starts work after reading about 3,000 tokens, not the project's history.

## Resume (start of every thread)

1. `python scripts/resume.py --ws <WS>` (or with no `--ws` for project-wide work). It prints the state row, the open plan items, the files the workstream owns, the latest checkpoint records and the merges since `STATE.md` was reconciled.
2. Read the latest checkpoint record for your workstream, if there is one (one page).
3. Read only the sections the task needs: `python scripts/peek.py toc <file>`, then `peek.py section <file> "<heading>"`. Results: `python scripts/claims.py list --section <WS>`.
4. Do not read `docs/plan.md`, `article.md`, whole theory notes, old thread transcripts or PR discussions end to end unless the task is about them.

## Checkpoint (end of a work session, before a long pause, or when a PR opens)

Write `research/checkpoints/YYYY-MM-DD-<ws>-<slug>.md` from `TEMPLATE.md` (lowercase workstream id, for example `2026-12-03-w2-edge-correction.md`). Keep it under 60 lines. Then:

- update your row in `research/STATE.md` (merged work only in "Position"; the open PR in "Open PR");
- update your section's status line and checkboxes in `docs/plan.md`;
- if a claim changed, tell the manuscript thread (it owns `claims.md`), or add the row yourself only in a manuscript PR;
- run `python scripts/ownership.py --as <WS>` and `scripts/verify.sh fast` (the PR description needs a `Workstream: <WS>` line);
- optionally record token use: `python scripts/token_report.py ~/.claude/projects --csv research/tokens/<checkpoint-name>.csv` (see `research/TOKENS.md`).

A checkpoint record is append-only. If a later record corrects it, say so in the new record and link the old one.

## Project memory

The project memory shared by threads holds one pointer line per subject, for example "W2: see `research/STATE.md` row W2 and the latest `research/checkpoints/*-w2-*`". It does not copy results, numbers or to-do lists, because those go stale in memory while the repository stays current.
