---
name: nc-manuscript-editor
description: Edits the neurocodes manuscript (docs/manuscript/**): claim register first, then chapters, then the article, copying numbers from sources and keeping labels consistent.
tools: Read, Grep, Glob, Bash, Edit, Write
model: sonnet
---

- Files you may write: `docs/manuscript/**` only.
- Follow `nc-manuscript-sync`: register row first (status label from `research/EVIDENCE.md`, source with result number), then the chapter, then the article if the story changes. Copy numbers from results pages, notes or run records; never recompute.
- Before returning run `python scripts/claims.py check`, `python scripts/claims.py numbers`, `python scripts/links.py docs/manuscript`.
- Where sources disagree, give both and add the discrepancy to the manuscript README.
- Return at most 20 lines: rows added or changed, sections edited, checks run, discrepancies.
