# Token use: baseline and how to measure it

## Baseline (3 December 2026)

Measured with `scripts/token_report.py` on the transcript of the architecture thread (the only transcript in its container), and estimated from the installed plugin files.

| Quantity | Value | How measured |
|---|---|---|
| Start-up context of a project thread (first request, before any file is read) | 92,915 tokens | transcript, first request (cache write + cache read) |
| Start-up context of a subagent (web-fetch) | 4,720 tokens | same, subagent transcript |
| Cache-read tokens over a 47-request thread | 7.39 M, of which about 4.4 M (47 × 93 k) is the start-up context re-read on every request | transcript |
| Skill descriptions shipped by the 23 installed plugins (~200 skills) | ~66,500 characters (~16,600 tokens) if every description is listed; the session listing truncates some to names | `SKILL.md` front matter |
| Research Markdown in `docs/` | ~603,000 characters (~150,000 tokens) | `git ls-files 'docs/*.md'` |
| Largest single notes | `persistent-canonical-form.md` ~18 k tokens, `margin-certificates.md` ~13 k, `dropout-containment.md` ~11 k, `article.md` ~10 k, `plan.md` ~7.5 k | `scripts/peek.py toc` |

What this says: the fixed start-up context is the largest single cost, because it is paid again on every request of every thread. The second cost is reading whole notes and the whole plan at the start of a thread. Tool output from the code is small by comparison.

## What this PR changes

- Resume reads `scripts/resume.py` output (~1–3 k tokens) plus one checkpoint record, instead of `docs/plan.md` (~7.5 k) and several notes.
- `scripts/peek.py section` reads one section (typically 0.3–1.5 k tokens) instead of a whole note (8–18 k).
- `scripts/claims.py get/list` returns register rows instead of the 16 k-character register.
- Deterministic scripts replace model work for link checks, number checks, ownership checks, multiplicity counts, provenance and counterexample enumeration.
- Agents run on smaller models where the work is mechanical (`.claude/agents/`).

The biggest remaining lever is outside the repository: plugins and connectors that are irrelevant to this project (see `research/TOOLS.md`). Disabling them is Joe's choice.

## How to measure

1. **Per thread, at each checkpoint** (optional, one command): `python scripts/token_report.py ~/.claude/projects --csv research/tokens/<checkpoint-name>.csv`. The CSV has one row per session: requests, start-up context, peak context, uncached input, cache write, cache read, output, tool-result characters.
2. **Fixed benchmark, before and after.** Run the same three prompts in fresh threads, once on the commit before this PR (`6c3b328`) and once after it merges, and compare the CSVs:
   - B1 "Resume W2: state the next bounded action and the files you would edit." (resume cost)
   - B2 "Is claim D7 consistent with its source? Answer with the evidence." (retrieval cost)
   - B3 "Check whether the W9 conjecture holds for all codes on 3 neurons." (computation cost; after: `enumerate_codes.py`)
   Score each answer for correctness (same rubric before and after) so that savings do not come from worse answers.
3. **After a plugin change.** Compare start-up context in the first request of a new thread before and after disabling plugins.
4. **Targets** (to be checked, not promised): start-up context −15% after the plugin clean-up; resume (B1) under 15 k tokens to first action; no drop in benchmark correctness.
