# ARCH: repository reorganised, one rules file and a findings index (2026-12-08)

- **Thread / PR:** Reorganize GitHub repo docs, PR (open), branch `claude/project-thread-f2h507`
- **Commit at checkpoint:** branch head of this PR (based on `0e0fcf5`, main after PR #96)
- **Goal of this session:** one authoritative place for instructions, a clear structure for findings, nothing deleted, CI checks still passing.

## Outcome

- `AGENTS.md` is the one file of standing rules. It now holds the workstream rules (from `docs/plan.md`), the thread rules (from the 3 December assignment table), the textbook rule, and "where a new file goes". `CLAUDE.md`, `research/CHECKPOINTS.md`, skills, agents and `docs/manuscript/README.md` add only what is specific to them.
- `docs/README.md` (new) indexes every theory note, results page, survey, proposal and review, and has the old-to-new path table.
- Moved with `git mv` (20 files): results pages to `docs/results/`, surveys to `docs/surveys/`, the research update to `docs/theory/`, three review records to `research/reviews/`, `research/ASSIGNMENTS.md` to `research/archive/`. All references rewritten (Markdown links, code spans, docstrings, `ownership.json`, the bibliography's notes). DECISIONS A-2026-12-08-a.
- `scripts/ownership.py`: most specific pattern wins (fixes ARCH's `research/*.md` shadowing MATH files). `scripts/resume.py`: plan items for every workstream section (TOOL now shows).
- Checks: `links.py --strict` 0 broken (10 to check by hand, as before), `claims.py check --strict` 0 problems, ruff clean; pytest result in the PR description.

## What failed or was ruled out

- Moving `docs/theory/*` or the JSON in `docs/results/` was ruled out: example scripts, tests and package docstrings name those paths, and CI discovers `docs/theory/*check*.py`.

## State of files

- Changed: see the PR's file list (20 renames, 1 new index, path updates in ~65 files).
- Uncommitted or on disk only: none.
- Long runs still going: none.

## Next bounded action

After merge: paused threads restart from `python scripts/resume.py --ws <WS>`; success = each resumes without asking where a moved file went.

## Open questions for Joe

None.
