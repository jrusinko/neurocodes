# ARCH: research-record checks enforced in CI, ownership staged (2026-12-04)

- **Thread / PR:** "[Arch] Make claim and link checks blocking in CI", PR (this branch, open), branch `claude/project-thread-6o89f0`
- **Commit at checkpoint:** based on `a40391e`
- **Goal of this session:** make `claims.py check`, `links.py --strict` and `ownership.py` part of CI once the D11 row is fixed and the ownership map is in use, without breaking active threads.

## Outcome

- D11 (the claim-register row split by an unescaped `|ρ|`) was already fixed in `89be688`; on `main` at `a40391e`, `claims.py check --strict` reports 103 claims, 0 problems, and `links.py --strict` 210 links, 0 broken. Tier: tooling.
- New workflow `.github/workflows/records.yml`: claims and links block on every push to `main` and every PR; the ownership check runs on PRs (also when the description is edited) and warns or blocks as `ci_mode` in `research/ownership.json` says (now `"warn"`).
- `scripts/ownership.py`: `--pr-body` (owner from a `Workstream: <WS>` line, else inferred when the changed files name one owner; core files must be named), `--ci` (GitHub annotations), an owner may edit its own `ownership.json` entry, blank lines in sectioned files are free, an empty diff passes. Tests in `tests/test_research_scripts.py`, each shown to fail when its rule is removed.
- Retrospective run on the merge commits of PRs #49–#63 with the new rules: 15 of 15 pass. Before the rule changes, #60–#63 were flagged (each new track added its own `ownership.json` entry; #62 also a blank line before its new plan section).

## What failed or was ruled out

- Inferring the owner from owned files alone named ARCH for STATE-only PRs (`research/*.md` is ARCH's); sectioned and append-only files are now excluded and their touched sections or rows name the owner instead.

## State of files

- Changed: `.github/workflows/records.yml`, `scripts/ownership.py`, `scripts/verify.sh`, `research/ownership.json`, `tests/test_research_scripts.py`, `AGENTS.md`, `research/CHECKPOINTS.md`, `research/DECISIONS.md`, `research/STATE.md` (ARCH row), `.claude/skills/nc-handoff/SKILL.md`, `.claude/skills/nc-manuscript-sync/SKILL.md`.
- Uncommitted or on disk only: none.
- Long runs still going: none.

## Next bounded action

Switch `ci_mode` to `"block"` once the five most recent merged PRs show no ownership warning in the `records` run. Failure criterion: a warning that is a false positive of the script; fix the rule first.

## Open questions for Joe

- `main` has no branch protection, so a red check does not stop a merge. Make `records` and `tests` required checks (Settings → Branches)?
