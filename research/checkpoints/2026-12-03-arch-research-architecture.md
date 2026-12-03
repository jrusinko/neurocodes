# ARCH: research architecture for accuracy, reproducibility and token use (2026-12-03)

- **Thread / PR:** "Streamline research architecture for accuracy and efficiency", PR (this branch), branch `claude/project-thread-rhpv8u`
- **Commit at checkpoint:** based on `6c3b328`
- **Goal of this session:** audit the project's instructions, tools and documents, then add shared state, evidence tiers, checkpoints, project skills, agents and deterministic scripts, without changing any scientific result.

## Outcome

- Added `AGENTS.md`, `CLAUDE.md`, `research/` (STATE, CONVENTIONS, DECISIONS, EVIDENCE, CHECKPOINTS, REPRODUCIBILITY, TOKENS, TOOLS, ownership.json), `scripts/` (resume, peek, claims, links, ownership, run, enumerate_codes, stat_audit, token_report, verify.sh), eight skills in `.claude/skills/nc-*`, eight agents in `.claude/agents/nc-*`. Tier: tooling, no research claims.
- Audit findings (computational, from the scripts): all 89 register claims with readable sources have their numbers verbatim in the source; register row D11 is malformed (unescaped `|ρ|`); three pages cite uncommitted outputs under `results/`; `calibration_checks.py` and `checks_taste.py` were not in CI (both pass; now run by a discovery test); `calibration.md` §3's quoted bin-Poisson shares (0.242; 0.168 / 0.232) are not what the committed check script prints (0.1844; 0.182 / 0.242), same qualitative result.
- Baseline: start-up context of a thread 92,915 tokens (`research/TOKENS.md`).

## What failed or was ruled out

- Context Mode, Serena, Context7: not recommended now (`research/TOOLS.md`). K-Dense: only an optional pinned subset.

## State of files

- Changed: see the PR. No research file was edited except a pointer paragraph in `README.md`; `.gitignore` and the CI ruff line gained `cache*/`, `.research-cache/`, `*.pkl` and `scripts`.
- On disk only: none.
- Long runs: none.

## Next bounded action

Measure benchmarks B1–B3 (`research/TOKENS.md`) in fresh threads after merge. Success: B1 under 15 k tokens to first action with a correct answer.

## Open questions for Joe

- Disable the plugins marked "Disable" in `research/TOOLS.md`?
- Change the package default `relation_test="poisson"` (DECISIONS Q-1)?
- Which claims go first to independent proof review (suggested: W4 margin note)?
