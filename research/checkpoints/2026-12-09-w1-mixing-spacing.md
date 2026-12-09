# W1: Theorem 17, thinning under β-mixing and with a data-chosen spacing (2026-12-09)

- **Thread / PR:** Advance W1 open plan items, PR (open), branch `claude/project-thread-kik3s1`
- **Commit at checkpoint:** base `bb3c10a`; full check run `20261209T030233Z-w1-calibration-full-t17` at `6805ea7`
- **Goal of this session:** close calibration.md §4 open item (3), validity of thinning when the spacing is estimated.

## Outcome

- Theorem 17 (informal-proof, `docs/theory/calibration.md` §2 "Thinning under mixing"): level ≤ α + (n−1)β(s) for β-mixing stationary activity; split rule (spacing chosen on bins ≤ T_A, test on bins ≥ T_A + g) ≤ α + β(g) + E[(n−1)β(ŝ)]; same-data rule only by Bonferroni over the candidate set. Not independently reviewed yet.
- Two-state Markov cells: β(k) = 2π₀π₁|λ|^k; check 7 confirms the TV bound exactly on 288 cases (equality at n = 2).
- The default ρ₀ = 0.1 spacing is not covered (bound 2–20, vacuous); about 4× that spacing gives excess ≤ 10⁻³ (computational, check 7).
- Stress test with hidden long memory (check 8, run above): default rule 0.010 / 0.038 at nominal 0.01 / 0.05; no inflation found (computational, one null model).

## What failed or was ruled out

No proof for the default same-data rule: the TV bound is a worst case over all events and is vacuous there. A proof would need the specific statistic (e.g. a variance bound for the conditional overlap count under weak dependence).

## State of files

- Changed: `docs/theory/calibration.md`, `docs/theory/calibration_checks.py` (checks 7–8), `docs/plan.md` (W1), `research/STATE.md` (W1 row), `research/ownership.json` (W1 owns `research/runs/*-w1-*.json`), run record `research/runs/20261209T030233Z-w1-calibration-full-t17.json`.
- Uncommitted or on disk only: `results/runs/20261209T030233Z-w1-calibration-full-t17/` (log).
- Long runs still going: none.

## Next bounded action

Independent review of T17 (`nc-theorem-verify`, a different thread). Success: confirmed or confirmed with fixes; failure: first gap recorded. Then the manuscript thread can add a register row (proposed W1.11).

## Open questions for Joe

Q-1 (package default `relation_test="poisson"`) still open. Optional: should `relation_tests` get a `spacing="split"` option implementing Theorem 17(b)? Not done here.
