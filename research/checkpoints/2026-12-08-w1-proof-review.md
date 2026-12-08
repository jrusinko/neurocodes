# W1: independent reviews of P13, T14, T15, P16, all confirmed with fixes (2026-12-08)

- **Thread / PR:** Advance W1 open plan items, PR (open), branch `claude/project-thread-kik3s1`
- **Commit at checkpoint:** base `edf161c` (reviewed text)
- **Goal of this session:** move the remaining W1 proofs (W1.4–W1.7) through independent review and close the open citation question on Hoeffding's comparison.

## Outcome

- W1.4–W1.7 (P13, T14, T15, P16): three fresh opus reviewers, all *confirmed with fixes*; wording fixes applied in `docs/theory/calibration.md`; record `research/reviews/2026-12-08-w1-calibration-review.md`; rows in `research/EVIDENCE.md`. Tier change (to proof-reviewed) is for the manuscript thread.
- P16's example is valid for the exact hypergeometric p_c (code default, what check 6 runs), not the Poisson-bound p_c; the note now says so.
- Hoeffding (K3): matches a secondary statement (Pitman 1997 §2, 0 ≤ p_i ≤ 1 allowed); primary paper not read (bot protection). (K1), (K2) unchecked.
- `scripts/verify.sh theory calibration_checks`: pass (short run); `tests/test_calibrated.py`: 17 pass.

## What failed or was ruled out

Project Euclid and the NCSU repository block automated fetches; the 1956 paper needs a manual download.

## State of files

- Changed: `docs/theory/calibration.md`, `research/reviews/2026-12-08-w1-calibration-review.md` (new, added to W1 in `research/ownership.json`), `docs/plan.md` (W1 section), `research/STATE.md` (W1 row), `research/EVIDENCE.md` (4 review rows, ARCH-owned append-only table).
- Uncommitted or on disk only: none.
- Long runs still going: none.

## Next bounded action

Open item (4) or (3) of calibration.md §4 is the next math step: e.g. a valid rule for a data-chosen spacing (sample split, or spacing from the other factors only under independent factor vectors). Success: a proof plus a calibration check in `calibration_checks.py`; failure: the first step that needs a stronger hypothesis.

## Open questions for Joe

Q-1 (package default `relation_test="poisson"`) is still his to decide.
