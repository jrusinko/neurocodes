# ARCH: first independent proof reviews, W4 margin note and W1 T10–T12 (2026-12-04)

- **Thread / PR:** [Arch] Review W4 margin note proof, PR (open), branch `claude/project-thread-rmfn4o`
- **Commit at checkpoint:** reviewed text at `a40391e`
- **Goal of this session:** run `nc-theorem-verify` on the W4 margin note (plan item W4, last open box), then the next unreviewed proofs; log verdicts.

## Outcome

- Ten review rows appended to `research/EVIDENCE.md`; full findings in `research/reviews/2026-12-04-w4-w1-proof-review.md`. Reviewers: three fresh `nc-prover-auditor` sessions (opus), note line ranges only, no Summary or audit record.
- confirmed (can move to proof-reviewed): W4.1 (Prop. A), W4.2 (Lemma B, Prop. C), W4.4 (Prop. E).
- confirmed with fixes (tier unchanged, wording/hypothesis fixes): W4.3 (Thm D: "not convex" means the abstract code; rate bounds from the selection part), W4.5 (F, F′), W1.1 (T10, product baseline only), W1.2 (T11, ≤ α), W1.3 (T12, ≤ α).
- gap: W4.6 Prop. J, union bound with a data-dependent K (survives with K fixed in advance). G, I confirmed with fixes; H confirmed.
- refuted: W4.8 noise-floor formula δμ/(1−δ); the dropout term is ≈ δμ and ε terms were omitted. Reproduced in this thread with an exact small computation. The code's plug-in `noise_floor` is unaffected.
- Checks: `margin_checks.py` and `calibration_checks.py` all pass (finite ranges only).

## What failed or was ruled out

- The `mathbox:proof-audit` skill was not available to the subagents; audits were by hand plus small exact enumerations in /tmp.
- Cited theorems in T10 (Hoeffding 1956, Grace–Walsh–Szegő) were not checked against sources.

## State of files

- Changed: `research/EVIDENCE.md` (appended rows), `research/reviews/2026-12-04-w4-w1-proof-review.md` (new), `research/STATE.md` (ARCH row), this checkpoint.
- Uncommitted or on disk only: `results/verify/theory-*.log`
- Long runs still going: none

## Next bounded action

Review W1.4–W1.7 and W2.1–W2.4 with `nc-theorem-verify`. Success: one EVIDENCE row each. Failure: a reviewer cannot pin the statement from the note alone (record that as a finding).

## Open questions for Joe

None. Fixes belong to W4, W1, W6 and MS (listed in the review record's follow-ups).
