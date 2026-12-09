# W3: round 9 — speed-aware passes for the pass model (2026-12-09)

- **Thread / PR:** Advance W3 open plan items, PR (open), branch `claude/project-thread-yvqead`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** next unblocked W3 item after PR #87 (Joe, 8 Dec 2026: keep every workstream progressing): remove speed effects between passes.

## Outcome

- Proposition 16 (stretching complete passes to the mean duration makes within-pass spike-time distributions identical across passes; thresholds then exact): informal-proof, note §14. Code: `rescale_passes`, `rescale=True` on `gaussian_pass_model`, `pass_mixture_fit`, `pass_model_check`.
- Check 18 (computational): speeds 0.2–0.6 m/s, 40 laps. Worst θ* bias 0.216 → 0.030; second field found 70% → 100%; model-check flags on Gaussian cells 0.36 → 0.00.
- Finding: the §13 model check also fires on speed variation, not only on non-Gaussian fields; run it on stretched passes.
- Correction: `pass_model_check` needs n_boot ≥ 40 (not 39) to be able to flag at α = 0.05 with the Bonferroni factor 2; docstring and §13 fixed.

## What failed or was ruled out

- None. Background rate after the stretch varies by pass (b·T_L/T̄); not modelled, not checked.

## State of files

- Changed: `src/neurocodes/threshold.py`, `tests/test_threshold.py`, `docs/theory/persistent_checks.py`, `docs/theory/persistent-canonical-form.md`, `docs/plan.md` (W3), `research/STATE.md` (W3 row).
- Uncommitted or on disk only: none. Long runs: none.

## Next bounded action

With W6: CA1 run of `gaussian_pass_model(..., robust="mixture", max_fields=2, rescale=True)` and `pass_model_check(..., rescale=True, n_boot=99)` on 000044. Success: flagged fraction and θ* vs map θ* (bias, MAE, Spearman) against PR #52's robust=True numbers. Failure: most cells flagged even when stretched; then report which statistic fires.

## Open questions for Joe

None. P16 needs a claim-register row from the manuscript thread.
