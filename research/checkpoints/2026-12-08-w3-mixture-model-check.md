# W3: C3′ round 8 — background mixture, two-field cells, spike-only model check (2026-12-08)

- **Thread / PR:** Advance W3 open plan items, PR (open), branch `claude/project-thread-yvqead`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** close the open C3′ items of the Gaussian pass model (Joe, 7 Dec 2026: progress on every workstream's open items).

## Outcome

- Mixture fit (Gaussian field(s) + uniform background, EM; `pass_mixture_fit`, `gaussian_pass_model(..., robust="mixture")`): computational, check 17a. Max |bias| of θ* at 40 laps: 0.014 / 0.046 / 0.050 / 0.078 at 0 / 0.5 / 1 / 2 Hz background, against 0.023 / 0.080 / 0.173 / 0.557 for trimming. Note §13.
- Two-field cells (`max_fields=2`, BIC): computational, check 17b. Second field found in 20/20 sessions at 0 and 0.5 Hz; 3/80 and 2/80 false second fields; θ* bias ≤ 0.03 with two fields vs up to 0.116 with one.
- Lemma 15 (θ*_σ = max_t min_i f_i(t) for continuous curves): informal-proof, note §13.
- Model check (`pass_model_check`: Cramér–von Mises on PIT + residual skewness, parametric bootstrap): computational, check 17c. False flags 0.06 averaged over cells (nominal 0.05); 2:1 skew flagged 40–70% at 40 laps, 100% at 100 laps; two-field cell under one-field fit flagged 100%.

## What failed or was ruled out

- The `n − 1` per pass degrees-of-freedom correction overstates τ with background spikes (τ 6–7% high at 1 Hz); the leverage correction (`R_L − Σr²/R_L`) brought it to 4–6%. The rest is the incidental-parameter (Neyman–Scott) bias of free pass centres; it vanishes with more spikes per pass (< 1% at 60 Hz peaks).
- Unconstrained two-field EM collapses a field onto single spikes; fixed by a width floor of 0.2 robust τ and minimum mass/separation rules.
- Starting the second field at width τ_robust missed fields that the robust τ straddled; starts at τ_robust/2 fixed it.

## State of files

- Changed: `src/neurocodes/threshold.py`, `tests/test_threshold.py`, `docs/theory/persistent_checks.py`, `docs/theory/persistent-canonical-form.md`, `docs/plan.md` (W3), `research/STATE.md` (W3 row).
- Uncommitted or on disk only: none.
- Long runs still going: none. `persistent_checks.py` now takes about 2 min (was 45 s).

## Next bounded action

With W6: run the mixture fit with `max_fields=2` and `pass_model_check(n_boot=99)` on CA1 (000044, 001958). Success: flagged fraction and θ* vs map θ* (bias, MAE, Spearman) reported against the robust=True numbers of PR #52. Failure: the fit does not converge or flags most cells; then report which check fires.

## Open questions for Joe

None. Claim register rows for P15/Lemma 15 are for the manuscript thread.
