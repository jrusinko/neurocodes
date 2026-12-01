# Project to-do

*Updated 1 December 2026 after the theory review ([research update](research-update-2026-12.md)). Items are in order. The theorem numbers refer to [`theory/statistical-canonical-form.md`](theory/statistical-canonical-form.md).*

## Done

- [x] Pure-Python package: codes with counts, neural ideal, canonical form, RF relations (PR #1).
- [x] Noise handling: lap-restricted bins, 30%-of-peak activity, statistical canonical form (PR #1).
- [x] Place-cell validation on DANDI 000044 and simulations, with circular-shift null (PR #1).
- [x] Theory: consistency, noise thresholds by relation type, thresholding, dependent bins, convexity under denoising (Theorems 1–9).
- [x] Literature review 2022–2026 and open-problem list.

## Next: fix and extend the statistics (before taste)

1. **Calibrate relation p-values for autocorrelated bins** (Theorem 9). Options, simplest first: count violation *episodes* instead of bins; thin bins to a spacing beyond the autocorrelation time; per-relation circular-shift p-values. Re-run check 2 of `docs/theory/checks.py` as the regression test (target: false-acceptance share ≈ α at 20-bin episodes).
2. **Report per relation:** κ̂ = O/Ê, the effective number of independent episodes, and whether κ̂ is within a factor of 2 of `max_ratio` (fragile).
3. **Dropout-aware Type-2 test** (Theorem 3c, open problem 2): estimate each cell's dropout δ̂_j from passes through its field (laps) or trials, then test P(j off | i on) against δ̂_j.
4. **Threshold sweep** (Theorem 8): critical threshold θ*_σ for each Type-1 relation from the rate maps and from the data; threshold interval for each Type-2 relation; persistence summary of the Type-1 filtration.
5. **Denoised code and convexity check with a margin** (Theorem 4, Propositions 6–7): compute V(SCF), local obstructions via mandatory codewords, and for each obstruction the κ̂ of the relation that removed the mandatory word.
6. ~~Small code fixes~~ done in the theory PR: `scan_relations` docstring corrected (Lemma 1), `detectable` notes the independence assumption, `docs/theory/checks.py` runs in CI.

## Then: test the theory's predictions on place cells

7. Pool laps across sessions on the same track. Prediction (Theorem 3): Type-1 recall rises with data, Type-2 recall does not unless dropout is below r(1 − p_j).
8. Estimate ε and δ per cell from the measured fields and compare the predicted κ with the observed κ̂ for each true relation.
9. 1-D convexity on the track: test the inferred codes for the consecutive-ones (interval) property (open problem 6).
10. Open field (DANDI 000165, 000552 or 001958): estimate embedding dimension (open problem 7).

## Then: taste (DANDI 002009)

11. Loader for trial-aligned calcium activity and tastant labels; "taste fields" from trial-averaged responses ([plan](next-sense-taste.md)).
12. Single-trial codes per epoch (early 0–0.5 s, late 0.5–2 s) and LC-stimulation vs control, using the calibrated tests from items 1–3. Trials make dropout directly estimable.
13. Boolean-matrix view of the neurons × tastes code: consecutive-ones order (palatability axis) and Boolean rank by epoch (open problem 8).

## Mathematics (student projects and papers)

See the open-problem list in the [research update](research-update-2026-12.md#3-open-problems-that-would-support-the-project). Good student projects: persistent canonical form (5), noisy interval codes (6), taste as Boolean matrix structure (8).
