# W2: triples under shared dropout (D7) and calibration of the exact paired test (2026-12-09)

- **Thread / PR:** W2, branch `claude/project-thread-udskb7` (PR opened 9 Dec 2026)
- **Commit at checkpoint:** see the PR head; run `20261209T031049Z-w2-paired-calibration` at `92746e1b`
- **Goal of this session:** the two W2 plan items open after PR #90 that did not depend on other threads: triples under shared dropout; calibrating `paired_exact_test`.

## Outcome

- Theorem D7 (note 8.5): Theorem 3(b) holds with pass-averaged rates under any joint gain law; to first order the triple ratio is multiplied by the gain lift Λ of the sub-assemblies (Λ ≥ 1 for associated gains; (1 − s)^{1−|S|} for a shared lap dropout). Shared dropout makes Type-1 triples less noise-tolerant. Proved here, checked numerically (population, ε-scaling, simulation).
- Calibration (note 8.6): zone-stratified exact test holds its level at 2 and 5 cm zones (0.015–0.055 at α = 0.05) for CA1-like and steep profiles; fails at 10 cm zones at a field edge (up to 0.46 at 120 laps). Computational.
- Bug fixed: alternating selection/estimation split biased the stratified test inside zones; now a random split (`seed`). CA1 paired certification re-run: recall 0.23, 202 pairs, precision 0.55 / 0.71 near; 25% of map containments falsified at 0.05.

## What failed or was ruled out

- 5-bin zones on the check's steep profile (0.05 → 0.65 over 12.5 bins): 13% rejection of a true containment; the check now uses 2-bin zones.
- The first calibration run (alternating split) was discarded, not kept as a record.

## State of files

- Changed: `src/neurocodes/dropout.py` (random split, `seed`), `examples/dropout_containment.py` (`--calibration`), `docs/theory/dropout-containment.md` (Summary D7 row, 8.3, 8.4 numbers, new 8.5, 8.6), `docs/theory/checks_dropout.py` (D7 blocks, D6 edge pair), `docs/plan.md` W2, STATE row W2.
- On disk only: `results/dropout6/`; copies in project files `repro/2026-12-09/w2-dropout6/`. Regenerate: `python examples/dropout_containment.py --sim --dandi --calibration --out results/dropout6` (about 5 minutes).
- Long runs still going: none.

## Next bounded action

H5/H6 under mild asymmetry: bound the error of the edge correction when `asym_j ≤ sym_tol`. Success: an explicit bound in terms of asym_j with a check. Alternatives: real-data nulls for `paired_exact_test` with W1; a figure for note 8.6.

## Open questions for Joe

None. Proposed register row W2.13 (D7) for the manuscript thread; D6/D7 and H6 still need an independent review.
