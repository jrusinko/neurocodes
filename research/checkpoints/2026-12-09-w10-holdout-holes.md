# W10: held-out holes; sucrose-axis holes are mostly missed detections (2026-12-09)

- **Thread / PR:** Advance W10 open plan items, PR (open), branch `claude/project-thread-gmfjgd`
- **Commit at checkpoint:** script at `ff76474`; see the PR head for the page
- **Goal of this session:** plan item A2, separate real holes from missed detections with held-out trials.

## Outcome

- Computational, `docs/results/perceptual-holdout-holes.md`, runs `20261209T030344Z-w10-holdout-holes-mixture-002009`, `20261209T030512Z-w10-holdout-holes-sucrose-002009`: gap fill fraction F sucrose 0.720 (mouse 0.568, 0.903), mixture 0.605 (0.342, 0.857).
- Two-stimulus gap fields fill least (mixture 0.433, sucrose 0.581): best candidates for real non-convexity.
- With 6 trials per condition, ~half of out-of-field positions respond on held-out trials: thresholded fields are very incomplete.

## What failed or was ruled out

- Binary holes cannot separate "real hole" from "convex but graded (weaker middle response)"; F < 1 fits both.

## State of files

- Changed: `examples/perceptual_holdout_{holes_002009,figure}.py`, `docs/results/perceptual-holdout-holes.md`, `docs/results/perceptual_holdout_holes_002009.json`, `docs/figures/perceptual/holdout_holes_002009.png`, `docs/README.md` (one row), plan W10, STATE W10.
- On disk only: `results/w10/holdout_holes_*_002009.json`; data in `cache/taste002009_{mix,suc}/`.
- Long runs still going: none.

## Next bounded action

A3: held-out unimodality test of graded response profiles along each axis. Success: per-neuron profiles classified (monotone / single-peaked / multi-peaked) on half B for neurons selected on half A, with a label-shuffle null; failure: fewer than 50 eligible neurons per series.

## Open questions for Joe

None.
