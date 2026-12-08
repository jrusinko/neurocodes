# W10: analyses A and B2 run; neither supports nor rules out a taste map (2026-12-08)

- **Thread / PR:** Advance W10 open plan items, PR (open), branch `claude/project-thread-gmfjgd`
- **Commit at checkpoint:** see the PR head (scripts at `f4be84e` and `00d2ef7`)
- **Goal of this session:** run the open W10 data items A (known axes) and B2 (gain-corrected betweenness).

## Outcome

- **S5b** (informal-proof, note Section 5, check `perceptual_space_checks.py`): partial covariance given a reference pool disjoint from the pair equals a_iᵀK′a_j with K′ PSD; labelled-line pairs stay ≥ 0; a large balanced pool recovers the map term. Simulation: uncorrected power 0.00, corrected 1.00, size 0.00 (its noise model).
- **B2** (computational, `results/perceptual-gain-corrected.md`, run `20261208T122044Z-w10-gain-corrected-002009`): B reproduced (+0.0304); corrected +0.0020, mouse-level (−0.0161, 0.0275); sucrose-minus-other-tastes +0.0000. The gain explains B's positive sign; no negative sign appears.
- **A** (computational, `results/perceptual-axis.md`, runs `20261208T121437Z-w10-axis-mixture-002009`, `20261208T121439Z-w10-axis-sucrose-002009`): holes fewer than random sets pooled (mixture 311 vs 358.5; sucrose 196 vs 261.0) but bootstrap excess includes 0; delivered order ranks 2nd of 12 in both; peaks/dips confined to 1–3 sessions.
- Overlap: W7 ran a graded-axis interval analysis the same night (results-taste §8); numbers agree where pipelines coincide (control/late/mixture: 1,385 responsive, 287 vs 287.5).

## What failed or was ruled out

- Counting detected holes cannot test S2 at 24 trials and ~0.5 dropout; needs a noise model (A2).
- The trial-shuffle null understates between-session spread (null SD ~0.004 vs bootstrap widths ~0.04); use bootstrap intervals for B/B2 conclusions.

## State of files

- Changed: `docs/theory/perceptual-space.md` (S5b), `docs/theory/perceptual_space_checks.py`, `examples/perceptual_{axis_002009,axis_figure,gain_corrected_002009}.py`, `docs/results-perceptual-{axis,gain-corrected}.md`, `docs/results/perceptual_{axis,gain_corrected}_002009.json`, `docs/figures/perceptual/{axis,gain_corrected}_002009.png`, plan W10 section, STATE row W10.
- On disk only: `results/w10/*.json`, `results/runs/<run ids>/`, data in `cache/taste002009{,_mix,_suc}/`.
- Long runs still going: none.

## Next bounded action

A2: cross-fitted holes on both axes. Success: holes on held-out halves compared with a simulated convex-field + dropout model at matched detection rates; failure: detection rate per half too low (< 10% responsive) to count holes.

## Open questions for Joe

None.
