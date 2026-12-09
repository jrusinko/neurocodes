# Embedding dimension of CA1 place-cell codes: open field vs linear track

*W8, December 2026. Theory: [theory/embedding-dimension.md](../theory/embedding-dimension.md). To reproduce: `python examples/embedding_dimension_dandi_000552.py` (add `--all-cells` for the second table). Raw output: `docs/results/embedding_dimension_000552_*.json`.*

## Question

If place fields are convex regions of the environment, the co-activity complex of the cells is their nerve, and its homology bounds from below the *convex embedding dimension*: the smallest $d$ in which the fields can be convex sets (Helly, Leray). For a flat arena or a straight track this is the environment's own dimension; for a ring it is not (a ring needs 2). The notions of dimension are compared in [theory/dimension-notions.md](../theory/dimension-notions.md). Can that bound be read from **spikes alone, without position**, and does it say 2 for an open field and 1 for a linear track?

## Method

- **Data.** DANDI 000552 (Huszár et al. 2022): silicon-probe CA1 recordings in mice. The 7 behaviour+ecephys sessions with an open field (3 mice); 3 of them also have a linear track in the same recording, so the same cells can be compared across a 2-D and a 1-D environment.
- **Code.** Running periods only (speed above 5% of the arena's extent per second; tracks split by running direction). 50 ms bins, Gaussian smoothing σ = 0.2 s, a cell is active at ≥ 30% of its peak rate, as in the place-cell pipeline. Place cells are selected from spikes + position (spatial information ≥ 0.5 bits/spike, peak ≥ 1 Hz). **Single-field filter:** only cells whose place field (≥ 30% of peak on the rate map) has one connected component, since a cell with two fields is not a convex receptive field and can close a cycle even on a line.
- **Bound.** `dimension_lower_bound`: the co-activity complex is estimated with the facet-baseline ratio ν̂ (Theorem E1 proves it consistent), and the bound is the largest *witness*: an empty triangle or chordless cycle (dimension ≥ 2), an empty tetrahedron or octahedron (≥ 3). Thresholds r ∈ {0.1, 0.2, 0.3, 0.5}; "consensus" is the value reached by at least half of them.
- **Held-out confirmation.** Witnesses are searched on alternating 30 s blocks and the 20 strongest at each level are re-tested on the other blocks, Bonferroni-corrected within the level. "Same bins" means search and report on the same data. *Poisson*: per-set Poisson tests at α = 10⁻³ per level, which treat bins as independent. *Calibrated*: tests valid for autocorrelated stationary activity, with spacing = the cells' median autocorrelation time (13–40 bins, 0.7–2 s): non-faces by W1's thinned exact conditional test (Fisher, PR #21) or its circular-shift test; faces by block KL confidence bounds showing ν > r (margin note, Lemma B); family-wise α = 0.05 per level.
- **Whole-session evidence and pooling.** Cross-fitting uses every bin for confirmation: witnesses of 2 are searched on the even 30 s blocks and tested on the odd ones, then the other way round (r = 0.3, the 10 strongest per half). A witness's p-value is the largest over its sets (intersection–union). Non-faces get 2 · min(thinned exact, circular shift) after the gate O ≤ rÊ. Faces get a circular block bootstrap of ν̂ with blocks of 4 × the autocorrelation time, 9,999 draws, for the null ν ≤ r; this is asymptotically valid for stationary mixing activity, not a finite-sample bound. The recording's p-value is the smallest witness p-value times the number tested (Bonferroni, about 20). Recordings are pooled by Fisher's method and by min-p × n. The tracks are the control.

## Results (single-field cells)

| Session | Environment | Cells (of place cells) | Running min | Same bins | **Held out** (Poisson) | Held out, calibrated | Whole-session p for 2 |
|---|---|---|---|---|---|---|---|
| e15-13f1 220118 | open field | 109 (170) | 23.6 | 3 | **2** | 1 | 0.24 |
| e15-13f1 220119 | open field | 86 (131) | 16.4 | 3 | **2** | 1 | **0.012** |
| e16-3m2 211211 | open field | 37 (74) | 12.3 | 2 | **2** | 1 | 1 (best witness 0.05) |
| e13-26m1 211124 | open field | 32 (55) | 16.3 | 2 | 1 | 1 | 1 (best 0.10) |
| e16-3m2 211212 | open field | 20 (55) | 11.1 | 2 | 1 | 1 | 1 (best 0.21) |
| e15-13f1 220117 | open field | 13 (42) | 19.9 | 1 | 1 | 1 | no witness |
| e16-3m2 211210 | open field | 1 (16) | 19.7 | 0 | 0 | 0 | no witness |
| e15-13f1 220118 | linear track, → | 82 (133) | 3.2 | 2 | **1** | 1 | 1 (best 0.30) |
| e15-13f1 220118 | linear track, ← | 84 (125) | 3.4 | 3 | **1** | 1 | 1 (best 0.57) |
| e16-3m2 211212 | linear track, → | 29 (54) | 2.0 | 2 | **1** | 1 | 1 (best 1) |
| e16-3m2 211212 | linear track, ← | 23 (42) | 1.9 | 2 | **1** | 1 | 1 (best 0.66) |
| e16-3m2 211211 | linear track, → / ← | 2, 4 | 2.5 | 0 | 0 | 0 | no witness |

**Reading.**

**Whole-session evidence (last column): one open-field recording confirms 2 on its own, and no track does.** In e15-13f1 220119 the chordless 5-cycle 12–211–274–133–142 has p = 0.0006, or 0.012 after correcting for the 20 witnesses tested. In 220118 the best witness has p = 0.012, which is 0.24 after correction. Every track recording gives 1 (best witness p 0.30 or more), as a 1-D environment should. Pooled over the 5 open-field recordings with witnesses, Fisher's p is 0.31 and min-p × 5 is 0.062; the 3 recordings with p = 1 dilute Fisher's method. So the corrected claim is: dimension 2 is confirmed in one recording at 1.2% and is at 6% when the choice among recordings is accounted for. This rests on the bootstrap face test; with the finite-sample KL face bounds every witness gets p = 1, because certifying an edge (ν > 0.3) from 300–400 effectively independent bins is the bottleneck, not the non-faces (the non-face pairs of the 4–146–158–101 cycle have shift p-values of 7·10⁻⁵ and 3·10⁻⁴ on the whole session).

0. **With calibrated tests, nothing above 1 is confirmed** (last column). The bound of 2 rests on Poisson tests that treat 50 ms bins as independent; activity comes in episodes of 1–2 s, so those p-values are too small. Example, e16-3m2 211211, cycle 4–146–158–101 on 12 min of held-out data: the non-face pair 101–146 has 0 co-active bins against 20 expected, but its shift p-value is 0.014, above the level-corrected 0.008; and after thinning to every 40th bin only 174 bins are left, too few to certify the cycle's edges. W1's exact thinned test (PR #21) does not change this: after thinning, the expected co-activity of that pair is about 0.5 bins, so no valid test can reject independence; the limit is effective sample size, not the test. So the open-field result below is **strong evidence but not yet a calibrated finding**: it needs more held-out time (or a better use of it), not a different method.

1. **Open field: dimension 2 with Poisson tests** in every session with at least 37 single-field cells (3 of 3), by chordless cycles of 4–6 cells confirmed on held-out data, e.g. cells 4–146–158–101 in e16-3m2 211211 at every threshold. Sessions with 13–32 cells give 1: too few cells for a confirmed cycle (in 211124 one threshold out of four confirms 2).
2. **Linear track: 1 in every direction with enough cells**, including the 82–84 cells of e15-13f1 220118, the same recording that gives 2 in the open field. No empty triangle or chordless cycle survives held-out testing on a track.
3. **Same-bin bounds overshoot.** Searched and reported on the same bins, the open field gives 3 (empty tetrahedra) and the tracks 2–3. Held-out testing removes all of these except one empty tetrahedron in 220118 at r = 0.1 (the consensus over thresholds is still 2). This matches W4's experience with local obstructions.
4. **Multi-field cells matter.** Without the single-field filter (all place cells, second table), the held-out bound on the e15-13f1 220118 track is 2 in both directions, from empty triangles and cycles. Cells with two fields on a track are expected (theory note §8), and they are exactly the cells the convex model excludes.

## Finite-sample face test (Proposition E6, run 20261208T061159Z-w8-evalue-face-test-000552)

The whole-session evidence above rests on a block bootstrap for faces, which is only asymptotically valid. The theory note's Proposition E6 gives a finite-sample alternative: an averaged betting e-value on a lag-paired co-activity statistic, valid when the cells' patterns are stationary and independent at lags of `spacing` bins or more (the cells' median autocorrelation time). Same witnesses, same cross-fitting, same Bonferroni correction over about 20 witnesses (r = 0.3); only the face test changes. Numbers from [docs/results/embedding_dimension_evalue_000552.json](embedding_dimension_evalue_000552.json).

| Recording | Witness p for 2, bootstrap (asymptotic) | Block KL (finite-sample) | **E-value (finite-sample)** | E-value, best witness before correction |
|---|---|---|---|---|
| e15-13f1 220119 open field | 0.0125 | 1 | **0.45** | 0.023 (cycle 12–211–274–133–142) |
| e15-13f1 220118 open field | 0.24 | 1 | 1 | 0.72 |
| e16-3m2 211211 open field | 1 | 1 | 1 | 0.51 |
| e13-26m1 211124 open field | 1 | 1 | 1 | 0.33 |
| e16-3m2 211212 open field | 1 | 1 | 1 | 0.95 |
| 4 linear-track directions | 1 | 1 | 1 | 0.78–1 |

Pooled over the 5 open-field recordings, the e-value version gives min-p × 5 = 1 and Fisher 0.999 (bootstrap: 0.0625 and 0.311; KL: 1 and 1).

**Reading.** The e-value test is the first finite-sample face test here with real power: for the best witness of 220119 it gives 0.023 where the KL bounds give 1, and in simulation its median p-value is 0.012 where KL gives 1 (theory note, check C7). It is still not enough: after correcting for the 20 witnesses tested, no recording confirms 2 with finite-sample tests (220119: 0.45). On that witness the faces are no longer uniformly the bottleneck; one edge (211–274) carries the 0.023. So the calibrated open-field result remains "2 at the asymptotic level in one recording, not yet at a finite-sample level".

**Caveat on the assumption.** The test needs cells to be independent at lag `spacing` (13–40 bins here). `lagged_independence_ratio` estimates how far this fails: for the faces of the best witnesses it ranges from 0.39 to 2.49 (JSON, `lag_ratio_faces`), so lagged co-activity of place cells is far from the independent baseline at 1–2 s, as expected when the animal's position links the cells. A ratio below 1 makes the test anti-conservative for that edge (it tests ν ≤ ratio × r). Since nothing is confirmed, this does not change a conclusion here, but a positive finding from this test on place cells would need a larger lag or a correction for it.

## Spikes-only screen for cells with several fields (Lemma E7, run 20261209T082619Z-w8-multifield-link-test-000552)

**Question.** Can a test from spikes alone replace the position-based single-field filter? Without the filter the e15-13f1 220118 track gives a false 2 (table above). Theory: [embedding-dimension.md §6b](../theory/embedding-dimension.md) (Lemma E7: one connected field covered by the other cells has a connected link). Script: `examples/embedding_dimension_multifield_000552.py`; numbers from [embedding_dimension_multifield_000552.json](embedding_dimension_multifield_000552.json).

**Method.** All place cells of each recording (no filter). Reference: the number of fields on the rate map (position). Two spikes-only tests: the strict link test `multi_field_cells` (certified triples, cut of at most 1 neighbour, components of at least 3), and the graded score `link_conductance` (0: the cell's partners split into two groups that never co-fire). AUC = probability that a cell with several fields on the rate map scores lower than a single-field cell. Bounds are held-out (Poisson tests, alternating 30 s blocks, as in the first table); the column gives the consensus over r ∈ {0.1, 0.2, 0.3, 0.5}.

| Recording | Cells (several fields on the rate map) | Strict flags (of them several) | AUC of the score | No filter | Position filter | Strict test | Drop lowest 20% | 35% | 50% |
|---|---|---|---|---|---|---|---|---|---|
| e15-13f1 220118 track → | 133 (51) | 0 | 0.77 | 2 | **1** | 2 | 2 | 1 | 1 |
| e15-13f1 220118 track ← | 125 (41) | 0 | 0.78 | 2 | **1** | 2 | 2 | 2 | 1 |
| e16-3m2 211212 track → | 54 (25) | 1 (0) | 0.71 | 1 | 1 | 1 | 1 | 1 | 1 |
| e16-3m2 211212 track ← | 42 (19) | 3 (3) | 0.70 | 1 | 1 | 1 | 1 | 1 | 1 |
| e15-13f1 220118 open field | 170 (61) | 0 | 0.74 | 2 | **2** | 2 | 2 | 1 | 1 |
| e15-13f1 220119 open field | 131 (45) | 0 | 0.68 | 2 | **2** | 2 | 2 | 2 | 2 |
| e16-3m2 211211 open field | 74 (37) | 0 | 0.74 | 2 | **2** | 2 | 2 | 1 | 1 |
| e16-3m2 211212 open field | 55 (35) | 0 | 0.72 | 2 | 1 | 2 | 1 | 1 | 1 |
| e13-26m1 211124 open field | 55 (23) | 0 | 0.55 | 2 | 1 | 2 | 2 | 2 | 2 |
| e15-13f1 220117 open field | 42 (29) | 2 (1) | 0.45 | 1 | 1 | 1 | 1 | 1 | 1 |

(Recordings with fewer than 20 cells are in the JSON; they give 0 or 1 under every filter.)

![Link-split score per cell, by rate-map field count](../figures/embedding_dimension/link_scores_000552.png)

*Figure: the graded link-split score of every place cell in the recordings with at least 40 cells; orange: two or more fields on the rate map, blue: one; bars are medians. Spikes only; position is used only to colour the points. No dropout correction.*

**Reading.**

1. **The strict test is sound but nearly blind on these data.** It flags 0 cells in every recording with more than 55 cells, although 23–61 cells per recording have several fields on the rate map. In simulation it never flagged a single-field cell (check C8: 0 in 5 tracks; 0 in 10 more sessions in development) and caught merged units with far-apart fields, but with 6 two-field cells among 40 it caught about 1 in 6. On CA1, a third to two thirds of the place cells have several fields on the rate map (table), so the likely reason is the one seen in simulation: the two parts of a cell's link are bridged by other multi-field cells and by cells that meet both fields (not checked cell by cell on the data).
2. **The graded score carries a real but weak signal.** In the seven recordings with at least 54 cells the AUC is 0.68–0.78 (0.45–0.55 in the two smallest open-field recordings): cells with several fields on the rate map tend to score lower (figure), with heavy overlap.
3. **No drop level does the job of the position filter.** Dropping the lowest-scoring 50% of cells brings both 220118 track directions back to 1, as the position filter does; but the same rule turns the open field of 220118 and of 211211 from 2 into 1, where the position filter keeps 2. Dropping 20% keeps the open fields but leaves both tracks at 2. The open-field loss is power: removing half the cells removes the cycles too.

**Conclusion.** The position-based single-field filter stays. Lemma E7 shows what a spikes-only test can certify, and the score ranks cells in the right direction, but neither separates multi-field from single-field cells well enough to replace the filter on CA1. The rate-map count is itself a noisy reference (a ragged field can show two components), so part of the disagreement may be the reference's.

## Results (all place cells, no single-field filter)

| Session | Environment | Cells | Same bins | Held out |
|---|---|---|---|---|
| e15-13f1 220118 | open field | 170 | 3 | 2 |
| e15-13f1 220119 | open field | 131 | 3 | 2 |
| e16-3m2 211211 | open field | 74 | 3 | 2 |
| e13-26m1 211124 | open field | 55 | 3 | 2 |
| e16-3m2 211212 | open field | 55 | 2 | 2 |
| e15-13f1 220117 | open field | 42 | 2 | 1 |
| e16-3m2 211210 | open field | 16 | 2 | 1 |
| e15-13f1 220118 | linear track → / ← | 133 / 125 | 3 / 3 | 2 / 2 |
| e16-3m2 211212 | linear track → / ← | 54 / 42 | 2 / 2 | 1 / 1 |
| e16-3m2 211211 | linear track → / ← | 8 / 10 | 1 / 0 | 0 / 0 |

## Caveats

- The Poisson held-out tests assume independent bins; bins smoothed at 0.2 s are not (theory notes, Theorem 9). With W1's calibrated tests no session confirms a bound above 1 (Reading, item 0). Ways to gain power: confirm on the whole session with calibrated tests and a Bonferroni correction over all candidate witnesses (no split); pool witnesses across sessions; use episode-level face tests instead of thinning.
- A bound is a lower bound. "2 and no confirmed 3" fits a planar convex realization; it does not prove one.
- The single-field filter uses position. Everything else uses spikes only.
- Running time on the tracks is short (2–3.5 min per direction), so a 1 there is partly a power statement. The same cells' open-field bound of 2 in e15-13f1 220118 shows the method has power at that cell count.
