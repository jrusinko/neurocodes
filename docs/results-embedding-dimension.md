# Embedding dimension of CA1 place-cell codes: open field vs linear track

*W8, December 2026. Theory: [theory/embedding-dimension.md](theory/embedding-dimension.md). To reproduce: `python examples/embedding_dimension_dandi_000552.py` (add `--all-cells` for the second table). Raw output: `results/embedding_dimension_000552_*.json`.*

## Question

If place fields are convex regions of the environment, the co-activity complex of the cells is their nerve, and its homology bounds the dimension of the environment from below (Helly, Leray). Can that bound be read from **spikes alone, without position**, and does it say 2 for an open field and 1 for a linear track?

## Method

- **Data.** DANDI 000552 (Huszár et al. 2022): silicon-probe CA1 recordings in mice. The 7 behaviour+ecephys sessions with an open field (3 mice); 3 of them also have a linear track in the same recording, so the same cells can be compared across a 2-D and a 1-D environment.
- **Code.** Running periods only (speed above 5% of the arena's extent per second; tracks split by running direction). 50 ms bins, Gaussian smoothing σ = 0.2 s, a cell is active at ≥ 30% of its peak rate, as in the place-cell pipeline. Place cells are selected from spikes + position (spatial information ≥ 0.5 bits/spike, peak ≥ 1 Hz). **Single-field filter:** only cells whose place field (≥ 30% of peak on the rate map) has one connected component, since a cell with two fields is not a convex receptive field and can close a cycle even on a line.
- **Bound.** `dimension_lower_bound`: the co-activity complex is estimated with the facet-baseline ratio ν̂ (Theorem E1 proves it consistent), and the bound is the largest *witness*: an empty triangle or chordless cycle (dimension ≥ 2), an empty tetrahedron or octahedron (≥ 3). Thresholds r ∈ {0.1, 0.2, 0.3, 0.5}; "consensus" is the value reached by at least half of them.
- **Held-out confirmation.** Witnesses are searched on alternating 30 s blocks and the 20 strongest at each level are re-tested on the other blocks, Bonferroni-corrected within the level. "Same bins" means search and report on the same data.

## Results (single-field cells)

| Session | Environment | Cells (of place cells) | Running min | Same bins | **Held out** |
|---|---|---|---|---|---|
| e15-13f1 220118 | open field | 109 (170) | 23.6 | 3 | **2** |
| e15-13f1 220119 | open field | 86 (131) | 16.4 | 3 | **2** |
| e16-3m2 211211 | open field | 37 (74) | 12.3 | 2 | **2** |
| e13-26m1 211124 | open field | 32 (55) | 16.3 | 2 | 1 |
| e16-3m2 211212 | open field | 20 (55) | 11.1 | 2 | 1 |
| e15-13f1 220117 | open field | 13 (42) | 19.9 | 1 | 1 |
| e16-3m2 211210 | open field | 1 (16) | 19.7 | 0 | 0 |
| e15-13f1 220118 | linear track, → | 82 (133) | 3.2 | 2 | **1** |
| e15-13f1 220118 | linear track, ← | 84 (125) | 3.4 | 3 | **1** |
| e16-3m2 211212 | linear track, → | 29 (54) | 2.0 | 2 | **1** |
| e16-3m2 211212 | linear track, ← | 23 (42) | 1.9 | 2 | **1** |
| e16-3m2 211211 | linear track, → / ← | 2, 4 | 2.5 | 0 | 0 |

**Reading.**

1. **Open field: dimension 2 recovered** in every session with at least 37 single-field cells (3 of 3), by chordless cycles of 4–6 cells confirmed on held-out data, e.g. cells 4–146–158–101 in e16-3m2 211211 at every threshold. Sessions with 13–32 cells give 1: too few cells for a confirmed cycle (in 211124 one threshold out of four confirms 2).
2. **Linear track: 1 in every direction with enough cells**, including the 82–84 cells of e15-13f1 220118, the same recording that gives 2 in the open field. No empty triangle or chordless cycle survives held-out testing on a track.
3. **Same-bin bounds overshoot.** Searched and reported on the same bins, the open field gives 3 (empty tetrahedra) and the tracks 2–3. Held-out testing removes all of these except one empty tetrahedron in 220118 at r = 0.1 (the consensus over thresholds is still 2). This matches W4's experience with local obstructions.
4. **Multi-field cells matter.** Without the single-field filter (all place cells, second table), the held-out bound on the e15-13f1 220118 track is 2 in both directions, from empty triangles and cycles. Cells with two fields on a track are expected (theory note §8), and they are exactly the cells the convex model excludes.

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

- The held-out tests assume independent bins; bins smoothed at 0.2 s are not (theory notes, Theorem 9). The 30 s blocks with 1 s gaps make the two halves nearly independent of each other, but the per-set Poisson tests within the holdout are still anti-conservative. W1's calibrated tests should replace them.
- A bound is a lower bound. "2 and no confirmed 3" fits a planar convex realization; it does not prove one.
- The single-field filter uses position. Everything else uses spikes only.
- Running time on the tracks is short (2–3.5 min per direction), so a 1 there is partly a power statement. The same cells' open-field bound of 2 in e15-13f1 220118 shows the method has power at that cell count.
