# Chapter 8. Case study: hippocampal place cells

*Sources: [results-place-cells.md](../../results-place-cells.md) (PR #1), [results-ca1-predictions.md](../../results-ca1-predictions.md) (W6; PRs #14, #22, #29, #35). Labels as in the [manuscript README](../README.md#status-labels). All numbers here are **[numerical, data]** or **[numerical, simulation]** as marked; the theory they test is in Chapters 2–5.*

Place cells are the one case where the receptive fields can be measured directly, so every prediction of the theory can be checked.

## 8.1 Design

- **Data.** DANDI 000044: silicon-probe CA1 recordings of rats running laps on a *novel* linear track (Buzsáki lab; also CRCNS hc-11). Pyramidal cells with a place field, peak at least 1 Hz and at least 0.5 bits/spike. Each running direction separately. Ten direction-runs have linearised laps.
- **Ground truth.** Each cell's place field (rate at least 30% of its rate-map peak) and the canonical form of the field cover.
- **From spikes alone.** 50 ms bins inside laps, Gaussian smoothing 0.2 s, active at ≥ 30% of the cell's peak; the statistical canonical form up to degree 3.
- **Scores.** Recall (share of true relations implied by the inferred ones), strict recall (counting only inferences that are themselves true), precision.
- **Null.** Independent circular shifts of each cell's spikes within laps, 200 shuffles.

![Place fields and pairwise relations, rat Buddy, outbound laps](../../figures/buddy_out_fields.png)

## 8.2 First result: structure from spikes is real

**Simulation [numerical, simulation].** 12 cells, 1.6 m track, 20 laps per direction: about 90% recall at out-of-field noise up to 0.5 Hz (0.89–0.92), falling to 0.36 at 2 Hz. The 2022 method (exact canonical form) has recall 0.00 from 0.25 Hz on.

**CA1 [numerical, data].** Recall beats the shift null in 8 of 10 direction-runs ($p\le0.015$, mostly at the floor 0.005); the two exceptions have 5 and 8 place cells. Precision 0.69–1.00 against a null of 0.39–0.65. Overall recall about a quarter; Type-1 recall 0.25–0.53, Type-2 poor.

## 8.3 The theory's predictions (first pass, Poisson test)

**More data helps Type 1 only.** Pooled over the four 1.6 m sessions: Type-1 recall 0.31 → 0.46 from 25% to 100% of laps (plug-in ceiling 0.63); Type-2 recall 0.17 flat (ceiling 0.22). ✔ Theorem 2.5.

**The barrier is sharp.** Of 477 single containments, only 5% have the containing cell's dropout below $r(1-p_j)$. Strict recall is 0.36 for those, 0.05 for the rest. ✔ Corollary 2.6. The median cell is silent in more than half of the 50 ms bins inside its field.

**The bit-flip model is right in kind, wrong in size.** It predicts 5% of disjointness relations certifiable; 63% are. False positives concentrate next to the field: P(active) 0.36 inside, 0.14 one 5 cm bin outside, 0.06 three bins out, 0.02 at 30–40 cm. Cells independent *given position* fit the pooled ratios (Type 1: 0.34 observed against 0.34; Type 2: 0.71 against 0.74).

![Predicted vs. observed κ](../../figures/ca1_kappa_predicted_vs_observed.png)

**Shared variability helps containment a little.** Observed Type-2 ratios are below the position model in every 1.6 m run (0.71 against 0.74 pooled), the direction Theorem 4.3 predicts; the effect has no confidence interval yet.

**Strict recall.** About half of the lenient recall came through spurious lower-degree relations (near-miss pairs whose fields touch in one 5 cm bin). Reports now use strict recall.

## 8.4 With calibrated tests and the dropout correction

- **Calibration (Chapter 3).** Accepted relations 5,761 → 115, precision 0.82 → 0.89, strict Type-1 recall 0.25 → 0.03. With exact conditional p-values: 227 relations, precision 0.88, strict Type-1 recall 0.04, still rising with laps. A Type-1 relation now needs about 15–30 expected violation episodes, and 30–50 laps per direction rarely supply them.
- **Dropout correction (Chapter 4).** Pairwise containment recall 0.14 → 0.45 as laps go from 25% to 100% (precision 0.47; base rate 8%), while the plain test stays at 0.03–0.07. The barrier becomes a sample-size problem.

![Recall vs. laps, calibrated test and dropout-aware containment](../../figures/ca1_recall_vs_laps_calibrated.png)

## 8.5 More laps of the same cells (DANDI 001958)

000044 cannot pool laps across sessions (each is a different animal). DANDI 001958 (Lee et al., CC-BY-4.0) records rats on a W-track over 4–7 run epochs a day, with CA1 units sorted over the whole day. Each route plays the role of a running direction, with 102–189 traversals.

| share of traversals | 25% (26–47) | 50% | 75% | 100% (102–189) |
|---|---|---|---|---|
| Type 1, calibrated test, strict recall | 0.012 | 0.049 | 0.089 | **0.119** |
| Type 2, plain Poisson test | 0.099 | 0.107 | 0.108 | 0.108 |
| W2 containment recall (precision) | 0.29 (0.38) | 0.34 (0.39) | 0.36 (0.41) | 0.36 (0.40) |

Pooled over 4 rats × 4 routes, 636 cells. Calibrated Type-1 recall rises tenfold and rises in every one of the 16 runs **[numerical, data]**. Caveat: epochs differ in visual condition (light, dark, stimulation).

## 8.6 Without a fixed threshold

Using the rate maps' critical thresholds (Chapter 5): AUC 0.86 for calibrated disjointness, 0.84 for containment; 79% of W2's containments hold at some map threshold (base rate 26%); containment precision rises from 0.47 to 0.79 once the fixed threshold is dropped. The lap-bootstrap band is 0.5–1.0, so nothing is certified by margin **[numerical, data]**. Bringing the maps to the spike time scale (Chapter 5) does not close the gap between spike and map thresholds: with a robust field-crossing time the correction is large and makes agreement worse (Spearman 0.53 → 0.31). Spike timing alone, through W3's pass model, recovers the maps' critical thresholds to a median error of 0.12–0.14 **[numerical, data]**.

## 8.7 Convexity and dimension

See Chapter 6 (all 87 local obstructions inconclusive; per-bin dropout too high) and Chapter 7 (track order recovered from spikes in 3 runs; the track redrawn from spikes alone to a median 8–9 cm in Achilles, §7.4a; dimension 1 on tracks and 2 in the open field under Poisson held-out tests).

## 8.8 What the case study says

1. Disjointness relations recovered from spikes are trustworthy, and their number grows with laps as predicted.
2. Containment needs the dropout correction; with it, it grows with laps too.
3. The binding constraint is the number of independent violation episodes, which is why recordings of the same cells over many laps matter more than better tests.
4. CA1 at 50 ms is too unreliable per bin for convexity certificates.

## Open

Re-run the plug-in extrapolation with episodes as the sample size; certified threshold intervals with W3's relative band; a version of Theorem 2.5 with false-positive rates measured on the other cell's field (the boundary layer); an interval for the shared-variability effect.
