# Chapter 8. Case study: hippocampal place cells

*Sources: [results/place-cells.md](../../results/place-cells.md) (PR #1), [results/ca1-predictions.md](../../results/ca1-predictions.md) (W6; PRs #14, #22, #29, #35). Labels as in the [manuscript README](../README.md#status-labels). All numbers here are **[numerical, data]** or **[numerical, simulation]** as marked; the theory they test is in Chapters 2–5.*

*Worked examples: [`worked_examples.py`](worked_examples.py) `8`; they show how to read the numbers, and are not results.*

## 8.0 Definitions

- **Direction-run.** All laps of one session in one running direction; each is analysed separately, because place fields differ by direction.
- **Place cell (inclusion rule).** A putative pyramidal cell with rate-map peak at least 1 Hz and spatial information at least 0.5 bits/spike.
- **Ground-truth field and code.** Field: the spatial bins (5 cm) where the rate map is at least 30% of its peak. Truth code: the code of these fields over the track; its canonical form is the target.
- **Recall, strict recall, precision.** Recall is the share of truth relations implied by the inferred set; *strict* recall counts only implications by inferred relations that are themselves true; precision is the share of inferred relations true for the fields. (Example 8.B.)
- **Shift null.** Each cell's spikes are shifted circularly within laps by independent random offsets, which keeps each cell's firing statistics and destroys the relations between cells; the pipeline is rerun on 200 shifted copies, and the p-value is $(1+\#\{\text{null}\ge\text{observed}\})/(1+200)$.
- **Plug-in ceiling.** Theorem 2.2's rule applied to the observed ratios with unlimited data: a relation counts if its measured $\hat\kappa<r$, whatever the test's p-value. It extrapolates what more laps of the same kind could deliver ([results/ca1-predictions.md](../../results/ca1-predictions.md)).
- **Position model.** The prediction of each relation's $\kappa$ from the cells' measured firing probabilities at each position, assuming cells independent given position.
- **Traversal (W-track).** One run along a route of DANDI 001958's W-shaped track; the analogue of a lap.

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

**CA1 [numerical, data].** Recall beats the shift null in 8 of 10 direction-runs ($p\le0.015$, mostly at the floor 0.005); the two exceptions have 5 and 8 place cells.

> **Worked example 8.C (the floor 0.005).** With 200 shuffles the smallest attainable p-value is $(1+0)/(1+200)=0.0050$: "at the floor" means no shuffle reached the observed recall. A smaller p-value would need more shuffles, not more data. Precision 0.69–1.00 against a null of 0.39–0.65. Overall recall about a quarter; Type-1 recall 0.25–0.53, Type-2 poor.

## 8.3 The theory's predictions (first pass, Poisson test)

**More data helps Type 1 only.** Pooled over the four 1.6 m sessions: Type-1 recall 0.31 → 0.46 from 25% to 100% of laps (plug-in ceiling 0.63); Type-2 recall 0.17 flat (ceiling 0.22). ✔ Theorem 2.5.

**The barrier is sharp.** Of 477 single containments, only 5% have the containing cell's dropout below $r(1-p_j)$. Strict recall is 0.36 for those, 0.05 for the rest. ✔ Corollary 2.6. The median cell is silent in more than half of the 50 ms bins inside its field.

> **Worked example 8.A (why only 5% are below the barrier).** A typical containing field covers 20% of the track. If the cell is silent in half the bins inside it ($\delta_j=0.5$, the median above), then $p_j=0.5\times0.2=0.10$ and the barrier is $r(1-p_j)=0.3\times0.9=0.27$ (`barrier(0.1, 0.3)`). Dropout 0.5 is nearly twice that, so the containment is invisible to the plain test at any number of laps. Only cells with unusually reliable firing in their field (dropout below about a quarter) pass.

**The bit-flip model is right in kind, wrong in size.** It predicts 5% of disjointness relations certifiable; 63% are. False positives concentrate next to the field: P(active) 0.36 inside, 0.14 one 5 cm bin outside, 0.06 three bins out, 0.02 at 30–40 cm. Cells independent *given position* fit the pooled ratios (Type 1: 0.34 observed against 0.34; Type 2: 0.71 against 0.74).

![Predicted vs. observed κ](../../figures/ca1_kappa_predicted_vs_observed.png)

**Shared variability helps containment a little.** Observed Type-2 ratios are below the position model in every 1.6 m run (0.71 against 0.74 pooled), the direction Theorem 4.3 predicts; the effect has no confidence interval yet.

**Strict recall.** About half of the lenient recall came through spurious lower-degree relations (near-miss pairs whose fields touch in one 5 cm bin). Reports now use strict recall.

> **Worked example 8.B (lenient against strict recall).** Truth: $\{x_0x_2,\ x_1x_3\}$ (two disjoint pairs). Inferred: $\{x_0x_2,\ x_1\}$, where $x_1$ says "$U_1=\emptyset$", which is false. Every multiple of $x_1$ is implied by it, including $x_1x_3$, so *lenient* recall is 2/2 = 1.00. *Strict* recall uses only the true inferred relation $x_0x_2$ and is 1/2 = 0.50; precision is 1/2 = 0.50. A spurious low-degree relation buys recall it has not earned, which is what happened with near-miss pairs on CA1.

## 8.4 With calibrated tests and the dropout correction

- **Calibration (Chapter 3).** Accepted relations 5,761 → 115, precision 0.82 → 0.89, strict Type-1 recall 0.25 → 0.03. With exact conditional p-values: 227 relations, precision 0.88, strict Type-1 recall 0.04, still rising with laps. A Type-1 relation now needs about 15–30 expected violation episodes, and 30–50 laps per direction rarely supply them.

> **Worked example 8.D (laps, bins and episodes).** On a 1.6 m track at 0.4 m/s with 50 ms bins, one lap is $1.6/0.4/0.05=80$ bins. Proposition 2.4's 690 independent bins for two 10% fields would be $690/80=8.6$ laps. But one pass through a field is one episode, and a pair of fields offers at most a few chances per lap to show a violation; at 15–30 expected episodes, the requirement is measured in tens of laps per relation, which is the regime of the 30–50 laps recorded per direction.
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

## Exercises

1. With 1,000 shuffles, what is the smallest attainable p-value of the shift null?
2. Using Example 8.A, for which dropout is a 10% containing field exactly at the barrier?
3. In §8.5, Type-1 strict recall rises from 0.012 to 0.119 as traversals rise fourfold. Is this faster or slower than linear, and what does Chapter 3's episode rule suggest about why?

## Open

Re-run the plug-in extrapolation with episodes as the sample size; certified threshold intervals with W3's relative band; a version of Theorem 2.5 with false-positive rates measured on the other cell's field (the boundary layer); an interval for the shared-variability effect.
