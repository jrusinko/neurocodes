# Do taste fields form intervals along a mixture or a concentration series? (W10 analysis A, DANDI 002009)

*Workstream W10, 8 December 2026. Test of S2 of [theory/perceptual-space.md](theory/perceptual-space.md) (Section 4) along the two known axes of DANDI 002009. Runs `20261208T121437Z-w10-axis-mixture-002009` and `20261208T121439Z-w10-axis-sucrose-002009` (records in `research/runs/`), summary numbers in [results/perceptual_axis_002009.json](results/perceptual_axis_002009.json). Script: `examples/perceptual_axis_002009.py` (the analysis is pre-registered in its docstring); figure and summary JSON: `examples/perceptual_axis_figure.py`.*

## Summary

**Plain-language version.** If tastes sit on a continuous map and a 65:35 sucrose–salt mixture lies between a 90:10 and a 35:65 mixture, then a neuron that responds to both of those should also respond to the 65:35 mixture. A neuron that responds at both ends of a series but skips a middle step has a *hole*. We counted holes in 20 mixture sessions and 16 sucrose-concentration sessions. There are fewer holes than random response patterns would give, but far more than zero, and the delivered order is not the order that fits the responses best: in both series, swapping two neighbouring stimuli fits slightly better. Neurons tuned to a middle step only (*peaks*) or skipping a middle step in their graded response (*dips*) are rare, and almost all come from one to three sessions. So these data neither show taste behaving like a line along these axes nor rule it out. With 4 stimuli and 24 trials per stimulus, the single-trial detection noise is too large for the hole count alone to decide. The next step is to separate real holes from detection noise.

**Relation to W7.** The W7 thread ran an overlapping interval count on the same sessions overnight ([results-taste.md](results-taste.md) §8, run `20261208T012228Z-w7-taste-graded-axis`), split by stimulation condition and epoch. Where the two pipelines do the same thing they agree exactly: control trials, late window, mixture series, 1,385 responsive neurons, 287 holes against 287.5 expected, in both. W7's column-permutation test keeps the dependence between neurons and is the better test of whether the delivered order is special; it finds the mixture order special in LC-stimulation trials only. This page adds the all-trials pooling, the graded peak and dip test, the interior-only comparison with its null, and mouse-level intervals. It does not replace W7's order conclusions.

| Claim | Status |
|---|---|
| Mixture series (20 sessions, 1,973 responsive neurons): 311 holes in the delivered order against 358.5 expected under the same-sizes null, exact pooled p (fewer) = 0.00022; with control trials only, 287 against 287.5, p = 0.5 | numerical (this dataset, this pipeline) |
| Sucrose series (16 sessions, 1,540 responsive neurons): 196 holes against 261.0 expected, p (fewer) = 6.9 × 10⁻⁹; control trials only, 241 against 272.0, p = 0.0044 | numerical |
| The delivered order ranks 2nd of 12 in both series when the holes are pooled. Best: 65:35 – 90:10 – 35:65 – 10:90 (237 against 311) and 500 – 250 – 50 – 100 mM (174 against 196) | numerical; exploratory (the order search is not a pre-specified test) |
| Holes per responsive neuron, 95% mouse-level bootstrap: mixture 0.158 (0.111, 0.213), sucrose 0.127 (0.084, 0.168); the excess over the same-sizes null has intervals that include 0 in both | numerical |
| Interior-only fields (no response at either end) are slightly *fewer* than the same-sizes null: mixture 273 against 302.7 (p = 0.012), sucrose 184 against 217.2 (p = 0.0015) | numerical |
| Graded peaks: mixture 0, sucrose 17 (all from one session). Graded dips: mixture 22 (all from one session), sucrose 49 (from three sessions, 30 + 18 + 1). Each is above its label-shuffle null at the smallest p reachable with 100 shuffles (0.0099), but the mouse-level intervals of the per-neuron rate include 0 | numerical; the session concentration is descriptive |
| Taste is a 1-dimensional map along these axes, or is not | **not claimed** |

## Definitions

- **Series and positions.** The four stimuli of a session type in their delivered order, positions 0–3. Mixture: sucrose:NaCl 90:10, 65:35, 35:65, 10:90. Sucrose: 500, 250, 100, 50 mM. *Ends* = positions 0 and 3; *interior* = 1 and 2.
- **Trial response.** Mean calcium activity (CNMF-E, ΔF/noise) in the calcium-late window 1.0–2.5 s after delivery minus the mean in the baseline −3 to −1 s, as in W7 and analysis B.
- **Field** of a neuron: the set of positions where it responds. A response is a discovery of the one-sided sign-flip test of "mean trial response > 0" at false discovery rate 0.05 (Benjamini–Hochberg over neurons × 4 positions), with a positive mean. *Primary:* all 24 trials per stimulus (LC stimulation is on 12 of every stimulus's trials, so it is balanced across positions). *Robustness:* the 12 control trials only. A neuron is *responsive* if its field is nonempty.
- **Interval and hole.** A field is an *interval* of an order if its positions are consecutive in that order. A *hole* is a responsive neuron whose field is not an interval of the delivered order, e.g. {0, 2}, {0, 3} or {0, 1, 3}.
- **Same-sizes null (P4b of W7).** Each field is replaced by a uniformly random set of positions of the same size, independently across neurons. A size-*k* field is a non-interval with probability q_k = 1 − (5 − k)/C(4, k): q₂ = 1/2, q₃ = 1/2, q₁ = q₄ = 0. The hole count is then a sum of independent Bernoulli(q_k), and its exact distribution (Poisson–binomial) gives the p-values.
- **Order rank.** For each of the 12 orders of four positions (up to reversal), the number of non-interval fields; the rank of the delivered order is 1 + the number of orders with strictly fewer.
- **Interior-only field.** A nonempty field inside {1, 2}. Under the same-sizes null its probability is C(2, k)/C(4, k) for size *k* (1/2, 1/6, 0, 0).
- **Peak and dip (graded responses).** For an interior position *m*, a responsive neuron has a *peak* at *m* if its mean response at *m* exceeds its mean at both ends. The test is an intersection–union test: p = max of the two one-sided permutation p-values (*m* versus position 0, *m* versus position 3), with stimulus labels permuted within stimulation condition (1,000 permutations), and BH 0.05 over neurons × 2 interior positions. A *dip* is the mirror case (below both ends), tested only for neurons responsive at both ends.
- **Label-shuffle null for peaks and dips.** Stimulus labels shuffled across the four positions within each stimulation condition, and the whole pipeline rerun, including field detection (100 shuffles for all trials, 50 for control trials).
- **Bootstraps.** Session bootstrap: resample sessions. Mouse-level bootstrap: resample mice, keep all of each mouse's sessions. Both use 5,000 draws and percentile intervals of pooled per-neuron rates.

## Worked example: holes, intervals and the null

Take one session of the sucrose series with five responsive neurons and fields

| Neuron | 500 mM (0) | 250 mM (1) | 100 mM (2) | 50 mM (3) | Field | Interval of 0–1–2–3? |
|---|---|---|---|---|---|---|
| a | ✓ | ✓ | | | {0, 1} | yes (an *up-set*: contains the highest concentration) |
| b | | ✓ | ✓ | | {1, 2} | yes (interior-only: tuned to middle concentrations) |
| c | ✓ | | | ✓ | {0, 3} | **no: a hole at 1 and 2** |
| d | ✓ | ✓ | ✓ | ✓ | all | yes |
| e | | | ✓ | | {2} | yes (interior-only) |

S2 says that if the fields are convex sets in a map and each concentration lies between its neighbours, *c* cannot happen. Under the same-sizes null, *a*, *b* and *c* (size 2) are holes with probability 1/2 each, and *d* and *e* never are, so the expected count is 1.5 and P(holes ≤ 1) = P(at most one of three fair coins) = 1/2. Observing one hole is therefore not evidence either way in a single session; the pooled test adds such Bernoulli variables over about 1,500 neurons. Neurons *b* and *e* are the interesting ones for "intensity as a map coordinate": under a single monotone gain channel every field would contain an end of the series (an up-set {0}, {0, 1}, {0, 1, 2} or a down-set {3}, {2, 3}, {1, 2, 3}). In the data, interior-only fields occur at about the rate random sets would give (slightly less), and most of them are not confirmed by the graded peak test.

## Data and method

- **Data.** DANDI 002009, all 20 phasic-mixture sessions (12 mice, 3,995 neurons) and all 16 phasic-sucrose sessions (8 mice, 3,147 neurons). All of these are from ChrimsonR mice (there are no tdTomato light-only controls in these session types, so the pre-registered ChrimsonR/tdTomato split is empty). Miniscope calcium imaging of gustatory cortex; 4 stimuli × 24 trials (12 with LC stimulation). Neuron ids are per session, so neurons cannot be matched to the four-taste sessions.
- **Not known from the files.** Whether the mixtures keep total molarity fixed, and the acquisition order of trials (the files store trials in analysis order). A slow drift could produce a hole or a dip if the stimuli were given in blocks; this cannot be checked here.
- **Where it ran.** Cloud container, clean tree at commit `f4be84e`, seed 20261207, `--perm 1000 --shuffles 100`. The docstring's default of 200 shuffles was lowered to 100 before the run, for time. The mixture run took 492 s and the sucrose run 452 s (run records). An earlier launch on 7 December was cut off by the container stopping and left no record.

## Results

![Non-interval fields for every order of the four stimuli](figures/perceptual/axis_002009.png)

*Each bar is one order of the four stimuli (one of each order/reverse pair). Its height is the number of responsive neurons, pooled over sessions, whose field is not an interval of that order. Blue: the delivered order. Dashed: the expected count if fields were random sets of the same sizes. All trials.*

### 1. Holes along the delivered order

| Series | Trials | Responsive | Holes | Expected (null) | p (fewer) | Holes / responsive (mouse-level 95%) | Rank of delivered order |
|---|---|---|---|---|---|---|---|
| Mixture | all | 1,973 | 311 | 358.5 | 0.00022 | 0.158 (0.111, 0.213) | 2 of 12 |
| Mixture | control | 1,385 | 287 | 287.5 | 0.5 | 0.207 (0.161, 0.267) | 6 of 12 |
| Sucrose | all | 1,540 | 196 | 261.0 | 6.9 × 10⁻⁹ | 0.127 (0.084, 0.168) | 2 of 12 |
| Sucrose | control | 1,287 | 241 | 272.0 | 0.0044 | 0.187 (0.106, 0.270) | 3 of 12 |

Excess holes per responsive neuron over the null, mouse-level 95%: mixture −0.024 (−0.066, 0.022); sucrose −0.042 (−0.100, 0.011). The exact pooled p treats neurons as independent; the bootstrap intervals, which allow for differences between sessions and mice, include 0.

Per session, the delivered order has the fewest holes in 4 of 20 mixture sessions and 7 of 16 sucrose sessions (all trials). In 12 of 20 mixture sessions and 10 of 16 sucrose sessions, *some* order fits better than random sets would (best-order null p < 0.05, 500 simulations).

### 2. Field types

| Series | Size 1 / 2 / 3 / 4 | Interior-only (expected) | p (fewer) | Up-sets | Down-sets |
|---|---|---|---|---|---|
| Mixture, all trials | 490 / 346 / 371 / 766 | 273 (302.7) | 0.012 | 222 | 401 |
| Sucrose, all trials | 351 / 250 / 272 / 667 | 184 (217.2) | 0.0015 | 271 | 222 |

Here an up-set is a field {3}, {2, 3} or {1, 2, 3} and a down-set {0}, {0, 1} or {0, 1, 2}, by position. For the mixture, position 0 is the sucrose-rich end, so the 401 down-sets favour sucrose-rich mixtures. For sucrose, position 0 is 500 mM, so the 222 down-sets contain the highest concentration. The most common field contains all four stimuli (766 and 667). Mean fraction of neurons responding at positions 0–3: mixture 0.369, 0.320, 0.360, 0.309; sucrose 0.315, 0.342, 0.350, 0.342.

### 3. Graded peaks and dips

| Series | Trials | Peaks (shuffle mean; p) | Dips (shuffle mean; p) | Where |
|---|---|---|---|---|
| Mixture | all | 0 (0.03; 1.0) | 22 (0.12; 0.0099) | all 22 dips in `sub-LCGC005_ses-20250814` |
| Mixture | control | 1 (0.10; 0.078) | 0 (0.32; 1.0) | |
| Sucrose | all | 17 (0.04; 0.0099) | 49 (0.09; 0.0099) | peaks all in `sub-LCGC012_ses-20251219`; dips 30 in `sub-LCGC008_ses-20251023`, 18 in `sub-LCGC009_ses-20251023`, 1 in `sub-LCGC012` |
| Sucrose | control | 11 (0.16; 0.0196) | 17 (0.36; 0.0196) | |

p = 0.0099 (all trials) and 0.0196 (control trials) are the smallest values reachable with 100 and 50 shuffles. Mouse-level 95% intervals of the per-neuron rate: sucrose peaks 0.011 (0.000, 0.042), sucrose dips 0.032 (0.000, 0.065), mixture dips 0.011 (0.000, 0.042). The sessions with dips are also the sessions with the most holes for their size (38 against 26.0 expected in `LCGC005`; 45 against 29.5 and 38 against 23.0 in `LCGC008` and `LCGC009`). That looks like a session-level property (drift, imaging or behaviour), not a property of the population.

## What this does and does not show

- **Shown (numerical, finite).** With these windows, thresholds and trial counts, fields along both axes are intervals of the delivered order somewhat more often than random sets would be (strongly for sucrose; for the mixture only when all 24 trials are used), but about 13–21% of responsive neurons still have a hole, and a neighbouring swap of the order fits better. Interior-tuned neurons are not more common than chance. Graded dips and peaks exist but are concentrated in a few sessions.
- **Not shown.** That the holes are real. With about 0.5 single-trial dropout (W7) and 24 trials, a convex field can easily be measured with a gap, so S2's "no holes" prediction cannot be tested by counting detected fields alone. Nor that the delivered order is wrong: the best-order search is exploratory, and the differences between the top orders are small next to the session-to-session spread.
- **For the map reading.** The test is weak rather than negative: the data do not contradict convex fields along the axes once detection noise is allowed for, and they do not single out a map either. In the table of Section 4 of the note, the observed pattern (few interior-only fields, most fields touching an end) is the one listed for monotone channels, but with this much detection noise it cannot be told apart from the map case.
- **Caveats.** Neurons within a session are not independent, so the exact pooled p-values overstate the evidence; the bootstrap intervals are the better summary. The acquisition order is unknown (drift). The sucrose series runs from high to low concentration, so "interior" means 250 and 100 mM.

## Next steps (proposals)

1. **Holes under a noise model.** Cross-fitted fields (define fields on half the trials, test intervals on the other half, as W2 does for containments) or a W2-style dropout correction, so that "holes beyond detection noise" can be counted. This is the test S2 actually needs.
2. **Session-level checks** for `LCGC005`, `LCGC008`, `LCGC009` (dips) and `LCGC012` (peaks): response time courses and baseline stability, to see whether the graded violations are drift or real tuning.
3. **Mixture and four-taste sessions together.** For the 8 mice with all three session types, compare the population geometry (not the neurons) of the mixture series with the NaCl–sucrose edge of the four-taste sessions.
4. **Order recovery as an estimate.** Treat the order as unknown and report the posterior over the 12 orders under a dropout model; the 65:35 – 90:10 swap may be a real non-monotonicity of mixture perception or noise.

## Reproduce

```
python -c "from neurocodes.data.taste import taste_assets; import urllib.request as u, os; \
[u.urlretrieve(a.url, d + '/' + a.path.split('/')[-1]) for k, d in (('mixture', 'cache/taste002009_mix'), \
('sucrose', 'cache/taste002009_suc')) if os.makedirs(d, exist_ok=True) is None for a in taste_assets(k)]"
python scripts/run.py start --name w10-axis-mixture-002009 --seed 20261207 --outputs "results/w10/axis_mixture_002009.json" -- \
  python examples/perceptual_axis_002009.py cache/taste002009_mix mixture results/w10/axis_mixture_002009.json --perm 1000 --shuffles 100
python scripts/run.py start --name w10-axis-sucrose-002009 --seed 20261207 --outputs "results/w10/axis_sucrose_002009.json" -- \
  python examples/perceptual_axis_002009.py cache/taste002009_suc sucrose results/w10/axis_sucrose_002009.json --perm 1000 --shuffles 100
python examples/perceptual_axis_figure.py results/w10/axis_mixture_002009.json results/w10/axis_sucrose_002009.json \
  results/w10/gain_corrected_002009.json docs/figures/perceptual docs/results
```
