# Are the holes along a mixture or concentration series real, or missed detections? (W10 analysis A2, DANDI 002009)

*Workstream W10, 9 December 2026. Follow-up to [perceptual-axis.md](perceptual-axis.md) (analysis A), which tests S2 of [theory/perceptual-space.md](../theory/perceptual-space.md). Runs `20261209T030344Z-w10-holdout-holes-mixture-002009` and `20261209T030512Z-w10-holdout-holes-sucrose-002009` (records in `research/runs/`), summary in [perceptual_holdout_holes_002009.json](perceptual_holdout_holes_002009.json). Script: `examples/perceptual_holdout_holes_002009.py` (pre-registered in its docstring); figure: `examples/perceptual_holdout_figure.py`.*

## Summary

**Plain-language version.** Analysis A found many neurons that respond at both ends of a series but seem to skip a middle step: a *hole*. With only 12 trials per condition, a neuron can be missed at a step where it really does respond. So we split each session's trials in half, found the holes using one half, and asked what the "skipped" step does on the other half. If the holes are missed detections, the skipped step should respond as strongly as the rest of the neuron's field. If the holes are real, it should stay as quiet as steps outside the field. For sucrose concentration, the skipped step behaves mostly like part of the field: about 72% of the way from "outside" to "inside". So most of those holes are missed detections, which is what a continuous map with convex fields predicts. For the sucrose–salt mixtures, the answer is about 60%, and the uncertainty is too wide to decide. In both series the skipped steps respond a little less than the detected ones, so a minority of holes may be real, especially in fields of two stimuli with a gap between them.

| Claim | Status |
|---|---|
| Sucrose series (16 sessions, 8 mice): gap fill fraction F = 0.720, mouse-level 95% (0.568, 0.903). By the pre-registered reading, holes are mostly missed detections | numerical (this dataset, this pipeline) |
| Mixture series (20 sessions, 12 mice): F = 0.605, mouse-level 95% (0.342, 0.857). Undecided by the pre-registered reading | numerical |
| Holes in two-stimulus fields ({0,2}, {1,3}, {0,3}) are filled less than holes in three-stimulus fields: mixture 0.433 against 0.905, sucrose 0.581 against 0.826 | numerical; secondary, not corrected for multiplicity |
| With 6 trials per condition, field detection is weak. About half of the positions *outside* a detected field respond on the other half of the trials (sign-flip p < 0.05: 0.50 mixture, 0.43 sucrose) | numerical; this is what makes the raw hole counts of analysis A uninformative |
| Taste fields are convex along these axes | **not claimed** (S2 is not proved by data; see below) |

## Definitions

- **Trial response, series, positions, field, BH-FDR.** As in [perceptual-axis.md](perceptual-axis.md): calcium-late window 1.0–2.5 s minus baseline −3 to −1 s; positions 0–3 in the delivered order (mixture 90:10, 65:35, 35:65, 10:90 sucrose:NaCl; sucrose 500, 250, 100, 50 mM).
- **Split.** Within each stimulus × stimulation-condition cell (12 trials), 6 trials go to half A and 6 to half B at random. Each of 50 random splits is used in both directions: A defines fields and B tests them, then the reverse.
- **Defining-half field.** One-sided exact sign-flip test of "mean response > 0" on that half's 12 trials of each stimulus, BH-FDR 0.05 over neurons × 4 positions, positive mean.
- **Categories of (neuron, position) pairs**, all from the defining half:
  - *GAP*: a position strictly between the lowest and highest positions of a field that is not an interval. This is the hole.
  - *MEMBER*: a position in the field of a neuron that has a hole.
  - *OUT*: a position outside the span of the field, over all responsive neurons.
- **Held-out effect size.** The neuron's mean response on the testing half's trials of that position, divided by the SD of its responses over all testing-half trials. Per session, the category means g (GAP), m (MEMBER) and o (OUT) are averaged over splits and directions.
- **Gap fill fraction.** F = (ḡ − ō)/(m̄ − ō), where the bars are means over sessions. F = 1 means a hole responds on new trials like the rest of the field (a missed detection). F = 0 means it stays silent like a position outside the field (a real hole).
- **Pre-registered reading.** If the mouse-level 95% interval is above 0.5 and excludes 0, holes are mostly missed detections. If it is below 0.5 and excludes 1, holes are mostly real. Otherwise the result is undecided.

## Worked example

One sucrose-series neuron, half A: it responds at 500 mM (position 0) and 100 mM (position 2), but not at 250 mM (1) or 50 mM (3). Its field {0, 2} is not an interval, so position 1 is a GAP, positions 0 and 2 are MEMBERs, and position 3 is OUT. On half B its mean responses, divided by its SD, are 0.9 (500 mM), 0.6 (250 mM), 0.8 (100 mM) and 0.3 (50 mM). Then g = 0.6, m = (0.9 + 0.8)/2 = 0.85 and o = 0.3, so for this neuron (g − o)/(m − o) = 0.3/0.55 ≈ 0.55. The 250 mM step responds on new trials, about halfway between the neuron's field and the outside. The statistic on this page does the same with category means pooled over all hole neurons and sessions, which avoids dividing by a small m − o for one neuron.

Why the held-out half is needed: on the defining half, a GAP is selected for *not* passing the test and a MEMBER for passing it. Measured on the same trials, GAP would look silent and MEMBER strong by construction, even when both lie inside the true field. On independent trials that selection effect is gone.

## Results

![Held-out responses of field members, holes and outside positions](../figures/perceptual/holdout_holes_002009.png)

*Bars: mean held-out effect size of each category, averaged over sessions, 50 splits and both directions. Blue: detected field members of hole neurons. Orange: the holes. Grey: positions outside the field (all responsive neurons). F is in each panel title, with its 95% mouse-level interval.*

| Series | Sessions (mice) | Member m̄ | Hole ḡ | Outside ō | F | Mouse-level 95% | Session-level 95% | SD of F over splits |
|---|---|---|---|---|---|---|---|---|
| Mixture | 20 (12) | 0.784 | 0.667 | 0.488 | **0.605** | (0.342, 0.857) | (0.382, 0.814) | 0.113 |
| Sucrose | 16 (8) | 0.800 | 0.693 | 0.418 | **0.720** | (0.568, 0.903) | (0.524, 0.943) | 0.089 |

The sucrose F and its intervals use 15 sessions; in one session no hole was found on any half. Per half, a mean of 283 GAP, 592 MEMBER and 2,094 OUT pairs were found (mixture), and 265, 587 and 1,604 (sucrose). The mean number of responsive neurons per half, summed over sessions, is 1,384 (mixture) and 1,244 (sucrose).

**Fraction of pairs responding on the held-out half** (sign-flip p < 0.05, 6 trials per condition):

| Series | Member | Hole | Outside |
|---|---|---|---|
| Mixture | 0.773 | 0.680 | 0.501 |
| Sucrose | 0.788 | 0.709 | 0.434 |

**Robustness** (F, mouse-level 95%):

| Variant | Mixture | Sucrose |
|---|---|---|
| Holes in two-stimulus fields only | 0.433 (0.230, 0.619) | 0.581 (0.441, 0.739) |
| Holes in three-stimulus fields only | 0.905 (0.553, 1.217) | 0.826 (0.628, 1.100) |
| Members adjacent to the hole only | 0.642 (0.356, 0.939) | 0.775 (0.610, 0.960) |

## What this does and does not show

- **Shown (numerical, finite).** Along the sucrose-concentration axis, most holes detected with half the trials fill in on the other half. The raw hole counts of analysis A therefore mostly reflect weak detection, not gaps in the fields. Along the mixture axis the same direction holds, but the interval is too wide to decide.
- **Detection is weak.** Half of the "outside" positions respond on held-out trials. With 12 trials per stimulus, a field measured by thresholding misses much of a neuron's real tuning. This is the W2 dropout problem in another form. Fields from the full 24 trials (analysis A) miss less, but not little.
- **Not shown.** That fields are convex (S2 holds). F < 1 in both series, so holes respond less than the rest of the field. That fits a minority of real holes. It also fits the caveat stated in advance: graded tuning, where a middle stimulus evokes a smaller but nonzero response (a field that is convex but not flat). Binary holes cannot separate these two readings. Two-stimulus fields with a gap, such as {0, 2}, are the best candidates for real holes, mostly in the mixture series.
- **Caveats.** Neurons within a session are not independent; the bootstrap resamples sessions and mice, not neurons. The split-to-split SD (about 0.1) is smaller than the mouse-level interval, so the uncertainty comes from differences between mice, not from the choice of split. The acquisition order of trials is unknown, so a random split mixes early and late trials in both halves; that is fine for this test.

## Next steps (proposals)

1. **Graded fields.** Replace binary holes with a held-out test of unimodality (a response profile along the axis with one peak, or monotone) per neuron. This is the graded version of S2, and it separates "small middle response" from "no middle response".
2. **Two-stimulus gap fields in the mixture series.** List the neurons that are {0, 2}, {1, 3} or {0, 3} on both halves, and check their time courses. This is the most direct candidate for a real non-convexity.
3. **Use W2's dropout model** to predict F under convex fields with the measured detection rates. That would turn the F scale into a likelihood instead of a 0-to-1 reading.

## Reproduce

```
python scripts/run.py start --name w10-holdout-holes-mixture-002009 --seed 20261209 \
  --outputs "results/w10/holdout_holes_mixture_002009.json" -- \
  python examples/perceptual_holdout_holes_002009.py cache/taste002009_mix mixture results/w10/holdout_holes_mixture_002009.json --splits 50
python scripts/run.py start --name w10-holdout-holes-sucrose-002009 --seed 20261209 \
  --outputs "results/w10/holdout_holes_sucrose_002009.json" -- \
  python examples/perceptual_holdout_holes_002009.py cache/taste002009_suc sucrose results/w10/holdout_holes_sucrose_002009.json --splits 50
python examples/perceptual_holdout_figure.py results/w10/holdout_holes_mixture_002009.json \
  results/w10/holdout_holes_sucrose_002009.json docs/figures/perceptual docs/results
```

The download line for the mixture and sucrose files is in [perceptual-axis.md](perceptual-axis.md). Both runs took under 2 minutes in the cloud container, at commit `ff76474` with a clean tree (89 s and 68 s). A smoke run on 3 sucrose sessions with 2 splits, used to check the code, came after the pre-registration was committed.
