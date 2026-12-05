# Is sucrose "between" NaCl and citric acid? A noise-correlation test on DANDI 002009 (W10 analysis B)

*Workstream W10, 4 December 2026. First data test of the map model of [theory/perceptual-space.md](theory/perceptual-space.md), Section 5. Runs `20261204T210029Z-w10-betweenness-002009` (pre-registered analyses) and `20261204T210458Z-w10-betweenness-002009-reqtarget` (sensitivity, added after the first run), records in `research/runs/`, summary numbers in [results/perceptual_betweenness_002009.json](results/perceptual_betweenness_002009.json). Script: `examples/perceptual_betweenness_002009.py` (the test is pre-registered in its docstring); figure: `examples/perceptual_betweenness_figure.py`.*

## Summary

**Plain-language version.** If tastes sit on a continuous map with sucrose between NaCl and citric acid, then on sucrose trials the cells "leaning towards NaCl" and the cells "leaning towards citric acid" should take turns: when one group fires a bit more than usual, the other should fire a bit less, so their trial-to-trial co-variation should be *negative*. We looked for this in all 26 four-taste sessions. We did not find it. The two groups co-vary slightly *positively* on sucrose trials, about as much as they do on the other tastes' trials and before the taste arrives. The test was sensitive enough to see an effect of the size our simulations predicted, so this is a real "not seen", not a lack of data. It does not rule out a taste map: a shared up-and-down of the whole circuit from trial to trial (arousal, licking) adds positive co-variation and can hide negative ones, and the cleaner test of "betweenness" is along the mixture sessions (analysis A).

| Claim | Status |
|---|---|
| On sucrose trials, the mean cross-camp noise correlation over the 26 sessions is +0.030 (95% session-bootstrap interval 0.009 to 0.057); one-sided trial-shuffle p for "< 0" is 1.0 | numerical (this dataset, this pipeline) |
| An effect of the size of the S6 simulation (−0.062 in the binary statistic) would have been detected with power ≈ 1; the binary statistic is +0.026 (0.008 to 0.048) | numerical; the power figure uses a normal approximation and S6's simulated noise levels |
| No sucrose-specific negative component: sucrose-trial minus other-taste-trial cross-camp correlation is +0.007 (−0.006 to 0.020) | numerical |
| The same holds around citric acid: +0.022 (0.008 to 0.038) | numerical |
| The two camps are distinct correlation clusters (cross minus within = −0.075, label-shuffle p = 0.0005), but equally so on every taste and before delivery | numerical; *not* evidence for the map, since it is not taste-specific |
| Negative noise correlations would contradict labelled lines; a shared gain cannot create them | proved in the note (S3–S5; informal-proof tier until reviewed), not new here |
| What the camp structure reflects (shared tuning, or shared background in one-photon imaging) | conjecture |
| Map shape or dimension of taste | **not claimed**: this test neither shows nor rules out a 1-D map |

## Definitions

- **Trial response.** For neuron *i* on trial *k*: the mean calcium activity (CNMF-E, ΔF/noise) in the calcium-late window 1.0–2.5 s after delivery minus the mean in the baseline −3 to −1 s, as in W7 ([results-taste.md](results-taste.md)).
- **Noise residual.** The trial response minus its mean over the trials of the same taste *and the same stimulation condition* (12 control and 12 locus-coeruleus trials per taste), so a shift caused by stimulation is not counted as co-variation.
- **Noise correlation** of neurons *i, j* on taste *t*: the Pearson correlation of their noise residuals over the 24 trials of *t*.
- **Camps around a target taste.** In the order NaCl – sucrose – citric acid – quinine (W7's best interval order), the target's *left* neighbour is the taste before it and the *right* neighbour the taste after it. A neuron's taste field is measured on the **other three tastes only** (exact sign-flip test, BH-FDR 0.05 over neurons × 3 tastes, all 24 trials of each taste). The *left camp* responds to the left neighbour and not to the right one; the *right camp* the reverse. Target sucrose: NaCl versus citric acid camps (the primary test). Target citric acid: sucrose versus quinine camps (secondary).
- **Cross-camp statistic.** Per session, the mean noise correlation over all (left, right) pairs on the target's trials; pooled, the mean over sessions (equal weights, as in the S6 simulation). **Camp contrast**: cross-camp minus within-camp mean correlation.
- **Trial-shuffle null.** Each neuron's residuals permuted across trials independently, within condition: neurons independent given the stimulus. 2,000 permutations; the smallest reportable p is 1/2001 ≈ 0.0005.
- **Camp-label shuffle null.** The same neurons split at random into groups of the camps' sizes; it tests the camp contrast and is blind to offsets shared by every pair.
- **Minimal detectable effect (MDE80).** (z₀.₉₅ + z₀.₈₀) × SD of the null pooled statistic: the smallest negative mean that a one-sided 0.05 test would detect with 80% power, under a normal approximation.

## Worked example: why the map model predicts a negative sign

Take a 1-dimensional map with sucrose at 0, NaCl to the left and citric acid to the right. Neuron *a* has the field (−2, 0], extending from sucrose towards NaCl; neuron *b* has (0, 2), extending towards citric acid. On a sucrose trial the perceived point is *Y* = 0 + *Z* with *Z* symmetric about 0. Then *a* fires when *Z* ≤ 0 and *b* when *Z* > 0, so each fires on half of the trials and never together: Cov = P(both) − P(a)P(b) = 0 − ½ · ½ = −¼, and since each variance is ¼ the correlation is −1. S3a of the note gives the same: the field normals point in opposite directions (θ = π), so Cov = (π/2 − π)/2π = −¼. Dropout, false positives and a shared gain shrink this towards 0 (S5 says the gain can only push it up), which is why the S6 simulation model, with its noise levels (re-simulated by this script, 400 sessions), predicts a pooled binary cross-camp correlation of about −0.06 rather than −1. Under labelled lines (no shared map) every covariance is ≥ 0.

## Data and method

- **Data.** DANDI 002009, all 26 palatability sessions (16 mice; 21 sessions from ChrimsonR mice, 5 from tdTomato light-only controls; 5,038 neurons). **Miniscope** (one-photon) calcium imaging of gustatory cortex, CNMF-E traces; 4 tastants × 24 trials, 12 with LC stimulation. (An earlier article draft said two-photon; the references chapter corrected it, PR #68.)
- **Camps.** Sucrose camps: median 12.5 (NaCl side) and 21.5 (citric side) neurons per session, smallest 1 and 2; 9,723 cross pairs in all. Citric camps: median 27 and 19; 21,337 pairs. Every session has both camps.
- **Uncertainty.** 95% intervals resample sessions (5,000 bootstrap draws). Sessions from the same mouse are treated as independent, so the intervals may be somewhat too narrow; a mouse-level bootstrap is a follow-up.
- **Where it ran.** Cloud container, 236 s (primary) and 194 s (sensitivity), clean tree, seed 20261204. An earlier launch of the primary run at the same seed and commit failed at the final file write (missing output folder) and was discarded; the numbers printed before the failure are identical to the recorded run.

## Results

![Cross-camp noise correlations against the trial-shuffle null](figures/perceptual/betweenness_002009.png)

*Grey: one dot per session. Blue: pooled mean with 95% session-bootstrap interval. Shaded: 95% band of the trial-shuffle null for the pooled mean. The map model predicts the top ("test") row of each panel to lie left of 0, and lower than the other rows.*

### 1. Primary test: sucrose camps on sucrose trials

| Analysis | Sessions | Cross-camp mean (95% CI) | Null 95% band | p (< 0) | MDE80 | Sessions < 0 |
|---|---|---|---|---|---|---|
| **All mice (primary)** | 26 | **+0.0304** (0.0091, 0.0567) | (−0.0076, 0.0075) | 1.0 | 0.0097 | 10 |
| ChrimsonR | 21 | +0.0269 (0.0076, 0.0499) | (−0.0074, 0.0072) | 1.0 | 0.0093 | 7 |
| tdTomato (light only) | 5 | +0.0453 (−0.0095, 0.1431) | (−0.0244, 0.0238) | 1.0 | 0.0304 | 3 |
| Control trials only | 26 | +0.0384 (0.0086, 0.0759) | (−0.0109, 0.0106) | 1.0 | 0.0136 | 10 |
| LC-stimulation trials only | 26 | +0.0231 (−0.0004, 0.0498) | (−0.0113, 0.0113) | 1.0 | 0.0141 | 11 |
| Window 0.5–2.5 s | 26 | +0.0358 (0.0157, 0.0602) | (−0.0082, 0.0083) | 1.0 | 0.0104 | 7 |
| Binary code (S6 statistic) | 26 | +0.0259 (0.0082, 0.0479) | (−0.0083, 0.0086) | 1.0 | 0.0106 | 10 |

The sign is positive in every variant. In the opposite (upper) tail the trial-shuffle p is at its floor, 0.0005, for all rows except tdTomato: the camps co-vary *more* than independent neurons would.

**Power.** The null SD of the pooled continuous statistic is 0.0039, so a pooled mean of −0.0097 or lower would be detected with 80% power. In the binary statistic the S6 simulation predicts −0.062 (map model, 24 trials, 5 neurons per group, dropout 0.3, false positives 0.1, shared gain); the binary null SD is 0.0043, so the power at that effect is ≈ 1. The observed binary interval (0.008, 0.048) excludes it.

### 2. Secondary test: citric camps on citric acid trials

Mean +0.0222 (0.0084, 0.0383), null band (−0.0053, 0.0054), p (< 0) = 1.0, MDE80 0.0066, 4 of 26 sessions below 0.

### 3. Taste specificity (the drift and imaging control)

A slow drift, a shared background or a demixing artefact of one-photon imaging does not depend on which taste was delivered; the map model's prediction does. So the sucrose camps were also scored on the other tastes' trials and on the pre-delivery baseline of the sucrose trials.

| Sucrose camps scored on | Cross-camp mean (95% CI) | Camp contrast (cross − within) |
|---|---|---|
| sucrose trials (test) | +0.0304 (0.0091, 0.0567) | −0.0753 |
| NaCl trials | +0.0085 (−0.0073, 0.0244) | −0.0995 |
| citric acid trials | +0.0371 (0.0093, 0.0687) | −0.0362 |
| quinine trials | +0.0253 (0.0002, 0.0513) | −0.0529 |
| before delivery (−3 to −1 s) | +0.0527 (0.0312, 0.0737) | −0.0418 |

Per session, sucrose-trial minus mean-of-other-tastes cross-camp correlation: **+0.0068 (−0.0059, 0.0204)**; for the citric camps, citric-trial minus other tastes: +0.0088 (−0.0042, 0.0214). If a shared gain adds the same positive amount on every taste, this difference removes it; a sucrose-specific negative component below about −0.006 lies outside the interval. NaCl and citric acid trials were also used to choose the sucrose camps, so those two rows carry a mild selection effect; quinine and the baseline do not.

Every camp contrast has label-shuffle p = 0.0005 (the floor; label-null band for the primary test (−0.0178, 0.0161)). The camps are real correlation clusters, but because the contrast is as strong before delivery and on other tastes, it says nothing about betweenness at sucrose. Around citric acid the contrasts are −0.0345 (citric trials), −0.0941 (sucrose), −0.0908 (NaCl) and −0.0506 (quinine).

### 4. Sensitivity: camps that also respond to sucrose

The note states the prediction for fields {NaCl, sucrose} versus {sucrose, citric acid}, that is, cells whose fields end *at* sucrose. Requiring a sucrose response (fields measured on all four tastes) chooses the groups with the sucrose trials' means; the trial-shuffle null keeps each neuron's values, so it stays valid, but this run was added after the primary result and is exploratory. Result: 24 sessions with both camps (median 8 and 6 neurons, 1,866 pairs), cross-camp mean **+0.0697 (0.0275, 0.1209)**, MDE80 0.0199, 6 of 24 sessions below 0. ChrimsonR +0.0873 (0.0380, 0.1466); tdTomato +0.0030 (−0.0320, 0.0358). Around citric acid: +0.0559 (0.0213, 0.1043). Cells that both respond to sucrose co-vary *more* positively, as a shared gain would make them.

## What this does and does not show

- **Shown (numerical, finite).** With these camps, windows and trial counts, the pre-registered betweenness statistic has the opposite sign to the map model's prediction in all 26-session variants, and no sucrose-specific (or citric-specific) negative component is detected.
- **Not shown.** That taste has no map, or that it is not 1-dimensional. S5 says a shared gain hides negative correlations; the positive baseline correlation (+0.053) shows that a shared positive component is present in these recordings. The taste-specificity contrast removes a gain that is the *same* on every taste, but not one that is larger on sucrose trials (for example, licking vigour that differs by taste). One-photon background can also add positive covariance between nearby cells.
- **Caveats.** Sessions of one mouse are not independent (16 mice, 26 sessions). Calcium smoothing and thresholding of the binary code are not covered by S3 (open problem 3 of the note). The camps are defined by significance at FDR 0.05, so some members are misassigned; that dilutes but does not reverse the predicted sign.

## Next steps (proposals)

1. **Gain-corrected statistic.** Remove a per-trial shared factor (for example the population response of non-camp neurons) before correlating, with a simulation showing that the correction does not itself create negative pairs (subtracting a common mean does, on average, by about −1/(N−1)). Needs a short theory addition to S5.
2. **Mouse-level bootstrap** and a mouse-level random-effects version of the pooled mean.
3. **Analysis A first.** Betweenness along the sucrose–NaCl mixture axis (20 sessions) is a test of convexity along a known axis and does not depend on noise-correlation signs.
4. **Tell W7** (analysis C): the expected enrichment of W7's false single-trial disjointness calls among opposite-side pairs has no support from noise-correlation signs here.

## Reproduce

```
python -c "from neurocodes.data.taste import taste_assets; import urllib.request as u; \
[u.urlretrieve(a.url, 'cache/taste002009/' + a.path.split('/')[-1]) for a in taste_assets()]"
python scripts/run.py start --name w10-betweenness-002009 --seed 20261204 \
  --outputs "results/w10/betweenness_002009.json" -- \
  python examples/perceptual_betweenness_002009.py cache/taste002009 results/w10/betweenness_002009.json --B 2000
python examples/perceptual_betweenness_figure.py results/w10/betweenness_002009.json docs/figures/perceptual/betweenness_002009.png
```

Add `--require-target` (and another output name) for the sensitivity run.
