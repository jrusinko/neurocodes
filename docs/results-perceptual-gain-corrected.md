# Betweenness after removing the shared gain (W10 analysis B2, DANDI 002009)

*Workstream W10, 8 December 2026. Follow-up to [results-perceptual-betweenness.md](results-perceptual-betweenness.md) (analysis B), using S5b of [theory/perceptual-space.md](theory/perceptual-space.md) (Section 5). Run `20261208T122044Z-w10-gain-corrected-002009` (record in `research/runs/`), summary in [results/perceptual_gain_corrected_002009.json](results/perceptual_gain_corrected_002009.json). Script: `examples/perceptual_gain_corrected_002009.py` (pre-registered in its docstring); figure: `examples/perceptual_axis_figure.py`.*

## Summary

**Plain-language version.** Analysis B looked for "taking turns" between the cells leaning towards NaCl and the cells leaning towards citric acid on sucrose trials, and instead found that they rise and fall together slightly. One explanation was a shared up-and-down of the whole circuit from trial to trial (arousal, licking), which pushes every pair towards positive co-variation. Here we estimated that shared signal from *other* cells in the same session and removed it. The positive co-variation disappears: it was the shared signal. But the negative sign the map model predicts does not appear in its place. After the correction the two groups are about independent on sucrose trials, and no more negative on sucrose trials than on salt, citric acid or quinine trials. So the sucrose-between-NaCl-and-citric-acid reading still has no support from trial-to-trial variability, and the earlier "not seen" was not only a masking effect of the gain.

| Claim | Status |
|---|---|
| Removing one shared factor estimated from a disjoint pool of neurons cannot create negative correlations between labelled-line neurons, and returns the map term when the pool is large and balanced (S5b) | proved in the note (informal-proof tier until reviewed); checks pass |
| Analysis B is reproduced exactly: uncorrected sucrose cross-camp mean +0.0304 | numerical |
| Gain-corrected (pool mean, primary): +0.0020, 95% mouse-level interval (−0.0161, 0.0275), one-sided trial-shuffle p (< 0) = 0.71 | numerical (this dataset, this pipeline) |
| With one or three principal components of the pool removed: −0.0046 (−0.0219, 0.0137) and −0.0126 (−0.0252, 0.0006) | numerical |
| No sucrose-specific component: corrected sucrose-trial minus other-taste-trial difference +0.0000 (mouse-level −0.0114 to 0.0132); for the citric camps +0.0128 (0.0040, 0.0220), the wrong sign for the map | numerical |
| The shared positive co-variation in B is explained by one shared factor | numerical; one-factor reading only |
| Taste has no map, or no 1-D map | **not claimed** |

## Definitions

- **Trial response, noise residual, camps, cross-camp statistic.** Exactly as in analysis B: calcium-late (1.0–2.5 s) minus baseline (−3 to −1 s); residuals centred within stimulation condition on the target taste's trials; NaCl camp and citric-acid camp defined from the three non-sucrose tastes only (BH-FDR 0.05); per-session mean Pearson correlation over (NaCl-camp, citric-camp) pairs; pooled = equal-weight mean over the 26 sessions.
- **Reference pool.** All neurons of the session in neither camp, responsive or not (median 153 per session, range 36–308; from the neuron and camp counts of analysis B). It never contains the two neurons of a pair.
- **Gain estimate ĝ.** The per-trial mean of the pool's z-scored residuals. *Variants:* the first principal component of the pool's z-scored residuals (PC1), or the first three (3 PCs).
- **Gain-corrected residual.** A camp neuron's residual minus its least-squares projection on ĝ (or on the PCs). The corrected correlation of two neurons is the sample version of the partial correlation given ĝ.
- **Trial-shuffle null.** Every neuron's residuals, camps and pool alike, permuted across trials independently within stimulation condition; the correction recomputed on each shuffle; 500 shuffles, one-sided lower p.
- **Taste specificity.** The same corrected statistic for the same camps on the NaCl, citric-acid and quinine trials and on the baseline window of the sucrose trials; per session, the sucrose value minus the mean of the three other tastes.
- **Mouse-level bootstrap.** Resample the 16 mice with replacement and keep all of each mouse's sessions; 5,000 draws; 95% percentile interval. A session bootstrap is also reported in the JSON.

## Worked example: why the correction helps and why it is safe

The note's S5b example: a 1-D map with gain variance 1 and map variance 0.25. Neuron *i* leaves sucrose towards NaCl and neuron *j* towards citric acid, both with gain loading 1. Without correction their covariance is 1 − 0.25 = 0.75, positive, so the gain hides the map. With a pool of 60 neurons that load on the gain with weight 1, whose field directions cancel, and whose private noise has variance 1, the pool average has noise variance 1/60. Partialling it out leaves gain variance 1 − 1/(1 + 1/60) ≈ 0.016, so the corrected covariance is 0.016 − 0.25 ≈ −0.23: the map's negative sign reappears.

It is safe because the pool excludes *i* and *j*. If instead one subtracts the mean of a population that includes them, independent neurons become negatively correlated by about −1/(N − 1). With N = 6 the check gives −0.20, which would be a false "map" signal. With a disjoint pool, S5b(ii) shows that labelled-line pairs stay ≥ 0 in the population. The trial-shuffle null below confirms there is no finite-sample negative bias: its mean is −0.0000 for the primary statistic.

## Data and method

- **Data.** DANDI 002009, all 26 phasic-palatability sessions (16 mice; 21 ChrimsonR and 5 tdTomato light-only sessions). Every session has both camps. Same files as analysis B.
- **Where it ran.** Cloud container, clean tree at commit `00d2ef7`, seed 20261208, 500 trial shuffles (the docstring's default is 2,000; it was lowered before the run, for time). 98 s. A smoke run with 5 shuffles was made first to check the code, and it printed the observed statistics. The pre-registration in the docstring was committed before that smoke run and was not changed afterwards.

## Results

![Cross-camp noise correlations before and after removing the shared gain](figures/perceptual/gain_corrected_002009.png)

*Dots: pooled mean over 26 sessions. Bars: 95% mouse-level bootstrap. Blue: sucrose trials (the test). Grey: the same camps on other tastes' trials and before delivery, with the pool-mean correction. The map model predicts blue below 0 and below grey.*

### 1. Sucrose camps on sucrose trials

| Correction | Cross-camp mean | Mouse-level 95% | Session-level 95% | p (< 0), trial shuffle | MDE80 | Sessions < 0 |
|---|---|---|---|---|---|---|
| none (B reproduced) | +0.0304 | (0.0097, 0.0574) | (0.0091, 0.0563) | 1.0 | 0.0095 | 38% |
| **pool mean (primary)** | **+0.0020** | (−0.0161, 0.0275) | (−0.0168, 0.0249) | 0.71 | 0.0102 | 73% |
| pool PC1 | −0.0046 | (−0.0219, 0.0137) | (−0.0217, 0.0143) | 0.13 | 0.0097 | 62% |
| pool 3 PCs | −0.0126 | (−0.0252, 0.0006) | (−0.0256, 0.0006) | 0.0060 | 0.0102 | 62% |
| pool mean, ChrimsonR (21 sessions, 13 mice) | −0.0033 | (−0.0195, 0.0180) | (−0.0203, 0.0173) | 0.19 | 0.0093 | 71% |
| pool mean, tdTomato (5 sessions, 3 mice) | +0.0245 | (−0.0250, 0.1857) | (−0.0223, 0.1053) | 0.98 | 0.0314 | 80% |
| pool mean, control trials only | +0.0089 | (−0.0223, 0.0491) | (−0.0224, 0.0469) | 0.93 | 0.0139 | 58% |

The trial-shuffle p and MDE80 measure only within-session sampling noise (null SD about 0.004). The bootstrap intervals, which are 4–5 times wider, also include the differences between sessions and mice and are the honest uncertainty. The 3-PC row is therefore not a detection: its interval reaches above 0, and the same camps are as negative on NaCl trials (next table).

### 2. Taste specificity (pool-mean correction)

| Sucrose camps scored on | Cross-camp mean | Mouse-level 95% | p (< 0) |
|---|---|---|---|
| sucrose trials (test) | +0.0020 | (−0.0161, 0.0275) | 0.71 |
| NaCl trials | −0.0104 | (−0.0235, 0.0020) | 0.0060 |
| citric acid trials | +0.0151 | (−0.0079, 0.0412) | 1.0 |
| quinine trials | +0.0013 | (−0.0232, 0.0284) | 0.64 |
| before delivery | −0.0042 | (−0.0215, 0.0159) | 0.15 |

Per session, sucrose minus the mean of the other three tastes: **+0.0000**, mouse-level (−0.0114, 0.0132). For the citric camps (sucrose camp versus quinine camp), citric acid minus the other tastes: +0.0128 (0.0040, 0.0220). Secondary test around citric acid, corrected: +0.0055 (−0.0081, 0.0232), p = 0.98. The most negative corrected value in the run is the citric camps on NaCl trials, −0.0180 (−0.0349, −0.0010). That was not a pre-registered test; it is noted for the next round and not interpreted.

## What this does and does not show

- **Shown (numerical, finite).** The positive cross-camp co-variation of analysis B is removed by partialling out one shared factor from other neurons, as S5 and S5b predicted for a shared gain. After the correction, the cross-camp correlation on sucrose trials is near 0, and it is not lower on sucrose trials than on other tastes' trials.
- **Not shown.** That taste has no map. A gain that differs between tastes, several shared factors that also carry map signal (the 3-PC variant removes more of both), calcium smoothing (open problem 3 of the note), and camps defined at FDR 0.05 with some misassigned members all weaken the test. The minimal detectable effect (about −0.01) assumes the within-session noise only.
- **For the map reading.** Two tests of "sucrose lies between NaCl and citric acid", B and B2, now agree that its trial-to-trial signature is not there at the size the S6 simulation predicts. W7's interval order NaCl – sucrose – citric acid – quinine remains a statement about which neurons respond to which tastes, not evidence of a perceptual line.

## Next steps (proposals)

1. **A pre-registered NaCl-trial test.** The negative values on NaCl trials (both camp pairs) were not predicted by the order N – S – C – Q; check whether another order or a 2-D map predicts them, then test on held-out sessions or another dataset.
2. **Taste-specific gain.** Fit a per-taste shared factor (the pool mean on each taste separately is what was done here) plus a lick-rate covariate if the files have one; they do not in the current loader.
3. **Calcium-to-spike check.** Repeat B and B2 on deconvolved events to address open problem 3.
4. **Tell W7** that the W10 noise-correlation route gives no support for a re-reading of W7's single-trial "false" relations (analysis C stays open but low priority).

## Reproduce

```
python scripts/run.py start --name w10-gain-corrected-002009 --seed 20261208 \
  --outputs "results/w10/gain_corrected_002009.json" -- \
  python examples/perceptual_gain_corrected_002009.py cache/taste002009 results/w10/gain_corrected_002009.json --B 500
python examples/perceptual_axis_figure.py results/w10/axis_mixture_002009.json results/w10/axis_sucrose_002009.json \
  results/w10/gain_corrected_002009.json docs/figures/perceptual docs/results
```

The download line for the 26 palatability files is in [results-perceptual-betweenness.md](results-perceptual-betweenness.md).
