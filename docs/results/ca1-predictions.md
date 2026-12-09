# CA1: do the theory's predictions hold? (W6)

*December 2026. To reproduce: `python examples/ca1_theory_predictions.py` (calibrated "thinned" test, about an hour; add `--cache DIR` to keep a local copy of the tables, `--relation-test poisson` for the original test, about 6 minutes). The first pass below the update used the original per-bin Poisson test; its κ comparisons do not depend on the test, but its recall numbers do.*

## Update, 9 December: a band for each relation's own margin

Numbers are copied from runs `20261208T223504Z-w6-relation-band-coverage` (6 simulated cells), `20261209T030351Z-w6-relation-band-coverage-40cells`, `20261208T223504Z-w6-relation-bands-000044`, `20261209T080314Z-w6-relation-bands-001958` (one output per rat; its exit code 1 came from a bug in the final merge step) and `20261209T081102Z-w6-relation-bands-001958-merge` (the merge, rerun after the fix).

**Definitions.** Let λᵢ be cell *i*'s true normalised map. The *critical threshold* of a pair is θ*ᵢⱼ = maxₓ min(λᵢ(x), λⱼ(x)). The *violation margin* of a containment U_i ⊆ U_j at threshold θ is g(θ) = maxₓ min(λᵢ(x) − θ, θ − λⱼ(x)). With divisors as in `certify_relation` (Type-3 divisors left out), the canonical margins are:

- c(θ) = min(θ − θ*ᵢⱼ, 1 − θ) for the pair relation xᵢxⱼ (fields disjoint at θ);
- c(θ) = min(−g(θ), 1 − θ) for the containment xᵢ(1 − xⱼ).

The *positive part* is c⁺ = max(c, 0). A relation is *certified at θ* when its estimated c⁺ exceeds its band ε_f. A **false certificate** is a relation certified at a threshold where its true margin is ≤ 0.

**Why a band on c⁺ suffices.** If |ĉ⁺(θ) − c⁺(θ)| ≤ ε_f at every grid threshold, then ĉ⁺ > ε_f forces c⁺ > 0, so no certificate of f is false. The positive part ignores errors where the relation is far from holding, such as the background level of a cell well outside another's field. Those errors dominated the per-cell bands of the 8 December update.

**The band** (`neurocodes.predictions.relation_bands`). Resample laps *B* = 100 times (`ca1_certified_bands.py` caps it at 100). For each relation f record e_bf = max over θ in {0.05, 0.10, …, 0.95} of |ĉ⁺_b(θ) − ĉ⁺(θ)|. Set its scale s_f to the 90% quantile of its errors, floored at 0.025. The critical value c is the 90% quantile of max_f e_bf / s_f over **all** pairs and ordered pairs together, and ε_f = c·s_f. Without the floor, a relation whose errors are almost always zero gets a tiny scale, and one rare error then sets a huge c for every relation. On 000044 the critical value was 25–575 without the floor and 2.5–9.8 with it.

**Worked example.** Take two cells whose fields are 0.5 m apart. In every resample, θ*₀₁ lies between 0.04 and 0.07 (the background rate over the peak rate). So e_b ≤ 0.03, s_f = 0.025 (the floor), and with c = 2 the band is ε_f = 0.05. With θ̂* = 0.05, at θ = 0.30 the estimate is ĉ⁺ = min(0.30 − 0.05, 0.70) = 0.25 > 0.05, so the pair is certified disjoint at map threshold 0.30. The per-cell band for the same pair was the larger of the two cells' sup-norm bands, about 0.5, which is more than the margin. `tests/test_predictions.py::test_relation_bands_narrower_than_cell_bands` checks this case on simulated data.

**Is it valid?** The bootstrap of a maximum of non-smooth functions is not covered by W3's Theorem 9, so validity is **checked numerically only**. The quantity that matters is the share of simulated sessions with at least one false certificate (nominal at most 0.10):

| simulation | laps | sessions with a false certificate | pairs certified (true disjoint pairs) | median band, pair: per relation / per cell |
|---|---|---|---|---|
| 6 cells, one with tied peaks | 40 | 0.015 | 11.6 (15) | 0.14 / 0.56 |
| 6 cells | 150 | 0.005 | 14.3 (15) | 0.06 / 0.29 |
| 40 random cells, every fifth with two equal fields | 40 | 0.035 | 473 (709) | 0.19 / 0.63 |
| 40 random cells | 150 | 0.035 | 586 (709) | 0.08 / 0.33 |

The band is not a confidence band for every margin at once. All margins fall inside their bands in only 6–72% of sessions, because the maximum of noisy maps is biased and the bootstrap does not see that bias. But the error that matters, a certificate where the relation is false, stays below the nominal 10%. Containments are rarely certified (0–8 of 544 true ones).

**On CA1:**

| | pairs | certified disjoint: per cell / **per relation** | spike-accepted pairs (calibrated test) | of these, certified disjoint (per relation) | certified pairs that the spike test accepts |
|---|---|---|---|---|---|
| 000044 (8 runs, 31–76 laps) | 2,888 | 0 / **187** | 209 | 80 (38%) | 0.43 |
| 001958 (16 routes, 102–189 laps) | 14,502 | 201 / **5,728** | 2,910 | **2,276 (78%)** | 0.40 |

| | ordered pairs | certified containments: per cell / per relation | W2-accepted | of these, certified |
|---|---|---|---|---|
| 000044 | 5,776 | 0 / 0 | 745 | 0 |
| 001958 | 29,004 | 3 / 19 | 2,284 | 18 |

![Certified disjoint pairs per run](../figures/ca1/certified_pairs.png)

*Figure: the share of cell pairs certified disjoint in each run, by band. The orange tick marks the pairs that are certified by the per-relation band and also accepted by the calibrated spike test. Maps are computed from all spikes, without a dropout model.*

- **Banding each relation's own margin certifies about 30 times more pairs than banding each cell.** On 001958 it certifies 5,728 disjoint pairs (39% of pairs) in all 16 routes, against 201 with the per-cell band. On 000044 it certifies 187 pairs, where the per-cell band certifies none.
- **A lower bound on the precision of the calibrated spike test.** On 001958, 2,276 of the 2,910 pairs that the calibrated test accepts as disjoint (78%) are certified disjoint in the measured fields at some map threshold. That is a certified lower bound on its precision, valid up to the numerically checked error rate of the band. On 000044, with fewer laps, it is 38%. The remaining acceptances are undetermined, not shown to be false.
- **The spike test finds about 40% of the certified pairs** (0.40 on 001958 and 0.43 on 000044). With the per-cell band it found 0.80 of a much smaller and easier set. The missing 60% are mostly pairs with few violation episodes, which matches the episode extrapolation below.
- **Containment stays out of reach.** Only 19 containments are certified on 001958, and W2's test accepts 18 of them. A containment margin is set by the smaller cell's whole field, which moves with every lap, unlike a pair's critical threshold, which depends only on where the two fields cross.

**Reproduce:** `python examples/ca1_cell_band_coverage.py --relations [--cells 40]` (2–13 minutes); `python examples/ca1_certified_bands.py --cache cache/ --spikes` (000044, 1 minute); for 001958 run each rat separately (`--w-track DIR --only-w-track --spikes`, with DIR holding one rat's cache file) and merge the outputs with `--combine` (8 minutes in parallel); figure: `python examples/ca1_certified_bands_figure.py OUT_000044.json OUT_001958.json`.

## Update, 8 December: certified relations with per-cell bands, and recall extrapolated in episodes

Two open W6 items. Numbers are copied from runs `20261208T013012Z-w6-cell-band-coverage` (simulation), `20261208T012927Z-w6-certified-bands-spikes44` (000044), `20261208T061158Z-w6-certified-bands-1958` (001958) and `20261208T013129Z-w6-episode-extrapolation`.

### Certified relations of the measured fields

**Definitions.** For a cell *i*, write λᵢ for its true normalised rate map (rate divided by the peak rate, so its maximum is 1) and Vᵢ for the map estimated from the recorded laps. A **band** for cell *i* is a number εᵢ such that sup over positions of |Vᵢ − λᵢ| ≤ εᵢ. A band is **simultaneous at level 0.9** when, with probability about 0.9, this holds for every cell at once. The **canonical margin** c_f(θ) of a relation f at threshold θ (W3, [persistent canonical form](../theory/persistent-canonical-form.md)) is positive when f is in the canonical form of the thresholded fields {λ ≥ θ} and negative when it is not; its size says how far the maps would have to move to change that. A relation is **certified in** when c_f(θ) > ε_f at some threshold of the grid 0.05, 0.075, …, 0.95, **certified out** when c_f(θ) < −ε_f at every threshold, and **undetermined** otherwise. Here ε_f is the largest band among the cells f involves.

**Why a per-cell band is enough.** A relation's margin depends only on the maps of the cells it involves. So if each of those maps moves by at most εᵢ in sup norm, the margin moves by at most ε_f = max over i in f of εᵢ (W3's Theorem 1 applied to those columns). W3's bands use one ε for all cells, set by the noisiest cell. On CA1 that was 0.5–1.0 (update of 2 December, late), which certifies nothing.

**The new band** (`neurocodes.predictions.cell_bands`). Resample laps with replacement *B* = 200 times. In each resample *b* record every cell's error eᵦᵢ: with `method="relative"`, twice the largest change of its raw rate map divided by its peak rate. That error bounds the normalised error even when two fields tie for the peak (W3, Lemma 3 and Theorem 9(b)). Scale each cell by sᵢ, the 90% quantile of its own errors. Take c as the 90% quantile over resamples of the largest scaled error, maxᵢ eᵦᵢ / sᵢ, and set εᵢ = c·sᵢ. Well-measured cells get narrow bands and noisy cells wide ones, but the 0.9 is for all cells together. `method="hybrid"` uses the normalised error (without the factor 2) for cells whose bootstrap peak stays within one spatial bin in at least 95% of resamples. That check is a heuristic test of Theorem 9(a)'s single-peak condition, not a proved pre-test.

**Worked example (one pair).** Take two cells with single fields at 0.2 m and 0.8 m on a 1.6 m track, both of width 5 cm. Their maps never exceed 0.01 together, so the critical threshold θ*₀₁ = maxₓ min(λ₀, λ₁) is about 0. At θ = 0.5 the relation x₀x₁ (fields disjoint) holds with margin 0.5 − θ* ≈ 0.5. Its divisors x₀ and x₁ are violated with margin 1 − θ = 0.5 (each field reaches 1). So c(0.5) ≈ 0.5. With bands ε₀ = 0.2 and ε₁ = 0.35, ε_f = 0.35 < 0.5, so the pair is **certified disjoint** at θ = 0.5, and at every θ with c(θ) > 0.35. With one band of 0.6 for all cells (the size of the global relative band on these data) the same pair is undetermined. `tests/test_predictions.py::test_certify_relation_three_way` checks this case, and also a pair of overlapping fields that comes out "certified out".

**Coverage in simulation** (6 cells, peak rates 2.5–20 Hz, one cell with two equal fields; 200 sessions; nominal 0.90):

| band | 40 laps: coverage | band per cell (strongest → weakest) | 150 laps: coverage | band per cell |
|---|---|---|---|---|
| per cell, relative | 1.00 | 0.30 … 0.80 | 1.00 | 0.16 … 0.42 |
| per cell, hybrid | 0.79 | 0.11 … 0.42 | 0.89 | 0.06 … 0.22 |
| global, relative (W3) | 1.00 | 0.63 for all | 1.00 | 0.33 for all |
| global, normalised (W3) | 0.90 | 0.27 for all | 0.90 | 0.14 for all |

The per-cell relative band is valid and conservative, and about half as wide as W3's relative band for the well-measured cells. The hybrid band under-covers at 40 laps (0.79; the normalised per-cell band alone, on the five untied cells, gives 0.83). It is close to nominal at 150 laps (0.89). So I use it only on DANDI 001958 (102–189 laps per route), and as supporting evidence only.

**On CA1:**

| | pairs (Type 1) | certified disjoint: global normalised / global relative / **per cell relative** / per cell hybrid | ordered pairs (Type 2) | certified containment: same four bands |
|---|---|---|---|---|
| 000044 (8 runs, 31–76 laps, 165 cells) | 2,888 | 0 / 0 / **0** / 98 | 5,776 | 0 / 0 / **0** / 6 |
| 001958 (16 routes, 102–189 laps, 636 cells) | 14,502 | 54 / 0 / **201** / 2,898 | 29,004 | 2 / 0 / **3** / 52 |

- **With per-cell bands and 100–190 laps, relations of the true fields can be certified for the first time.** On 001958 the valid band certifies 201 disjoint pairs in 12 of the 16 routes, where W3's relative band certifies none. W3's normalised band certifies 54, all in one route, and it is not valid for tied peaks. At 31–76 laps (000044) the valid band still certifies nothing. Its median width there is 1.37, against 0.93 on 001958.
- **The calibrated spike test agrees with the certified relations.** Of the 201 certified-disjoint pairs, the calibrated test (degree 2, any spike threshold 0.1–0.6) accepts 161 (**recall 0.80**). All 3 certified containments are accepted by W2's test. This is recall against ground truth that is itself certified, rather than against the noisy 30% fields used so far. It is far above the overall strict recall (0.012–0.119), because certified pairs are the clearly separated pairs of well-measured cells.
- **Nothing is certified out**, so these runs cannot certify a spike acceptance as false. "Out" needs the margin to stay below −ε_f at every threshold. For a pair of cells that includes thresholds above both fields' overlap, where the pair *is* disjoint. So precision against certified truth is not measured here.
- **Where the width comes from.** Rarely visited spatial bins are not the cause. In a diagnostic on one route (L14, 139 laps, not a recorded run), dropping bins with less than 0.5 s of occupancy changed the median per-cell relative error only from 0.12 to 0.11. Each cell's own error is modest (median about 0.1). Simultaneity across 40–60 cells with heavy-tailed errors makes a typical band about 3–4 times that median, and the relative method doubles it again. A band valid relation by relation, with a multiplicity correction over the relations tested, may be cheaper; that is not tried here.

### Recall extrapolated with the calibrated test's effective sample size

**Definitions.** For a true relation, E is the number of violating time bins expected if the cells fired independently, and κ̂ = O/E the observed ratio. The calibrated "thinned" test (W1) keeps every m-th bin, with m the largest autocorrelation time of the cells involved (`autocorrelation_times`, level ρ₀ = 0.1). Its **effective expected count** is therefore E/m, the number of independent *episodes* rather than bins. The plug-in rule of Theorem 1 predicts acceptance with s times the data when κ̂ < r = 0.3 and the Poisson test at level α = 10⁻³ passes with κ̂·sE/m violations against sE/m expected. The first pass used m = 1 (independent bins).

**Worked example.** One Type-1 pair from the table: E = 15.2 bins, κ̂ = 0. The bin rule asks P(Poisson(15.2) ≤ 0) = e^(−15.2) ≈ 2.5·10⁻⁷ ≤ 10⁻³, so it predicts acceptance now. With m = 13 (the median spacing), the effective count is 15.2/13 ≈ 1.2, and e^(−1.2) ≈ 0.31 > 10⁻³, so it predicts rejection now. With 8× the laps, e^(−9.4) ≈ 8·10⁻⁵, so it predicts acceptance. Acceptance needs about ln(1/α) ≈ 6.9 effective episodes, that is E ≥ 6.9·m ≈ 90 bins.

`examples/ca1_episode_extrapolation.py` reads the relation table of the thinned-test run of `ca1_theory_predictions.py` (the 4 December reproduction, `repro/2026-12-04/ca1_thinned/predictions.json` in the project files). It recomputes each cell's autocorrelation time and checks that the analysed cells are the same. Spacings m: median 13 bins (quartiles 11–17) for Type 1 and 14 (12–17) for Type 2. Pooled over the 1.6 m sessions (2,466 Type-1 and 12,299 Type-2 true relations):

| laps | Type 1: bin rule | **Type 1: episode rule** | Type 1 observed (strict) | Type 2: bin rule | Type 2: episode rule | Type 2 observed (strict) |
|---|---|---|---|---|---|---|
| 25% | 0.12 | 0.00 | 0.004 (0.003) | 0.08 | 0.00 | 0.021 (0.002) |
| 50% | 0.20 | 0.006 | 0.024 (0.017) | 0.12 | 0.010 | 0.022 (0.004) |
| 75% | 0.25 | 0.024 | 0.045 (0.030) | 0.14 | 0.020 | 0.023 (0.005) |
| 100% | 0.28 | **0.036** | 0.061 (**0.044**) | 0.16 | 0.028 | 0.023 (0.005) |
| 2× | 0.38 | 0.083 | | 0.20 | 0.048 | |
| 4× | 0.46 | 0.15 | | 0.21 | 0.088 | |
| 8× | | 0.22 | | | 0.13 | |
| 16× | | 0.31 | | | 0.16 | |
| unlimited (κ̂ < r) | 0.63 | 0.63 | | 0.22 | 0.22 | |

- **Counting episodes instead of bins makes the plug-in prediction match the calibrated test.** At full data the episode rule predicts Type-1 recall 0.036, against 0.044 observed (strict), and it rises with laps in the same way. The bin rule predicted 0.28, about 6× too high. The plug-in rows count only relations that pass the test themselves, so they are compared with the strict column.
- **The calibrated test needs many more laps on this track.** Type-1 recall is predicted to reach 0.15 at 4× the laps and 0.31 at 16×. The ceiling of 0.63 is reached only far beyond that. 4× the laps (about 160–200) is the range of DANDI 001958, where calibrated strict recall was 0.119. That is consistent with the prediction, although the two datasets differ in track, cells and noise.
- **For Type 2 the episode rule over-predicts the plain test** (0.028 against 0.005 strict). The dropout barrier, which the plug-in rule ignores at finite data, explains the gap. W2's containment test, not the plain test, is the one to extrapolate for Type 2.

**Reproduce:** `python examples/ca1_cell_band_coverage.py` (about 4 minutes); `python examples/ca1_certified_bands.py --cache cache/ --spikes` (000044, about 2 minutes) and `--w-track cache1958/ --only-w-track --spikes` (001958, about 15 minutes); `python examples/ca1_episode_extrapolation.py --predictions PATH/predictions.json --cache cache/` (about 2 minutes). `ca1_pooled_epochs.py` now picks the session file of each rat in DANDI 001958 as the largest NWB asset, because the dandiset has since gained small per-object files.

## Update, 3 December (night): field thresholds from spike timing alone (W3, PR #41), and a correction to the evening update

W3's Gaussian pass model fits each cell's field from spike times within laps. It needs no position, no smoothing and no binarisation. It uses differences of mean spike times between cells in the same lap, and the spread τᵢ of each cell's spike times within a lap. For two Gaussian fields the critical threshold is then θ*ᵢⱼ = exp(−(tᵢ − tⱼ)² / 2(τᵢ + τⱼ)²). `examples/ca1_pass_model.py` compares it with θ*ᵢⱼ of the rate maps, for pairs of single-field cells (one connected 30% field) that fire in at least 10 laps.

| | pairs | Spearman | mean (model − map) | median abs. difference | τ quartiles (s) |
|---|---|---|---|---|---|
| 000044, τ = within-lap SD (`pass_time_scales`) | 1,221 | 0.76 | +0.34 | 0.34 | 0.55 / 0.85 / 1.37 |
| 000044, robust τ and centres (`robust=True`, W3 PR #47) | 1,221 | 0.78 | **−0.03** | **0.14** | 0.18 / 0.25 / 0.40 |
| 001958, τ = SD | 4,707 | 0.56 | +0.52 | 0.56 | 0.95 / 1.36 / 2.15 |
| 001958, robust τ and centres | 4,707 | 0.63 | **+0.00** | **0.11** | 0.13 / 0.19 / 0.38 |

- **With a robust τ, spike timing alone recovers the maps' critical thresholds without bias**, to a median error of 0.11–0.14, and it ranks pairs at least as well as with the SD (Spearman 0.63–0.78). (`robust=True` from W3's PR #47 starts from within-lap pairwise differences and iterates a trimmed SD; my first version, IQR/1.349 of deviations from each lap's median, gave −0.01 / +0.02 and 0.14 / 0.12.)
- **The within-lap standard deviation overstates τ about threefold on CA1.** Spikes outside the field, such as false positives and firing at the track ends, form heavy tails within a lap. They inflate the SD but hardly move the quartiles. W3's simulations had no such tails.
- **Correction to the evening update below.** It used the SD τ (median 0.87 s) and concluded that the time-scale correction is small. With the robust τ (median 0.27 s against s = 0.2 s), the exponents 1/κ are 0.42 / 0.64 / 0.80, so the correction is large. Applied, it makes the agreement *worse*. The Spearman between θ* and the calibrated spike onset drops from 0.53 to 0.31. The containment AUC drops from 0.84 to 0.77, and the share of ordered pairs whose maps contain each other at some threshold rises from 0.26 to 0.58. A likely reason, not checked: raising a normalised map to a power below 1 lifts its low-rate background (0.05^0.42 ≈ 0.28), so every corrected field grows. The Gaussian scale model fits the field cores (as the table shows) but not their tails. So the evening update's conclusion still stands, but for a different reason. Time smoothing does matter at this scale, but the Gaussian correction does not close the gap between spike thresholds and map thresholds on CA1.

## Update, 3 December (evening): maps at the spike time scale (W3, PR #38)

W3's Proposition 12 says how to bring a rate map to the time scale of the spike code. For each cell, take the spread τᵢ of its spike times within a pass, which is the time it takes to cross the field. Then raise the normalised map to the power 1/κᵢ, where κᵢ = 1 + (s/τᵢ)² and s = 0.2 s. `threshold_free_comparison(..., scale_correction=True)` does this before the comparison (`examples/ca1_threshold_free.py --scale-correction`).

**On CA1 the correction is small and changes little** (but see the correction above: these τ are inflated about threefold). Field crossings take τ = 0.57 / 0.87 / 1.27 s (quartiles, 165 cells), much longer than the 0.2 s smoothing, so the exponents 1/κ are 0.89 / 0.95 / 0.98. Pooled over the 8 runs:

| | without | with correction |
|---|---|---|
| Disjointness (calibrated): AUC of θ* / Spearman θ* vs onset | 0.858 / 0.534 | 0.852 / **0.572** |
| Disjointness (Poisson): AUC / Spearman | 0.840 / 0.422 | 0.833 / 0.379 |
| Containment (W2): AUC of persistence / share holding at some map threshold | 0.838 / 0.79 | 0.832 / 0.80 |

- The calibrated test's onsets track the corrected θ* slightly better (Spearman 0.53 → 0.57), but the Poisson onsets track it slightly worse, and the AUCs move by less than 0.01. None of this is a clear change.
- So the gap between spike thresholds and map thresholds seen above (calibrated disjointness matches map thresholds of only 0.07–0.14) **does not come from time smoothing** on these data. W3's worked example (8 cm fields at 0.4 m/s, τ = 0.2 s) predicted a large shift. Real CA1 fields take four times longer to cross, so the shift is small. The remaining candidates are the mass weighting and the boundary layer (W3's open item), and the active-fraction rule of the spike code.
- Caveat: τᵢ assumes one field crossing per pass. For two-field cells it is inflated, which makes the correction smaller still.

## Update, 3 December (later): certificates re-run with W4's round 6 (PR #32)

PR #32 removed the link-size limit, returns oversized links as "undetermined", adds each certificate's noise floor, and prunes unsupported observed words by default (Proposition J). `examples/ca1_certify_convexity.py` now also runs whole direction-runs. On DANDI 000044 (8 whole runs, 51 two-field stars and 51 control stars) **no local obstruction is left, but only because nothing is left at all**. Pruning keeps only the empty word, in whole runs (424 observed words pruned in Achilles "in") and in every star (median 33–36 pruned). With per-bin dropout bounds of 0.43 / 0.75 / 0.93 (quartiles) and false-positive bounds of 0.02 / 0.05 / 0.10, the data cannot show that any atom is non-empty, not even a single cell's. So "no obstruction" here says nothing about convexity. It is the same obstacle as below, met one step earlier. A certificate on CA1 needs a code with small dropout *and* small false-positive rates, which 50 ms spike bins do not give (see the pass-level caveat below).

## Update, 3 December: pooling laps of the same cells across a day (DANDI 001958), and W4's certificates

**Pooling laps.** DANDI 000044 cannot pool laps beyond one session, because each session is a different rat and units are sorted per session. DANDI 001958 (Lee et al., CC-BY-4.0, open without an account) records rats on a W-track in 4–7 run epochs on one day, with CA1 units sorted over the whole day, so the same cells are seen in every epoch. `neurocodes.data.trajectories` streams only the tables needed (CA1 units, head position, epochs, traversals), a few hundred MB out of 200–400 GB per file. Each traversal type ("center_to_left", ...) plays the role of a running direction, with 102–189 traversals per route. Fields are 2-D rate maps on 4 cm bins measured from all traversals; the ladder draws k of the traversals at random from all epochs. `examples/ca1_pooled_epochs.py` reproduces it (about 1.5 h per rat; `--pool` pools the per-rat files).

Pooled over 4 rats × 4 routes (16 runs, 636 cells), strict recall:

| share of traversals (≈ laps) | 25% (26–47) | 50% | 75% | 100% (102–189) |
|---|---|---|---|---|
| Type 1, calibrated (thinned) test | 0.012 | 0.049 | 0.089 | **0.119** |
| Type 1, Poisson test | 0.32 | 0.36 | 0.37 | 0.38 |
| Type 2, Poisson test (barrier) | 0.099 | 0.107 | 0.108 | 0.108 |
| Type 2, calibrated test | 0.008 | 0.012 | 0.015 | 0.017 |
| W2 containment recall (precision) | 0.29 (0.38) | 0.34 (0.39) | 0.36 (0.41) | 0.36 (0.40) |

- **Calibrated Type-1 recall keeps rising with laps of the same cells, tenfold from 25% to 100%, in every one of the 16 runs** (full-data values 0.03–0.52). On 000044 (about 50 laps per run) it was 0.04; here, with two to four times as many laps, it is 0.12 and has not levelled off. This is T3(a) and W1's episode count at work: detectability is limited by violation episodes, and pooling epochs supplies them.
- **Type 2 with the plain test stays flat (0.10–0.11)**, as the dropout barrier predicts; W2's test recovers about a third of the containments, rising slowly (0.29 → 0.36) at precision about 0.4.
- **Caveat:** the run epochs differ in visual condition (light, dark, stimulation), so fields need not be the same in every epoch, and the fields measured from all traversals mix conditions. `trajectory_laps(session, route, epochs=[...])` restricts to chosen epochs when that matters.

**W4's `certify_convexity` on 000044.** On a whole session it does not run: with 40–50 cells the denoised code has hundreds of local obstructions (461 in Achilles "in") with links of 20–40 vertices, beyond the 20-vertex limit for minimal non-faces, and some links are too large for the homology computation. So `examples/ca1_certify_convexity.py` certifies local stars: each of the 51 cells whose 30% field has two components, with the six cells whose fields overlap most with its span, and as a control 51 single-field cells with their neighbours (7 direction-runs with two-field cells; holdout 861–1,964 bins).

- 29 two-field stars and 12 control stars have local obstructions (87 in all). **Every one is inconclusive, with m̄ = 1 and γ_L = 0**; none is refuted.
- The cause is the per-bin dropout bound. The cross-fitted bounds of Proposition F′ are δ = 0.41 / 0.71 / 0.93 (quartiles) and ε = 0.03 / 0.05 / 0.10. With δ that large the noise factors (1−δ)^|σ| of Proposition C push every upper bound to 1, and the crude lower bound of Proposition C(d) is positive only when a region's probability exceeds η = max δ, which no region of a 7-cell star does; the sharper bound C(e) is also zero because its neighbour upper bounds are 1. So **at 50 ms bins on CA1 the certificates are vacuous, and stay so with more laps**: the obstacle comes before the noise floor of Proposition G. **Correction (4 December 2026).** This bullet used to add that the noise floor of Proposition G is about δμ/(1−δ), about 2.3μ at δ = 0.7, so that no number of laps certifies finer than the neighbouring atoms. The independent proof review ([record](../../research/reviews/2026-12-04-w4-w1-proof-review.md)) refuted that formula: the keep factor cancels the survival of the obstruction's own cells, so the dropout term is about δμ, and false positives add about ε·μ(∅)/(1−δ), which can dominate (margin note §5, check M12). Recomputed with the software's own plug-in floor (`noise_floor`) on the same 87 obstructions, pruning off as in PR #35 (run `20261204T160659Z-w4-ca1-noise-floor-noprune`; it reproduces 87 obstructions, all inconclusive with m̄ = 1 and γ_L = 0, and the rate quartiles above): the floor is 0 for 56 (no pattern behind m̄ occurs in the holdout), at or above the resolution m₀ for 27 (17 at the cap 1), and positive but below m₀ for 4 (median m₀ 0.059). So the floor rules out finer certification with more laps of this coding for about a third of the obstructions, and does not decide the rest (a zero count on 861–1,964 holdout bins is a point estimate, not a bound). The "however many laps" statement is withdrawn. The finding of this bullet, that the certificates are vacuous because the bounds are, stands.
- The thinned relation test also finds almost nothing on half the data of a 7-cell star (median 0 relations for two-field stars), so the denoised code keeps the noisy observed words.
- What might help (for W4): certify at the level of field passes (one word per spatial bin per lap), where the dropout is the share of passes with no activity at all. On these cells that is lower but still large (quartiles 0.17 / 0.43 / 0.69, against 0.47 / 0.70 / 0.82 per bin), so it would help only for stars of reliable cells. Pass-level words also multiply the false-positive rate by the pass length. At ε = 0.03–0.10 per bin and about 16 bins per pass, that gives ε_pass ≈ 0.4–0.8, so out-of-field firing has to be handled first, probably through rate thresholds (W3). For whole sessions, certificates would need the link only up to the faces that matter.

## Update, 2 December (late): comparison across thresholds (W3)

The comparisons above fix the place-field threshold at 30% of the rate-map peak. Here the measured fields enter through W3's exact threshold sweep instead, so no map threshold is chosen. For each pair of cells the rate maps give the **critical threshold** θ*_ij, above which the two fields are disjoint (Theorem 8(b)), and for each ordered pair the **length of the threshold range** on which U_i ⊆ U_j holds. Spikes are tested at spike thresholds 0.1, 0.2, …, 0.6. Disjointness uses the pipeline's relation test at degree 2; containment uses W2's dropout-aware test (`containment_sweep`, standard and robust modes). The comparison asks how well the map quantities *rank* the spike verdicts. `examples/ca1_threshold_free.py` reproduces it in about 10 minutes.

Pooled over the 8 direction-runs on the 1.6 m track (2,888 unordered and 5,776 ordered pairs):

| | accepted at some spike threshold | AUC of the map quantity | other |
|---|---|---|---|
| Disjointness, calibrated test | 209 pairs | **0.86** (θ*_ij) | Spearman 0.55 between θ*_ij and the spike onset threshold |
| Disjointness, Poisson test | 1,162 pairs | 0.84 | Spearman 0.42 |
| Containment, W2 test | 745 ordered pairs | **0.84** (map persistence) | **79%** of them hold at some map threshold (base rate 26%) |
| Containment, W2 robust mode | 450 ordered pairs | 0.85 | 82% hold at some map threshold |

- **The threshold-free picture is consistent.** Pairs with low critical thresholds are the ones certified disjoint from spikes. Pairs whose containment persists over a long threshold range are the ones W2 accepts. The order also carries over: the threshold at which a pair first becomes disjoint in spikes rises with θ*_ij.
- **Containment precision rises from 0.47 to 0.79 once the fixed threshold is dropped.** Most of W2's "false" containments at 30% hold for the fields at a slightly different threshold. That is the threshold dependence of Type-2 relations that Theorem 8(c) predicts, not an error of the test.
- **The calibrated disjointness test finds most pairs at spike thresholds 0.2–0.3** (67, 120, 117, 84, 32 and 6 pairs at 0.1 … 0.6). At high thresholds cells are active too rarely to give enough violation episodes.
- **The lap-bootstrap band is too wide on CA1 to certify anything.** The band ε of the normalised maps is 0.5–1.0 in every run, so no relation has a margin above it. The current band assumes one peak per cell. For CA1 cells with two fields of similar height, a resampled lap set can swap which peak is the maximum. W3's relative band (PR #24) is valid in that case, but about 2.5× wider. Certified threshold intervals on these sessions will therefore need more laps, or a band computed per field rather than per cell.
- **Matching the spike and map threshold scales.** I matched each spike threshold to the map threshold whose relations agree best (Jaccard). For containment the matches rise with the spike threshold (0.14, 0.26, 0.34, 0.39, 0.51 for spike thresholds 0.1–0.5). For calibrated disjointness they stay low (0.07–0.14). This matching is crude and per-run noisy, so I don't read a conversion factor from it.

## Update, 2 December (evening): W1's exact conditional p-values (PR #21)

The thinned test now uses exact conditional (Fisher-type) p-values by default. Re-running the calibrated numbers (pooled over the 1.6 m sessions; the figure below is from this run and now also shows W2's robust mode):

| laps used | Type-1 recall (strict) | Type-2 recall (strict) |
|---|---|---|
| 25% | 0.01 (0.00) | 0.02 (0.00) |
| 50% | 0.02 (0.02) | 0.02 (0.00) |
| 75% | 0.05 (0.03) | 0.02 (0.01) |
| 100% | 0.06 (**0.04**) | 0.02 (0.01) |

- The pipeline now accepts 227 relations (115 before), with precision 0.88 (0.89 before). Strict Type-1 recall rises from 0.03 to 0.04 and still grows with laps.
- The plain test's Type-2 recall stays near zero (strict 0.005). That is expected: a sharper p-value cannot help when κ itself is above r, which is the dropout barrier (strict recall 0.28 below the barrier, 0.05 above). Containment needs W2's test, whose numbers do not depend on W1 and are unchanged (0.13 → 0.45, precision 0.47; robust 0.04 → 0.27, precision 0.58).

## Update, 2 December: re-run with W1 (calibrated test) and W2 (dropout-aware containment)

![Recall vs. laps, calibrated test and dropout-aware containment](../figures/ca1_recall_vs_laps_calibrated.png)

Pooled over the four 1.6 m sessions (8 direction-runs):

| laps used | Type-1 recall, calibrated test (strict) | Type-2 recall, calibrated test (strict) | pairwise containment, W2 test: recall (certified) / precision | W2 robust mode: recall (certified) / precision |
|---|---|---|---|---|
| 25% | 0.00 (0.00) | 0.00 (0.00) | 0.14 (0.04) / 0.41 | 0.05 (0.00) / 0.46 |
| 50% | 0.01 (0.01) | 0.01 (0.00) | 0.31 (0.06) / 0.46 | 0.19 (0.02) / 0.58 |
| 75% | 0.03 (0.02) | 0.01 (0.00) | 0.39 (0.09) / 0.47 | 0.24 (0.02) / 0.58 |
| 100% | 0.04 (0.03) | 0.02 (0.00) | **0.45** (0.12) / 0.47 | **0.27** (0.03) / 0.58 |

(W2 columns: 10 random lap subsets per size; the calibrated-test columns use 3, since that test takes about 40 s per analysis. The figure was made before the robust mode was added; the script now draws it too.)

For comparison, the original Poisson test reaches Type-1 recall 0.46 (strict 0.25) and pairwise containment recall 0.07 (0.03 with the calibrated test) on all laps.

1. **Most of the earlier Type-1 recall was the anti-conservative p-value.** With the calibrated test, the pipeline accepts 115 relations instead of 5,761, with precision 0.89 instead of 0.82, and strict Type-1 recall falls from 0.25 to 0.03. A Type-1 relation now needs about 15–30 *violation episodes* expected under independence (W1). With 30–50 laps per direction, few pairs of cells pass through each other's fields that often. The κ̂ values are unchanged (they do not depend on the test), so Theorem 1's ceiling of 0.63 still stands. What changed is how far the recorded laps are from reaching it.
2. **Type 1 still rises with data.** Calibrated recall goes 0.00 → 0.01 → 0.03 → 0.04 as laps are added and has not levelled off. So the prediction holds, but the recordings sit near the bottom of the curve. Valid certification of disjointness needs several times more laps per session than DANDI 000044 has. Pooling across sessions cannot supply them, because cells are not shared between sessions.
3. **The dropout barrier is gone with W2's test, and containment now behaves like Type 1.** Pairwise containment recall with the dropout-aware test rises steadily with laps (0.13 → 0.45). The plain test stays at 0.03–0.07 whatever the data, as Corollary 3.1 predicts. This is the clearest confirmation in the data of Theorem 3(c) and of W2's Theorem D1: subtracting the containing cell's dropout turns a barrier into an ordinary sample-size problem. Precision is 0.47 against a base rate of 8% (the share of pairs that are true containments); many of the "false" acceptances are near misses (see W2's notes). W2's conservative **robust mode** (for dropout that varies across the field, PR #16) trades recall for precision (0.27 and 0.58 on all laps), and its recall also grows with laps (0.05 → 0.27).
4. **Under the calibrated test the barrier still separates containments,** but at lower levels: strict recall 0.16 below the barrier and 0.03 above.

**What this means.** Valid (calibrated) inference on these sessions recovers few relations, but those it does recover are mostly right. Both relation types grow with data at the rate the theory predicts, *provided* containment is tested with the dropout correction. For the software, `relation_test="thinned"` plus W2's containment test should become the defaults, and reports should give the expected number of violation episodes per relation, so that a missing relation is read as "not enough data" rather than "absent". For taste (W7), which has fixed trial counts, the episode count per relation should be computed *before* the analysis to decide which relations are testable at all.

**Still open.** Redo the comparison with W3's threshold sweep (PR #13, merged; `containment_sweep` in PR #20 for Type 2) instead of a fixed 30% field. Re-run the plug-in extrapolation with the calibrated test's effective sample size (the extrapolation in the first pass assumes independent bins, which is too optimistic).

---

# First pass, 1 December (original Poisson test)

## What was tested

The theory notes ([statistical-canonical-form.md](../theory/statistical-canonical-form.md)) make three predictions about the noise-tolerant relation test:

1. **Theorem 1.** With enough data a relation *f* is accepted exactly when its violation ratio κ_f (violations observed / expected if the cells fired independently) is below r = 0.3.
2. **Theorem 3.** Under bit-flip noise (false-positive rate ε_i outside the field, dropout δ_i inside it), disjointness (Type 1) depends on false positives, and containment (Type 2) depends on the dropout of the *containing* cell. A containment U_i ⊆ U_j can never be certified if δ_j ≥ r(1 − p_j) (Corollary 3.1).
3. **Consequence.** More laps raise Type-1 recall but not Type-2 recall.

For place cells every quantity in these statements can be measured, since the fields are known. For each session and running direction the new module `neurocodes.predictions`:

- estimates each cell's field share a_i, ε_i, δ_i and its lap-level dropout (share of passes through its field with no activity);
- computes, for every true relation (canonical form of the measured fields, degree ≤ 3), the observed κ̂ = O/Ê with a lap-bootstrap 90% interval, and two predictions:
  - **bit-flip κ**: the model of Theorem 3, with the measured ε_i and δ_i;
  - **tuning κ**: cells independent *given position*, each with its measured P(active | position). It is cross-fitted (each cell's tuning comes from a different fold of laps), so the prediction cannot absorb the cells' joint lap-to-lap fluctuations;
- measures recall with 25%, 50%, 75% and 100% of the laps (10 random lap subsets each, ground truth held fixed), and extrapolates to 2×, 4× and unlimited laps with Theorem 1's rule (accept iff κ̂ < r and the Poisson test passes at the scaled Ê).

**Why "pooling sessions" means pooling relations.** The task was to pool laps across sessions on the same track. In DANDI 000044 that is not possible for the same cells: each session is a different rat (or a different novel room), and units are spike-sorted per session. So laps are pooled *within* a session (by subsampling, to see how recall grows), and *relations* are pooled across the four 1.6 m sessions. The 2 m track session (Cicero 09/17) is reported separately; the earlier results page listed it as 1.6 m, which was wrong.

## Results (1.6 m track, 4 sessions × 2 directions; 2,466 Type-1 and 12,299 Type-2 true relations)

Two recall columns are reported. **Recall** is the existing metric: a true relation counts when some inferred relation divides it. **Strict recall** only counts inferred relations that are themselves true. The difference matters: about half of all "recovered" relations were implied only by a *spurious* lower-degree relation (typically a near-miss pair whose fields touch in one 5 cm bin).

### 1. More data: Type 1 rises, Type 2 does not ✔

![Recall vs. laps](../figures/ca1_recall_vs_laps.png)

| laps used | Type-1 recall (strict) | Type-2 recall (strict) |
|---|---|---|
| 25% | 0.31 (0.15) | 0.17 (0.07) |
| 50% | 0.40 (0.21) | 0.17 (0.08) |
| 75% | 0.44 (0.24) | 0.17 (0.08) |
| 100% | 0.46 (0.25) | 0.17 (0.08) |
| plug-in, 2× laps | 0.38 | 0.20 |
| plug-in, 4× laps | 0.46 | 0.21 |
| plug-in, unlimited (κ̂ < r) | **0.63** | **0.22** |

The prediction holds. Type-1 recall grows steadily with laps and has room to grow (its ceiling under Theorem 1 is about 0.63). Type-2 recall is flat from a quarter of the laps on and its ceiling is 0.22: for most containments, more laps of the same kind will not help. (The plug-in rows count a relation only when it passes the test itself, so at 100% they sit below the observed recall, which also counts implied relations. Compare their *shape*, not their level.)

### 2. The Type-2 barrier is sharp ✔

Of the 477 single containments U_i ⊆ U_j, only **5%** have the containing cell's dropout below the barrier, δ_j < r(1 − p_j). Strict recall is **0.36** for those and **0.05** for the rest. Dropout is high on these novel tracks: the median cell is silent in more than half of the 50 ms bins inside its field, and misses its field entirely on many laps.

### 3. The bit-flip model is right in kind but wrong in size; position tuning fits

![Predicted vs. observed κ](../figures/ca1_kappa_predicted_vs_observed.png)

| | observed κ̂ (pooled ΣO/ΣÊ) | bit-flip κ | tuning κ | share with κ < r: observed / bit-flip / tuning |
|---|---|---|---|---|
| Type 1 | 0.34 | 0.53 | 0.34 | 0.63 / 0.05 / 0.45 |
| Type 2 | 0.71 | 0.82 | 0.74 | 0.22 / 0.00 / 0.07 |

- **The bit-flip model is too pessimistic, mainly for Type 1.** It predicts that only 5% of the true disjointness relations could ever be certified; 63% can. The reason is that false positives are not spread evenly outside the field, as the model assumes. They sit in a boundary layer next to it (Remark 8.1). Pooled over cells, P(active) is 0.36 inside the field, **0.14** one 5 cm bin outside, 0.06 three bins out and **0.02** at 30–40 cm. Two disjoint fields a long way apart therefore see much less spurious co-activity than the average ε_i implies. Theorem 3(a) is correct as stated, but its bound uses the average ε. A version with ε_i measured *on U_j* (cell i's false-positive rate inside cell j's field) would be the useful form.
- **Independence given position explains the pooled ratios** (0.34 vs 0.34 for Type 1; 0.74 vs 0.71 for Type 2). Per relation the agreement is moderate: the tuning model gets the "κ < r" verdict right for 66% of Type-1 and 82% of Type-2 relations, with Spearman correlations 0.32 and 0.59. Many κ̂ come from small Ê, so per-relation scatter is expected.
- **Shared variability helps containment a little.** Observed Type-2 ratios are slightly lower than the tuning model predicts (0.71 vs 0.74, and lower in every 1.6 m direction-run). Cells that drop out together make violations of U_i ⊆ U_j rarer. That is the direction the shared-noise conjecture in the theory notes (open problem 3) predicts, but the effect is small and has no confidence interval yet.
- **Medians mislead for Type 1.** The median per-relation κ̂ (0.09) is far below the pooled ratio (0.34). Violations come in clumps (Theorem 9), so a relation with a small Ê often shows zero violations by chance. That is the calibration problem W1 addresses.

### 4. Field threshold (sensitivity check)

PR #6 (W3) showed that smoothing spikes over 0.2 s widens activity, so "30% of peak" in the spike code corresponds to roughly 10% of peak on the rate map. Rerunning with fields at 10% of the map peak (`--field-threshold 0.1`):

- The bit-flip model fits much better (pooled Type-1 κ 0.20 vs observed 0.11; share with κ < r 0.71 vs 0.88). The in-field dropout falls, and P(active) one bin outside the field drops from 0.14 to 0.04. Much of the "noise" at 30% was a mismatch between the two thresholds.
- The Type-2 barrier gets *worse*: no single containment is below it (0 of 465), and strict Type-2 recall is 0.04.
- The ground truth changes a lot. Wider fields overlap more, so most true Type-1 relations become triples, which are hard to certify (strict Type-1 recall 0.08 against a lenient 0.80). That large gap shows the lenient recall metric should be retired in favour of the strict one.

The threshold choice therefore changes the ground truth as much as it changes the fit. W3's sweep (critical thresholds from rate maps, `neurocodes.threshold`) is the right way to make the comparison threshold-free; this is the first thing to redo.

## Per direction-run (30% fields)

| session | dir | cells | laps | T1 recall (strict) | T1 κ̂ / bit-flip / tuning | T2 recall (strict) | T2 κ̂ / bit-flip / tuning |
|---|---|---|---|---|---|---|---|
| Buddy 06/27 | in | 11 | 31 | 0.52 (0.52) | 0.15 / 0.39 / 0.15 | 0.16 (0.05) | 0.74 / 0.87 / 0.81 |
| Buddy 06/27 | out | 17 | 35 | 0.34 (0.26) | 0.43 / 0.57 / 0.43 | 0.27 (0.07) | 0.57 / 0.74 / 0.64 |
| Gatsby 08/02 | in | 12 | 44 | 0.36 (0.36) | 0.50 / 0.57 / 0.38 | 0.22 (0.04) | 0.79 / 0.86 / 0.81 |
| Gatsby 08/02 | out | 14 | 42 | 0.38 (0.35) | 0.37 / 0.50 / 0.33 | 0.13 (0.03) | 0.74 / 0.83 / 0.77 |
| Achilles 10/25 | in | 46 | 49 | 0.53 (0.32) | 0.31 / 0.48 / 0.31 | 0.14 (0.05) | 0.76 / 0.85 / 0.79 |
| Achilles 10/25 | out | 55 | 43 | 0.43 (0.20) | 0.35 / 0.56 / 0.35 | 0.19 (0.10) | 0.67 / 0.80 / 0.70 |
| Cicero 09/01 | in | 5 | 64 | 0.00 (0.00) | 1.57 / 0.86 / 1.60 | 0.00 (0.00) | 0.81 / 0.91 / 0.84 |
| Cicero 09/01 | out | 5 | 76 | 1.00 (1.00) | 0.06 / 0.41 / 0.14 | 0.12 (0.00) | 0.88 / 0.93 / 0.92 |
| Cicero 09/17 (2 m) | in | 8 | 59 | 0.25 (0.25) | 0.57 / 0.58 / 0.60 | 0.10 (0.03) | 0.75 / 0.85 / 0.82 |
| Cicero 09/17 (2 m) | out | 9 | 47 | 0.30 (0.30) | 0.50 / 0.59 / 0.58 | 0.00 (0.00) | 0.78 / 0.89 / 0.87 |

κ columns are pooled ratios (ΣO/ΣÊ and the Ê-weighted predictions). Achilles contributes most of the pooled relations. Full per-relation and per-cell tables (ε_i, δ_i, lap dropout, κ̂ with intervals, both predictions, barrier) are written by `python examples/ca1_theory_predictions.py` to `results/ca1_predictions/predictions.json` (not committed; `results/` is git-ignored, so regenerate it with that script).

## What this means

- **Confirmed:** Type-1 recall grows with data and Type-2 does not; the Type-2 barrier separates recoverable from unrecoverable containments almost cleanly (0.36 vs 0.05 strict recall).
- **Corrected:** the bit-flip model's *average* false-positive rate overstates Type-1 noise, because spurious activity sits at field edges. Predictions should use the position-dependent rates, or ε_i measured on the other cell's field.
- **For the software:** report strict recall, not the lenient one; prefer the threshold-free comparison of W3; and for Type 2, a test that compares P(j off | i on) with δ̂_j (W2) is needed, since more laps will not fix the current test.
- **For taste:** containment-type relations will only be certifiable for neurons that respond reliably on almost every trial. That should be checked per neuron before any Type-2 claim.

## Still to do (W6)

- Re-run with W1's calibrated test (PR #10), which will change which Type-1 relations count as detectable and add valid intervals.
- Re-run Type 2 with W2's dropout-aware containment test (PR #7).
- Redo the comparison across thresholds with W3's sweep instead of a fixed field threshold.
- Add a confidence interval for the "shared variability helps containment" effect (lap-shuffle surrogate).
