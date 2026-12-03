# Chapter 5. Thresholds, time scales and persistence (W3)

*Source: [theory/persistent-canonical-form.md](../../theory/persistent-canonical-form.md). PRs #6, #13, #20, #24, #30, #38, #41. Labels as in the [manuscript README](../README.md#status-labels).*

## 5.1 Two arbitrary choices

The binary code depends on two choices that the stimulus does not make: the activity threshold (30% of the cell's peak) and the time scale (0.2 s smoothing). This chapter makes the canonical form a function of both, proves it stable, and separates what spikes can estimate from what needs position.

## 5.2 The canonical margin

**Definition 5.1.** For a relation $f$, the canonical margin $c_f(\theta)$ is a real-valued function of the threshold, positive exactly where $f$ is in the canonical form at threshold $\theta$ and negative where it is not (Lemma 2 of the note **[proved]**).

One function per relation encodes the whole canonical form at every threshold. `threshold_sweep` computes where $c_f>0$ exactly, as threshold intervals.

**Theorem 5.2 [proved] (stability, Theorem 1).** If every normalised tuning curve moves by at most $\varepsilon$ in the sup norm, every $c_f$ moves by at most $\varepsilon$, and $c_f$ is 1-Lipschitz in $\theta$. So the parts with margin above $\varepsilon$ survive, and nothing new appears outside margin $-\varepsilon$.

**Corollary 5.3 [cited, applied] (Theorem 2).** The 0-dimensional persistence diagrams of each $c_f$, and the Type-1 persistence diagram, move by at most $\varepsilon$ in bottleneck distance.

*Reading.* A bar of the canonical form whose margin is smaller than the error of the rate maps is not a finding.

## 5.3 Time scale is spatial width

**Theorem 5.4 [proved] (Theorem 3).** On straight runs at speed $v$, smoothing spikes in time with a kernel of width $s$ is the same as smoothing the tuning curves in space with width $vs$. For Gaussian fields of width $w$ this widens each field to $\sqrt{w^2+v^2s^2}$, so the spike code at threshold $\theta$ is the rate-map code at the cell-dependent threshold $\theta^{1+(vs/w)^2}$. A Lipschitz bound covers general fields.

At the pipeline's defaults ($s=0.2$ s, $v\approx0.4$ m/s, $w\approx8$ cm), "30% of peak" in the spike code is about 9% of peak on the rate map. On CA1, rerunning the comparison with 10% map fields made the bit-flip model fit much better, because much of the apparent noise at 30% was this mismatch **[numerical, data]** (Chapter 8).

## 5.4 What spikes can and cannot estimate

**Proposition 5.5 [proved] (Proposition 4).** From spikes alone, the plug-in estimate of a critical threshold (a maximum over time bins) is inconsistent: it converges to the top of the noise.

**Proposition 5.6 [proved] (Propositions 5, 7).** From spikes, the Type-1 relation $x_\sigma$ is accepted in the limit above $\theta^*_\sigma+u$ and rejected below a *mass-weighted* critical threshold $\theta^*_\sigma(m)-u$, where $u$ is the width of the boundary layer and $m\approx r\prod a_i$. The mass-weighted margin is 1-Lipschitz in $\theta$, stable in the tuning curves, and moves only between masses $m\pm\rho$ when the occupancy changes by total variation $\rho$.

So spikes estimate $\theta^*_\sigma(m)$, a stable relative of $\theta^*_\sigma$ that ignores intersections of tiny measure.

**Proposition 5.7 [proved] (Proposition 6, with Bernstein's inequality [cited]).** With position, plug-in rate maps estimate the whole persistent canonical form at margin $\varepsilon_T\approx\sqrt{2\log(2nG/\beta)/(M\,o_{\min})}$ with probability $1-\beta$. How many spikes that takes is stated two ways in the note: its summary table says margin 0.1 needs about 2000 expected peak spikes per spatial bin, while its worked example (n = 50 cells, G = 32 bins, β = 0.05) says about 9000, against roughly 75 for 40 laps at 15 Hz. Either way, rate maps from one session are far from certifying small margins.

## 5.5 Containment across thresholds

**Proposition 5.8 [proved] (Propositions 8, 8′).** With Chapter 4's dropout-corrected ratio, a containment that holds on the rate maps with margin $u$ is accepted from spikes at that threshold whatever the dropout, and one violated on occupancy at least $m_\theta$ with margin $u$ is rejected. The plain ratio stays above $\delta_j/(1-p_j)$ at every threshold. Proposition 8′ extends this to dropout shared across cells, using the conditional dropout estimate.

So Type-2 relations get threshold intervals from spikes, like Type 1 (`containment_sweep`).

## 5.6 Confidence bands

**Theorem 5.9 [proved] (Theorem 9, using known bootstrap results).** A lap bootstrap for normalised rate maps is asymptotically exact when each cell's rate map has a single peak bin (9a). With tied peaks it fails, and a relative band is a valid conservative replacement (9b).

In simulation: 90% coverage at nominal 90%, width 0.20 at 20 laps and 0.14 at 40 laps; with tied peaks, coverage 0.77 at nominal 0.90 **[numerical, simulation]**. Relations with margin above the band width are reported as certified.

## 5.7 Threshold and time scale together (round 6)

**Proposition 5.10 [proved] (Proposition 10).** Across threshold $\theta$ and time scale $s$, the Type-1 complexes form a bifiltration for Gaussian fields but not in general: a narrow secondary bump can make a pair's critical threshold fall as $s$ grows. So multiparameter persistence invariants are the wrong summary; the per-scale profiles $\theta^*_\sigma(s)$ (the vineyard of diagrams) are the right one.

**Theorem 5.11 [proved, with the stability theorem cited] (Theorem 11).** The profiles, margins and diagrams move by at most $2Lv\sqrt{2/\pi}\sqrt{s'^2-s^2}/M$ between scales $s$ and $s'$. Scales should be sampled uniformly in $s^2$. In checks, observed changes were at most 0.13 of the bound **[numerical, simulation]**.

**Proposition 5.12 [proved] (Proposition 12).** For Gaussian fields, in the coordinate $u=\log(-\log\theta)$ a change of scale is a per-cell shift by $\log(1+s^2/\tau_i^2)$, where $\tau_i$ is the spread of the cell's spike times within a pass. $\tau_i$ is estimable from spikes alone (3% error at 20 laps **[numerical, simulation]**), so each cell's spike-scale map can be put on the rate-map scale. In simulation the profile error at $s=0.2$ s fell from 0.28 to 0.05 **[numerical, simulation]**.

**Proposition 5.13 [proved; the dependence on $s$ numerical, simulation] (Proposition 14, round 7).** The binarise-and-test onset converges, with unlimited laps, to the onset of a noise-blurred ratio $\kappa_s(\theta)$, which depends on $s$. Calibrating the test cannot remove this. Test-based onsets should not be read as $\theta^*$.

**Proposition 5.14 [proved, checked numerically] (Proposition 13, round 7).** Under a Gaussian pass model (each pass crosses each field once), $\theta^*_{ij}=\exp(-\Delta^2/2(w_i+w_j)^2)$, $\theta^*_\sigma$ is the minimum over pairs, and containment holds below $\exp(-\Delta^2/2(w_j-w_i)^2)$. All of these are estimable from spike times within passes (centroid differences and spreads): no smoothing, no binarisation, and robust to changes of speed between laps (`gaussian_pass_model`). At 40 laps: bias ≤ 0.02, sd ≤ 0.04; skewed fields bias it by about 0.07 **[numerical, simulation]**.

## 5.8 On data

- **CA1, threshold-free comparison** (8 direction-runs, 2,888 unordered and 5,776 ordered pairs). The critical threshold $\theta^*_{ij}$ ranks spike-certified disjointness with AUC 0.86 (calibrated test); the persistence of a containment over thresholds ranks W2's acceptances with AUC 0.84; 79% of W2's containments hold at some map threshold, against a base rate of 26% **[numerical, data]**. The lap-bootstrap band is 0.5–1.0, so nothing is certified by margin **[numerical, data]**: CA1 cells with two fields of similar height have tied peaks.
- **CA1, maps at the spike time scale and the pass model** (PRs #39, #45). Measured by the within-pass SD, crossing times are 0.57 / 0.87 / 1.27 s and the correction looked negligible; but the SD overstates $\tau$ about threefold on CA1 (out-of-field spikes give heavy tails). With the robust spread IQR/1.349 (quartiles 0.19 / 0.27 / 0.40 s on 000044), the exponents $1/\kappa_i$ are 0.42 / 0.64 / 0.80, and the correction makes agreement worse (Spearman of $\theta^*$ against calibrated onset 0.53 → 0.31; containment AUC 0.84 → 0.77) **[numerical, data]**. A likely reason, not checked: a power below 1 lifts each map's low-rate background, so every corrected field grows; the Gaussian model fits field cores, not tails. Proposition 5.14's pass model with the robust $\tau$ recovers the maps' $\theta^*_{ij}$ from spike timing alone without bias, median error 0.14 (000044, 1,221 pairs) and 0.12 (001958, 4,707 pairs) **[numerical, data]**. A `robust=True` option in the library is pending (PR #47).
- **Taste, persistence as a filter.** Relations accepted at more than half of the activity thresholds are the most precise for every test (W2: 1,282 containments at 91%) **[numerical, data]**.

## Open

C3′: a check of the Gaussian pass model on data, a non-parametric scale-free version, and cells with two fields.
