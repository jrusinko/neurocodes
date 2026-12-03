# Chapter 5. Thresholds, time scales and persistence (W3)

*Source: [theory/persistent-canonical-form.md](../../theory/persistent-canonical-form.md). PRs #6, #13, #20, #24, #30, #38, #41. Labels as in the [manuscript README](../README.md#status-labels). Worked examples: [`worked_examples.py`](worked_examples.py) `5`; illustrations, not results.*

## 5.0 Definitions

- **Tuning curve, normalised curve, threshold field.** As in §2.5: $\lambda_i$ is cell $i$'s mean rate as a function of the stimulus, $\tilde\lambda_i=\lambda_i/\max\lambda_i\in[0,1]$, and $U_i(\theta)=\{x:\tilde\lambda_i(x)\ge\theta\}$. The code at threshold $\theta$ is $\mathcal C(\theta)$, its canonical form $CF(\theta)$.
- **Rate map.** An estimate of $\lambda_i$ on $G$ spatial bins: spike count in each bin divided by time spent there (occupancy $o_g$). $M$ is the peak rate, $o_{\min}$ the smallest occupancy.
- **Violation margin** of $f_{\sigma,\tau}$: with $b_f(x)=\min_{i\in\sigma}\tilde\lambda_i(x)$ and $a_f(x)=\max_{j\in\tau}\tilde\lambda_j(x)$ (and $-\infty$ for empty $\tau$),
$$g_f(\theta)=\max_x\min\big(b_f(x)-\theta,\ \theta-a_f(x)\big).$$
It is positive iff some stimulus violates $f$ at threshold $\theta$ (all of $\sigma$ above $\theta$, all of $\tau$ below).
- **Canonical margin.** $c_f(\theta)=\min\big(-g_f(\theta),\ \min_{k}g_{f/k}(\theta)\big)$, where $f/k$ drops neuron $k$'s factor. Positive iff $f$ holds and none of its divisors does, i.e. $f\in CF(\theta)$.
- **Persistent canonical form.** The family $\{(f,c_f)\}$; for each $f$, the set of thresholds where $c_f>0$ is a union of intervals (its *bars*), which `threshold_sweep` computes exactly.
- **Persistence diagram.** For a function of $\theta$, the birth and death thresholds of its bars; the *bottleneck distance* between two diagrams is the smallest $\varepsilon$ such that bars can be matched with endpoints moving by at most $\varepsilon$ (unmatched bars of length at most $2\varepsilon$).
- **Time scale.** Spikes are smoothed with a kernel of width $s$ (0.2 s in the pipeline) before thresholding. The animal's speed is $v$, a field's spatial width $w$.
- **Mass-weighted critical threshold** $\theta^*_\sigma(m)$: the highest threshold at which the fields of $\sigma$ overlap on occupancy mass at least $m$ (ignoring overlaps of tiny measure).
- **Within-pass spread** $\tau_i$: the standard deviation of cell $i$'s spike times within one pass through its field, in seconds; robustly estimated as IQR/1.349.
- **Lap bootstrap band.** Resample laps with replacement, recompute the normalised rate maps, and take the quantile of the sup-norm deviation: a band of half-width $b$ around each map.

## 5.1 Two arbitrary choices

The binary code depends on two choices that the stimulus does not make: the activity threshold (30% of the cell's peak) and the time scale (0.2 s smoothing). This chapter makes the canonical form a function of both, proves it stable, and separates what spikes can estimate from what needs position.

## 5.2 The canonical margin

**Definition 5.1.** For a relation $f$, the canonical margin $c_f(\theta)$ is a real-valued function of the threshold, positive exactly where $f$ is in the canonical form at threshold $\theta$ and negative where it is not (Lemma 2 of the note **[proved]**).

One function per relation encodes the whole canonical form at every threshold. `threshold_sweep` computes where $c_f>0$ exactly, as threshold intervals.

**Theorem 5.2 [proved] (stability, Theorem 1).** If every normalised tuning curve moves by at most $\varepsilon$ in the sup norm, every $c_f$ moves by at most $\varepsilon$, and $c_f$ is 1-Lipschitz in $\theta$. So the parts with margin above $\varepsilon$ survive, and nothing new appears outside margin $-\varepsilon$.

**Corollary 5.3 [cited, applied] (Theorem 2).** The 0-dimensional persistence diagrams of each $c_f$, and the Type-1 persistence diagram, move by at most $\varepsilon$ in bottleneck distance.

*Reading.* A bar of the canonical form whose margin is smaller than the error of the rate maps is not a finding.

> **Worked example 5.A (margins and bars of three Gaussian fields).** Cells 0 and 1 have Gaussian tuning curves centred at 40 and 60 cm with width 8 cm; cell 2 is wide, centred at 50 cm with width 20 cm. For $f=x_0x_1$ (disjointness of the two narrow fields), $b_f(x)=\min(\tilde\lambda_0,\tilde\lambda_1)$ peaks at 50 cm with value $\theta^*=0.4578$ (Example 2.E), and $g_f(\theta)=\theta^*-\theta$. Its divisors $x_0$ and $x_1$ have $g=1-\theta>0$. So $c_f(\theta)=\theta-0.4578$ for $\theta<1$: `canonical_margin` gives $c_f(0.3)=-0.158$ (the fields overlap; not in the canonical form) and $c_f(0.6)=+0.142$ (disjoint, with 0.142 to spare). `threshold_sweep` on a 0.02 cm grid returns the bars
>
> | relation | canonical for $\theta$ in | closed form |
> |---|---|---|
> | $U_0\subseteq U_2$, $U_1\subseteq U_2$ | $[0.05,\,0.707]$ | $\exp(-10^2/(2\cdot12^2))=0.7066$ |
> | $U_0\cap U_1=\emptyset$ | $[0.458,\,1]$ | $\exp(-20^2/(8\cdot8^2))=0.4578$ |
> | $U_0\cap U_2=\emptyset$, $U_1\cap U_2=\emptyset$ | $[0.938,\,1]$ | $\exp(-10^2/(2\cdot28^2))=0.9382$ |
>
> (The sweep also reports slivers of width 0.0003 next to 0.707, an artefact of the grid.) Between 0.707 and 0.938 a narrow field overlaps the wide one without being inside it, and no pairwise relation between them holds. Reading the bars: a relation with a long bar, like $U_0\cap U_1=\emptyset$ (from 0.46 up), is a robust feature of the cover; one with a bar of length 0.01 is not, unless the rate maps are known to that precision (Theorem 5.2).

## 5.3 Time scale is spatial width

**Theorem 5.4 [proved] (Theorem 3).** On straight runs at speed $v$, smoothing spikes in time with a kernel of width $s$ is the same as smoothing the tuning curves in space with width $vs$. For Gaussian fields of width $w$ this widens each field to $\sqrt{w^2+v^2s^2}$, so the spike code at threshold $\theta$ is the rate-map code at the cell-dependent threshold $\theta^{1+(vs/w)^2}$. A Lipschitz bound covers general fields.

At the pipeline's defaults ($s=0.2$ s, $v\approx0.4$ m/s, $w\approx8$ cm), "30% of peak" in the spike code is about 9% of peak on the rate map.

> **Worked example 5.B (the exponent $1+(vs/w)^2$).** At $v=0.4$ m/s and $s=0.2$ s, temporal smoothing blurs by $vs=8$ cm. For a field of width $w=8$ cm the exponent is $1+(8/8)^2=2$, so 30% of peak in the spike code is $0.3^2=0.090$ of peak on the map. For $w=12$ cm the exponent is 1.444 and the map threshold 0.176; for a narrow $w=4$ cm field it is 5 and $0.3^5=0.002$, practically the whole track. Narrow fields are widened far more than wide ones, so the spike code at a single threshold does not correspond to the map code at any single threshold. On CA1, rerunning the comparison with 10% map fields made the bit-flip model fit much better, because much of the apparent noise at 30% was this mismatch **[numerical, data]** (Chapter 8).

## 5.4 What spikes can and cannot estimate

**Proposition 5.5 [proved] (Proposition 4).** From spikes alone, the plug-in estimate of a critical threshold (a maximum over time bins) is inconsistent: it converges to the top of the noise.

**Proposition 5.6 [proved] (Propositions 5, 7).** From spikes, the Type-1 relation $x_\sigma$ is accepted in the limit above $\theta^*_\sigma+u$ and rejected below a *mass-weighted* critical threshold $\theta^*_\sigma(m)-u$, where $u$ is the width of the boundary layer and $m\approx r\prod a_i$. The mass-weighted margin is 1-Lipschitz in $\theta$, stable in the tuning curves, and moves only between masses $m\pm\rho$ when the occupancy changes by total variation $\rho$.

So spikes estimate $\theta^*_\sigma(m)$, a stable relative of $\theta^*_\sigma$ that ignores intersections of tiny measure.

**Proposition 5.7 [proved] (Proposition 6, with Bernstein's inequality [cited]).** With position, plug-in rate maps estimate the whole persistent canonical form at margin $\varepsilon_T\approx\sqrt{2\log(2nG/\beta)/(M\,o_{\min})}$ with probability $1-\beta$. How many spikes that takes is stated two ways in the note: its summary table says margin 0.1 needs about 2000 expected peak spikes per spatial bin, while its worked example (n = 50 cells, G = 32 bins, β = 0.05) says about 9000, against roughly 75 for 40 laps at 15 Hz. Either way, rate maps from one session are far from certifying small margins.

> **Worked example 5.C (inverting the margin formula).** Solving $\varepsilon_T=\sqrt{2\log(2nG/\beta)/(M\,o_{\min})}$ for $\varepsilon_T=0.1$ with $n=50$, $G=32$, $\beta=0.05$ gives $M\,o_{\min}=2\ln(64{,}000)/0.01=2{,}213$ expected peak spikes per spatial bin, the order of the summary table's "about 2000". The note's worked example arrives at about 9000 for the same inputs (README, source discrepancy 2); this textbook does not resolve the difference, which presumably lies in constants dropped from the displayed approximation. Against either, 40 laps at 15 Hz give roughly 75.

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

> **Worked example 5.D (the pass model's formulas).** Two fields 20 cm apart with widths 8 and 8 cm: $\theta^*_{ij}=\exp(-20^2/(2\cdot16^2))=0.4578$, the same number as Example 2.E, as it must be (for equal widths the curves cross at the midpoint). Equal widths never give a containment. With widths 6 and 10 cm, still 20 cm apart, $\theta^*_{ij}$ is again 0.4578 (it depends on $w_i+w_j$), and the narrow field is inside the wide one only below $\exp(-20^2/(2\cdot4^2))=3.7\times10^{-6}$, i.e. never in practice. With widths 5 and 10 cm and centres 4 cm apart, the fields overlap up to $\theta^*=0.9651$ and the containment holds below 0.7261 (Example 2.E again). In the pass model the ratios $\Delta/(w_i\pm w_j)$ come from within-pass spike times alone: the difference of the two cells' mean spike times in the same pass, over the sum or difference of their spreads $\tau_i,\tau_j$, so speed cancels as long as it is constant within a pass.

## 5.8 On data

- **CA1, threshold-free comparison** (8 direction-runs, 2,888 unordered and 5,776 ordered pairs). The critical threshold $\theta^*_{ij}$ ranks spike-certified disjointness with AUC 0.86 (calibrated test); the persistence of a containment over thresholds ranks W2's acceptances with AUC 0.84; 79% of W2's containments hold at some map threshold, against a base rate of 26% **[numerical, data]**. The lap-bootstrap band is 0.5–1.0, so nothing is certified by margin **[numerical, data]**: CA1 cells with two fields of similar height have tied peaks.
- **CA1, maps at the spike time scale and the pass model** (PRs #39, #45). Measured by the within-pass SD, crossing times are 0.57 / 0.87 / 1.27 s and the correction looked negligible; but the SD overstates $\tau$ about threefold on CA1 (out-of-field spikes give heavy tails). With the robust spread IQR/1.349 (quartiles 0.19 / 0.27 / 0.40 s on 000044), the exponents $1/\kappa_i$ are 0.42 / 0.64 / 0.80, and the correction makes agreement worse (Spearman of $\theta^*$ against calibrated onset 0.53 → 0.31; containment AUC 0.84 → 0.77) **[numerical, data]**. A likely reason, not checked: a power below 1 lifts each map's low-rate background, so every corrected field grows; the Gaussian model fits field cores, not tails. Proposition 5.14's pass model with the robust $\tau$ recovers the maps' $\theta^*_{ij}$ from spike timing alone without bias, median error 0.14 (000044, 1,221 pairs) and 0.12 (001958, 4,707 pairs) **[numerical, data]**. A `robust=True` option in the library is pending (PR #47).
- **Taste, persistence as a filter.** Relations accepted at more than half of the activity thresholds are the most precise for every test (W2: 1,282 containments at 91%) **[numerical, data]**.

## Exercises

1. In Example 5.A, compute $c_f(\theta)$ for $f=x_0(1-x_2)$ (the containment $U_0\subseteq U_2$) at $\theta=0.5$ and $\theta=0.8$, and check the signs against the table.
2. Show from the definition that $c_f$ is 1-Lipschitz in $\theta$ (Lemma 2(3) of the note).
3. With Example 5.B's numbers, at what spike-code threshold does a $w=12$ cm field correspond to 30% of peak on the map?

## Open

C3′: a check of the Gaussian pass model on data, a non-parametric scale-free version, and cells with two fields.
