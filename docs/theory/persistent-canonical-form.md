# The persistent canonical form (OP5)

*Research notes, 1 December 2026, workstream W3. These notes answer open problem 5 of the [research update](research-update-2026-12.md#3-open-problems-that-would-support-the-project): define a canonical form that persists across thresholds and time scales, prove that it is stable, and say which parts can be estimated from spikes. They build on Theorem 8 of [statistical-canonical-form.md](statistical-canonical-form.md) (cited as T8). The software is `neurocodes.threshold`; numerical checks are in [`persistent_checks.py`](persistent_checks.py) (run `python docs/theory/persistent_checks.py`, about 5 seconds; CI runs it).*

**Status labels** are as in the earlier notes: *Proved here* (complete proof below, elementary), *Known* (cited, used as stated), *Checked numerically* (supports, does not prove), *Conjecture* (no proof claimed).

## Summary

| # | Result | Status | What it means for the project |
|---|---|---|---|
| D1 | The **canonical margin** c_f(θ) of a relation f: positive exactly where f is in the canonical form at threshold θ, negative where it is not | Definition; Lemma 2 proved here, checked numerically | One real-valued function per relation encodes the whole canonical form at every threshold. `threshold_sweep` computes where c_f > 0 exactly, as threshold intervals. |
| T1 | **Stability.** If every normalised tuning curve moves by at most ε in the sup norm, every c_f moves by at most ε, and c_f is 1-Lipschitz in θ. So the parts with margin > ε survive, and nothing new appears outside margin −ε | Proved here, checked numerically | Report relations with their margin. A bar of the canonical form whose margin is below the error of the rate maps is not a finding. |
| T2 | The 0-dimensional persistence diagrams of each c_f, and the Type-1 persistence diagram, move by at most ε in bottleneck distance | Known theorem, applied; checked numerically | `type1_persistence` and `bottleneck_distance` give threshold-free summaries with a guarantee. |
| T3 | **Time scale.** On straight runs at speed v, smoothing spikes in time with a kernel of width s is the same as smoothing the tuning curves in space with width v·s. For Gaussian fields this widens each field to √(w² + v²s²), so the spike code at threshold θ is the rate-map code at the cell-dependent threshold θ^{1+(vs/w)²}. A Lipschitz bound covers general fields | Proved here, checked numerically | At the pipeline's default (s = 0.2 s, v ≈ 0.4 m/s, w ≈ 8 cm), "30% of peak" in the spike code means about 9% of peak on the rate map. Truth and inferred codes should be compared at matched scales. |
| P4 | From spikes alone, the plug-in estimate of a critical threshold (maximum over time bins) is inconsistent: it converges to the top of the noise, not to θ* | Proved here, checked numerically | The exact sweep must not be run on spike-derived rates. Use the test-based sweep. |
| P5 | From spikes, the Type-1 relation x_σ is accepted (in the limit of data) above θ*_σ + u and rejected below a **mass-weighted** critical threshold θ*_σ(m) − u, where u is the width of the boundary layer and m ≈ r·∏ aᵢ | Proved here, checked numerically | What spikes estimate is θ*_σ(m), a stable relative of θ*_σ that ignores intersections of tiny measure. |
| P6 | With position, plug-in rate maps estimate the whole persistent canonical form at margin ε_T ≈ √(2 log(2nG/β) / (M·o_min)) with probability 1 − β | Proved here (Bernstein's inequality is Known), checked numerically | Certifying margin 0.1 needs about 2000 expected peak spikes per spatial bin. Smoothing the maps trades this against the bias of T3. |
| P7 | **Mass-weighted margin** g_f^(m), c_f^(m) (round 2): 1-Lipschitz in θ, moves ≤ ε under sup-norm ε, moves only between masses m ± ρ when the occupancy changes by total variation ρ; c_f^(m) > 0 means f is in the canonical form of "relations violated on mass < m"; for Type 1 it is θ*_σ(m) − θ | Proved here, checked numerically | A margin that ignores atoms of mass below m, as the spike data do. With position it is estimable at the rate of the rate maps. |
| B1 | **Lap-bootstrap band** for normalised rate maps: 90% coverage at nominal 90% in simulation; width 0.20 at 20 laps and 0.14 at 40 laps. Round 4: proved asymptotically exact when each cell's rate map has a single peak bin (Theorem 9a), with a tie-robust conservative variant (9b); tied peaks do break the plain band (coverage 0.77 at nominal 0.90) | Proved here (Theorem 9, using Known bootstrap results), checked numerically | About 20 times tighter than Proposition 6. Relations with margin above the band width are reported as certified (`BootstrapBand.certified`). |
| P8 | **Containment across thresholds from spikes** (round 3, C1). With W2's dropout-corrected ratio, a containment that holds on the rate maps with margin u (g_f(θ) < −u) is accepted from spikes at θ whatever the dropout, and one violated on occupancy at least m_θ with margin u is rejected. The plain ratio stays above δ_j/(1 − p_j) at every threshold | Proved here, checked numerically | Type-2 relations get threshold intervals from spikes, like Type 1. `containment_sweep` runs W2's test at each threshold. |
| P8′ | Round 5: Proposition 8 holds for dropout **shared** across cells (any joint law of lap gains), with δ_j replaced by the conditional dropout δ_{j\|i}, when j's dropout is estimated on i's up laps (W2's conditional estimate, the default with lap ids) | Proved here, checked numerically | Containment intervals from spikes are valid under shared dropout too. |
| P10 | Round 6 (C3): across threshold θ and time scale s, the Type-1 complexes form a bifiltration for Gaussian fields but **not in general** (a narrow secondary bump makes a pair's critical threshold fall with s) | Proved here, checked numerically | Multiparameter invariants are the wrong summary. Use the per-scale profiles θ*_σ(s), equivalently the vineyard of diagrams. |
| T11 | **Stability in the scale**: the profiles, margins and diagrams move by at most 2·L·v·√(2/π)·√(s′² − s²)/M between scales s and s′ | Proved here (stability theorem Known), checked numerically | Sample scales uniformly in s². Observed changes were at most 0.13 of the bound. |
| P12 | For Gaussian fields, in coordinates u = log(−log θ) a change of scale is a per-cell shift by log(1 + s²/τᵢ²). τᵢ, the spread of a cell's spike times within a pass, is **estimable from spikes alone** (3% error at 20 laps) | Proved here, checked numerically | Rescaling each cell's normalised rates by κᵢ = 1 + s²/τᵢ² puts spike-scale maps on the rate-map scale. In simulation, profile error at s = 0.2 s fell from 0.28 to 0.05. Making test-based onsets scale-free remains open. |
| P13 | Round 7: under a **Gaussian pass model** (each pass crosses each field once), θ*_ij = exp(−Δ²/2(w_i+w_j)²), θ*_σ = min over pairs, and containment holds below exp(−Δ²/2(w_j−w_i)²). All of these are estimable from spike times alone (centroid differences and spreads within a pass): no smoothing, no binarisation, robust to changes of speed between laps | Proved here, checked numerically | Scale-free spike-only θ*: bias ≤ 0.02, sd ≤ 0.04 at 40 laps (`gaussian_pass_model`). Skewed fields bias it (0.07). |
| P14 | The binarise-and-test onset converges to the onset of a noise-blurred ratio κ_s(θ), which depends on s. Calibrating the test cannot remove this | Proved here (limit); checked numerically (s-dependence) | Do not read test-based onsets as θ*. Report them as a non-parametric check alongside P13. |
| P15 | Round 8 (C3′): a **pass mixture model** (Gaussian field(s) plus uniform background, fitted by EM) replaces trimming; up to two fields per cell (BIC); θ*_σ = max_t min_i f_i(t) for any curves (Lemma 15); a spike-only **model check** (PIT and skewness, parametric bootstrap) | Lemma 15 proved here; the fit and the check checked numerically (check 17) | `gaussian_pass_model(..., robust="mixture", max_fields=2)` plus `pass_model_check`. Bias of θ* at most 0.08 up to 2 Hz background (trimming: 0.56); second fields found in 20 of 20 sessions; false flags about 0.06 at α = 0.05. |
| P16 | Round 9 (C3″): **speed-aware passes.** Stretching each complete pass to the mean duration makes every cell's within-pass spike-time distribution the same in every pass, whatever the speed; the pass model's thresholds then equal the spatial ones exactly | Proved here (Poisson mapping theorem Known); checked numerically (check 18) | Use `rescale=True` on end-to-end laps. At speeds 0.2–0.6 m/s it cut the worst θ* bias from 0.22 to 0.03 and the model check's false flags from 0.36 to 0. |

**Literature.** The threshold filtration is close in spirit to the clique-topology method of Giusti, Pastalkova, Curto and Itskov (PNAS 2015), which filters a correlation matrix by its entries; the canonical-form version here is, as far as the December 2026 search went (alphaXiv and OpenAlex; see the research update), not in the literature. No further search was done for this note, so this is not a novelty claim.

## 0. Setting

$X$ is a compact metric space (a track, an arena, or a finite set of stimuli, such as the visited spatial bins of a rate map). Each neuron $i\in[n]$ has a continuous normalised tuning curve $\tilde\lambda_i:X\to[0,1]$ with $\max_X\tilde\lambda_i=1$. At threshold $\theta\in(0,1]$ the receptive fields are $U_i(\theta)=\{x:\tilde\lambda_i(x)\ge\theta\}$, the codeword at $x$ is $w_\theta(x)=\{i:\tilde\lambda_i(x)\ge\theta\}$, and $\mathcal C(\theta)=\{w_\theta(x):x\in X\}$, as in T8. (Here every point counts, not only points of positive measure; Section 4 returns to measure.) $J(\theta)$ is the neural ideal of $\mathcal C(\theta)$ and $CF(\theta)$ its canonical form.

For disjoint $\sigma,\tau\subseteq[n]$ let $f=f_{\sigma,\tau}=x_\sigma\prod_{j\in\tau}(1-x_j)$ and
$$b_f(x)=\min_{i\in\sigma}\tilde\lambda_i(x)\ \ (+\infty\text{ if }\sigma=\emptyset),\qquad a_f(x)=\max_{j\in\tau}\tilde\lambda_j(x)\ \ (-\infty\text{ if }\tau=\emptyset).$$
Then $f(w_\theta(x))=1$ iff $\sigma\subseteq w_\theta(x)$ and $\tau\cap w_\theta(x)=\emptyset$, i.e.
$$f(w_\theta(x))=1\iff a_f(x)<\theta\le b_f(x).\tag{0.1}$$
So $f\notin J(\theta)$ iff $\theta\in\bigcup_{x}(a_f(x),b_f(x)]$. For $f=x_\sigma$ this is $(0,\theta^*_\sigma]$ with $\theta^*_\sigma=\max_x\min_{i\in\sigma}\tilde\lambda_i(x)$, which is T8(b).

## 1. The canonical margin

**Definition 1.** The *violation margin* of $f$ is
$$g_f(\theta)=\max_{x\in X}\ \min\big(b_f(x)-\theta,\ \theta-a_f(x)\big)\in\mathbb R\cup\{+\infty\},$$
with $g_1\equiv+\infty$ for the constant $1$ ($\sigma=\tau=\emptyset$). For $f$ of degree $\ge1$ write $f/k$ for $f$ with the factor of neuron $k\in\sigma\cup\tau$ removed. The *canonical margin* is
$$c_f(\theta)=\min\Big(-g_f(\theta),\ \min_{k\in\sigma\cup\tau}g_{f/k}(\theta)\Big).$$
The **persistent canonical form** (PCF) is the family $\{(f,c_f)\}$ over all pseudo-monomials $f$ (in practice, those of degree $\le D$), and the *canonical-form set* of $f$ is $I_f=\{\theta:f\in CF(\theta)\}$.

The maximum in $g_f$ exists: $a_f$ and $b_f$ are continuous (finite maxima and minima of continuous functions), so the function of $x$ inside is continuous on the compact $X$. If $f$ is not constant, $g_f$ is finite: with $\sigma\ne\emptyset$ the inner function is at most $1-\theta$, and with $\sigma=\emptyset\ne\tau$ it equals $\theta-a_f(x)$, which is finite.

**Lemma 2 (Proved here).** For $f$ of degree $\ge1$ and $\theta\in(0,1]$:

1. $g_f(\theta)>0\Rightarrow f\notin J(\theta)$, and $g_f(\theta)<0\Rightarrow f\in J(\theta)$.
2. $c_f(\theta)>0\Rightarrow f\in CF(\theta)$, and $c_f(\theta)<0\Rightarrow f\notin CF(\theta)$.
3. $g_f$ and $c_f$ are 1-Lipschitz in $\theta$.

*Proof.* (1) If $g_f(\theta)>0$, some $x$ has $b_f(x)>\theta$ and $a_f(x)<\theta$, so by (0.1) the word at $x$ violates $f$. If $g_f(\theta)<0$, every $x$ has $b_f(x)<\theta$ or $a_f(x)>\theta$, so by (0.1) no word violates $f$, i.e. $f$ vanishes on $\mathcal C(\theta)$, which for a pseudo-monomial is membership in $J(\theta)$ (Curto, Itskov, Veliz-Cuba, Youngs 2013, Lemma 4.2, *Known*).

(2) $f\in CF(\theta)$ iff $f\in J(\theta)$ and no proper pseudo-monomial divisor of $f$ lies in $J(\theta)$. Every proper divisor $f'$ divides some $f/k$, and if $f'\in J$ then $f/k\in J$ (an ideal contains multiples). So $f\in CF(\theta)$ iff $f\in J(\theta)$ and $f/k\notin J(\theta)$ for every $k$. When $\deg f=1$, $f/k=1$, which is not in $J(\theta)$ because $\mathcal C(\theta)\neq\emptyset$, matching $g_1=+\infty$. Now apply (1) to $f$ and to each $f/k$: $c_f>0$ gives $g_f<0$ and all $g_{f/k}>0$; $c_f<0$ gives $g_f>0$ or some $g_{f/k}<0$.

(3) For fixed $x$, $\theta\mapsto\min(b_f(x)-\theta,\theta-a_f(x))$ is 1-Lipschitz (a minimum of functions with slopes $\pm1$, or a single one when $a$ or $b$ is infinite), and a pointwise maximum of 1-Lipschitz functions is 1-Lipschitz. $c_f$ is a minimum of finitely many such functions and of $+\infty$ constants, with at least one finite term ($-g_f$). $\square$

**Remark 2.1 (the scanned family).** The pipeline scans only $\sigma\ne\emptyset$ (Type-3 relations are vacuous whenever some stimulus activates no cell, Remark 0.2 of the earlier notes). The same proof shows that if $c_f$ is defined with the divisors $f/k$ that have $\sigma=\emptyset$ left out, its sign decides membership in the set of *minimal elements of $J(\theta)$ among pseudo-monomials with $\sigma\neq\emptyset$*, which is what `threshold_sweep` and `significant_relations` both compute. Check 1 confirms the sign rule on 13,125 (relation, threshold) pairs.

**Remark 2.2 (what the software computes).** By (0.1), $\{g_f>s\}=\bigcup_x\big(a_f(x)+s,\ b_f(x)-s\big)$ and $\{g_f<s\}$ is the complement of $\bigcup_x[a_f(x)+s,\ b_f(x)-s]$. So for any margin $m$,
$$\{c_f>m\}=\Big(\bigcup_x[a_f(x)-m,\ b_f(x)+m]\Big)^{c}\ \cap\ \bigcap_k\ \bigcup_x\big(a_{f/k}(x)+m,\ b_{f/k}(x)-m\big),$$
a finite union of intervals when $X$ is finite. `ThresholdSweep.bars` holds $\{c_f>0\}$ (up to endpoints), and `ThresholdSweep.robust(f, m)` holds $\{c_f>m\}$ for any $m$, including negative $m$.

**Examples.** *Type 1, $f=x_\sigma$, $|\sigma|\ge2$*: $g_f(\theta)=\theta^*_\sigma-\theta$ and $g_{f/k}=\theta^*_{\sigma\setminus k}-\theta$, so
$$c_{x_\sigma}(\theta)=\min\big(\theta-\theta^*_\sigma,\ \min_k\theta^*_{\sigma\setminus k}-\theta\big),\qquad I_{x_\sigma}=\big(\theta^*_\sigma,\ \min_k\theta^*_{\sigma\setminus k}\big]:$$
the lifetime of $\sigma$ as a *minimal non-face* of the code's simplicial complex. Its height $\max c$ is half the bar's length. (For $|\sigma|=1$, $x_i$ never holds since $\max\tilde\lambda_i=1$.) *Type 2, $f=x_i(1-x_j)$*: $g_f(\theta)=\max_x\min(\tilde\lambda_i(x)-\theta,\theta-\tilde\lambda_j(x))$; for Gaussian fields with $w_j>w_i$ the containment $U_i\subseteq U_j$ holds on $(0,\theta_c]$ with $\theta_c=\exp(-(c_i-c_j)^2/2(w_j-w_i)^2)$ (T8(c)), which `test_gaussian_containment_interval_theorem_8c` reproduces. A Type-2 bar can be arbitrarily short, and then its height is small, which is the point of the next theorem.

## 2. Stability

**Theorem 1 (Proved here; checked numerically).** Let $\tilde\lambda,\tilde\lambda'$ be two families of normalised tuning curves on the same $X$ with $\|\tilde\lambda_i-\tilde\lambda'_i\|_\infty\le\varepsilon$ for all $i$. Then for every pseudo-monomial $f$ and every $\theta$,
$$|g_f(\theta)-g'_f(\theta)|\le\varepsilon,\qquad|c_f(\theta)-c'_f(\theta)|\le\varepsilon,$$
and consequently
$$\{c_f>\varepsilon\}\ \subseteq\ \{c'_f>0\}\ \subseteq\ I'_f\ \subseteq\ \{c'_f\ge0\}\ \subseteq\ \{c_f\ge-\varepsilon\}.$$
In words: wherever $f$ is in the canonical form with margin more than $\varepsilon$, it stays there under any $\varepsilon$-perturbation, and the perturbed canonical form contains $f$ only where the original margin is at least $-\varepsilon$. By Lemma 2(3), a bar of $\{c_f>0\}$ of height $h$ (the maximum of $c_f$ on it) has length at least $2h$ unless it touches the ends of the threshold range, and for $h>\varepsilon$ it survives as a bar of the perturbed form containing $\{c_f>\varepsilon\}$.

*Proof.* Minimum and maximum are 1-Lipschitz for the sup norm, so $|a_f(x)-a'_f(x)|\le\varepsilon$ and $|b_f(x)-b'_f(x)|\le\varepsilon$ wherever they are finite (where infinite they are equal). Then $|\min(b-\theta,\theta-a)-\min(b'-\theta,\theta-a')|\le\varepsilon$ pointwise, and taking the maximum over $x$ preserves the bound. $c_f$ is a minimum of finitely many such terms (and $+\infty$ constants, which are the same for both), so it also moves by at most $\varepsilon$. The inclusions follow from Lemma 2(2). $\square$

**Lemma 3 (normalisation; Proved here).** If raw rates satisfy $\|\lambda_i-\lambda'_i\|_\infty\le\delta$ and $M=\max\lambda_i>\delta$, then $\|\lambda_i/M-\lambda'_i/M'\|_\infty\le2\delta/(M-\delta)$, where $M'=\max\lambda'_i$.

*Proof.* $|M-M'|\le\delta$, so $M'\ge M-\delta$, and $|\lambda/M-\lambda'/M'|\le|\lambda-\lambda'|/M'+(\lambda/M)\,|M-M'|/M'\le2\delta/M'$. $\square$

**Theorem 2 (Known theorem, applied; checked numerically).** (a) For finite $X$, each $c_f$ is piecewise linear on $[\theta_{\min},1]$, so it has a well-defined 0-dimensional superlevel-set persistence diagram $\mathrm{Dgm}(c_f)$, and $d_B(\mathrm{Dgm}(c_f),\mathrm{Dgm}(c'_f))\le\|c_f-c'_f\|_\infty\le\varepsilon$ by the stability theorem of Cohen-Steiner, Edelsbrunner and Harer (*Stability of persistence diagrams*, Discrete Comput. Geom. 37, 2007), for tame functions. (b) For the Type-1 filtration (simplex $\sigma$ enters as $\theta$ decreases past $\theta^*_\sigma$, T8(b)), $d_B\le\max_\sigma|\theta^*_\sigma-\theta'^*_\sigma|\le\varepsilon$, by the same theorem in its form for filtrations of a fixed simplicial complex (the filtration is monotone because $\theta^*_\tau\ge\theta^*_\sigma$ for $\tau\subseteq\sigma$).

*Implementation note.* `type1_persistence` stops at $\theta_{\min}$ and only builds simplices with $\theta^*_\sigma\ge\theta_{\min}$; classes alive at $\theta_{\min}$ are reported as dying there. That diagram equals the diagram of the filtration clipped at $\theta_{\min}$ (every value replaced by $\max(\theta^*_\sigma,\theta_{\min})$) apart from zero-length pairs, and clipping is 1-Lipschitz, so (b) applies to it; `bottleneck_distance(..., truncated=True)` compares these diagrams. Check 3: on 20 random perturbations, the bottleneck distance was at most $0.50\,\varepsilon$.

## 3. Time scale and bin size

The spike pipeline does not see $\tilde\lambda_i(x)$. It sees smoothed rates in time bins: counts in bins of width $b$, convolved with a Gaussian of width $s$ seconds, renormalised at the ends of each lap (`smoothed_rates`). Without spiking noise, the value at time $t$ is an average $\lambda_{i,s}(t)=\int\lambda_i(x(u))\,K_t(du)$ of the tuning curve along the path, where $K_t$ is a probability measure (binning, then the kernel, then the edge correction).

**Theorem 3 (Proved here; checked numerically).**

(a) *Straight runs.* If on the support of $K_t$ the path is $x(u)=x(t)+v(u-t)e$ (constant speed $v$, direction $e$), then $\lambda_{i,s}(t)=\int\lambda_i(x(t)+vye)\,K_t(t+dy)$: smoothing in time with kernel $K$ is smoothing in space, along the path, with the kernel rescaled by $v$.

(b) *Gaussian fields.* On a linear track, if $\lambda_i(x)=M_i\exp(-(x-c_i)^2/2w_i^2)$ and $K_t$ is a Gaussian of width $s$ (no binning, interior times), then $\lambda_{i,s}(t)=M_i\frac{w_i}{w_i'}\exp(-(x(t)-c_i)^2/2w_i'^2)$ with $w_i'=\sqrt{w_i^2+v^2s^2}$. After normalisation, the spike field at threshold $\theta$ is the rate-map field at threshold
$$\theta_i'=\theta^{\,1+(vs/w_i)^2},$$
which depends on the cell.

(c) *General bound.* Let $T$ be the set of bin centres, $\eta$ such that every point of $X$ is within $\eta$ of some $x(t)$, $t\in T$, $L_i$ the Lipschitz constant of $\lambda_i$, $m_1=\sup_t\int|u-t|\,K_t(du)$, $\delta_i=L_ivm_1$, and $\Delta_i=\delta_i+L_i\eta<M_i$. Then the canonical margins computed from the smoothed rates on $T$ and from $\tilde\lambda$ on $X$ satisfy
$$|c^{(s)}_f(\theta)-c_f(\theta)|\le\max_i\frac{2\delta_i+L_i\eta}{M_i-\Delta_i}+\max_i\frac{L_i}{M_i}\,\eta .$$

*Proof.* (a) Substitute $u=t+y$. (b) By (a), $\lambda_{i,s}(t)$ is the convolution of $\lambda_i$ with a Gaussian of width $vs$, evaluated at $x(t)$, and the convolution of Gaussians of widths $w_i$ and $vs$ is a Gaussian of width $w_i'$ with mass $M_iw_i\sqrt{2\pi}$ (a standard identity). Normalising removes the factor $w_i/w_i'$. Then $\{x:\exp(-(x-c)^2/2w'^2)\ge\theta\}=\{|x-c|\le w'\sqrt{2\ln(1/\theta)}\}$, which equals $\{|x-c|\le w\sqrt{2\ln(1/\theta')}\}$ exactly when $w^2\ln(1/\theta')=w'^2\ln(1/\theta)$.
(c) $|\lambda_i(x(u))-\lambda_i(x(t))|\le L_iv|u-t|$, so $|\lambda_{i,s}(t)-\lambda_i(x(t))|\le\delta_i$. The path maximum $\max_{t\in T}\lambda_i(x(t))$ is within $L_i\eta$ of $M_i$, so the maximum $M_{i,s}$ of the smoothed rates over $T$ satisfies $|M_{i,s}-M_i|\le\Delta_i$. As in Lemma 3, $|\lambda_{i,s}(t)/M_{i,s}-\lambda_i(x(t))/M_i|\le(\delta_i+\Delta_i)/(M_i-\Delta_i)$. By Theorem 1 applied on the point set $T$, the margins from the smoothed rates and from $\tilde\lambda$ restricted to $\{x(t):t\in T\}$ differ by at most the first term. Finally, $x\mapsto\min(b_f(x)-\theta,\theta-a_f(x))$ is $\max_iL_i/M_i$-Lipschitz, so its maximum over an $\eta$-dense subset is within $\max_i(L_i/M_i)\eta$ of its maximum over $X$; the same holds for every $g_{f/k}$, hence for $c_f$. $\square$

**What the check shows (check 4).** Four laps at 0.4 m/s, five Gaussian fields of widths 7–12 cm, expected (noise-free) counts in 5 ms bins. The identity (b) holds on interior bins to within 0.2% of the peak. The bound (c) holds but is loose and becomes vacuous above $s\approx0.1$ s; the actual change in the canonical margins is 0.003, 0.016, 0.076, 0.226 and 0.359 for $s=$ 0.01, 0.05, 0.1, 0.2 and 0.3 s. **So the time scale is not a small perturbation at the pipeline's default $s=0.2$ s**: by (b), with $vs=8$ cm and $w=8$ cm, the spike code at 30% of peak corresponds to the rate-map code at $0.3^2=0.09$ of peak, while narrower fields are widened more than wider ones. The example `examples/threshold_sweep_simulated.py` shows the consequence: spike-based Type-1 onsets rise with $s$.

**Recommendation for W6.** Compare spike-derived relations with rate maps smoothed in space by the matching width $v s$ (or compare the two sweeps, which needs no single threshold), and report the scale. Binning adds a box of width $b$, i.e. variance $b^2/12$, so the effective spatial width is about $v\sqrt{s^2+b^2/12}$.

**The two-parameter form.** Writing $c_f(\theta,s)$ for the margin of the time-domain code at threshold $\theta$ and scale $s$, Theorem 3 makes $(\theta,s)\mapsto c_f(\theta,s)$ 1-Lipschitz in $\theta$ and continuous at $s=0$ with $c_f(\theta,0)=c_f(\theta)$ (as $\eta\to0$). Whether it has a useful two-parameter persistence summary is Conjecture C3 below. The software provides the spike-side object at a grid of $(\theta,s)$: `multiscale_spike_sweep`.

## 4. What can be estimated

### 4.1 From spikes alone, the plug-in is wrong

**Proposition 4 (Proved here; checked numerically).** Let $\hat r_i(t)$ be normalised smoothed rates from spikes, and $\hat\theta_\sigma=\max_{t\le T}\min_{i\in\sigma}\hat r_i(t)$ the plug-in critical threshold. Suppose the bins are stationary and $m$-dependent and, for some $\theta'$, $q=\Pr(\min_{i\in\sigma}\hat r_i(t)\ge\theta')>0$. Then $\Pr(\hat\theta_\sigma<\theta')\le(1-q)^{\lfloor T/(m+1)\rfloor}\to0$.

*Proof.* The bins $t=1,m+2,2m+3,\dots$ are independent, there are $\lfloor T/(m+1)\rfloor$ of them at least, and $\hat\theta_\sigma<\theta'$ requires each of them to miss the event. $\square$

So as recordings get longer $\hat\theta_\sigma$ converges to the top of the support of the noisy statistic, which is above $\theta^*_\sigma$ whenever background spiking can make the cells look co-active. In check 5 two cells with far-apart fields ($\theta^*=0$) and 0.5 Hz background give plug-in values 0.17, 0.23, 0.25 at 10, 40 and 160 laps. The exact sweep is for rate maps; spikes need the test-based sweep.

### 4.2 From spikes alone, the test-based sweep estimates a mass-weighted threshold

Now use measure. Let $\mu$ be the occupancy distribution on $X$ and define the **mass-weighted critical threshold**
$$\theta^*_\sigma(m)=\sup\{\theta:\ \mu(U_\sigma(\theta))\ge m\},\qquad m>0,$$
with $\theta^*_\sigma(0^+)=\lim_{m\downarrow0}\theta^*_\sigma(m)$, the essential supremum of $\min_{i\in\sigma}\tilde\lambda_i$ (at most $\theta^*_\sigma$). It is non-increasing in $m$, and it is stable: if $\|\tilde\lambda_i-\tilde\lambda'_i\|_\infty\le\varepsilon$ then $|\theta^*_\sigma(m)-\theta'^*_\sigma(m)|\le\varepsilon$ (*Proved here*: $U_\sigma(\theta+\varepsilon)\subseteq U'_\sigma(\theta)$, so for every $\theta<\theta^*_\sigma(m)-\varepsilon$ we get $\mu(U'_\sigma(\theta))\ge\mu(U_\sigma(\theta+\varepsilon))\ge m$, hence $\theta'^*_\sigma(m)\ge\theta^*_\sigma(m)-\varepsilon$; swap the roles).

Model the spike code at threshold $\theta$ as in M1 of the earlier notes, with stimulus-dependent activity probabilities $s_i(x;\theta)$, and assume a **boundary layer** of width $u$ and leak $\eta$:
$$s_i(x;\theta)\le\eta\ \text{ if }\tilde\lambda_i(x)\le\theta-u,\qquad s_i(x;\theta)\ge1-\eta\ \text{ if }\tilde\lambda_i(x)\ge\theta+u.\tag{BL}$$
(Remark 8.1 of the earlier notes gives $\eta\le e^{-\nu u^2}$ for boxcar windows, with $\nu$ proportional to the window length times the peak rate.)

**Proposition 5 (Proved here; checked numerically).** Under (BL), with $k=|\sigma|$, $p_i(\theta)=\int s_i\,d\mu$ and $\kappa$ the violation ratio of $x_\sigma$ (earlier notes, Section 0):

1. If $\theta\ge\theta^*_\sigma(0^+)+u$ and $\eta<r\prod_{i\in\sigma}p_i(\theta)$, then $\kappa_{x_\sigma}(\theta)<r$, so $x_\sigma$ is accepted with probability $\to1$ (Theorem 1 of the earlier notes).
2. If $\mu(U_\sigma(\theta+u))\,(1-\eta)^k>r\prod_{i\in\sigma}\big(\mu\{\tilde\lambda_i>\theta-u\}+\eta\big)$, then $\kappa_{x_\sigma}(\theta)>r$, so $x_\sigma$ is rejected with probability $\to1$.

In particular, with $m_\theta:=r\prod_i(\mu\{\tilde\lambda_i>\theta-u\}+\eta)/(1-\eta)^k$, rejection holds whenever $\theta+u<\theta^*_\sigma(m_\theta)$. So the threshold above which spikes certify disjointness lies, in the limit of data, between $\theta^*_\sigma(m_\theta)-u$ and $\theta^*_\sigma(0^+)+u$: spikes locate a mass-weighted critical threshold, up to the boundary layer.

*Proof.* (1) For $\mu$-a.e. $x$, $\min_{i\in\sigma}\tilde\lambda_i(x)\le\theta^*_\sigma(0^+)\le\theta-u$, so some $i\in\sigma$ has $s_i(x;\theta)\le\eta$, and $q_{x_\sigma}=\int\prod_\sigma s_i\,d\mu\le\eta$. Divide by $\prod p_i$. (2) On $U_\sigma(\theta+u)$ every $s_i\ge1-\eta$, so $q\ge\mu(U_\sigma(\theta+u))(1-\eta)^k$. And $s_i\le\eta$ where $\tilde\lambda_i\le\theta-u$ and $s_i\le1$ elsewhere, so $p_i\le\mu\{\tilde\lambda_i>\theta-u\}+\eta$. $\square$

Check 6 evaluates $\kappa$ by integration for a logistic boundary layer and finds no violation of either bound over 273 (u, θ) pairs. Two caveats carry over from the earlier notes: the acceptance in (1) also needs enough data (Proposition 2 there: about $\ln(1/\alpha)/\pi_f$ independent bins), so at high thresholds the spike sweep stops accepting for lack of data; and with autocorrelated bins the p-values are anti-conservative (Theorem 9 there), which W1 is fixing. The SpikeSweep `type1_onset` reports the lower end of the top run of accepted thresholds, which is the empirical version of the threshold in Proposition 5.

### 4.3 With position, plug-in rate maps estimate everything with margin

**Proposition 6 (Proved here; uses Bernstein's inequality, Known; checked numerically).** Partition $X$ into $G$ spatial bins with occupancy times $o_g\ge o_{\min}$. Given the trajectory, assume the spikes of cell $i$ form an inhomogeneous Poisson process with rate $\lambda_i(x(t))$, and let $\bar\lambda_{ig}$ be the occupancy-weighted mean of $\lambda_i$ over the trajectory in bin $g$. Let $\hat\lambda_{ig}=N_{ig}/o_g$ (spike count over occupancy, no smoothing), $M\ge\max_{i,g}\bar\lambda_{ig}$, $\ell=\ln(2nG/\beta)$ and
$$\delta=\frac{2\ell}{3o_{\min}}+\sqrt{\frac{2\ell M}{o_{\min}}},\qquad\varepsilon_T=\frac{2\delta}{\min_i\max_g\bar\lambda_{ig}-\delta}.$$
With probability at least $1-\beta$, the normalised maps satisfy $\|\hat{\tilde\lambda}_i-\bar{\tilde\lambda}_i\|_\infty\le\varepsilon_T$ for all $i$. Hence, with the same probability, every bar of the PCF of the bin-averaged curves with margin above $\varepsilon_T$ is recovered by `threshold_sweep` on the estimated maps, no recovered bar lies where the true margin is below $-\varepsilon_T$, and all persistence diagrams are within $\varepsilon_T$ (Theorems 1 and 2).

*Proof.* Restrictions of a Poisson process to disjoint time sets are independent Poisson variables, so $N_{ig}\sim\mathrm{Poisson}(o_g\bar\lambda_{ig})$, independent over $g$. Bernstein's inequality for a Poisson variable with mean $\mu$, $\Pr(|N-\mu|\ge t)\le2\exp(-t^2/(2(\mu+t/3)))$, with $t=o_gu$ gives $\Pr(|\hat\lambda_{ig}-\bar\lambda_{ig}|\ge u)\le2\exp(-o_gu^2/(2(\bar\lambda_{ig}+u/3)))$. The value $u=\delta$ makes the exponent at least $\ell$ (solve $o u^2=2\ell(M+u/3)$; its positive root is at most $\delta$), so a union bound over $nG$ pairs gives probability at most $\beta$ of any exceedance. Lemma 3 converts to normalised maps, with the denominator bounded below by the smallest peak. The rest is Theorems 1 and 2. $\square$

**What this means in practice.** For margin $\varepsilon$ one needs roughly $M\,o_{\min}\gtrsim 8\ell/\varepsilon^2$ expected peak-rate spikes per spatial bin. With $n=50$ cells, $G=32$ bins and $\beta=0.05$, $\ell\approx11$: margin 0.3 needs about 1000 and margin 0.1 about 9000 peak spikes per bin, against roughly 75 for 40 laps at 15 Hz and 5 s of occupancy per bin. Check 7 confirms the bound is valid (it held in all of 200 runs at each occupancy) and shows it is conservative. Spatial smoothing pools bins and reduces the variance, at the price of the bias quantified in Theorem 3(b) (smoothing widens fields). Choosing the smoothing to balance the two, and replacing the union bound with a bootstrap band, are the obvious next steps (C2).

The bin-averaged curves $\bar\lambda$ differ from $\lambda$ at bin centres by at most $L_i$ times the bin radius, so Theorem 1 and Lemma 3 also bound the distance to the PCF of $\lambda$ on the bin centres, and Theorem 3(c)'s last term covers the rest of $X$.

## 5. What is not proved (next questions for W3)

- **C1 (round 3: answered by Proposition 8 in Section 8, for independent lap dropout; shared dropout open).** Type-2 relations from spikes. In the spike code the containment $U_i(\theta)\subseteq U_j(\theta)$ fails near points of $U_i(\theta)$ where $\tilde\lambda_j$ is barely above $\theta$, because the cell $j$ "drops out" there (Theorem 3(c) of the earlier notes with a $\theta$-dependent dropout). *Conjecture:* under (BL) the spike-accepted set for $x_i(1-x_j)$ lies between $\{\theta: g_f(\theta)<-u\ \text{and dropout condition}\}$ and $\{\theta:g_f(\theta)<u\}$, with a mass-weighted margin in place of $g_f$. W2's dropout-aware test is the natural partner.
- **C2 (round 2: definition and stability done in Section 7; bootstrap checked numerically).** A mass-weighted margin for every relation. Replace the maximum in $g_f$ by an upper $\mu$-quantile, $g_f^{(m)}(\theta)=\sup\{t:\mu\{x:\min(b_f-\theta,\theta-a_f)>t\}\ge m\}$. It is again stable under sup-norm perturbations (the proof of Theorem 1 goes through for quantiles), and for Type 1 it reproduces $\theta^*_\sigma(m)$. Open: estimability from spikes for Type 2 and 3, and a confidence band for $c_f$ from rate maps that is sharper than Proposition 6 (bootstrap over laps).
- **C3, two-parameter persistence (round 6: mostly answered in Section 11).** $(\theta,s)\mapsto c_f(\theta,s)$ is a two-parameter family. Multiparameter persistence has no complete discrete invariant, but the fibered barcode or the rank invariant along lines would summarise it. Open whether any such summary is both stable and estimable from spikes. A simpler deliverable: for Gaussian-like fields, Theorem 3(b) suggests reparametrising by $\theta'$ per cell; whether this makes the spike sweep scale-free is checkable on CA1 (W6).
- **Persistence with noise in the complex.** Theorem 2(b) is for the exact filtration. The spike-side filtration of Proposition 5 is defined only up to the boundary layer, and it need not be monotone in $\theta$ (the violation ratio $\kappa_{x_\sigma}(\theta)$ is not monotone in general).

## 6. Audit record

Self-review on 1 December 2026 (not independent: the same model wrote and reviewed these proofs), following the `mathbox:proof-audit` checklist. Edge cases checked: infinite $a_f$, $b_f$ (empty $\tau$ or $\sigma$) in Lemma 2 and Theorem 1; degree-1 relations, whose divisor is the constant 1; Type-3 divisors left out of the scanned family (Remark 2.1); the boundary of the threshold range in Theorem 2's implementation note; the endpoint conventions in Remark 2.2, where the software ignores single-point differences. Corrections during the audit: Theorem 3(c) initially compared normalisations over $X$ and over the path without the $L_i\eta$ term; Proposition 5(1) initially used $\theta^*_\sigma$ instead of the essential supremum; Proposition 6 needs the smallest *peak* in the denominator, not $M$. External results used as stated: Curto et al. 2013 Lemma 4.2; the persistence stability theorem (Cohen-Steiner, Edelsbrunner, Harer 2007); Bernstein's inequality for Poisson variables.

## 7. Round 2 (2 December 2026): mass-weighted margins and confidence bands

### 7.1 The mass-weighted margin

Let $\mu$ be the occupancy distribution on $X$ and $h_f(x,\theta)=\min(b_f(x)-\theta,\ \theta-a_f(x))$, the quantity maximised in $g_f$. For $m\in(0,1]$ define
$$g^{(m)}_f(\theta)=\sup\{t:\ \mu\{x:h_f(x,\theta)>t\}\ge m\},\qquad c^{(m)}_f=\min\Big(-g^{(m)}_f,\ \min_kg^{(m)}_{f/k}\Big),$$
an upper $m$-quantile of $h_f(\cdot,\theta)$ under $\mu$ ($-\infty$ if no $t$ qualifies; $+\infty$ for the constant 1). Let $V_f(\theta)=\{x:a_f(x)<\theta\le b_f(x)\}$ be the set of stimuli whose codeword violates $f$, and $J_m(\theta)=\{f:\mu(V_f(\theta))<m\}$, the relations that hold *up to mass $m$*.

**Proposition 7 (Proved here; checked numerically).**

1. $g^{(m)}_f$ and $c^{(m)}_f$ are 1-Lipschitz in $\theta$, and $g^{(m)}_f$ is non-increasing in $m$.
2. If $\|\tilde\lambda_i-\tilde\lambda'_i\|_\infty\le\varepsilon$ for all $i$, then $|g^{(m)}_f-g'^{(m)}_f|\le\varepsilon$ and $|c^{(m)}_f-c'^{(m)}_f|\le\varepsilon$.
3. If $|\mu(A)-\mu'(A)|\le\rho$ for every measurable $A$ (total variation $\le\rho$), then $g^{(m+\rho)}_f\le g'^{(m)}_f\le g^{(m-\rho)}_f$.
4. $c^{(m)}_f(\theta)>0\Rightarrow f$ is a minimal element of $J_m(\theta)$ (its violations have mass $<m$ and those of every $f/k$ have mass $\ge m$); $c^{(m)}_f(\theta)<0\Rightarrow f$ is not.
5. For $f=x_\sigma$: $g^{(m)}_{x_\sigma}(\theta)=\theta^*_\sigma(m)-\theta$, with $\theta^*_\sigma(m)$ the mass-weighted critical threshold of Section 4.2.

*Proof.* (1) For each $x$, $h_f(x,\cdot)$ is 1-Lipschitz, so $\{h_f(\cdot,\theta')>t\}\supseteq\{h_f(\cdot,\theta)>t+|\theta-\theta'|\}$; hence $g^{(m)}_f(\theta')\ge g^{(m)}_f(\theta)-|\theta-\theta'|$, and symmetrically. A minimum of 1-Lipschitz functions is 1-Lipschitz. Monotonicity in $m$: the set of admissible $t$ shrinks as $m$ grows. (2) As in Theorem 1, $|h_f-h'_f|\le\varepsilon$ pointwise, so $\{h'_f>t\}\supseteq\{h_f>t+\varepsilon\}$ and $g'^{(m)}\ge g^{(m)}-\varepsilon$; swap roles. (3) If $\mu\{h_f>t\}\ge m+\rho$ then $\mu'\{h_f>t\}\ge m$, so every $t$ admissible for $(\mu,m+\rho)$ is admissible for $(\mu',m)$; and if $\mu'\{h_f>t\}\ge m$ then $\mu\{h_f>t\}\ge m-\rho$. (4) By (0.1), $\{h_f>0\}\subseteq V_f\subseteq\{h_f\ge0\}$. If $g^{(m)}_f<0$, pick $t\in(g^{(m)}_f,0)$: $\mu(V_f)\le\mu\{h_f>t\}<m$. If $g^{(m)}_{f/k}>0$, some $t>0$ has $m\le\mu\{h_{f/k}>t\}\le\mu(V_{f/k})$. $J_m$ is closed under multiples ($V_{fg}\subseteq V_f$), so as in Lemma 2, $f$ is minimal in $J_m$ iff $f\in J_m$ and no $f/k\in J_m$; the case $c^{(m)}_f<0$ is symmetric. (5) With $\tau=\emptyset$, $h=b-\theta$ and $\{h>t\}=\{\min_\sigma\tilde\lambda_i>\theta+t\}$; for finite $X$ the upper quantile of $b$ is $\theta^*_\sigma(m)$ (both are the largest value $v$ of $b$ with $\mu\{b\ge v\}\ge m$). $\square$

So the mass-weighted form has the stability of Theorem 1 *and* is insensitive to atoms of mass below $m$, which is what Proposition 5 says spikes can see. With position, the occupancy $\mu$ is observed exactly, so by (2) the plug-in $c^{(m)}_f$ from estimated rate maps is within the rate maps' sup-norm error, exactly as in Proposition 6. Check 8 confirms (2), (3) and (5) on random examples. Software: `mass_violation_margin`, `mass_canonical_margin`, `type1_critical_mass`.

### 7.2 A lap-bootstrap confidence band

Proposition 6 is valid but loose. A practical band: resample laps with replacement, recompute the normalised rate maps, and take the 90% quantile $\hat\varepsilon$ of $\sup|\tilde\lambda^*-\hat{\tilde\lambda}|$ over resamples (`bootstrap_band`). By Theorem 1, every bar with $\hat c_f>\hat\varepsilon$ is then reported as certified (`BootstrapBand.certified`).

**Checked numerically (check 9), not proved.** Five Gaussian fields with Poisson spikes, laps resampled 60 times, 30 sessions per setting. Coverage of the noise-free (smoothed) population maps: 0.90 at 20 laps and 0.90 at 40 laps (nominal 0.90). Mean band width: 0.20 and 0.14, shrinking like $1/\sqrt{\text{laps}}$ (0.10 at 80 laps in a separate run). Proposition 6's bound at 40 laps is about 2.6 without smoothing. The band covers sampling error only. The smoothing bias of Theorem 3 is separate: it changes *what* is estimated (fields widened by the smoothing width), not how precisely.

*Conjecture B1 (round 4: settled by Theorem 9 in Section 9).* If laps are i.i.d. and each map is a smooth functional of lap-level sufficient statistics (spike and occupancy histograms), the lap bootstrap of the sup-norm error is consistent; the standard bootstrap results for smooth functionals of i.i.d. means would apply, but the supremum over bins and the normalisation by the maximum (a non-smooth functional when two bins tie for the peak) are not covered as stated.

**Audit (round 2).** Self-review as in Section 6. Edge cases: $m$ larger than the total mass ($g=-\infty$), the constant divisor, strict versus non-strict inequalities in (4) and (5) (handled by the inclusions $\{h>0\}\subseteq V_f\subseteq\{h\ge0\}$). Correction during the audit: (3) first stated $g^{(m-\rho)}\le g'^{(m)}$, the wrong direction.

## 8. Round 3 (2 December 2026): containment relations across thresholds from spikes

The plain test cannot certify a containment $U_i\subseteq U_j$ once cell $j$ skips more than about $r(1-p_j)$ of its field passes (Corollary 3.1 of the first notes), at *any* threshold. W2 removed that barrier at a fixed threshold with the dropout-corrected ratio
$$\tilde\kappa_{ij}=\frac{\Pr(j\text{ off}\mid i\text{ on})-\hat\delta_j}{1-\hat\delta_j-p_j}$$
([dropout-containment.md](dropout-containment.md), Theorem D1), where $\hat\delta_j$ is $j$'s off-rate on *reference bins* inside its field. Here the two are combined: run the corrected test at every threshold, and compare with the containment margin of the rate maps.

**Model.** Cells are conditionally independent given the stimulus (lap-level dropout independent across cells). At threshold $\theta$, cell $k$ is on with probability $s_k(x;\theta)=(1-\delta_k)\,\sigma_k(x;\theta)$: a stimulus-independent dropout $\delta_k$ (skipped passes) times a response $\sigma_k\in[0,1]$ with the boundary layer (BL) of Section 4.2, $\sigma_k\le\eta$ where $\tilde\lambda_k\le\theta-u$ and $\sigma_k\ge1-\eta$ where $\tilde\lambda_k\ge\theta+u$. The reference region of $j$ is a set $R_j\subseteq\{\tilde\lambda_j\ge\theta+u\}$ of positive mass (the software uses the rate-map field at $\theta+0.1$, `field_reference_at`), and $\hat\delta_j$ is the $\mu$-average of $1-s_j$ over $R_j$ (its large-sample value). Write $f=x_i(1-x_j)$, $p_k=\int s_k\,d\mu$, and assume $1-\hat\delta_j-p_j>0$.

**Proposition 8 (Proved here; checked numerically).**

1. $\delta_j\le\hat\delta_j\le\delta_j+\eta$.
2. *(Acceptance.)* If $g_f(\theta)<-u$ (the rate maps' containment holds at $\theta$ with margin $u$), then $\tilde\kappa_{ij}\le\dfrac{\eta\,(1+p_i)}{p_i\,(1-\hat\delta_j-p_j)}$, whatever $\delta_i,\delta_j$ are.
3. *(Rejection.)* Let $M=\mu\{\tilde\lambda_i\ge\theta+u,\ \tilde\lambda_j\le\theta-u\}$. If $M(1-\delta_i)(1-\eta)(1-2\eta-\delta_j)>p_i\big(\eta+r(1-\hat\delta_j-p_j)\big)$, then $\tilde\kappa_{ij}>r$.
4. *(The plain ratio.)* At every threshold, $\Pr(j\text{ off}\mid i\text{ on})\ge\delta_j$, so the plain ratio is at least $\delta_j/(1-p_j)$.

By W2's consistency result (Proposition D2a there), the corrected test accepts with probability $\to1$ in case 2 once the bound is below $r$, and rejects with probability $\to1$ in case 3. Since $M=\mu\{h_f(\cdot,\theta)\ge u\}$, case 3 applies whenever $g^{(m_\theta)}_f(\theta)>u$ for $m_\theta=p_i(\eta+r(1-\hat\delta_j-p_j))/((1-\delta_i)(1-\eta)(1-2\eta-\delta_j))$ (strictly more than that mass, to be exact). So the spike-side threshold interval of a containment lies between the rate maps' interval shrunk by the margin $u$ and the mass-weighted interval of Section 7 expanded by $u$: the Type-2 analogue of Proposition 5.

*Proof.* (1) On $R_j$, $\sigma_j\ge1-\eta$, so $1-s_j\in[\delta_j,\ \delta_j+(1-\delta_j)\eta]$; average over $R_j$. (2) $g_f(\theta)<-u$ means every $x$ has $\tilde\lambda_i(x)<\theta-u$ or $\tilde\lambda_j(x)>\theta+u$. Let $A=\{\tilde\lambda_j\ge\theta+u\}$ and $B=X\setminus A\subseteq\{\tilde\lambda_i<\theta-u\}$. The numerator of $\tilde\kappa$ is $N=\int s_i(1-s_j-\hat\delta_j)\,d\mu$ (equation (1.2) of the dropout note, with denominator $p_i(1-\hat\delta_j-p_j)$). On $A$, $1-s_j-\hat\delta_j\le1-(1-\delta_j)(1-\eta)-\delta_j\le\eta$, so $\int_A\le\eta p_i$. On $B$, $s_i\le\eta$ and $1-s_j-\hat\delta_j\le1$, so $\int_B\le\eta$. (3) Everywhere $s_j\le1-\delta_j$, so $1-s_j-\hat\delta_j\ge\delta_j-\hat\delta_j\ge-\eta$ by (1); the part of $N$ outside the set counted by $M$ is therefore $\ge-\eta p_i$. On that set $s_i\ge(1-\delta_i)(1-\eta)$ and $1-s_j\ge1-\eta$, so $1-s_j-\hat\delta_j\ge1-2\eta-\delta_j$. Hence $N\ge M(1-\delta_i)(1-\eta)(1-2\eta-\delta_j)-\eta p_i$, which exceeds $r\,p_i(1-\hat\delta_j-p_j)$ under the hypothesis. (4) $1-s_j\ge\delta_j$ everywhere. $\square$

**Checks.** Check 10 integrates the model (logistic $\sigma$, $\delta_i=0.3$, $\delta_j=0.35$, $r=0.3$, two field layouts, three values of $u$). The acceptance bound was tested at 89 (u, θ) pairs and the rejection bound at 163, with no violations; the plain ratio never fell below $\delta_j/(1-p_j)$. `test_containment_sweep_removes_dropout_barrier` runs the whole pipeline on a simulated track with 35% independent lap dropout: the containment of a narrow field in a wide one is accepted at every threshold from 0.2 to 0.7 by the corrected sweep, and at none by the plain ratio. In a second layout, where the containment fails above $\theta\approx0.61$ on the true tuning curves, the corrected sweep accepted up to 0.75. That is case 3's tolerance at work: violations of small mass relative to $r$ are not detected, and the 0.1 s smoothing widens both fields (Theorem 3).

**Not covered (round 3).** Dropout *shared* across cells was not covered here; round 5 (Section 10) covers it. Heterogeneous dropout within a field (W2's Remark 3) enters through $\eta$ only near the boundary; dropout that varies deep inside the field is not modelled.

## 9. Round 4 (2 December 2026): validity of the lap bootstrap (B1)

**Setting.** Laps $k=1,\dots,K$ are i.i.d. (laps in one running direction, or out-and-back pairs when both directions are pooled; see the remark below). Lap $k$ contributes $Y_k=(S_k,O_k)\in\mathbb R^{nG+G}$: the spike count of each cell in each spatial bin and the time spent in each bin. Assume $\mathbb E\|Y_k\|^2<\infty$ (true for Poisson spiking with bounded lap length). Let $L$ be the spatial smoothing (a fixed non-negative $G\times G$ matrix; `rate_maps` smooths spikes and occupancy separately, as here), $\mu=\mathbb EY_k$, and $\mathcal G$ the bins with $(L\mu_O)_g>0$. The estimated and population rate maps on $\mathcal G$ are
$$\hat r_{ig}=\frac{(L\bar S_i)_g}{(L\bar O)_g},\qquad r_{ig}=\frac{(L\mu_{S,i})_g}{(L\mu_O)_g},$$
with $\bar Y=K^{-1}\sum_kY_k$. Normalisation is $\psi(r)_{ig}=r_{ig}/M_i(r)$ with $M_i(r)=\max_{g\in\mathcal G}r_{ig}$, and $M_i(r)>0$ for every cell analysed. The **normalised band** $\hat\varepsilon$ is the $q$-quantile of the bootstrap law of $\|\psi(\hat r^*)-\psi(\hat r)\|_\infty$ (resampling laps). The **relative band** is $\hat\varepsilon_{\mathrm{rel}}=2\hat t$, with $\hat t$ the $q$-quantile of the bootstrap law of $\max_i\|\hat r^*_i-\hat r_i\|_\infty/M_i(\hat r)$ (`bootstrap_band(..., method="relative")`).

**Theorem 9 (Proved here, using Known results; checked numerically).**

(a) If for every cell $i$ the maximum of $r_i$ over $\mathcal G$ is attained at a single bin, and $\sqrt K(\psi(\hat r)-\psi(r))$ has a non-degenerate limit, then $\Pr\big(\|\psi(\hat r)-\psi(r)\|_\infty\le\hat\varepsilon\big)\to q$.

(b) With no assumption on the peaks, $\liminf_K\Pr\big(\|\psi(\hat r)-\psi(r)\|_\infty\le\hat\varepsilon_{\mathrm{rel}}\big)\ge q$.

(c) When two bins tie for a cell's peak, $\psi$ is only directionally differentiable at $r$, and the bootstrap of (a) is in general not consistent.

*Proof.* Known ingredients: the multivariate CLT for $\sqrt K(\bar Y-\mu)$; the bootstrap CLT for means, which holds in probability under a finite second moment (Bickel and Freedman, Ann. Statist. 1981); the delta method for the bootstrap, which transfers both to $\sqrt K(\Phi(\bar Y)-\Phi(\mu))$ and $\sqrt K(\Phi(\bar Y^*)-\Phi(\bar Y))$ for $\Phi$ differentiable at $\mu$ (van der Vaart, *Asymptotic Statistics*, 1998, Theorem 23.5); and convergence of quantiles at points where the limit distribution function is continuous and strictly increasing (same book, Lemma 21.2).

(a) The map $\bar Y\mapsto\hat r$ is a ratio of linear maps with positive denominators near $\mu$, so it is differentiable at $\mu$. If each $\arg\max_g r_{ig}$ is a single bin $g_i^*$, then near $r$ the maximum is $r_{ig_i^*}$ and $M_i$ is linear there, so $\psi$ is differentiable at $r$. Hence $\Psi=\psi\circ\Phi$ is differentiable at $\mu$, and $\sqrt K(\Psi(\bar Y)-\Psi(\mu))\Rightarrow Z$, a centred Gaussian vector; by the bootstrap delta method, $\sqrt K(\Psi(\bar Y^*)-\Psi(\bar Y))\Rightarrow Z$ conditionally, in probability. The sup norm is continuous, so both $\sqrt K\|\cdot\|_\infty$ statistics converge to $\|Z\|_\infty$. Since $Z\not\equiv0$, the law of $\|Z\|_\infty$ has no atom on $(0,\infty)$ (an atom at $c>0$ would need $|Z_g|=c$ with positive probability for some non-degenerate coordinate), puts no mass at $0$, and its distribution function is strictly increasing on $(0,\infty)$ (the support of $Z$ is a non-zero linear subspace, which contains points of every norm). So $\sqrt K\hat\varepsilon$ converges in probability to the $q$-quantile $c>0$ of $\|Z\|_\infty$, and by Slutsky $\Pr(\sqrt K\|\psi(\hat r)-\psi(r)\|_\infty\le\sqrt K\hat\varepsilon)\to\Pr(\|Z\|_\infty\le c)=q$.

(b) Only $\Phi$ is needed, and it is differentiable without any condition on the peaks. $M_i(\cdot)$ is continuous, so $M_i(\hat r)\to M_i(r)>0$ almost surely. By the CLT, the continuous mapping theorem and Slutsky, $\sqrt K\max_i\|\hat r_i-r_i\|_\infty/M_i(\hat r)\Rightarrow\max_i\|Z_{r,i}\|_\infty/M_i(r)$. The bootstrap statistic $\sqrt K\max_i\|\hat r^*_i-\hat r_i\|_\infty/M_i(\hat r)$ has the same conditional limit (bootstrap delta method for $\Phi$; the scale $M_i(\hat r)$ is fixed given the data and converges). So the event $E=\{\|\hat r_i-r_i\|_\infty\le\hat tM_i(\hat r)\ \forall i\}$ has $\Pr(E)\to q$, by the argument of (a). (If $Z_r\equiv0$, then $\Pr(E)\to1$.) On $E$, the symmetric form of Lemma 3, $|r/M-\hat r/\hat M|\le|r-\hat r|/\hat M+(r/M)|M-\hat M|/\hat M\le2\delta/\hat M$ with $\delta=\hat tM_i(\hat r)$ and $|M-\hat M|\le\delta$, gives $\|\psi(\hat r)_i-\psi(r)_i\|_\infty\le2\hat t$. Hence the normalised error is at most $\hat\varepsilon_{\mathrm{rel}}$ with probability at least $\Pr(E)\to q$.

(c) With a tie at bins $g,g'$, $M_i$ near $r$ is $\max(r_{ig},r_{ig'})$ plus smaller terms, whose derivative at $r$ is the non-linear map $h\mapsto\max(h_g,h_{g'})$. Then $\sqrt K(\psi(\hat r)-\psi(r))$ converges to a non-Gaussian limit, and the standard bootstrap is consistent for a directionally differentiable map only when its derivative is linear (Fang and Santos, *Inference on directionally differentiable functions*, Rev. Econ. Stud. 2019, Theorem 3.1; *Known*, used as stated). $\square$

**Checked numerically (check 11).** 40 laps, 150 simulated sessions per case, nominal level 0.90:

| Population peak | Normalised band | Relative band |
|---|---|---|
| single bin per cell | 0.88 | 1.00 |
| two tied bins for one cell | **0.77** | 0.99 |

So the failure in (c) is real, not only a gap in the proof. The relative band is valid in both cases but about 2.5 times wider (0.31 against 0.12 at 40 laps, unique peaks), because twice the relative raw error is a loose bound on the normalised error.

**What to use.** Place cells with two fields of similar height (common in CA1 on long tracks) are exactly the tie case. Recommendation: use the normalised band when every cell's rate map has a clear single peak, for example when the top two local maxima differ by more than the band itself, and use `method="relative"` otherwise. A sharper tie-robust band would follow Fang and Santos's modified bootstrap (estimate the derivative $h\mapsto\max(h_g,h_{g'})$ on the near-tied bins); not implemented.

**Remark (which laps are i.i.d.).** On a linear track, laps alternate direction and the two directions have different fields, so single laps are not identically distributed. When both directions are pooled in one map, the i.i.d. unit is an out-and-back pair; when the directions are analysed separately (the pipeline's default for place cells), the unit is a lap of that direction. `bootstrap_band` resamples whatever ids it is given in `segment`, so pass pair ids or per-direction data accordingly. The simulations above resampled single laps of a pooled map and still covered, but Theorem 9 is proved only for i.i.d. units. Slow drift across a session (representational drift, fatigue) breaks the i.i.d. assumption and is not covered.

**Audit (round 4).** Self-review as in Section 6. Points checked: differentiability of the ratio map requires positive smoothed occupancy, hence the restriction to $\mathcal G$; for large $K$, every bin of $\mathcal G$ is visited in the sample and in bootstrap resamples with probability tending to 1, so the finite-sample code's restriction to visited bins does not matter asymptotically; quantile convergence needs a strictly increasing limit distribution function, argued from the support of a Gaussian; (b) uses the symmetric form of Lemma 3 (dividing by the estimated peak), which follows from the same two-line proof. Correction during the audit: the first draft of (b) divided by the population peak inside the bootstrap statistic, which is not computable.

## 10. Round 5 (2 December 2026): shared dropout across thresholds

**Model.** Each lap draws gains $(g_1,\dots,g_n)\in\{0,1\}^n$ with an arbitrary joint law, independent of the stimulus path. Given the gains and the stimulus $x$, cells fire independently, cell $k$ with probability $g_k\sigma_k(x;\theta)$, where $\sigma_k$ satisfies (BL). So a lap on which $i$'s gain is up can also make $j$'s gain more (or less) likely to be up. Write $\delta_{j|i}=\Pr(g_j=0\mid g_i=1)$ and $\tilde p_i=\int\sigma_i\,d\mu$.

The software's estimate (`containment_sweep` with lap ids, which calls W2's test with `conditional=True`) computes $j$'s dropout only from laps where $i$ was active in its own reference bins, so the ratio is $\tilde\kappa=(c-d)/D$ with $c=\Pr(j\text{ off}\mid i\text{ on})$, $d$ that conditional estimate, and $D=(1-d)(1-a_j)>0$ the software's normaliser ($a_j=p_j/(1-d_{\text{marg}})$).

**Proposition 8′ (Proved here; checked numerically).** In this model, with $R_j\subseteq\{\tilde\lambda_j\ge\theta+u\}$ and $f=x_i(1-x_j)$:

1. $\delta_{j|i}\le d\le\delta_{j|i}+\eta$ (large-sample values).
2. If $g_f(\theta)<-u$, then $c-d\le\eta(1+1/\tilde p_i)$, so $\tilde\kappa\le\eta(1+1/\tilde p_i)/D$.
3. With $M$ as in Proposition 8, $c-d\ge M(1-\eta)(1-2\eta-\delta_{j|i})/\tilde p_i-\eta$, so $\tilde\kappa>r$ whenever this exceeds $rD$.
4. $c\ge\delta_{j|i}$: the plain ratio is at least $\delta_{j|i}/(1-p_j)$.

*Proof.* Without false positives, $i$ is active only on laps with $g_i=1$, and "active in its own reference bins" depends only on $g_i$ and $i$'s own spikes. Given the gains and the path, those are independent of $j$'s spikes. So conditioning on it is conditioning on $g_i=1$ as far as $j$ is concerned, and $j$ fires at $x$ with probability $(1-\delta_{j|i})\sigma_j(x)$. Hence
$$c=\frac{1}{\tilde p_i}\int\sigma_i\big(1-(1-\delta_{j|i})\sigma_j\big)\,d\mu,\qquad d=\frac{1}{\mu(R_j)}\int_{R_j}\big(1-(1-\delta_{j|i})\sigma_j\big)\,d\mu .$$
These are the quantities of Proposition 8 with $s_i=\sigma_i$ (no dropout for $i$, since we condition on its gain) and $\delta_j$ replaced by $\delta_{j|i}$, divided by $\tilde p_i$. Items 1–4 are then items 1–4 of Proposition 8, after dividing the numerator bounds by $\tilde p_i$, because their proofs never used the denominator. $\square$

With the *marginal* dropout estimate ($\delta_j$ in place of $\delta_{j|i}$), $c-d$ is shifted by about $\delta_{j|i}-\delta_j$ inside $j$'s field, which is W2's Theorem D3(b) bias. Positively correlated gains ($\delta_{j|i}<\delta_j$) would then make false containments look true. So the conditional estimate is the right default, and it is what `containment_sweep` uses whenever lap ids are passed.

**Checks.** Check 12 integrates the model for two joint gain laws, one positively and one negatively correlated, with two field layouts and three boundary-layer widths: 90 acceptance cases and 166 rejection cases, with no violations of 2–4. `test_containment_sweep_with_shared_dropout` simulates 30% shared plus 10% independent lap dropout. The true containment is accepted at thresholds 0.3 and 0.5, and the far-apart pairs never are.

**A borderline case seen along the way.** In the same simulations, the reverse relation (the wide field inside the narrow one, which is false: about 54% of the wide field lies outside the narrow one) had a corrected ratio of about 0.37 whatever the dropout model. That is just above $r=0.3$, so it was falsely accepted at 0–19% of (seed, threshold) pairs, depending on the dropout model (8 seeds × 2 thresholds per model). The cause is not shared dropout. A narrow 5 cm field crossed in 0.13 s at 15 Hz often produces too few spikes to cross the threshold, so the narrow cell's "dropout" is large and depends on position (W2's Remark 3, heterogeneous dropout). This inflates the subtracted dropout. W2's certified flag (upper confidence bound below $r$) is the safer report for such pairs.

## 11. Round 6 (3 December 2026): threshold and time scale together (C3)

**Setting.** As in Theorem 3(a)–(b): straight runs at speed $v$, a Gaussian time kernel of width $s\ge0$, no binning, interior times. Then the time-domain rate of cell $i$ at scale $s$ is $\lambda_{i,s}=\lambda_i*\varphi_{vs}$ evaluated along the path, where $\varphi_r$ is the centred Gaussian density of width $r$, and $\tilde\lambda_{i,s}=\lambda_{i,s}/M_{i,s}$ with $M_{i,s}=\sup\lambda_{i,s}$. Write $\theta^*_\sigma(s)=\sup_x\min_{i\in\sigma}\tilde\lambda_{i,s}(x)$ for the **Type-1 profile** of $\sigma$, $\theta^*_\sigma(m,s)$ for its mass-weighted version (Proposition 7), $\Delta(\theta,s)=\{\sigma:\theta^*_\sigma(s)\ge\theta\}$, and $D(s)$ for the Type-1 persistence diagram at scale $s$.

**The object.** For each fixed $s$, $\theta\mapsto\Delta(\theta,s)$ is a filtration (it grows as $\theta$ falls). So the whole two-parameter family of complexes is determined by the profiles $s\mapsto\theta^*_\sigma(s)$, one function per simplex, and the canonical forms by the margins $c_f(\cdot,s)$. The proposed summary is these profiles together with the **vineyard** $s\mapsto D(s)$. The next proposition explains why not a multiparameter persistence module.

**Proposition 10 (Proved here; checked numerically).**
(a) For Gaussian fields $\lambda_i=M_i\exp(-(x-c_i)^2/2w_i^2)$ on a line, $\tilde\lambda_{i,s}(x)$ is nondecreasing in $s$ at every $x$. Hence $\Delta(\theta,s)\subseteq\Delta(\theta',s')$ whenever $\theta\ge\theta'$ and $s\le s'$: the family is a bifiltration, and every profile is nondecreasing.
(b) In general it is not. Let $\lambda_1=e^{-x^2/2w^2}+h\,e^{-(x-a)^2/2\epsilon^2}$ (a main field and a narrow secondary bump of height $h<1$) and $\lambda_2=e^{-(x-a)^2/2w_2^2}$, with $a$ large compared to $w$ and $w_2$. Then $\theta^*_{12}(0)\approx h$, and $\theta^*_{12}(s)\approx h\,\epsilon/\sqrt{\epsilon^2+v^2s^2}$ for small $s$, which decreases. So the edge $\{1,2\}$ is in $\Delta(\theta,0)$ but not in $\Delta(\theta,s)$ for $h\epsilon/\sqrt{\epsilon^2+v^2s^2}<\theta\le h$.

*Proof.* (a) By Theorem 3(b), $\tilde\lambda_{i,s}(x)=\exp(-(x-c_i)^2/2(w_i^2+v^2s^2))$, which increases with $s$. The minimum over $\sigma$ and the supremum over $x$ preserve the order. (b) Near $a$ the main field of cell 1 is negligible and $\tilde\lambda_{2,s}(a)\to1$ for small $s$, so $\theta^*_{12}(s)$ is, up to terms that vanish as $a\to\infty$, the height of the smoothed bump, $h\epsilon/\sqrt{\epsilon^2+v^2s^2}$, divided by $M_{1,s}$. Now $M_{1,s}\le1+$(the bump's contribution, which vanishes as $a\to\infty$), and $M_{1,s}\ge w/\sqrt{w^2+v^2s^2}$, so $M_{1,s}\to1$ as $s\to0$. $\square$

Check 13 runs case (b) with $w=0.08$, $a=0.6$, $\epsilon=0.01$, $h=0.8$ and $w_2=0.05$ (in metres). The profile of the pair falls from 0.80 at $s=0$ to 0.37 at $s=0.05$ s and to 0.12 at $s=0.3$ s, while five sets of six random Gaussian fields of unequal widths gave nondecreasing profiles.

So the inclusions that multiparameter persistence needs along the $s$ axis fail for ordinary fields. The rank invariant and the fibered barcode (Section 5) are therefore not defined for real data. In the Gaussian case they are defined but add nothing: Proposition 12 below describes the whole family exactly. The vineyard needs no inclusions along $s$, and Theorem 11 makes it stable.

**Theorem 11 (stability in the scale; proved here, using Known results; checked numerically).** Let $L_i$ be the Lipschitz constant of $\lambda_i$ along the path. For $0\le s\le s'$ put
$$\varepsilon(s,s')=\max_i\frac{2L_iv\sqrt{2/\pi}\,\sqrt{s'^2-s^2}}{M_{i,s'}}.$$
Then $\|\tilde\lambda_{i,s'}-\tilde\lambda_{i,s}\|_\infty\le\varepsilon(s,s')$ for every $i$. Hence $|\theta^*_\sigma(s')-\theta^*_\sigma(s)|$, $|\theta^*_\sigma(m,s')-\theta^*_\sigma(m,s)|$ and $|c_f(\theta,s')-c_f(\theta,s)|$ are all at most $\varepsilon(s,s')$, and $d_B(D(s),D(s'))\le\varepsilon(s,s')$ for the truncated diagrams.

*Proof.* The Gaussians form a semigroup: $\varphi_{vs'}=\varphi_{vs}*\varphi_{vr}$ with $r=\sqrt{s'^2-s^2}$ (Known; variances add). Convolution with a probability density preserves the Lipschitz constant, so $\lambda_{i,s}$ is $L_i$-Lipschitz. Hence
$$|\lambda_{i,s'}(x)-\lambda_{i,s}(x)|=\Big|\int\big(\lambda_{i,s}(x-y)-\lambda_{i,s}(x)\big)\varphi_{vr}(y)\,dy\Big|\le L_i\,v r\,\mathbb E|Z|=L_ivr\sqrt{2/\pi}.$$
For normalisation, let $f=\lambda_{i,s}$ and $g=\lambda_{i,s'}$, with suprema $F$ and $G$. Then $|F-G|\le\|f-g\|$ and $f\le F$, so
$$\Big|\frac fF-\frac gG\Big|\le\frac{|f-g|}{G}+\frac fF\cdot\frac{|G-F|}{G}\le\frac{2\|f-g\|}{G}.$$
The minimum over $\sigma$ and the supremum over $x$ are 1-Lipschitz in the sup norm, which gives the bound for $\theta^*_\sigma$. Proposition 7 gives it for the mass-weighted version, and Theorem 1 for $c_f$. The diagrams come from filtrations of the same simplex set whose values differ by at most $\varepsilon$, so the stability theorem for filtrations bounds their bottleneck distance (Known: Cohen-Steiner, Edelsbrunner and Harer 2007, in the simplicial form used for T2). $\square$

The bound is Hölder-$\tfrac12$ at $s=0$ and Lipschitz away from 0, since $\sqrt{s'^2-s^2}\le\sqrt{2s'(s'-s)}$. **So a grid that is uniform in $s^2$ gives equal guaranteed steps.** At $s=0$ it reproduces the first term of Theorem 3(c) up to the constant. Check 13 tested it on six random populations of six cells, each a sum of one to three bumps of widths 1–10 cm, at the scales 0, 0.025, 0.05, 0.1, 0.15, 0.2 and 0.3 s. The bound held at all 36 consecutive steps, for both the profiles and the bottleneck distance. The largest observed change was 0.13 of the bound, so the bound is conservative by about a factor of 8.

**Proposition 12 (log-log coordinates; proved here; checked numerically).** Let $u(\theta)=\log(-\log\theta)$, which is strictly decreasing on $(0,1)$, and use Gaussian fields as in Proposition 10(a) with $\rho_i(s)=1+(vs/w_i)^2$.
(a) $u(\tilde\lambda_{i,s}(x))=u(\tilde\lambda_{i,0}(x))-\log\rho_i(s)$. With equal widths, $u(\theta^*_\sigma(s))=u(\theta^*_\sigma(0))-\log\rho(s)$ for every $\sigma$ with $\theta^*_\sigma(0)<1$. **In $u$-coordinates, the Type-1 diagram only translates along the diagonal, and every bar length is independent of the time scale.**
(b) With unequal widths, after removing the best common shift $c(s)$, profiles and diagrams in $u$-coordinates move by at most $\tfrac12\log(\rho_{\max}(s)/\rho_{\min}(s))$.
(c) *Per-cell correction.* With $\kappa_i=\rho_i(s)/\rho_i(s_0)$, we have $\tilde\lambda_{i,s}^{\kappa_i}=\tilde\lambda_{i,s_0}$ exactly. Moreover $\rho_i(s)=1+s^2/\tau_i^2$, where $\tau_i=w_i/v$ is the standard deviation of cell $i$'s spike times within one pass through its field.

*Proof.* (a) By Theorem 3(b), $\tilde\lambda_{i,s}=\tilde\lambda_{i,0}^{1/\rho_i}$, and $u(\theta^{1/\rho})=u(\theta)-\log\rho$. Since $u$ is decreasing, $u(\theta^*_\sigma)=\inf_x\max_{i\in\sigma}u(\tilde\lambda_i(x))$. A common shift of every $u(\tilde\lambda_i)$ commutes with $\inf\max$. The diagram is computed from the order of the filtration values, which a monotone change of coordinates preserves, so its points map through $u$. (b) The shifts $\log\rho_i(s)$ lie in $[\log\rho_{\min},\log\rho_{\max}]$. $\inf\max$ is monotone and commutes with constants, so $u(\theta^*_\sigma(s))+c$ lies within half that interval of $u(\theta^*_\sigma(0))$ when $c$ is its midpoint. The diagram statement follows from the stability theorem in $u$-coordinates. Vertices have value $\theta=1$ at every scale, so their $u$-value is $-\infty$; replacing it by a common finite value below all others changes neither the pairing nor the bound. (c) The first claim is the identity in (a). For the second: within a pass, spike times have density proportional to $\lambda_i(x(t))$, a Gaussian in $t$ of standard deviation $w_i/v$. $\square$

So $\tau_i$ is **estimable from spike times alone**, with no position and no peak rate. `pass_time_scales` computes the pooled within-pass variance, which is unbiased for $\tau_i^2$ under the model. This matters because the obvious alternative fails. Estimating the widening from the fraction of time a cell spends above half its peak works on noise-free rates (error 3–8%), but on Poisson spikes the relative errors were 0.3–11. The peak normalisation is the problem (Proposition 4).

**Checks.** Check 14 has three parts.
1. With equal widths, the aligned log-log change is $8\times10^{-16}$ over $s$ up to 0.3 s.
2. With unequal widths (5–11 cm), the observed change and the bound of (b) are 0.04 and 0.06 at $s=0.05$, 0.11 and 0.19 at $s=0.1$, 0.27 and 0.42 at $s=0.2$, and 0.36 and 0.56 at $s=0.3$.
3. On Poisson spikes (15 Hz peak), $\tau_i$ has a median relative error of 0.032 at 20 laps. On lap-averaged maps from 40 laps, Type-1 profiles are compared with the $s=0$ truth. Without correction they differ by up to 0.28 at $s=0.2$ s and 0.45 at $s=0.3$ s. After correction with the estimated $\tau_i$ they differ by up to 0.05 at both scales, about the sampling error of the maps.

`test_pass_time_scales_and_correction` checks that the correction is exact on noise-free curves.

**What this settles, and what stays open.**
- The two-parameter object is the family of Type-1 profiles, equivalently the vineyard. It is not a bifiltration in general (Proposition 10), so multiparameter invariants are the wrong tool.
- It is stable in the scale (Theorem 11) and in the tuning curves (Theorem 1).
- With position, it is estimable at the rate of the rate maps: plug-in or bootstrap band (Proposition 6, Theorem 9), one map per scale.
- For Gaussian-like fields, the per-cell correction removes most of the scale dependence, with $\tau_i$ taken from spike times. W6 can use it to compare spike-derived relations with rate maps at $s=0$ (`scale_exponents(tau, s)` with `rescale_values`).

Still open:
- **Test-based onsets.** Whether the correction makes the spike sweep's onsets (`spike_scale_profile`) scale-free. In one simulated session (40 laps, $s=0.2$ s), it moved the onset of a weakly overlapping pair from 0.70 to 0.40, against a rate-map value of 0.36. For strongly overlapping pairs, however, the corrected onsets fell well below the rate-map value (0.40 against 0.71). The onset estimates the mass-weighted threshold of Proposition 5, whose mass and boundary layer both depend on the noise at scale $s$. A per-scale calibration (W1) is the likely fix. Not proved.
- **Non-Gaussian fields.** For these, the correction is only approximate, with error controlled by how far $\tilde\lambda_{i,s}$ is from a power of $\tilde\lambda_{i,0}$. No bound is given here.

**Software.**
- `scale_profile(values_by_scale, scales, m=...)` returns a `ScaleProfile` with:
  - `profiles`, `diagrams` and `vineyard_steps()`;
  - `is_bifiltration()`;
  - `profile_distance(a, b, coords="theta"|"loglog", align=...)`.
- `pass_time_scales(spike_times, intervals)` estimates $\tau_i$, and `scale_exponents(tau, s, s_ref)` with `rescale_values` applies the correction.
- `spike_scale_profile(multiscale_spike_sweep(...), simplices)` gives the spike-side onsets across scales.

## 12. Round 7 (3 December 2026): spike-only thresholds that do not depend on the time scale

Round 6 left one question open: can the test-based spike sweep be made to give the same Type-1 onsets at every smoothing width $s$? The answer has two parts. The binarise-and-test approach cannot do this, even with unlimited data and the per-cell correction (Proposition 14). For Gaussian-like fields, a different estimator gets $\theta^*_\sigma$ from spike times directly, with no smoothing and no threshold, so there is no scale to depend on (Proposition 13).

**Setting (Gaussian pass model).** The data are passes $L=1,\dots,P$ (laps or runs). Each pass crosses every field once, at a speed $v_L$ that is constant within the pass and may vary between passes. Cell $i$ has field $\lambda_i(x)=M_i\exp(-(x-c_i)^2/2w_i^2)$, which lies inside the pass. Spikes are inhomogeneous Poisson, independent across cells and passes given the path. In time units within pass $L$, cell $i$'s field is centred at $o_L+c_i/v_L$, with standard deviation $\tau_{i,L}=w_i/v_L$.

**Proposition 13 (Proved here; checked numerically).**
(a) *Closed form.* Write $\Delta_{ij}=c_j-c_i$. Then $\theta^*_{ij}=\exp\big(-\Delta_{ij}^2/2(w_i+w_j)^2\big)$ and $\theta^*_\sigma=\min_{i,j\in\sigma}\theta^*_{ij}$. If $w_j>w_i$, the field $U_i(\theta)$ lies inside $U_j(\theta)$ exactly for $\theta\le\exp\big(-\Delta_{ij}^2/2(w_j-w_i)^2\big)$. If $w_j\le w_i$, it never does.
(b) *Speed invariance.* These quantities depend only on the ratios $\Delta_{ij}/w_k$. Inside a pass these equal $(\Delta_{ij}/v_L)/\tau_{k,L}$, so a change of speed between passes cancels.
(c) *Estimation from spike times.*
  - Within pass $L$, the spike times of cell $i$ are i.i.d. with mean $o_L+c_i/v_L$ and variance $\tau_{i,L}^2$, given their number. So the pooled within-pass variance (`pass_time_scales`) is unbiased for $\tau_i^2$ at constant speed.
  - The within-pass mean $m_{iL}$ satisfies $E[m_{iL}-m_{jL}\mid n_{iL},n_{jL}\ge1]=(c_i-c_j)/v_L$. The pass offsets $o_L$ cancel.
  - The weighted least-squares fit $m_{iL}\approx t_i+o_L$ (`gaussian_pass_model`) is therefore consistent for $c_i/v$ up to a common constant as $P\to\infty$. Plugging the estimates into (a) gives estimates of $\theta^*_\sigma$ and of the containment thresholds that converge at rate $P^{-1/2}$.
  - No smoothing width and no binarisation enter, so these estimates are scale-free by construction.

*Proof.* (a) In one dimension, $U_i(\theta)=[c_i-w_ia,\,c_i+w_ia]$ with $a=\sqrt{2\ln(1/\theta)}$.
- Two such intervals meet iff $|\Delta_{ij}|\le(w_i+w_j)a$, that is, iff $\theta\le\exp(-\Delta_{ij}^2/2(w_i+w_j)^2)$.
- A family of intervals has a common point iff every two of them meet (Helly's theorem in $\mathbb R$; Known). This gives the minimum over pairs.
- $U_i\subseteq U_j$ iff $|\Delta_{ij}|+w_ia\le w_ja$, which needs $w_j>w_i$ and then means $a\ge|\Delta_{ij}|/(w_j-w_i)$.

(b) Substitute the time units. (c) Given $n$ spikes, an inhomogeneous Poisson process on a pass has i.i.d. spike times with density proportional to the intensity, here a Gaussian in $t$. The pooled variance with $n-1$ denominators is unbiased. Differences of means within a pass remove $o_L$. With $v_L$ constant the model is a two-way layout with additive pass and cell effects, and weighted least squares is consistent for the cell effects up to a constant. When $v_L$ varies, the targets become weighted averages of $c_i/v_L$ and of $w_i^2/v_L^2$ over passes, with weights set by the spike counts. Their ratio differs from $c_i/w_i$ by a factor of the form $\bar E[1/v]/\bar E[1/v^2]^{1/2}\le1$ (Jensen), which is about 0.99 for speeds uniform on [0.3, 0.5] m/s. This is an approximation, and check 15 uses varying speeds. The plug-in maps of (a) are smooth away from $w_i=w_j$, so the rate follows by the delta method. $\square$

The containment threshold depends on $w_j-w_i$, a difference of two estimates, so it is noisier than $\theta^*$. For a 5 cm field 3 cm from a 10 cm field, at 40 laps, the bias was $-0.013$ and the standard deviation $0.06$.

**Proposition 14 (Proved here; the dependence on $s$ is checked numerically).** Take the binarise-and-test sweep at scale $s$: threshold $\theta$ times the 99th-percentile peak, optionally with the per-cell exponents of Proposition 12, and a test of the ratio against $r$. Let the passes be i.i.d. and $P\to\infty$. Then at every $\theta$ where $\kappa_s(\theta)\ne r$, the test accepts $x_ix_j$ with probability tending to $[\kappa_s(\theta)<r]$, where
$$\kappa_s(\theta)=\frac{\bar\pi_{ij}}{\bar\pi_i\,\bar\pi_j},\qquad \pi_i(t)=\Pr\big(\hat R_{i,s}(t)\ge\theta\,q_{i,s}\big),$$
with $\bar\pi$ the time average over a pass, $\pi_{ij}$ the joint probability, and $q_{i,s}$ the population 99th percentile of $\hat R_{i,s}$. The onset therefore converges to the onset of $\kappa_s$. This depends on $s$ through the spike noise in $\pi_i$, because the variance of $\hat R_{i,s}(t)$ is about $\lambda_{i,s}(t)/(2\sqrt\pi\,s)$. So it equals the noise-free onset only if every $\pi_i$ is an indicator function.

*Proof.* The bins of different passes are i.i.d. blocks, so the empirical frequencies converge to $\bar\pi_i$, $\bar\pi_j$ and $\bar\pi_{ij}$ (law of large numbers). The empirical 99th percentile converges to $q_{i,s}$ wherever the distribution function is continuous and increasing there. The ratio observed/expected converges to $\kappa_s(\theta)$. A test that is consistent against fixed alternatives accepts with probability tending to 1 when $\kappa_s<r$ and to 0 when $\kappa_s>r$. $\square$

**Check 16.** With 300 laps (essentially the limit) and the per-cell correction, the ratio onsets for the five pairs at $s$ = 0.05, 0.1, 0.2 and 0.3 s were compared with the noise-free onsets.

| Pair | Noise-free onset | Onsets at s = 0.05, 0.1, 0.2, 0.3 s |
|---|---|---|
| (1, 3) | 0.50 | 0.60, 0.50, 0.50, 0.45 |
| (0, 2) | 0.35 | 0.45, 0.30, 0.30, 0.35 |
| (2, 4) | 0.40 | 0.95, 0.40, 0.40, 0.50 |
| (0, 1) | 0.70 | never below $r$ at any scale |

For (0, 1), spike noise makes the two cells co-active often enough that the ratio never drops below $r$.

**Can W1's calibration fix this?** A calibrated test changes only how fast the limit is reached, not the limit itself, so it cannot fix this. In practice it also costs too much power: at 40 laps the thinned test of W1 at $\alpha=10^{-3}$ accepted no Type-1 pair at any of the four scales, because its spacing grows with $s$.

**Check 15.**
- *Accuracy.* Laps at a speed drawn per lap from [0.3, 0.5] m/s, peak 15 Hz, widths 5–11 cm, 30 sessions per setting. For the five pairs, the largest $|$bias$|$ of $\hat\theta^*$ was 0.024 at 20 laps and 0.019 at 40 laps. The largest standard deviations were 0.052 and 0.036. At the same 40 laps, the corrected test-based onsets (4 sessions) differed from $\theta^*$ by up to 0.4 and moved by up to 0.4 between scales.
- *Containment.* The containment threshold was 0.850 against 0.83 on a grid.
- *Model failure.* With skewed fields (twice as wide behind the centre as ahead), the error at 200 laps is 0.067. That is a bias of the model, not noise.

**What this settles for C3.** For fields that are close to Gaussian along the path, the scale-free spike-only estimate of the Type-1 profile at the rate-map scale is `gaussian_pass_model(spikes, passes).type1_critical(sigma)`. `GaussianPassModel.values()` feeds the exact sweep (`threshold_sweep`, `scale_profile`) at $s=0$. The test-based sweep remains useful as a non-parametric check, but its onsets estimate $\kappa_s$'s onset, which depends on $s$ and on the noise. They should not be read as $\theta^*$.

### 12.1 A robust version for real data (3 December 2026)

On CA1, W6 found that the model's $\hat\theta^*$ ranks pairs well against the map $\theta^*$ but is biased upward by 0.3–0.5. The cause is $\hat\tau$. Spikes outside the field, such as stray spikes and firing at the track ends, give the within-pass spike times heavy tails, and the standard deviation is very sensitive to them. W6 found that an interquartile-range estimate removed most of the bias.

`pass_time_scales(..., robust=True)` and `gaussian_pass_model(..., robust=True)` now do this in two stages, with no extra assumptions.

1. *Start.* Take the median of all within-pass absolute pairwise differences, divided by $0.6745\sqrt2$. For a Gaussian field, a difference of two spike times in the same pass is $N(0,2\tau^2)$ whatever the number of spikes. So this start is consistent with no small-sample correction, unlike deviations from a per-pass median, which shrink when a pass has few spikes.
2. *Trimming.* Within each pass, keep the spikes within $k\hat\tau$ of the pass centre, re-centring three times from the median. Take their pooled standard deviation, divide by the standard deviation of a standard normal truncated to $[-k,k]$, and iterate. Pass centres use the same trimmed means. The default is $k=2.5$, and it can be changed with the `trim=` argument.

**Checked numerically, not proved.** The setting is the one in check 15 (40 laps, speeds varying per lap, 20 sessions), plus uniform background spikes on every lap. The table gives the largest $|$bias$|$ of $\hat\theta^*$ over the five pairs.

| Background rate | Plain | Robust, $k=2$ | Robust, $k=2.5$ | Robust, $k=3$ |
|---|---|---|---|---|
| None | 0.01 | 0.04 | 0.02 | 0.006 |
| 0.5 Hz | 0.50 | 0.015 | 0.05 | 0.13 |
| 1 Hz | 0.58 | 0.07 | 0.19 | 0.38 |

Smaller $k$ resists more contamination but is biased low when a pass has few spikes (−12% for $\tau$ at about 8 spikes per pass with $k=2$). Check 15b and `test_robust_pass_time_scales_resist_stray_spikes` cover the default. A mixture model, a Gaussian plus a uniform background fitted by EM, would remove this trade-off. It is not done here.

W6's earlier conclusion that time smoothing barely matters on CA1 used the plain $\tau$ (about 0.9 s). With a robust $\tau$ of about 0.25 s, Proposition 12 gives $\kappa\approx1.6$ at $s=0.2$ s. W6 is re-running that comparison.

**Caveat on Proposition 12 for real maps (W6, CA1, 3 December 2026).** With the robust $\tau$ (quartiles 0.19 / 0.27 / 0.40 s), the per-cell correction needs powers $1/\kappa_i$ of 0.42–0.80 to put rate maps on the spike scale. On CA1 this made the comparison with calibrated onsets *worse*: the Spearman correlation fell from 0.53 to 0.31, and the containment base rate rose from 0.26 to 0.58. The likely reason is unchecked, but it follows from the algebra. The identity $\tilde\lambda_{i,s}=\tilde\lambda_{i,0}^{1/\rho_i}$ holds only for an exact Gaussian. A real map has a background floor $b$ outside the field, and a power below 1 raises it: $0.05^{0.42}\approx0.28$. That creates spurious overlaps at low thresholds. Two practical consequences follow.
- Apply the correction in the direction that shrinks: raise spike-scale curves to $\kappa_i\ge1$, not maps to $1/\kappa_i$. Or subtract the floor first.
- Calibrated onsets are not $\theta^*$ in any case (Proposition 14). For comparisons with maps, `gaussian_pass_model(..., robust=True)` is the scale-free route. On CA1 its bias against the map $\theta^*$ is $-0.01$ / $+0.02$, with median absolute error 0.14 / 0.12 (W6, PR #45).

**Still open (C3′).**
- A model check that tells, from spikes alone, when the Gaussian model is too far off. Candidates: the within-pass skewness, or agreement with the test-based onset at large $s$.
- A non-parametric version: deconvolving $\pi_i$ in Proposition 14, using the known Poisson noise of $\hat R_{i,s}$.
- Cells with two fields in one pass: they break the model, and they inflate $\tau$, as W6 observed on CA1.

## 13. Round 8 (8 December 2026): a background mixture, two-field cells and a model check (C3′)

Section 12.1 left three practical gaps in the pass model: trimming trades resistance to stray spikes against bias with few spikes per pass; a cell with two fields on the path breaks the model; and nothing tells the user, from spikes alone, when the Gaussian shape is wrong. This round closes the first two with one model and adds a check for the third. The fourth item of C3′, a non-parametric (deconvolution) version of the onset limit in Proposition 14, is still open.

**Definitions.**
- A *pass* is a time interval $[a_L,b_L)$, $L=1,\dots,P$, such as one lap, in which the animal crosses each field at most once.
- The *pass mixture model* for one cell says that its spikes in pass $L$ form a Poisson process with intensity
$$\lambda_L(t)=\sum_{k=1}^{K}A_k\,\varphi\!\left(t;\ \mu_L+\delta_k,\ \tau_k^2\right)+b,\qquad t\in[a_L,b_L),$$
where $\varphi(\cdot;m,s^2)$ is the normal density. Here $K\in\{1,2\}$ is the number of fields, $A_k$ the expected number of spikes per pass from field $k$, $\tau_k$ the field's crossing time (seconds), $\delta_k$ its time offset from field 1 ($\delta_1=0$, field 1 is the earlier one), $b$ the rate of *background* spikes (Hz, spikes unrelated to the field), and $\mu_L$ the time at which pass $L$ reaches field 1's centre. The $\mu_L$ are free, one per pass, so only spike times within the same pass are compared.
- The *normalised tuning curve* of a cell in pass time is $f_i(t)=g_i(t)/\max g_i$ with $g_i(t)=\sum_k h_k\exp(-(t-t_i-\delta_k)^2/2\tau_k^2)$ and peak heights $h_k=A_k/(\sqrt{2\pi}\tau_k)$. For $K=1$ this is the Gaussian of Section 12.
- The *probability integral transform* (PIT) of a spike at time $t$ in pass $L$ is $u=F_L(t)$, where $F_L$ is the distribution function of the density $\lambda_L/\int_{a_L}^{b_L}\lambda_L$. Given the number of spikes in a pass, a Poisson process has i.i.d. spike times with that density, so under the model the PIT values are i.i.d. uniform on $[0,1]$ (when the parameters are known).

**Fitting (`pass_mixture_fit`).** For each cell, expectation–maximisation (EM) on the Poisson-process likelihood $\sum_t\log\lambda_{L(t)}(t)-P\sum_kA_k-b\sum_L(b_L-a_L)$:
1. *E step.* Each spike gets responsibilities $r_k(t)=A_k\varphi_k(t)/\lambda_L(t)$ for the fields and $r_0(t)=b/\lambda_L(t)$ for the background.
2. *M step.* $A_k=\sum_tr_k/P$; $b=\sum_tr_0/\sum_L(b_L-a_L)$; $\mu_L$ is the responsibility-weighted mean of $t-\delta_k$ over the pass (weights $r_k/\tau_k^2$); $\delta_2$ is the $r_2$-weighted mean of $t-\mu_L$; $\tau_k^2$ is the $r_k$-weighted sum of squared residuals divided by $\sum_L R_{kL}(1-\ell_L/R_L)$, where $R_{kL}$ is field $k$'s total responsibility in pass $L$, $R_L=\sum_kR_{kL}$, and $\ell_L=\sum_{t\in L}(\sum_kr_k(t))^2/R_L$ is the leverage of the fitted pass centre. This replaces the usual $n-1$: with hard responsibilities ($r\in\{0,1\}$) it is exactly $n-1$ per pass.
3. *Start.* $\tau$ from the robust estimate of Section 12.1, pass centres from trimmed means.
4. *Two fields.* With `max_fields=2` the two-field model is started from ten splits of the one-field fit (separations 1, 1.5, 2, 3 and 4 robust $\tau$, two starting widths) and from the cluster of spikes the one-field fit calls background. A two-field fit is kept only if both fields carry at least a tenth of the larger field's spikes, the fields are separated by more than the larger $\tau$, neither width is at the floor of $0.2\,\hat\tau_{\rm robust}$ (the likelihood is unbounded when a field shrinks onto one spike), and its Bayesian information criterion (BIC, $-2\log\text{lik}+p\log n$ with $p$ the number of parameters and $n$ the number of spikes) is lower than the one-field fit's.

`gaussian_pass_model(spikes, passes, robust="mixture")` then fits the cell centres $t_i$ by the same weighted two-way least squares as Proposition 13, with each pass weighted by its expected number of field spikes $R_L$. With `max_fields=2`, a cell's second field is stored in `extra` and enters every threshold through $f_i$.

**Lemma 15 (Proved here).** For any continuous normalised tuning curves $f_i$ on a pass that vanish at $\pm\infty$, $\theta^*_\sigma=\max_t\min_{i\in\sigma}f_i(t)$.

*Proof.* $\theta^*_\sigma$ is the largest $\theta$ at which the superlevel sets $U_i(\theta)=\{f_i\ge\theta\}$, $i\in\sigma$, have a common point. A point $t$ lies in all of them iff $\min_if_i(t)\ge\theta$. So the common intersection is non-empty iff $\theta\le\sup_t\min_if_i(t)$. The function $\min_if_i$ is continuous and tends to 0 at $\pm\infty$, so the supremum is attained when it is positive. $\square$

For one Gaussian per cell this gives the closed form of Proposition 13(a). For a two-field cell, `type1_critical` evaluates it on a grid of 4001 times covering every field to four widths. `containment_threshold` uses a grid of thresholds with step 0.005.

**What is not proved.** The pass centres $\mu_L$ are incidental parameters: their number grows with the data. Maximum likelihood with incidental parameters is in general inconsistent for the shared parameters (the Neyman–Scott problem; Known). The leverage correction removes the leading term of that bias when responsibilities are hard, but with background spikes it is a heuristic. With 15 Hz peaks (about 5–12 field spikes per pass) and 1 Hz background at constant speed, $\hat\tau$ was 4–6% too large; with 60 Hz peaks the error was below 1%. Speed changes between passes enter as in Proposition 13(c). For a two-field cell they also smear the time offset $\delta_2=\Delta/v_L$, which the model treats as fixed.

**Worked example (one cell, one pass).** Take a pass with field spikes at 4.9, 5.0 and 5.1 s, one stray spike at 8.0 s, $\tau=0.1$ s, $A=3$ and $b=0.5$ Hz. At $\mu_L=5.0$ the field intensity at 8.0 s is $3\varphi(8.0;5.0,0.01)\approx3\cdot3.99\,e^{-450}\approx0$, so $r_0(8.0)\approx1$: the stray spike gets no field weight. At 5.1 s the field intensity is $3\cdot3.99\,e^{-0.5}\approx7.26$, so $r_1(5.1)=7.26/7.76\approx0.94$, and at 5.0 s $r_1=11.97/12.47\approx0.96$. The pass centre stays at 5.0, while the plain mean of all four spikes would be 5.75 and their standard deviation 1.5 s instead of 0.1 s. That is why one stray spike per pass gave the plain estimate in Section 12.1 a bias of 0.5 in $\theta^*$. Trimming at $k\hat\tau$ also drops this spike, but it must choose $k$ in advance; the mixture weighs each spike by how likely it is under the field and under the background, with $b$ estimated from the data. For two cells with $\hat t_j-\hat t_i=0.25$ s and $\hat\tau_i=\hat\tau_j=0.15$ s, Proposition 13(a) gives $\hat\theta^*_{ij}=\exp(-0.25^2/(2\cdot0.3^2))=\exp(-0.347)\approx0.71$.

**Check 17 (checked numerically, not proved).** Same laps as check 15: speed drawn per lap from [0.3, 0.5] m/s, 15 Hz peaks, widths 5–11 cm, 40 laps. Numbers are copied from `persistent_checks.py` (run of 8 December 2026).

(a) *Background spikes.* Largest $|$bias$|$ of $\hat\theta^*$ over the five pairs, 20 sessions:

| Background rate | Trimmed (`robust=True`, $k=2.5$) | Mixture (`robust="mixture"`) |
|---|---|---|
| None | 0.023 | 0.014 |
| 0.5 Hz | 0.080 | 0.046 |
| 1 Hz | 0.173 | 0.050 |
| 2 Hz | 0.557 | 0.078 |

The mixture has no trimming parameter, so the trade-off of Section 12.1 is gone: it is at least as good as trimming at every rate tried and degrades slowly.

(b) *A cell with two fields.* Cell 2 (9 cm wide at 0.5 m) has a second field 22 cm ahead, 6 cm wide and 0.8 as high. This creates a strong overlap with cell 4 at 0.7 m (true $\theta^*$ 0.80). In 20 sessions per row:

| Background | Second field found | False second fields (other 4 cells) | $|$bias$|$ for pairs (0,2), (2,4), (1,2), one field | same, up to two fields |
|---|---|---|---|---|
| None | 100% | 3 of 80 | 0.016, 0.005, 0.116 | 0.004, 0.030, 0.009 |
| 0.5 Hz | 100% | 2 of 80 | 0.028, 0.021, 0.087 | 0.003, 0.004, 0.006 |

With one field, the fit stretches a single wide Gaussian over both fields. Here that happens to get pair (2,4) about right but misses pair (1,2) by about 0.1, and it would miss any cell that overlaps only one of the two fields. With up to two fields every bias is at most 0.03. In development runs with the same cells (20 sessions each, not part of the check), the detection rate was 70–90% with 1 Hz background and false second fields were 2–7 of 80.

(c) *The model check* (`pass_model_check`). For each cell it computes two statistics: the Cramér–von Mises distance of the pooled PIT values from uniform (any misfit), and the field-weighted skewness of the residuals $(t-\mu_L)/\tau_1$ (a directional statistic: negative when the field trails behind its centre). Both are calibrated by a parametric bootstrap: data are simulated from the fitted cell on the same passes and refitted, so the p-values account for the fitted pass centres. `flagged(alpha)` uses the smaller p-value with a Bonferroni factor 2. Flag rates at $\alpha=0.05$ with 49 bootstrap fits:

| Cells | Laps | Sessions | Flag rate per cell |
|---|---|---|---|
| Gaussian fields | 40 | 10 | 0.1, 0.0, 0.0, 0.1, 0.1 |
| Skewed fields (2:1, as in check 15) | 40 | 10 | 0.5, 0.5, 0.6, 0.7, 0.4 |
| Skewed fields (2:1) | 100 | 5 | 1.0 for every cell |
| Two-field cell under a one-field fit | 40 | 10 | 1.0 (the other four cells: 0.1, 0.0, 0.1, 0.1) |

The false-flag rate (0.06 averaged over cells) is close to the nominal 0.05, though 50 cell-sessions cannot tell 0.05 from 0.1. A skew of 2:1 caused a $\theta^*$ error of 0.067 in check 15, so a check that catches it half the time at 40 laps and always at 100 is a useful warning, not a guarantee. A cell that is not flagged may still be mildly skewed. During development, a two-field cell was still flagged 40% of the time *after* the two-field fit, because varying speeds smear the offset between its fields.

**How to use this on data.**
1. Fit with `gaussian_pass_model(spikes, passes, robust="mixture", max_fields=2)`.
2. Run `pass_model_check(spikes, passes, max_fields=2, n_boot=99)` and report its flags with the thresholds. The smallest p-value is $1/(n_\text{boot}+1)$. With the factor 2, a flag at $\alpha=0.05$ needs $2/(n_\text{boot}+1)<0.05$, that is, at least 40 bootstrap fits. (Corrected 8 December 2026: an earlier version said 39, which can never flag.)
3. For flagged cells, report $\hat\theta^*$ with the warning, and compare with the rate-map $\theta^*$ where positions exist (W6), or with the test-based onset as a non-parametric check (Proposition 14 says what that onset estimates).

**Still open after this round.**
- The non-parametric version (deconvolving $\pi_i$ in Proposition 14).
- A consistency result for the mixture fit with incidental pass centres, or a conditional likelihood that removes them.
- Speed-dependent offsets for two-field cells: if passes have measured durations, $\delta_{2,L}=\delta_2\bar T/T_L$ would remove the smear.
- Running the mixture fit and the check on CA1 (W6's data) and reporting how many cells are flagged.

## 14. Round 9 (8 December 2026): speed-aware passes (C3″)

Proposition 13(c) assumed that the speed is the same in every pass, and treated speed changes between passes as an approximation. For a cell with two fields, Section 13 noted a second problem: the time between the two fields, $\delta_{2,L}=\Delta/v_L$, changes from pass to pass, while the model holds it fixed. This round removes both problems when every pass covers the same stretch of track.

**Definitions.**
- A pass $[a_L,b_L)$ has *duration* $T_L=b_L-a_L$, and $\bar T$ is the mean duration over passes.
- A pass is *complete* if it runs over the same stretch of track $[x_0,x_0+D]$, from one end to the other, at a constant speed $v_L$. Then $T_L=D/v_L$.
- The *stretch* of pass $L$ is the map $t\mapsto a_L+(t-a_L)\,\bar T/T_L$ (`rescale_passes`). It maps $[a_L,b_L)$ onto $[a_L,a_L+\bar T)$.

**Proposition 16 (Proved here).** Let every pass be complete. Spikes are Poisson with intensity $\lambda_i(x(t))$ for a field $\lambda_i$ of any shape. After the stretch, the spikes of cell $i$ in pass $L$ form a Poisson process on $[a_L,a_L+\bar T)$ with intensity $(T_L/\bar T)\,\lambda_i\big(x_0+(s-a_L)D/\bar T\big)$ at stretched time $s$.
(a) The *shape* of each cell's intensity in stretched time is the same in every pass. Only its height changes, by the factor $T_L/\bar T$. So within-pass spike-time distributions (centres, widths, offsets between two fields, skewness) are identical across passes after the stretch.
(b) For Gaussian fields, the stretched model has $\tau_i=w_i\bar T/D$ and centres $c_i\bar T/D$ in every pass. The thresholds of Proposition 13(a) depend only on ratios of these, so they equal the spatial ones exactly, with no Jensen factor. For a two-field cell the offset is $\delta_2=\Delta\bar T/D$ in every pass, so the model of Section 13 holds exactly.

*Proof.* Position at time $t$ in pass $L$ is $x_0+v_L(t-a_L)=x_0+(t-a_L)D/T_L$. Write $s=a_L+(t-a_L)\bar T/T_L$, so $x=x_0+(s-a_L)D/\bar T$, which does not depend on $L$. A Poisson process mapped by an increasing affine map with slope $\bar T/T_L$ is a Poisson process whose intensity is the old one at the preimage times $T_L/\bar T$ (the mapping theorem for Poisson processes; Known). This gives the displayed intensity, and (a) follows because a factor that is constant in $s$ does not change the normalised density. For (b), substitute the Gaussian; the ratios $\Delta_{ij}/w_k$ are unchanged by the common factor $\bar T/D$. $\square$

*What it does not cover.* The proposition needs complete passes. If the animal slows down inside a pass, or a pass is cut short (a lap that starts late), the stretch is wrong for that pass. The pass mixture model's background rate $b$ also stops being constant: after the stretch it becomes $b\,T_L/\bar T$ in pass $L$, which the fit treats as one rate. With background rates small next to peak rates this is a minor model error; it is not checked here.

**Worked example.** Two laps over a 1 m track, the first at 0.2 m/s ($T_1=5$ s, starting at 0) and the second at 0.6 m/s ($T_2=1.67$ s, starting at 10 s). A cell fires at the 0.5 m point: at 2.5 s in lap 1 and at $10+0.83$ s in lap 2. Then $\bar T=3.33$ s. The stretch sends 2.5 s to $0+2.5\times3.33/5=1.67$ s, and $10.83$ s to $10+0.83\times3.33/1.67=11.67$ s. Both are 1.67 s after the start of their pass, which is $0.5\,\bar T/D$. Without the stretch the cell's centre within a pass would be 2.5 s in one lap and 0.83 s in the other, and a field of width 6 cm would have $\tau=0.3$ s in lap 1 and 0.1 s in lap 2. This is the first check in `test_rescale_passes_removes_speed_changes` and check 18.

**Check 18 (checked numerically, not proved).** Speeds drawn per lap from [0.2, 0.6] m/s (a threefold range), 40 laps, the cells of check 15, and cell 2 with the second field of check 17; 10 sessions for $\theta^*$, 5 for the model check (49 bootstrap fits). Numbers are copied from `persistent_checks.py` (run of 8 December 2026).

| | Plain passes | Stretched passes (`rescale=True`) |
|---|---|---|
| $|$bias$|$ of $\theta^*$ for pairs (0,2), (2,4), (1,2), (1,3); true 0.36, 0.80, 0.82, 0.54 | 0.052, 0.216, 0.054, 0.047 | 0.008, 0.008, 0.001, 0.030 |
| Second field found | 70% | 100% |
| Model check flags on one-field Gaussian cells | 0.36 | 0.00 |

The last row is a finding about the model check of Section 13: on plain passes it flags Gaussian cells when speeds vary a lot, because a field's width in time really does change between passes. So a flag on real data can mean "the field is not Gaussian" or "speed varies between passes". Run the check on stretched passes to tell them apart. At the narrower speed range of check 17 ([0.3, 0.5] m/s), development runs gave the same picture on a smaller scale (flag rate about 0.17 plain, 0 stretched).

**How to use this on data.** Where laps run end to end (linear tracks, W6's CA1 data), pass `rescale=True` to `gaussian_pass_model`, `pass_mixture_fit` and `pass_model_check`. Times are then in units of the mean lap. Where passes are partial (open fields, a pass cut at the track ends), leave it off.

**Still open after this round.** A non-parametric (deconvolution) version of Proposition 14; consistency of the mixture fit with per-pass centres (the Neyman–Scott bias of Section 13); speed changes within a pass (stretching by position needs the position, which the spike-only model avoids); running the fit and check on CA1 with W6.
