# Containment relations under dropout

*Research notes, workstream W2, 1 December 2026. These notes address open problems 2 and 3 of the [research update](../research-update-2026-12.md#3-open-problems-that-would-support-the-project). Notation and the noise model M1 are those of [statistical-canonical-form.md](statistical-canonical-form.md) (Section 0). Numerical checks: [`checks_dropout.py`](checks_dropout.py) (about 2 seconds, run by CI). Software: `neurocodes.dropout`, `neurocodes.pipeline.dropout_containment`.*

**Status labels** as in the main note: *Proved here*, *Known*, *Checked numerically*, *Conjecture*.

## Summary

| # | Result | Status | What it means for the project |
|---|---|---|---|
| D1 | Subtracting each cell's dropout gives a **corrected violation ratio** κ̃ that equals the noise-free violation ratio of the fields. Cell *j*'s noise (dropout *and* false positives) cancels exactly. For a true pairwise containment, κ̃ = ε_i/p_i. | Proved here, checked numerically | The Type-2 barrier δ_j < r(1 − p_j) of Corollary 3.1 is gone. Containment now has the same noise tolerance as disjointness. |
| D2 | Consistency of the plug-in test, and a sample-size bound: telling a containment from an excess Δ of violations needs Θ((δ + Δ) log(1/α)/Δ²) independent units, both for *i*-on units and for dropout reference units. Matching upper and lower bounds up to a constant factor. | Proved here, checked numerically | Sets the data needed per relation. With δ = 0.4 and a 10% field, about 50 independent passes are a hard floor at α = 10⁻³. |
| D3 | Shared dropout (a lap-level gain with any joint law across cells). (a) It **helps** the plain test: the ratio of a true containment drops from δ_j/(1 − p_j) to δ_{j\|i}/(1 − p_j) when gains are positively correlated. (b) It **biases** the marginal correction towards accepting false containments, by a computable amount. (c) Estimating *j*'s dropout only from passes where *i* was up removes the bias exactly. | Proved here, checked numerically | Settles the OP3 conjecture for containment (true for positively correlated gains, false for negatively correlated ones). The software conditions on *i*'s passes by default. |
| D4 | Pairwise disjointness under shared dropout: Theorem 3(a) holds verbatim with each δ_i replaced by its lap-averaged value. | Proved here, checked numerically | The first half of OP3. Shared dropout does not affect Type-1 pairs at all. |
| H1 | Dropout that varies across the field: exact bias of the corrected ratio, (1 − β)(δ̄_j^{(i)} − δ̄_j)/((1 − δ̄_j)(1 − a_j)), where δ̄_j^{(i)} is *j*'s dropout averaged over where *i* fires. | Proved here, checked numerically | Explains the CA1 errors in both directions. |
| H2 | Using *j*'s dropout in its most reliable zone gives a corrected ratio that is never below the truth: heterogeneity can no longer create false containments. | Proved here, checked numerically | `robust=True`. On CA1: precision 0.47 → 0.57 (exact) and 0.68 → 0.77 (near), recall 0.44 → 0.26. |
| H3 | Non-identifiability: with heterogeneous dropout, no test that uses the code (co-firing) plus any rearrangement-invariant summary of each cell's own map can tell some containments from non-containments with κ⁰ = 2h. Interval fields with unimodal reliability do not rescue it (H4 refuted). | Proved here, checked numerically | Answers OP11 in the negative for per-cell scalars in general. |
| H5 | For interval fields with symmetric unimodal reliability (and $a_i\le a_j/2$), the **edge dropout** (mean of *j*'s least reliable zones covering a share $2a_i/a_j$) makes containment identifiable: κ̃ ≤ 0 for containments, κ̃ ≥ κ⁰ otherwise. | Proved here, checked numerically | Proves H4′. `robust="edge"` keeps recall where `robust=True` loses it. |

## 1. The corrected ratio

Fix cells *i* ≠ *j*. Write c_ij = Pr(j off | i on) and assume the dropout δ_j = Pr(j off | x ∈ U_j) is known; Section 3 estimates it. Define

$$\tilde\kappa_{ij}=\frac{c_{ij}-\delta_j}{1-\delta_j-p_j}. \tag{1.1}$$

More generally, for $f=x_\sigma\prod_{j\in\tau}(1-x_j)$ with σ, τ non-empty, put $Z_j=\mathbf 1[j\notin W]-\delta_j$ and

$$\tilde\kappa_f=\frac{\mathbb E\big[\prod_{i\in\sigma}\mathbf 1[i\in W]\prod_{j\in\tau}Z_j\big]}{\prod_{i\in\sigma}p_i\prod_{j\in\tau}(1-p_j-\delta_j)}. \tag{1.2}$$

For |σ| = |τ| = 1 this is (1.1), since $\mathbb E[\mathbf 1[i\in W]Z_j]=p_i(c_{ij}-\delta_j)$. The noise-free violation ratio of the fields is $\kappa^0_f=\mu(U_\sigma\setminus U^\cup_\tau)/(\prod_\sigma a_i\prod_\tau(1-a_j))$: 0 when f ∈ J_C, 1 when the fields are placed independently.

**Theorem D1 (Proved here).** Assume M1 with bit-flip noise, and for every j ∈ τ: a_j < 1 and ε_j + δ_j < 1. Assume p_i > 0 for i ∈ σ.

(a) $$\tilde\kappa_f=\frac{\int_X\prod_{i\in\sigma}s_i(x)\,\mathbf 1\big[x\notin U^\cup_\tau\big]\,d\mu(x)}{\prod_{i\in\sigma}p_i\prod_{j\in\tau}(1-a_j)}.$$
It does not depend on ε_j or δ_j for j ∈ τ.

(b) If ε_i = 0 for all i ∈ σ, then $\tilde\kappa_f=\kappa^0_f$ for any dropout rates. In particular $\tilde\kappa_f=0$ for every f ∈ J_C.

(c) For a pair, with $b=\mu(U_i\setminus U_j)$ and $m=\mu(X\setminus(U_i\cup U_j))$,
$$\tilde\kappa_{ij}=\frac{(1-\delta_i)\,b+\varepsilon_i\,m}{p_i\,(1-a_j)},$$
and if U_i ⊆ U_j (a.e.) then $\tilde\kappa_{ij}=\varepsilon_i/p_i$.

*Proof.* For j ∈ τ, $1-s_j(x)$ is $\delta_j$ on $U_j$ and $1-\varepsilon_j$ off it, so
$$\mathbb E[Z_j\mid x]=1-s_j(x)-\delta_j=(1-\varepsilon_j-\delta_j)\,\mathbf 1[x\notin U_j].$$
By conditional independence of the cells given x,
$$\mathbb E\Big[\prod_\sigma\mathbf 1[i\in W]\prod_\tau Z_j\Big]=\prod_\tau(1-\varepsilon_j-\delta_j)\int\prod_\sigma s_i\prod_\tau\mathbf 1[x\notin U_j]\,d\mu,$$
and $\prod_\tau\mathbf 1[x\notin U_j]=\mathbf 1[x\notin U^\cup_\tau]$. In the denominator, $p_j=a_j(1-\delta_j)+(1-a_j)\varepsilon_j$, so $1-p_j-\delta_j=(1-a_j)(1-\varepsilon_j-\delta_j)$, which is positive by hypothesis. The factors $(1-\varepsilon_j-\delta_j)$ cancel, giving (a).

(b) With $\varepsilon_\sigma=0$, $\prod_\sigma s_i=\prod_\sigma(1-\delta_i)\mathbf 1_{U_\sigma}$ and $p_i=a_i(1-\delta_i)$. The numerator of (a) is $\prod_\sigma(1-\delta_i)\,\mu(U_\sigma\setminus U^\cup_\tau)$; the factors $(1-\delta_i)$ cancel. By (0.1) of the main note, f ∈ J_C iff this measure is 0.

(c) Split X into U_i (where $s_i=1-\delta_i$) and its complement ($s_i=\varepsilon_i$). The part of U_i outside U_j has mass b; the part of the complement outside U_j has mass m. If U_i ⊆ U_j then b = 0 and m = 1 − a_j. $\square$

**Corollary D1.1 (the barrier is removed).** In the plain test a true containment has ratio κ = δ_j/(1 − p_j), and is lost for large T once δ_j > r(1 − p_j) (main note, Corollary 3.1). With the corrected ratio the same containment has κ̃ = ε_i/p_i, whatever δ_i and δ_j are. So it is accepted for large T iff ε_i/p_i < r: the share of *i*'s activity that is spurious must be below r. This is the same condition, for one cell, that Theorem 3(a) imposes on each cell of a disjoint pair.

**Remarks.**
1. *Why this is the right normaliser.* Under independence $c_{ij}=1-p_j$ and κ̃ = 1, as for the plain ratio. Equation (1.1) is the plain ratio with dropout removed from both the numerator and the "no-relation" baseline.
2. *False positives of i are not removed.* They put *i*-on bins outside U_j, which is indistinguishable from part of U_i lying outside U_j. Only position (or the stimulus) can separate the two.
3. *Heterogeneous dropout.* D1 assumes one dropout rate per cell. If dropout depends on position within the field, δ_j(x) (for example, cells fire less reliably at their field edges), then under containment $c_{ij}$ is δ_j averaged over where *i* fires, while δ̂_j averages over all of U_j. The difference is a bias of either sign, divided by $1-\delta_j-p_j$. It is large when δ_j is large. This is what limits the CA1 results (Section 5).

## 2. Consistency and sample size

**Plug-in estimator.** Replace $c_{ij}$, $p_j$ by their empirical frequencies, and δ_j by $\hat\delta_j$, the share of *j*'s **reference bins** (bins known to lie in U_j: passes through a measured field, trials of a stimulus *j* responds to) in which *j* is off. The test (`neurocodes.dropout.containment_test`) accepts U_i ⊆ U_j when $\hat{\tilde\kappa}_{ij}\le r$ and the one-sided test of $\tilde\kappa_{ij}<1$ (independence) has p ≤ α. The p-value uses a normal approximation with a bootstrap standard error that resamples whole laps or trials. A relation is also flagged **certified** when the upper confidence bound $\hat{\tilde\kappa}+z_{1-\alpha}\,\widehat{\mathrm{se}}$ is below r.

**Proposition D2a (consistency; Proved here, using one Known fact).** Let the data be K i.i.d. groups (laps or trials), each with a bounded number of bins, and suppose the number of *i*-on bins and of *j*-reference bins per group have positive mean. Under the hypotheses of D1, as K → ∞, $\hat{\tilde\kappa}_{ij}\to\tilde\kappa_{ij}$ almost surely. Consequently the test accepts with probability → 1 if $\tilde\kappa_{ij}<r$ and rejects with probability → 1 if $\tilde\kappa_{ij}>r$.

*Proof.* Every ingredient is a ratio of group sums, for example $\hat c_{ij}=\sum_kV_k/\sum_kN_k$. By the strong law of large numbers each normalised sum converges to its mean, and the means give $c_{ij}$, $p_j$ and δ_j (each bin in U_j has *j* off with probability δ_j). The map to κ̃ is continuous where $1-\delta_j-p_j>0$, which holds by the hypotheses of D1. If $\tilde\kappa<r$, eventually $\hat{\tilde\kappa}<r$. The bootstrap standard error of a smooth function of means is consistent and of order $K^{-1/2}$ (*Known*: Bickel and Freedman 1981; Hall 1992, Ch. 2). So the z-statistic $(1-\hat{\tilde\kappa})/\widehat{\mathrm{se}}\to\infty$ and p → 0. If $\tilde\kappa>r$, eventually $\hat{\tilde\kappa}>r$ and the relation is rejected. $\square$

The p-value is asymptotic. It is not claimed to have level α in finite samples. With α = 10⁻³ the normal tail is used far from the centre, where the approximation is weakest. This is shared with W1's calibration work.

**Sample size.** The core decision is: are *j*'s violations among *i*-on units at the dropout rate, or above it? Model it as two independent samples. There are n *i*-on units, each a violation with probability c, and m reference units, each with *j* off with probability δ. Under H_in (containment, no false positives) c = δ. Under H_out, c ≥ δ + Δ. By D1(c) with ε = 0, $c-\delta=(1-\delta_j)\,\beta$ with $\beta=\mu(U_i\setminus U_j)/a_i=(1-a_j)\kappa^0$, so separating κ⁰ = 0 from κ⁰ ≥ r means $\Delta=r(1-\delta_j)(1-a_j)$.

**Theorem D2 (Proved here; constants checked numerically).** Let 0 < α < 1/4 and δ + Δ < 1.

(a) *Upper bound.* The test "declare containment iff $\hat c-\hat\delta<\Delta/2$" has both error probabilities at most $2\exp\!\big(-\min(n,m)\,\Delta^2/(35(\delta+\Delta))\big)$. So $n,m\ge 35(\delta+\Delta)\ln(2/\alpha)/\Delta^2$ suffice for both errors ≤ α.

(b) *Lower bound.* Any test with both error probabilities ≤ α over this composite problem needs
$$n\ \ge\ \frac{(\delta+\Delta)(1-\delta-\Delta)}{\Delta^2}\ln\frac1{4\alpha}\quad\text{and}\quad m\ \ge\ \frac{(\delta+\Delta)(1-\delta-\Delta)}{\Delta^2}\ln\frac1{4\alpha}.$$

So for δ + Δ ≤ 1/2, the minimax number of units is $\Theta\big((\delta+\Delta)\log(1/\alpha)/\Delta^2\big)$, for the *i*-on units and for the reference units separately.

*Proof.* (a) Bernstein's inequality for a mean of n i.i.d. Bernoulli(q) (*Known*) gives $\Pr(|\hat q-q|\ge t)\le\exp(-nt^2/(2(q(1-q)+t/3)))$ for each tail. Use t = Δ/4. Under H_in an error needs $\hat c\ge\delta+\Delta/4$ or $\hat\delta\le\delta-\Delta/4$. Under H_out it needs $\hat c\le\delta+3\Delta/4$ or $\hat\delta\ge\delta+\Delta/4$. Binomial laws are stochastically increasing in q, so the worst case under H_out is c = δ + Δ. In every case the relevant q is at most δ + Δ, so $q(1-q)+t/3\le(\delta+\Delta)(1+1/12)$, and each term is at most $\exp(-k\Delta^2/(16\cdot2\cdot\frac{13}{12}(\delta+\Delta)))\le\exp(-k\Delta^2/(35(\delta+\Delta)))$ with k ∈ {n, m}.

(b) Bretagnolle–Huber inequality (*Known*): for any event A and laws P, Q, $P(A)+Q(A^c)\ge\frac12e^{-\mathrm{KL}(P\|Q)}$. If both errors are ≤ α, then $2\alpha\ge\frac12e^{-\mathrm{KL}}$, so KL ≥ ln(1/(4α)). Also KL ≤ χ², and for Bernoulli laws $\chi^2(\mathrm{Bern}(p)\|\mathrm{Bern}(q))=(p-q)^2/(q(1-q))$ (*Known*). *Pair 1:* (c, δ) = (δ, δ) in H_in against (δ + Δ, δ) in H_out. Only the *i*-on sample differs, so KL = n·kl(δ ‖ δ + Δ) ≤ nΔ²/((δ+Δ)(1−δ−Δ)). *Pair 2:* (δ + Δ, δ + Δ) in H_in against (δ + Δ, δ) in H_out. Only the reference sample differs: KL = m·kl(δ ‖ δ + Δ), with the same bound. $\square$

**Worked numbers.** Take δ_j = 0.4, a_j = 0.1 and r = 0.3, so Δ = 0.162. At α = 10⁻³ the lower bound is **52 units** of each kind. The upper bound's constant is loose (about 5,700). The exact error of the Neyman–Pearson test just below the lower bound is 0.15 (check 3), so the true requirement lies well above 52. At α = 0.05 the floor is 15 units.

**What a unit is.** Theorem D2 counts independent units. Under bin-level dropout (M1), bins are units, and a 40-lap session has hundreds of *i*-on bins. Under lap-level dropout (a cell skips a whole pass), the units are laps. Then a typical CA1 session (30–60 laps per direction) sits near the floor. The software then pairs the two samples: δ̂_j is computed from the same laps in which *i* was active. Under containment, *j*'s state is then nearly identical in *i*'s bins and in its own reference bins on each lap, so $\hat c-\hat\delta$ has much smaller variance than two independent samples would give. D2(b) does not cover this paired design. In the simulations of Section 4, 66% of containments are certified at α = 10⁻³ with 30 laps per direction and 30% lap dropout, although D2(b) would ask for about 50 laps for two independent samples. That is consistent with the pairing helping, but the simulations also have bin-level variation, so it is not a clean test.

## 3. Shared dropout (OP3)

**Model M3 (lap-level gains).** Bins come in passes k = 1, …, K. Each pass has a gain vector $G_k=(G_{1k},\dots,G_{nk})\in\{0,1\}^n$. Gain vectors are i.i.d. across passes, with **any joint law across cells**, and independent of the stimulus path. Given the gains and $x_t$, cells are independent with
$$s_i(x)=G_{ik}(1-\eta_i)\mathbf 1_{U_i}(x)+\varepsilon_i\mathbf 1_{U_i^c}(x),$$
so η_i is bin-level dropout and $\gamma_i=\Pr(G_i=1)$. The marginal dropout is $\delta_i=1-\gamma_i(1-\eta_i)$, and the **conditional dropout** of *j* given *i* is up is $\delta_{j|i}=1-(1-\eta_j)\Pr(G_j=1\mid G_i=1)$. Population quantities are ratios of expected counts per pass. Independent gains give $\delta_{j|i}=\delta_j$.

**Theorem D3 (Proved here; checked numerically).** Assume M3 with ε ≡ 0, $a_j<1$, $\gamma_i>0$. Let $\beta=\mu(U_i\setminus U_j)/a_i$, so $\kappa^0=\beta/(1-a_j)$.

(a) $c_{ij}=\beta+(1-\beta)\,\delta_{j|i}$. For a true containment the plain ratio is $\kappa=\delta_{j|i}/(1-p_j)$. If $\mathrm{Cov}(G_i,G_j)\ge0$ then $\delta_{j|i}\le\delta_j$, so the plain ratio is at most its value $\delta_j/(1-p_j)$ under independent dropout with the same marginals. Shared dropout helps the plain test. With negatively correlated gains the inequality reverses.

(b) The marginal correction (1.1) satisfies
$$\tilde\kappa^{\mathrm{marg}}_{ij}=\kappa^0-\frac{(1-\beta)(\delta_j-\delta_{j|i})}{(1-\delta_j)(1-a_j)}.$$
With positively correlated gains it is biased downward, towards accepting false containments.

(c) Let $\hat G_{ik}=1$ if *i* is on in at least one of its own reference bins in pass k. Then $\Pr(j\text{ off at a reference bin of }j\mid\hat G_i=1)=\delta_{j|i}$ exactly, and the **conditional correction**
$$\tilde\kappa^{\mathrm{cond}}_{ij}=\frac{c_{ij}-\delta_{j|i}}{(1-\delta_{j|i})(1-a_j)},\qquad a_j=\frac{p_j}{1-\delta_j},$$
equals κ⁰ for every joint law of the gains.

*Proof.* (a) A bin with *i* on has $x\in U_i$ and $G_i=1$. If $x\notin U_j$, *j* is off. If $x\in U_j$, *j* is off with probability $1-G_j(1-\eta_j)$. Given $G_i=1$, the stimulus and *i*'s bin noise are independent of $G_j$. So $c_{ij}=\beta+(1-\beta)(1-(1-\eta_j)\Pr(G_j=1\mid G_i=1))$. Next, $p_j=a_j\gamma_j(1-\eta_j)$, and the plain ratio is $c_{ij}/(1-p_j)$, with β = 0 under containment. Finally, $\Pr(G_j=1\mid G_i=1)\ge\Pr(G_j=1)$ iff $\mathrm{Cov}(G_i,G_j)\ge0$.

(b) Substitute (a) into (1.1), using $1-\delta_j-p_j=(1-\delta_j)(1-a_j)$ (ε = 0): the numerator is $\beta(1-\delta_j)+(1-\beta)(\delta_{j|i}-\delta_j)$.

(c) Since ε = 0, $\hat G_{ik}=1$ implies $G_{ik}=1$. Given the gains and the path, $\hat G_{ik}$ depends only on *i*'s bin noise, and the reference count $R_{jk}$ depends only on the path. So given $G_i=1$, the pair $(\hat G_{ik},R_{jk})$ is independent of $G_j$, and so is *j*'s bin noise. Hence $\mathbb E[\hat G_{ik}D_{jk}]=\mathbb E[\hat G_{ik}R_{jk}]\,(1-(1-\eta_j)\Pr(G_j=1\mid G_i=1))$, where $D_{jk}$ counts *j*'s reference bins with *j* off. The ratio of expectations is $\delta_{j|i}$. By (a), $c_{ij}-\delta_{j|i}=\beta(1-\delta_{j|i})$, so $\tilde\kappa^{\mathrm{cond}}=\beta/(1-a_j)=\kappa^0$. $\square$

So the OP3 conjecture "shared dropout helps containment" is **true for the plain test when gains are positively correlated**, and false in general. For the corrected test the right statement is different: shared dropout is harmless *if* dropout is estimated conditionally (c), and harmful if it is not (b). The software therefore uses the conditional estimator whenever laps or trials are given.

**Proposition D4 (Proved here).** Under M3 with false positives (ε_i ≥ 0, independent of the gains), if $\mu(U_i\cap U_j)=0$, then $q_{x_ix_j}$ is given by Theorem 3(a) of the main note with $\delta_i=1-\gamma_i(1-\eta_i)$ (the lap-averaged dropout).

*Proof.* As in Theorem 3(a), split X into U_i, U_j and the rest. On U_i, $s_is_j=G_i(1-\eta_i)\varepsilon_j$, with expectation $(1-\delta_i)\varepsilon_j$. No product $G_iG_j$ appears, because the fields are disjoint. The other two regions are the same. $\square$

For triples with overlapping pairs (Theorem 3(b)), products of gains do appear. Extending D4 to them is left open.

## 4. Simulations

`examples/dropout_containment.py --sim`. Setup: 12 simulated place cells, 30 laps per direction, 0.25 Hz out-of-field noise, 5 seeds × 2 directions. Each cell skips its field on a lap with probability "lap", independently, and all cells skip together with probability "shared". Containment is judged against the measured place fields (U_i ⊆ U_j on 5 cm bins); there are about 4–5 true containments per run. "Certified" means the upper confidence bound is below r = 0.3.

| lap | shared | plain test recall | corrected recall | certified recall | precision vs exact containment | precision vs κ⁰ < r | corr(κ̃, κ⁰) |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 0.78 | 1.00 | 0.94 | 0.28 | 0.79 | 0.99 |
| 0.15 | 0 | 0.13 | 1.00 | 0.88 | 0.32 | 0.74 | 0.99 |
| 0.3 | 0 | 0.01 | 1.00 | 0.66 | 0.32 | 0.80 | 0.99 |
| 0.5 | 0 | 0.00 | 1.00 | 0.34 | 0.28 | 0.74 | 0.98 |
| 0 | 0.3 | 0.84 | 1.00 | 0.90 | 0.30 | 0.81 | 0.99 |
| 0.3 | 0.3 | 0.00 | 0.98 | 0.41 | 0.26 | 0.75 | 0.98 |
| 0 | 0.3, *marginal δ* | 0.84 | 1.00 | 0.72 | **0.14** | **0.46** | 0.99 |

Findings:
- **The barrier is real and the correction removes it.** The plain test loses containments once lap dropout reaches 15% (recall 0.13), exactly as Corollary 3.1 predicts. The corrected test keeps recall at 1.0 up to 50% dropout.
- **κ̃ estimates κ⁰.** It correlates 0.98–0.99 with the noise-free ratio computed from the measured fields (Theorem D1(b)).
- **Precision against exact containment is low (about 0.3), and this is by design.** The test accepts κ⁰ < r, and with r = 0.3 that includes *near*-containments: a narrow field mostly inside a wide one. Three quarters of the accepted pairs do have κ⁰ < 0.3 for the measured fields. For exact containment, use a smaller `max_ratio` for Type 2 (0.1 removed about two thirds of the false acceptances in a spot check of 6 runs) or report the certified set.
- **Shared dropout (D3).** With 30% shared dropout and no independent dropout, the plain test recovers 0.84 of containments, more than with no shared dropout (0.78), as D3(a) predicts. The marginal correction halves precision (0.14), as D3(b) predicts. The conditional correction (default) restores it (0.30).

## 5. CA1 (DANDI 000044)

`examples/dropout_containment.py --dandi` runs the five linear-track sessions, both directions, with the same cell selection and parameters as the place-cell results. Results below; `python examples/dropout_containment.py --dandi --out results/dropout` regenerates them in `results/dropout/dandi_000044.json` (the `results/` folder is not committed, and later runs of the script add the rows for the robust modes of Section 7):

| session | dir | cells | laps | true containments | plain recall | corrected recall | certified recall | accepted | precision (exact) | precision (κ⁰ < r) | corr(κ̃, κ⁰) | corr(plain κ, κ⁰) | median δ̂ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Buddy 06/27 | in | 11 | 31 | 3 | 0.00 | 0.00 | 0.00 | 1 | 0.00 | 0.00 | 0.40 | 0.71 | 0.77 |
| Buddy 06/27 | out | 17 | 35 | 39 | 0.05 | 0.36 | 0.13 | 36 | 0.39 | 0.64 | 0.64 | 0.67 | 0.66 |
| Gatsby 08/02 | in | 12 | 44 | 23 | 0.04 | 0.43 | 0.04 | 12 | 0.83 | 0.83 | 0.65 | 0.58 | 0.78 |
| Gatsby 08/02 | out | 14 | 42 | 20 | 0.10 | 0.45 | 0.15 | 24 | 0.38 | 0.67 | 0.77 | 0.65 | 0.64 |
| Cicero 09/17 | in | 8 | 59 | 1 | 0.00 | 0.00 | 0.00 | 0 | – | – | 0.61 | 0.74 | 0.63 |
| Cicero 09/17 | out | 9 | 47 | 14 | 0.00 | 0.07 | 0.00 | 1 | 1.00 | 1.00 | 0.69 | 0.77 | 0.61 |
| Achilles 10/25 | in | 46 | 49 | 197 | 0.06 | 0.40 | 0.12 | 149 | 0.53 | 0.77 | 0.72 | 0.71 | 0.64 |
| Achilles 10/25 | out | 55 | 43 | 190 | 0.08 | 0.53 | 0.12 | 234 | 0.43 | 0.62 | 0.73 | 0.74 | 0.58 |
| Cicero 09/01 | in | 5 | 64 | 3 | 0.00 | 0.00 | 0.00 | 0 | – | – | 0.52 | 0.58 | 0.61 |
| Cicero 09/01 | out | 5 | 76 | 2 | 0.00 | 1.00 | 0.00 | 4 | 0.50 | 0.75 | 0.76 | 0.76 | 0.72 |

Reference bins from the activity map (the default). "True containments" are pairs with U_i ⊆ U_j for the rate-map place fields (30% of peak) on 5 cm bins; "precision (κ⁰ < r)" counts an accepted pair as correct when the measured fields have noise-free ratio below r = 0.3.

**Pooled over all ten runs** (492 true containments among 5,904 ordered pairs, a base rate of 8%):

| | plain test | corrected test | corrected, certified |
|---|---|---|---|
| recall of pairwise containments | **0.07** | **0.44** | 0.11 |
| accepted pairs | – | 461 | – |
| precision, exact containment | – | 0.47 (5.6× the base rate) | – |
| precision, κ⁰ < r | – | 0.68 | – |

Using the rate-map field as reference instead gives recall 0.45, certified recall 0.16, precision 0.43 and 0.64.

**Reading.**
1. **Type-2 recall rises from 7% to 44%.** This is the gap the place-cell results attributed to lap-to-lap variability, and the corrected test closes most of it in every session with enough cells. Precision is well above the base rate, and two thirds of accepted pairs are at least near-containments.
2. **Dropout in real CA1 is very high: the median δ̂ is 0.58–0.78.** That is far beyond the barrier r(1 − p_j) ≈ 0.27, which is why the plain test recovers almost nothing. Section 7.4 splits it: about half is whole skipped laps, the rest is within-lap and varies across the field. *(An earlier version of this note guessed it was mostly spatial; the split in 7.4 shows otherwise.)*
3. **The correction is noisy at this dropout level.** The denominator 1 − δ_j − p_j is small, so κ̃ correlates with the fields' κ⁰ at about 0.67 (median), no better than the plain ratio does (0.71); in simulations with δ ≈ 0.2–0.6 both were 0.98–0.99. Few relations are *certified*, because the standard errors are large with 30–60 laps (Theorem D2 puts the floor near 50 independent laps for δ = 0.4 at α = 10⁻³).
4. **Heterogeneous dropout (Remark 1.3) is a main error source.** A narrow field near the centre of a wide one sees a lower dropout than the wide cell's average, so κ̃ comes out negative; one near the edge sees a higher one. Section 7 makes this exact and gives a conservative fix.

## 6. What is not proved, and next questions

- **Finite-sample validity of the p-value.** The normal-bootstrap p-value is asymptotic (D2a). An exact or conservative version would use the paired lap structure, for example a sign or permutation test over laps on $V_k-N_k\hat\delta_{j|i}$. This belongs with W1.
- **Minimax rate for the paired design.** D2 covers two independent samples. When dropout is lap-level and the two samples are paired by lap, the required number of laps can be much smaller. A matching lower bound for the paired model is open.
- **Heterogeneous dropout**: see Section 7. H3 shows that per-cell scalars cannot resolve it in general; Theorem H5 settles interval fields with symmetric unimodal reliability; the unimodal-only version H4 is false. Open: robustness of H5 to mild asymmetry, and 2-D fields.
- **General f with shared dropout.** D3(c) is pairwise. For |τ| ≥ 2 the correction (1.2) needs the joint conditional dropout of τ given σ's passes. The estimator exists (condition on all of σ being up). Its exactness under M3 needs the analogue of (c) for products, which is not written out here.
- **Triples under shared dropout** (end of Section 3).

## 7. Heterogeneous dropout (OP11)

*Added 2 December 2026.* Sections 1–3 give each cell one dropout rate. Here the dropout of *j* depends on the stimulus: $s_j(x)=(1-\delta_j(x))\mathbf 1_{U_j}(x)$, with ε ≡ 0 (Model M1 otherwise). Write $\bar\delta_j=\int_{U_j}\delta_j\,d\mu/a_j$ for the field average, which is what reference bins estimate, and $p_j=a_j(1-\bar\delta_j)$. For cell *i*, write
$$\beta=\frac{\int_{U_i\setminus U_j}s_i\,d\mu}{\int s_i\,d\mu},\qquad \bar\delta^{(i)}_j=\frac{\int_{U_i\cap U_j}s_i\,\delta_j\,d\mu}{\int_{U_i\cap U_j}s_i\,d\mu},\qquad \kappa'=\frac{\beta}{1-a_j}.$$
β is the share of *i*'s activity that falls outside U_j, and $\bar\delta^{(i)}_j$ is *j*'s dropout averaged over where *i* fires inside U_j. $\kappa'$ is the noise-free ratio weighted by *i*'s firing; it equals κ⁰ when *i*'s own dropout is constant, and is 0 exactly when U_i ⊆ U_j (up to null sets).

### 7.1 The bias

**Theorem H1 (Proved here; checked numerically).** $c_{ij}=\beta+(1-\beta)\bar\delta^{(i)}_j$, and the marginal corrected ratio (1.1) is
$$\tilde\kappa_{ij}=\kappa'+\frac{(1-\beta)\big(\bar\delta^{(i)}_j-\bar\delta_j\big)}{(1-\bar\delta_j)(1-a_j)}.$$

*Proof.* A bin with *i* on has $x\in U_i$; it lies outside U_j with probability β (where *j* is always off) and inside with probability 1 − β, where *j* is off with probability $\bar\delta^{(i)}_j$ on average (cells are independent given x). Substitute into (1.1) with $1-\bar\delta_j-p_j=(1-\bar\delta_j)(1-a_j)$: the numerator is $\beta(1-\bar\delta_j)+(1-\beta)(\bar\delta^{(i)}_j-\bar\delta_j)$. $\square$

Theorem D3(b) is the special case where the variation is across laps instead of positions. The sign of the bias is the sign of $\bar\delta^{(i)}_j-\bar\delta_j$: a cell firing where *j* is unusually reliable makes κ̃ too small (risk of a false containment), one firing where *j* is unreliable makes it too large (a missed containment).

### 7.2 A conservative correction

Let $d\le\inf_{x\in U_j}\delta_j(x)$, for example *j*'s dropout in its most reliable zone. Define
$$\tilde\kappa^{\mathrm{rob}}_{ij}(d)=\frac{c_{ij}-d}{(1-d)(1-a_j)}.$$

**Theorem H2 (Proved here; checked numerically).** (a) $\tilde\kappa^{\mathrm{rob}}_{ij}(d)\ge\kappa'$. So heterogeneity can only make the robust ratio too large: if κ' > r the pair is rejected for large T, whatever the dropout profile. (b) Under containment, $\tilde\kappa^{\mathrm{rob}}_{ij}(d)=(\bar\delta^{(i)}_j-d)/((1-d)(1-a_j))\le(\sup_{U_j}\delta_j-d)/((1-d)(1-a_j))$, so the recall cost is set by the spread of *j*'s dropout.

*Proof.* (a) By H1, $c_{ij}-d=\beta+(1-\beta)\bar\delta^{(i)}_j-d\ge\beta+(1-\beta)d-d=\beta(1-d)$, using $\bar\delta^{(i)}_j\ge d$. Divide by $(1-d)(1-a_j)>0$. (b) Put β = 0. $\square$

With lap-level gains (Model M3 plus position-dependent bin dropout $\eta_j(x)$), the same argument applies with $d=1-\Pr(G_j=1\mid G_i=1)(1-\inf\eta_j)$: *j*'s dropout given *i* is up is $1-\Pr(G_j=1\mid G_i=1)(1-\bar\eta^{(i)}_j)\ge d$.

**Software.** `containment_test(..., zones=z, robust=True)` takes the zone label of each bin (spatial bin on a track; tastant for taste), estimates $\eta_j(z)$ from *j*'s reference bins on laps where *j* is up, and uses its minimum over zones with at least 20 bins (or a chosen quantile, `zone_quantile`), together with $\Pr(j\text{ up}\mid i\text{ up})$ and the field size $\hat a_j$ from the reference bins. The estimated minimum is biased low (a minimum of noisy estimates), which only makes the test more conservative. `dropout_profile` reports, per cell, the share of skipped laps, the within-lap dropout and its spread across zones.

### 7.3 What cannot be done with per-cell summaries

**Theorem H3 (Proved here; checked numerically).** Call a per-cell summary *rearrangement-invariant* if it depends on a cell's activity map $x\mapsto s_j(x)$ only through the distribution of its values under μ (examples: δ̄_j, a_j, min and quantiles of the dropout over the field). For every $h\in(0,1)$ there are two configurations of two cells on X = [0, 1) with uniform μ such that (i) the joint law of $(W_i,W_j)$ is the same, (ii) every rearrangement-invariant summary of each cell is the same, (iii) in the first U_i ⊆ U_j, and in the second κ⁰ = 2h.

*Proof.* Let U_j = [0, 1/2) with $\delta_j=0$ on [0, 1/4) and $\delta_j=h$ on [1/4, 1/2), the same in both configurations, and let *i* have no dropout and a field of mass m ≤ 1/4. In configuration A, U_i ⊂ [1/4, 1/2). In configuration B, U_i is a set of mass m(1 − h) in [0, 1/4) together with a set of mass mh in [1/2, 1). In both, $\Pr(i\text{ on})=m$, $\Pr(i\text{ on},j\text{ on})=m(1-h)$ and $\Pr(i\text{ on},j\text{ off})=mh$; the other two cells of the 2 × 2 table follow from $\Pr(j\text{ on})$, which is the same. Cell *j* is identical, and cell *i*'s map is the indicator of a set of mass m in both, so all rearrangement-invariant summaries agree. In B, $\mu(U_i\setminus U_j)=mh$, so κ⁰ = mh/(m · 1/2) = 2h. $\square$

So no consistent test can use only co-firing and per-cell scalars once dropout varies across fields: OP11's hoped-for estimator does not exist in that generality. H2 is the sound choice in that class, and its recall loss is unavoidable there. What breaks the example is geometry: in B, *i*'s field is split into two pieces on either side of *j*'s unreliable zone.

**Conjecture H4 is false as first stated (refuted 2 December 2026).** The first version said that interval fields with unimodal reliability make containment identifiable from the code plus per-cell rearrangement-invariant summaries. *Counterexample (proof sketch, checked numerically in check 5).* Take U_j an interval with an asymmetric unimodal dropout profile: low near one end, rising slowly to 0.9 towards the far end and quickly to 0.4 towards the near end. Let *i* be an interval of fixed length m with no dropout. As *i* slides inside U_j, $c_{ij}$ is the window average of δ_j, which varies continuously over [min, max] ≈ [0.11, 0.87]. Placing *i* across the near end, with a share β of its length outside, gives $c_{ij}=\beta+(1-\beta)\cdot(\text{window average of the remaining part})$, which stays inside [0.11, 0.87] for a range of β with κ⁰ ≥ r = 0.3 (38 of the 100 placements tried). By the intermediate value theorem a contained placement has the same $c_{ij}$. Both configurations have the same 2 × 2 law and the same per-cell value distributions, so they cannot be told apart.

### 7.3a Symmetric reliability on interval fields (H4′ proved as Theorem H5)

*Added 2 December 2026.* **Setting.** On a line, μ is uniform near the fields. U_j = [c − L, c + L] with $\delta_j(x)=g(|x-c|)$ for a nondecreasing $g:[0,L]\to[0,1)$: dropout is symmetric and smallest at the centre, as for a thresholded Gaussian tuning curve. U_i is an interval of length m ≤ L (so $a_i\le a_j/2$), and *i*'s own dropout is constant. ε ≡ 0. Define the **edge dropout**
$$d^{\mathrm{edge}}_{ij}=\frac1m\int_{L-m}^{L}g(u)\,du,$$
which is the mean of the largest values of δ_j occupying a share $m/L=2a_i/a_j$ of U_j. It depends only on the distribution of δ_j's values over U_j and on $a_i/a_j$, so it is a rearrangement-invariant summary.

**Lemma H5.1 (Proved here).** For every interval W ⊆ U_j of length m ≤ L, $\frac1m\int_W\delta_j\,d\mu\le d^{\mathrm{edge}}_{ij}$.

*Proof.* Fix t ∈ [0, L]. The set $\{x\in U_j:|x-c|>t\}$ is two intervals of length L − t, one at each end, separated by a gap of length 2t. If W meets only one of them, $|W\cap\{|x-c|>t\}|\le\min(m,L-t)$. If W meets both, W contains the gap, so m ≥ 2t and the intersection has length $m-2t\le L-t$, because $t\ge0\ge m-L$. In both cases the share of W with $|x-c|>t$ is at most $\min(1,(L-t)/m)$, which is the share for the end window $E=[c+L-m,c+L]$. Since δ_j is a nondecreasing function of $|x-c|$, every upper level set $\{\delta_j>s\}$ is of the form $\{|x-c|>t\}$ or $\{|x-c|\ge t\}$ (same measure), and the layer-cake formula $\frac1m\int_W\delta_j=\int_0^1\frac{|W\cap\{\delta_j>s\}|}m\,ds$ gives the bound by the average over E, which is $d^{\mathrm{edge}}_{ij}$. $\square$

**Theorem H5 (Proved here; checked numerically).** In this setting let β be the share of U_i outside U_j, so $\kappa^0=\beta/(1-a_j)$, and set $\tilde\kappa^{\mathrm{edge}}_{ij}=(c_{ij}-d^{\mathrm{edge}}_{ij})/((1-d^{\mathrm{edge}}_{ij})(1-a_j))$.

(a) If U_i ⊆ U_j, then $c_{ij}\le d^{\mathrm{edge}}_{ij}$, so $\tilde\kappa^{\mathrm{edge}}_{ij}\le0$.

(b) If not, then $c_{ij}\ge\beta+(1-\beta)\,d^{\mathrm{edge}}_{ij}$, so $\tilde\kappa^{\mathrm{edge}}_{ij}\ge\kappa^0$.

So, with the edge dropout, every containment is accepted for large T and every pair with κ⁰ > r is rejected: the decision "containment vs κ⁰ > r" is identifiable from the code plus rearrangement-invariant per-cell summaries, with separation $c\ge d^{\mathrm{edge}}+\beta(1-d^{\mathrm{edge}})$. This proves Conjecture H4′.

*Proof.* With constant dropout for *i*, *i*'s on-bins are spread uniformly over U_i, so $c_{ij}$ is β (outside U_j, where *j* is off) plus (1 − β) times the average of δ_j over $U_i\cap U_j$. (a) β = 0 and Lemma H5.1. (b) Since m ≤ L < 2L, U_i sticks out of U_j on one side only, so if β < 1, $U_i\cap U_j$ is a terminal segment $[c+L-m(1-\beta),c+L]$ (or its mirror image). The average of the nondecreasing g over a terminal segment $[L-k,L]$ decreases as k grows, so the average over this segment is at least the average over $[L-m,L]$, which is $d^{\mathrm{edge}}$. If β = 1, $c_{ij}=1$. Then $c_{ij}-d^{\mathrm{edge}}\ge\beta(1-d^{\mathrm{edge}})$; divide by $(1-d^{\mathrm{edge}})(1-a_j)$. $\square$

**Remarks.** (1) *Lap gains.* Under Model M3 with $\eta_j(x)=g(|x-c|)$, use $d=1-\Pr(G_j=1\mid G_i=1)(1-\eta^{\mathrm{edge}})$; the proof is the same, because the gain factor multiplies both sides. (2) *Why symmetry matters.* The H4 counterexample above has an asymmetric g, and there the largest contained window average is at the *less* reliable end, which a straddling placement at the other end can match. (3) *Scope.* The hypotheses m ≤ L and symmetric unimodal reliability are needed for the proof. For $a_i>a_j/2$ the software uses the field mean (share capped at 1), which is not covered by H5. (4) *Software.* `containment_test(..., zones=z, robust="edge")`. Unlike `robust=True` (H2), it gives up nothing on true containments when its hypotheses hold, and like H2 it never makes a non-containment look better than it is.

### 7.4 Results

**Simulations** (`examples/dropout_containment.py --sim`; the simulated fields are Gaussian, so dropout is low at the centre and high at the edges: zone dropout from 0.01 to 0.39 within a field). Default vs robust (conditional on laps in both), mean over 10 runs per row:

| lap dropout | shared | recall, default | recall, robust | precision (κ⁰ < r), default | precision (κ⁰ < r), robust | precision (exact), default | precision (exact), robust |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 1.00 | 0.95 | 0.79 | 0.94 | 0.28 | 0.43 |
| 0.15 | 0 | 1.00 | 0.83 | 0.74 | 0.90 | 0.32 | 0.47 |
| 0.3 | 0 | 1.00 | 0.90 | 0.80 | 0.90 | 0.32 | 0.44 |
| 0.5 | 0 | 1.00 | 0.71 | 0.74 | 0.88 | 0.28 | 0.34 |
| 0 | 0.3 | 1.00 | 0.89 | 0.81 | 0.93 | 0.30 | 0.40 |
| 0.3 | 0.3 | 0.98 | 0.82 | 0.75 | 0.86 | 0.26 | 0.38 |

The robust mode removes most acceptances with κ⁰ ≥ r (near-precision 0.74–0.81 → 0.86–0.94) at a recall cost of 5–29 points. Its certified recall is low (0.02–0.29), because the minimum over zones is a noisy statistic and its bootstrap spread is wide.

**CA1, where does the dropout come from?** `dropout_profile` on DANDI 000044 (activity reference, medians over cells):

| session | dir | δ̂ | laps skipped | within-lap dropout η̄ | η, most reliable zone | η, least reliable zone | recall, default | recall, robust | precision (κ⁰ < r), default | robust |
|---|---|---|---|---|---|---|---|---|---|---|
| Buddy 06/27 | in | 0.77 | 0.76 | 0.27 | 0.09 | 0.50 | 0.00 | 0.00 | 0.00 | – |
| Buddy 06/27 | out | 0.66 | 0.58 | 0.33 | 0.21 | 0.58 | 0.36 | 0.18 | 0.64 | 0.73 |
| Gatsby 08/02 | in | 0.78 | 0.56 | 0.36 | 0.19 | 0.53 | 0.43 | 0.09 | 0.83 | 0.67 |
| Gatsby 08/02 | out | 0.64 | 0.40 | 0.32 | 0.09 | 0.54 | 0.45 | 0.25 | 0.67 | 0.70 |
| Cicero 09/17 | in | 0.63 | 0.60 | 0.38 | 0.19 | 0.57 | 0.00 | 0.00 | – | – |
| Cicero 09/17 | out | 0.61 | 0.80 | 0.37 | 0.29 | 0.42 | 0.07 | 0.00 | 1.00 | 0.00 |
| Achilles 10/25 | in | 0.64 | 0.44 | 0.38 | 0.26 | 0.55 | 0.40 | 0.27 | 0.77 | 0.78 |
| Achilles 10/25 | out | 0.58 | 0.40 | 0.33 | 0.15 | 0.50 | 0.53 | 0.30 | 0.62 | 0.78 |
| Cicero 09/01 | in | 0.61 | 0.34 | 0.41 | 0.20 | 0.58 | 0.00 | 0.00 | – | 0.00 |
| Cicero 09/01 | out | 0.72 | 0.45 | 0.56 | 0.29 | 0.67 | 1.00 | 1.00 | 0.75 | 0.75 |

("–": no accepted pairs.) Pooled over the ten runs:

| | default | robust |
|---|---|---|
| recall of pairwise containments | 0.44 | 0.26 |
| accepted pairs | 461 | 222 |
| precision, exact containment (base rate 8%) | 0.47 | 0.57 |
| precision, κ⁰ < r | 0.68 | 0.77 |

**Reading.**
1. **About half of CA1 dropout is whole skipped laps** (median 0.51 of laps with no activity in the cell's own field), the kind D1–D3 handle exactly. The rest is within-lap (median η̄ = 0.37) and does vary across the field: from about 0.2 in a cell's most reliable 5 cm zone to about 0.55 in its least reliable one. The guess in Section 5 that the dropout was mostly spatial was wrong.
2. **The robust mode trades recall for precision as H2 predicts**: precision rises 0.47 → 0.57 (exact) and 0.68 → 0.77 (κ⁰ < r), recall falls 0.44 → 0.26. Both modes stay far above the plain test (recall 0.07).
3. **Which to use.** For a list of containments to trust, use `robust=True`. For recall, or to rank candidate relations, use the default and treat κ̃ as an estimate with the H1 bias. H3 says no per-cell fix removes this trade-off in general; Theorem H5 removes it in theory for symmetric reliability on interval fields (`robust="edge"`), but on CA1 that mode does not beat the default (Section 7.5).

### 7.5 The edge mode in practice

`examples/dropout_containment.py` re-run with `robust="edge"`, conditional on laps.

| setting | recall: default / min / edge | precision, exact containment: default / min / edge | precision, κ⁰ < r: default / min / edge |
|---|---|---|---|
| simulations, no lap dropout | 1.00 / 0.95 / 1.00 | 0.28 / 0.43 / 0.27 | 0.79 / 0.94 / 0.77 |
| simulations, 30% lap dropout | 1.00 / 0.90 / 1.00 | 0.32 / 0.44 / 0.30 | 0.80 / 0.90 / 0.75 |
| simulations, 50% lap dropout | 1.00 / 0.71 / 0.96 | 0.28 / 0.34 / 0.28 | 0.74 / 0.88 / 0.73 |
| CA1, 10 runs pooled | 0.44 / 0.26 / 0.43 | 0.47 / 0.57 / 0.39 | 0.68 / 0.77 / 0.60 |

**Reading.**
1. **The edge mode keeps recall, as H5(a) says.** It loses nothing on true containments in simulations and almost nothing on CA1 (0.43 against 0.44). The min mode (H2) loses a quarter to a half.
2. **It does not raise precision; on CA1 it lowers it** (0.47 → 0.39 exact, 0.68 → 0.60 near). H5(b) only promises κ̃ ≥ κ⁰ for non-containments. Accepted pairs with 0 < κ⁰ < r (near-containments) are still accepted, and more pairs are accepted overall (542 against 461). On CA1 the extra acceptances are partly real violations. Likely reasons, none tested yet: reliability profiles that are not symmetric (place fields on a novel track are often skewed against the running direction), pairs with $a_i>a_j/2$ outside H5's hypotheses, and the edge zones being the noisiest to estimate.
3. **Recommendation, unchanged:** `robust=True` (min) for a list of containments to trust, the default for recall. The edge mode is the right tool only where symmetry can be checked. A test of symmetry per cell (compare the dropout profile with its mirror image) would make it usable and is the next item.

### 7.6 A symmetry test per cell, and the `auto` mode

*Status: Checked numerically (simulations, CA1). No new theorem.*

**Statistic.** For cell j, let η_j(z) be its within-lap dropout in zone z of its field (zones with enough coverage only). For every mirror axis (a zone centre or a zone boundary) leaving at least two zone pairs and a quarter of the zones on each side, take the mean of |η_j(z) − η_j(z′)| over mirrored pairs (z, z′). The asymmetry `asym_j` is the minimum over axes; the signed mean of η_j(right) − η_j(left) at that axis is the skew. `neurocodes.dropout.profile_asymmetry` computes both. Minimizing over axes matters: centring on the noisy argmin gave 0.13 for an exactly symmetric profile.

**Mode.** `robust="auto"` uses the edge correction (H5) for a pair (i, j) only where H5's hypotheses can be checked: `asym_j ≤ sym_tol` (default 0.05) and a_i ≤ a_j/2. Every other pair falls back to the min correction (H2), which is sound without symmetry.

**Results** (`examples/dropout_containment.py`, conditional on laps).

| setting | recall: min / edge / auto | precision, exact: min / edge / auto | precision, κ⁰ < r: min / edge / auto |
|---|---|---|---|
| simulations, 0–50% lap dropout | auto identical to min in every setting (e.g. 30% lap dropout: 0.90 / 1.00 / 0.90) | 0.44 / 0.30 / 0.44 | 0.90 / 0.75 / 0.90 |
| CA1, 10 runs pooled | 0.26 / 0.43 / 0.28 | 0.57 / 0.39 / 0.58 | 0.77 / 0.60 / 0.77 |

**Reading.**
1. **Symmetry is common, but rarely together with a_i ≤ a_j/2.** Simulated profiles have median asymmetry 0.04–0.05 and 56–62% of cells pass the test; CA1 runs pass 0–80% (median about 0.3). Few pairs meet both hypotheses, so `auto` behaves like the min mode: on CA1 recall rises only 0.26 → 0.28, precision 0.57 → 0.58.
2. **No consistent skew against running direction on CA1.** Median skew is small and of mixed sign across sessions and directions (share symmetric, inbound / outbound: Buddy 0.18 / 0.24, Gatsby 0.50 / 0.29, Cicero 09-17 0.25 / 0.00, Achilles 0.39 / 0.44, Cicero 09-01 0.60 / 0.80). So the guess in Section 7.5 that the edge mode's precision loss comes from direction-skewed fields is not supported; the a_i > a_j/2 pairs and the noisy edge zones remain the likely causes.
3. **Recommendation, unchanged.** `robust=True` (min) for a list to trust; the default for recall. `auto` is safe (never less sound than min) and is the mode to use if later data have more small-in-large pairs. Widening H5 past a_i ≤ a_j/2 is what would make the edge correction pay off; that needs a different argument (H5's proof uses that the covering share 2a_i/a_j is at most 1).
