# Containment relations under dropout

*Research notes, workstream W2, 1 December 2026. These notes address open problems 2 and 3 of the [research update](research-update-2026-12.md#3-open-problems-that-would-support-the-project). Notation and the noise model M1 are those of [statistical-canonical-form.md](statistical-canonical-form.md) (Section 0). Numerical checks: [`checks_dropout.py`](checks_dropout.py) (about 2 seconds, run by CI). Software: `neurocodes.dropout`, `neurocodes.pipeline.dropout_containment`.*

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
| H6 | The same for $a_j/2<a_i\le a_j$, with edge dropout (2δ̄_j − (2 − ρ)·top_j(2 − ρ))/ρ, ρ = 2a_i/a_j, and *j*'s largest dropout in the denominator. The H5 separation does not extend, and the field mean used before was not sound there. | Proved here, checked numerically | `robust="edge"` and `"auto"` now cover every a_i ≤ a_j (Section 8.1). |
| D5 | Containment in a union U_σ ⊆ ∪_τ U_j under shared dropout with any joint gain law: the violation share is identified by back-substitution over the cells of τ that cover a bin. The conditional product formula is biased by an explicit covariance term where fields of τ overlap. | Proved here, checked numerically | `union_violation_share` (Section 8.2). |
| D6 | Lap-paired exact tests: Fisher's test of containment (stratified by zone under zone-wise dropout) has exact level for any path and gain law; a Berger–Boos certification p-value for "share ≥ b outside U_j" is valid. | Proved here, checked numerically | `paired_exact_test`: finite-sample p-values (Section 8.3). |
| D2p | Paired design: the sample size depends on the within-lap dropout η_j and the share of usable laps, not on δ_j; 1/Δ instead of 1/Δ² when all dropout is skipped laps. | Proved here | Explains why lap-paired data need fewer laps than D2 says. |
| D7 | Disjointness of three or more cells under shared dropout: Theorem 3(b)'s bound holds with pass-averaged rates, and to first order the ratio is multiplied by the sub-assemblies' gain lift Λ ≥ 1 (associated gains). | Proved here, checked numerically | Shared dropout hurts Type-1 triples, unlike pairs (D4) (Section 8.5). |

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

For triples with overlapping pairs (Theorem 3(b)), products of gains do appear; Theorem D7 (Section 8.5) handles them.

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

- **Finite-sample validity of the p-value.** The normal-bootstrap p-value of `containment_test` is asymptotic (D2a). Exact and conservative lap-paired tests now exist (Theorem D6, Section 8.3); calibrating the bootstrap p-value against them is W1's part.
- **Minimax rate for the paired design.** Settled for the setting of D2 plus lap gains (Proposition D2p, Section 8.3). Open: a rate that also counts the dependence of positions within a lap.
- **Heterogeneous dropout**: see Section 7. H3 shows that per-cell scalars cannot resolve it in general; Theorems H5 and H6 settle interval fields with symmetric unimodal reliability for every a_i ≤ a_j; the unimodal-only version H4 is false; with each bin's zone known, the stratified test D6(b) is exact. Open: robustness of H5/H6 to mild asymmetry, and 2-D fields.
- **General f with shared dropout.** Settled by Theorem D5 (Section 8.2) for constant within-field dropout.
- **Triples under shared dropout** in the disjointness direction: settled by Theorem D7 (Section 8.5).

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

**Remarks.** (1) *Lap gains.* Under Model M3 with $\eta_j(x)=g(|x-c|)$, use $d=1-\Pr(G_j=1\mid G_i=1)(1-\eta^{\mathrm{edge}})$; the proof is the same, because the gain factor multiplies both sides. (2) *Why symmetry matters.* The H4 counterexample above has an asymmetric g, and there the largest contained window average is at the *less* reliable end, which a straddling placement at the other end can match. (3) *Scope.* The hypotheses m ≤ L and symmetric unimodal reliability are needed for the proof. For $a_j/2<a_i\le a_j$ see Theorem H6 (Section 8.1); the field mean the software used there before H6 is not sound (H6(c)). (4) *Software.* `containment_test(..., zones=z, robust="edge")`. Unlike `robust=True` (H2), it gives up nothing on true containments when its hypotheses hold, and like H2 it never makes a non-containment look better than it is.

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
3. **Recommendation, unchanged.** `robust=True` (min) for a list to trust; the default for recall. `auto` is safe (never less sound than min) and is the mode to use if later data have more small-in-large pairs. Widening H5 past a_i ≤ a_j/2 is what would make the edge correction pay off; Theorem H6 (Section 8.1) does this.

## 8. Past half a field, unions, and the paired design

*Added 8 December 2026. Checks: [`checks_dropout.py`](checks_dropout.py), the blocks headed H6, D5 and D6/D2p. Software: `containment_test(robust="edge"|"auto")`, `union_violation_share`, `paired_exact_test`, `paired_sample_size` in `neurocodes.dropout`.*

Three of the open items of Section 6 are settled here, in the setting stated in each result. Notation: *U_j* = [c − L, c + L] is *j*'s field, *U_i* an interval of length m, and **ρ = m/L = 2a_i/a_j** is the size of *i*'s field relative to half of *j*'s. A **dropout profile** is the function x ↦ δ_j(x), the probability that *j* is off at a point of its own field. It is **symmetric unimodal** when δ_j(x) = g(|x − c|) for a nondecreasing g: [0, L] → [0, 1). The **overhang** β is the share of *U_i* outside *U_j*, so κ⁰ = β/(1 − a_j).

### 8.1 The edge correction for a_j/2 < a_i ≤ a_j (Theorem H6)

Theorem H5 needs ρ ≤ 1: the proof slides a window of length m inside one half of *U_j*. For 1 < ρ ≤ 2 every contained window covers the centre, and a different edge dropout is needed. Define

$$d^{\mathrm{edge}}_{ij}=\frac1m\int_{L-m}^{L}g(|u|)\,du=\frac{2\bar\delta_j-(2-\rho)\,\mathrm{top}_j(2-\rho)}{\rho},$$

where $\bar\delta_j$ is the field mean of δ_j and top_j(q) is the mean of δ_j over *j*'s least reliable share q of its field. (The two forms agree because the window [L − m, L] covers |u| ≤ m − L twice and m − L < |u| ≤ L once, and the twice-covered part is *j*'s most reliable share ρ − 1.) It depends only on the distribution of δ_j's values and on ρ, so it is a rearrangement-invariant summary. At ρ = 1 and ρ = 2 it equals $\bar\delta_j$; in between it is smaller.

**Theorem H6 (Proved here; checked numerically).** Setting of Section 7.3a with L < m ≤ 2L, constant dropout for *i*, ε ≡ 0, and $g_{\max}=\sup g<1$.

(a) If U_i ⊆ U_j, then $c_{ij}\le d^{\mathrm{edge}}_{ij}$.

(b) If not, then
$$c_{ij}-d^{\mathrm{edge}}_{ij}=\frac1m\int_{L-m}^{L-m+\beta m}\big(1-g(|x|)\big)\,dx\ \ge\ \beta\,(1-g_{\max}),$$
and when β ≤ 2(ρ − 1)/ρ the integrand is at least 1 − g(m − L), so $c_{ij}-d^{\mathrm{edge}}_{ij}\ge\beta(1-g(m-L))$. Hence
$$\tilde\kappa^{\mathrm{H6}}_{ij}=\frac{c_{ij}-d^{\mathrm{edge}}_{ij}}{(1-g_{\max})(1-a_j)}$$
is ≤ 0 for every containment and ≥ κ⁰ for every non-containment.

(c) The stronger form of H5(b), $c_{ij}\ge\beta+(1-\beta)d^{\mathrm{edge}}_{ij}$, is false for ρ > 1, and so is soundness of the field mean $\bar\delta_j$ (what `robust="edge"` used for a_i > a_j/2 before this section): there are non-containments with κ⁰ > r whose field-mean ratio is ≤ r.

*Proof.* Put c = 0. (a) A contained window is [s, s + m] with −L ≤ s ≤ L − m. Since m > L, s < 0 < s + m. Let F(s) = ∫_s^{s+m} g(|x|) dx. F is Lipschitz and, wherever g is continuous at both ends, F′(s) = g(s + m) − g(−s), which is ≤ 0 for s ≤ −m/2 and ≥ 0 for s ≥ −m/2, because g is nondecreasing. So F is largest at an end, s = −L or s = L − m, and the two ends give the same value by symmetry. That value is m·d^edge. Since *i*'s dropout is constant, its on-bins are spread uniformly over U_i, so $c_{ij}=F(s)/m\le d^{\mathrm{edge}}$.

(b) If U_i sticks out on both sides then m > 2L, which is excluded, so it sticks out on one side; by symmetry, U_i = [L − k, L − k + m] with overlap length k = m(1 − β) < m. Then $c_{ij}=\frac1m\big((m-k)+H(k)\big)$ with $H(k)=\int_{L-k}^{L}g(|x|)\,dx$. Also $d^{\mathrm{edge}}=H(m)/m$, so $c_{ij}-d^{\mathrm{edge}}=\frac1m\big((m-k)-(H(m)-H(k))\big)=\frac1m\int_{L-m}^{L-k}(1-g(|x|))\,dx$, an integral over a set of length βm. Each value of 1 − g is ≥ 1 − g_max, which gives the first bound. On [L − m, L − k] we have |x| ≤ max(m − L, L − k); if β ≤ 2(ρ − 1)/ρ then k ≥ 2L − m, so L − k ≤ m − L and g(|x|) ≤ g(m − L). Dividing by (1 − g_max)(1 − a_j) > 0: the numerator is ≤ 0 under (a) and ≥ β(1 − g_max) under (b), which gives ≥ β/(1 − a_j) = κ⁰.

(c) Counterexample: g = 0 on [0, 0.9L) and g = 1 − 10⁻⁶ on [0.9L, L], m = 2L (ρ = 2), and U_i shifted out by 0.1L (β = 0.05). Then d^edge = $\bar\delta_j$ ≈ 0.1, and H(1.9L) ≈ 0.1L, so $c_{ij}\approx(0.1L+0.1L)/2L=0.1$, below β + (1 − β)d^edge ≈ 0.145. Check H6(c) finds the stronger form violated in 1,370 of 8,000 placements over 100 random profiles, and the field-mean ratio ≤ 0.3 with κ⁰ > 0.3 in 384 of them. $\square$

**Remarks.** (1) *β is in fact identified.* Under these hypotheses the quantile function of δ_j determines g, so the curve β ↦ c(β) of (b) is known and strictly increasing; inverting it recovers κ⁰ exactly. The software uses the cruder, sound bound with g_max, because the inverse needs g at a finer resolution than zones of 5 cm give. (2) *The price.* The separation shrinks from β(1 − d^edge) (H5) to β(1 − g(m − L)) for small overhangs, the reliability of *j* at the point where a maximal contained window ends. Dividing by 1 − g_max keeps the test sound but makes κ̃ of non-containments large and noisy; it never helps a non-containment pass. (3) *Lap gains.* As for H5: replace g by 1 − γ(1 − η(x)), with γ = P(j up | i up); every quantity above is affine in η.

**Software.** `robust="edge"` now uses H5 for ρ ≤ 1, H6 for 1 < ρ ≤ 2 (with *j*'s least reliable zone in the denominator) and the field mean for ρ > 2, where no containment of intervals is possible. `robust="auto"` uses the edge correction for every pair with a symmetric profile and a_i ≤ a_j (before: a_i ≤ a_j/2), and the min correction (H2) elsewhere. On a simulated pair with ρ = 1.5 and a three-step profile (0.05, 0.3, 0.85), the edge mode gives κ̃ = −0.016 for a containment at *j*'s least reliable end and 2.75 for a placement sticking out by a quarter (κ⁰ = 0.417).

### 8.2 Containment in a union under shared dropout (Theorem D5)

Section 6 left open the relations $x_\sigma\prod_{j\in\tau}(1-x_j)$ with |τ| ≥ 2, such as U_i ⊆ U_j ∪ U_k, under lap gains with an arbitrary joint law (Model M3). For a bin where all of σ fire, let **T(x) = {j ∈ τ : x ∈ U_j}** be the set of cells of τ whose fields cover it, and write $w_T=\Pr(T(x)=T\mid\sigma\text{ on})$. The **violation share** is $w_\emptyset$: the share of σ's joint activity outside $U^\cup_\tau$. For S ⊆ T let

$$\pi_T(S)=\Pr\big(\text{the cells of }T\text{ that are on are exactly }S\ \big|\ x\in U_T,\ \text{all of }\sigma\text{ up}\big),$$

the joint on/off law of T inside its common field on passes where σ is up. It is estimated from **joint reference bins** of T (bins that are reference bins of every cell of T) on passes where every cell of σ is on in one of its own reference bins.

**Theorem D5 (Proved here; checked numerically).** Assume M3 with ε ≡ 0, within-field dropout η_j constant in each field, constant dropout for the cells of σ, and Pr(σ on) > 0. Let q(S) = Pr(the cells of τ that are on are exactly S | σ on).

(a) $q(S)=\sum_{T\supseteq S}w_T\,\pi_T(S)$ for every S ⊆ τ.

(b) If π_T(T) > 0 for every T with w_T > 0, the weights are determined by back-substitution from S = τ down to S = ∅:
$$w_S=\frac{q(S)-\sum_{T\supsetneq S}w_T\pi_T(S)}{\pi_S(S)},\qquad w_\emptyset=q(\emptyset)-\sum_{T\neq\emptyset}w_T\,\pi_T(\emptyset).$$
In particular $w_\emptyset=0$ iff $U_\sigma\subseteq U^\cup_\tau$ up to sets where σ does not fire, for every joint law of the gains. For σ = {i}, $\kappa^0_f=w_\emptyset/\prod_{j\in\tau}(1-a_j)$.

(c) The product formula (1.2) with each δ_j replaced by its conditional value $\delta_{j|\sigma}$ is exact for |τ| = 1 (it is D3(c)) but not for |τ| = 2: with τ = {j, k} its error is
$$\Pr(x\in U_j\cap U_k\mid\sigma\text{ on})\cdot\frac{(1-\eta_j)(1-\eta_k)\,\mathrm{Cov}(G_j,G_k\mid G_\sigma=1)}{(1-\delta_{j|\sigma})(1-\delta_{k|\sigma})}.$$

*Proof.* (a) A bin where all of σ fire has x ∈ U_σ and G_σ = 1. Given x, cells j ∉ T(x) are off (ε = 0). Cells in T(x) are on or off according to their gains and their bin noise, whose joint law given G_σ = 1 does not depend on x within U_{T(x)}, because η is constant in each field and the gains are independent of the path. So, given T(x) = T, the pattern of τ is "off outside T, and distributed as π_T on T". Averaging over T gives (a). The estimator of π_T is unbiased for the same reason as D3(c): on passes where σ is seen up in its own reference bins, the event that it is seen up depends only on σ's bin noise and the path, which are independent of G_τ given G_σ = 1.

(b) The system (a) is triangular: the equation for S involves w_T only for T ⊇ S, and the coefficient of w_S is π_S(S). Solve from the largest S. For S = ∅, π_∅(∅) = 1.

(c) For |τ| = 2 expand $\mathbb E[Z_jZ_k\mid x,\sigma\text{ on}]$ with $Z_j=\mathbf1[j\text{ off}]-\delta_{j|\sigma}$. Outside both fields it is $(1-\delta_{j|\sigma})(1-\delta_{k|\sigma})$; in U_j only it is $(1-\delta_{k|\sigma})\,\mathbb E[\mathbf 1[j\text{ off}]-\delta_{j|\sigma}]=0$, and likewise in U_k only; in U_j ∩ U_k it is the conditional covariance of the two off-indicators, which is (1 − η_j)(1 − η_k)Cov(G_j, G_k | G_σ = 1). Divide by the normaliser. $\square$

So the conditional product formula is exact unless σ fires where two cells of τ overlap and their gains are correlated, which is exactly the case of a cover by overlapping fields. Check D5 confirms (b) to 4 × 10⁻¹⁶ over 200 random joint gain laws, and the error formula in (c) to 2 × 10⁻¹⁵; the error exceeded 0.05 in 13 of the 200 cases. `union_violation_share(active, reference, groups, sigma, tau)` implements (b); with 40% shared lap dropout it gives 0.003 for a cover U_0 ⊆ U_1 ∪ U_2 (truth 0) and 0.203 for a share of 0.2.

**Not done here.** Triples under shared dropout in the disjointness direction: Section 8.5. D5 inherits H1's bias when η varies inside a field.

### 8.3 The paired design: exact tests and the sample size (Theorem D6, Proposition D2p)

**Setting.** Model M3 (passes k with gains $G_{jk}$, any joint law, within-field bin dropout η_j; no assumption on *j*'s false positives), and the stimulus path arbitrary (it may be the same on every lap). For a pair (i, j), split *j*'s reference bins at random, each independently with probability 1/2 and independently of the data, into **selection bins** and **estimation bins**, and leave out estimation bins where *i* is on. A pass is **j-up for the pair** when *j* is on in one of its selection bins where *i* is off. (The first version of the software split alternately, first, third, ...; that ties estimation bins to fixed positions inside a zone and biases the zone-stratified test when dropout varies inside zones, Section 8.6.) On such passes, let n be the number of *i*-on bins and Y the number of them with *j* off; let M be the number of *j*'s estimation bins and E the number with *j* off.

**Theorem D6 (Proved here; checked numerically).** Assume η_j is constant in U_j.

(a) *Containment is testable exactly.* If every *i*-on bin lies in U_j, then, conditionally on the path, the gains, *i*'s activity and the selection, the n + M indicators of "*j* off" at the *i*-on bins and at the estimation bins are i.i.d. Bernoulli(η_j). Hence Fisher's exact test of "Y is large given Y + E" has level α exactly (conservatively without randomisation), for any path and any joint law of the gains.

(b) *Zones.* If η_j is only constant within each zone z (position bins, tastants), the same holds within each zone, and the test that conditions on the zone totals (the sum of independent hypergeometric counts) has level α.

(c) *Certification.* Let $b\in(0,1)$ and suppose a share at least b of the *i*-on bins on j-up passes lies outside U_j (the null to reject before calling U_i ⊆ U_j certified; b = r(1 − a_j) matches the ratio threshold r). Let O_b = ⌈bn⌉ and let η_L be a one-sided Clopper–Pearson lower bound for η_j at level γ from (E, M). Then
$$p=\Pr\big(\mathrm{Bin}(n-O_b,\eta_L)\le Y-O_b\big)+\gamma$$
is a valid p-value: under the null, Pr(p ≤ α) ≤ α.

*Proof.* (a) Under M3, given the gains and the path, cells are independent across bins and across cells. A pass is selected using *j*'s state at its selection bins only. Selection bins lie in U_j, so *j* on there implies $G_{jk}=1$ whatever *j*'s false-positive rate. Given $G_{jk}=1$, *j*'s state at any other bin x ∈ U_j of the pass is Bernoulli(η_j) independently of the selection bins. Under containment every *i*-on bin is such a bin, and so is every estimation bin; *i*'s activity depends only on *i*'s gain and noise. So the n + M indicators are i.i.d. Bernoulli(η_j) given all of the above, and given their sum Y + E the positions of the "off"s are uniformly distributed: Y is hypergeometric. (b) The same argument within each zone, with independent zones. (c) Given the conditioning of (a), Y = O + Y′ with O ≥ O_b *i*-on bins outside U_j (where *j* is off with probability 1) and Y′ ~ Bin(n − O, η_j), independent of (E, M). Pr(O + Bin(n − O, η) ≤ y) is nonincreasing in O and in η. On the event η_L ≤ η_j, which has probability ≥ 1 − γ, the first term of p is at least the true null probability, so Pr(p ≤ α) ≤ Pr(first term at η_j ≤ α − γ) + γ ≤ α − γ + γ (Berger and Boos 1994, *Known*). $\square$

**Remarks.** (1) The tests are *falsification and certification* tests for a single pair; they do not replace the ratio κ̃, which estimates how far a relation is from holding. (2) With zones, (c) uses the minimum of the zone lower bounds over the zones where *i* fires; *i*-on bins in zones where *j* has no estimation bins are tested against the largest zone upper bound of *j* (valid if *j*'s dropout there is no larger), combined with (b) by Bonferroni. (3) Position is used per bin, so (b) is not a rearrangement-invariant summary, and H3 does not apply to it: heterogeneous dropout stops being an obstruction once each bin's zone is known. (4) The certification null is about the *in-sample* share of *i*'s on-bins outside U_j, including *i*'s false positives (Remark 2 of Section 1).

**Checks** (D6 blocks, 60 simulated sessions of 50 laps each, random split): with homogeneous dropout 0.3, 30% independent and 20% shared lap dropout, a true containment is rejected at α = 0.05 in 1.7% of sessions; with *i* at the unreliable edge of *j*'s field (dropout 0.05 at the centre to 0.65 at the edges, 2-bin zones), the zone-stratified test rejects it in 3.3%, while the unstratified test rejects it in 98% (heterogeneous dropout biases it exactly as H1 says). An overlapping pair with 60% outside is rejected in 100%, and the true containment is certified in 95%. With 5-bin zones on this steep profile the stratified test rejected the edge containment in 13% of the same sessions (first run of the check, not kept): zones must be small compared with the dropout gradient, which Section 8.6 quantifies. At the certification null's boundary (share 0.25 outside, b = 0.25) nothing was certified in 60 sessions: the test is conservative.

**Proposition D2p (sample size of the paired design; Proved here).** In the setting of D2 (units = bins, *i*-on bins' positions i.i.d., bins conditionally independent) add lap gains for *j* with Pr(G_j = 1 | G_i = 1) = γ, and let Δ′ = β(1 − η_j) be the excess of Pr(j off | i on, j up) over η_j, so Δ′ = r(1 − η_j)(1 − a_j) at κ⁰ = r.

(a) Any test with both errors ≤ α needs, on j-up passes, at least $\frac{(\eta_j+\Delta')(1-\eta_j-\Delta')}{\Delta'^2}\ln\frac1{4\alpha}$ *i*-on bins and as many estimation bins, even if it knows every gain. In expectation that is that number divided by γ in total *i*-on bins.

(b) The difference test of D2(a), applied to j-up passes found from selection bins, achieves this rate with the constant of D2(a). If η_j = 0 (all dropout is skipped laps), the test "reject containment iff some *i*-on bin on a j-up pass has *j* off" has type-I error 0 and needs only ln(1/α)/Δ′ such bins.

*Proof.* (a) Knowing the gains can only help. On passes with G_j = 0, *j* is off at every bin of its field under both hypotheses and both laws coincide; on passes with G_j = 1 the data are the two-sample problem of D2 with δ replaced by η_j. D2(b) applies to that problem. (b) On j-up passes found from selection bins, the *i*-on bins and estimation bins form two independent Bernoulli samples with means η_j + Δ′ and η_j (Theorem D6(a)'s argument), so D2(a) applies. With η_j = 0, under containment no *i*-on bin on a j-up pass can have *j* off, and under the alternative each one does with probability Δ′ independently: (1 − Δ′)^n ≤ e^{−nΔ′}. $\square$

**What this means.** Pairing removes the skipped laps from the noise: the rate depends on η_j (the within-lap part) and on the share γ of usable laps, not on the total dropout δ_j = 1 − γ(1 − η_j). Worked numbers (check D2p), with γ = 0.5, η_j = 0.37 (CA1's median within-lap dropout, Section 7.4), a_j = 0.1, r = 0.3 and α = 10⁻³: the unpaired lower bound of D2 at δ_j = 0.685 asks for 135 *i*-on units, the paired one for 95 *i*-on bins in total, so pairing lowers the floor by a factor 1.43. When dropout is all skipped laps (η_j = 0) the rate changes from 1/Δ² to 1/Δ′. The simulation remark at the end of Section 2 (66% certified with 30 laps where D2 asked for about 50) is consistent with this.

### 8.4 Results

`examples/dropout_containment.py --sim --dandi`, run `20261208T011949Z-w2-dropout-h6-paired` (outputs `results/dropout5/`, copied to the project files under `repro/2026-12-08/w2-dropout5/`). Conditional on laps, activity reference, α = 10⁻³ for both the bootstrap test and the exact certification (γ = 10⁻⁴), zones of 5 cm on CA1. The default and min rows reproduce Section 7.4 exactly (pooled recall 0.44 and 0.26, 461 and 222 accepted). The exact paired rows were re-run on 9 December with the random selection/estimation split (Section 8.6), run `20261209T031049Z-w2-paired-calibration` (outputs `results/dropout6/`, copied to `repro/2026-12-09/w2-dropout6/`); the bootstrap rows did not change.

**CA1, DANDI 000044, 10 runs pooled** (492 pairwise containments of the rate-map fields):

| test | recall | pairs | precision, exact containment | precision, κ⁰ < r |
|---|---|---|---|---|
| default (D1, accepted) | 0.44 | 461 | 0.47 | 0.68 |
| min (H2, accepted) | 0.26 | 222 | 0.57 | 0.77 |
| edge (H5 + H6, accepted) | 0.33 | 384 | 0.42 | 0.64 |
| auto (accepted) | 0.27 | 232 | 0.58 | 0.78 |
| bootstrap-certified, default / min / auto | 0.11 / 0.03 / 0.05 | | | |
| **exact paired certification (D6(c), zones)** | **0.23** | 202 | 0.55 | 0.71 |

**Simulations** (`simulate_linear_track`, 12 cells, 60 laps, mean over 10 runs per row): exact paired certification recall 0.79–0.92 across the six dropout settings (near-precision 0.81–0.89), against 0.02–0.42 for the bootstrap-certified auto and min modes and 0.73–0.95 for auto's *accepted* pairs.

**Reading.**
1. **H6 makes the edge mode sound but does not buy recall on CA1.** Edge recall drops from 0.43 (field mean, Section 7.5) to 0.33 and precision barely moves (0.39 → 0.42), because dividing by 1 − η_max makes κ̃ large for pairs with ρ > 1. `auto` gains almost nothing over min (recall 0.27 against 0.26, precision 0.58 against 0.57). The checkpoint's success criterion (auto gains recall without losing precision) is not met on these data; the recommendation stays: min for a list to trust.
2. **The exact paired test is the first certificate with useful recall.** At the same α, it certifies 0.23 of CA1's containments (bootstrap-certified min: 0.03) at precision 0.55 (exact) and 0.71 (near), close to the min mode's *accepted* list, and its level does not rest on asymptotics. In simulations it certifies about as many containments as auto accepts.
3. **Map containments are often contradicted by the code.** The exact test rejects containment at 0.05 for 25% of the rate-map containments on CA1 (6–16% in simulations, where map and code fields differ only by estimation error), and for a median of 55% of the pairs whose maps have κ⁰ ≥ r. Section 8.6 shows that within-zone heterogeneity of CA1's size does not inflate the test's level at 5 cm zones, so most of these rejections are disagreements between the rate-map fields and the spike code, not artefacts of the test.

### 8.5 Disjointness of larger sets under shared dropout (Theorem D7)

Proposition D4 shows that dropout shared across cells does not change the false-positive ratio of a *pair* of disjoint fields, because a product of two cells' gains never appears. For three or more cells it does. **Setting**: Model M3 with false positives, $s_i(x)=G_{ik}(1-\eta_i)\mathbf 1_{U_i}(x)+\varepsilon_i\mathbf 1_{U_i^c}(x)$, gains with any joint law, false positives independent of the gains. Write $\gamma_i=\Pr(G_i=1)$, and for a set S of cells define the **gain lift**
$$\Lambda_S=\frac{\mathbb E\big[\prod_{i\in S}G_i\big]}{\prod_{i\in S}\gamma_i},$$
the factor by which the cells of S are more often up together than if their gains were independent. Λ_S = 1 for |S| = 1, and for independent gains. All rates below ($q$, $p_i$, κ) are averages over passes, which is what any test computes. As in Theorem 3, $\kappa_{x_S}=q_{x_S}/\prod_{i\in S}p_i$ is the co-activity lift of S and $\kappa^0_{x_S}=\mu(U_S)/\prod_{i\in S}a_i$ its noise-free value.

**Theorem D7 (Proved here; checked numerically).** Let μ(U_σ) = 0 with |σ| ≥ 2, and $a_i>0$, $\gamma_i(1-\eta_i)>0$ for i ∈ σ.

(a) Theorem 3(b) holds verbatim with pass-averaged rates: $\kappa_{x_\sigma}\le\sum_{k\in\sigma}\frac{\varepsilon_k}{p_k}\,\kappa_{x_{\sigma\setminus k}}$.

(b) As ε → 0 with the fields, η and the gain law fixed,
$$\kappa_{x_\sigma}=\sum_{k\in\sigma}\frac{\varepsilon_k}{a_k\gamma_k(1-\eta_k)}\,\kappa^0_{x_{\sigma\setminus k}}\,\Lambda_{\sigma\setminus k}+O(\varepsilon^2),$$
and the observed sub-lift is $\kappa_{x_{\sigma\setminus k}}=\kappa^0_{x_{\sigma\setminus k}}\Lambda_{\sigma\setminus k}+O(\varepsilon)$, so the bound (a) is an equality to first order.

(c) If the gains are associated (for example, independent per-cell gains times one shared lap gain; Esary, Proschan and Walkup 1967, *Known*), then Λ_S ≥ 1. With independent lap dropout and a shared lap dropout of probability s (the model of `simulate_passes`), Λ_S = (1 − s)^{1−|S|}.

*Proof.* (a) Fix a gain vector g. As in the proof of Theorem 3(b), let B_k be the set of x for which k is the least index of σ with x ∉ U_k; the B_k partition X up to a null set, and $s_k=\varepsilon_k$ on B_k whatever g is. So $q_{x_\sigma}(g)=\sum_k\varepsilon_k\int_{B_k}\prod_{i\ne k}s_i(x;g)\,d\mu\le\sum_k\varepsilon_k\,q_{x_{\sigma\setminus k}}(g)$. Both sides are linear in the law of g, so averaging over passes keeps the inequality. Divide by $\prod_{i\in\sigma}p_i$.

(b) Expand $\prod_{i\ne k}s_i=\prod_{i\ne k}G_i(1-\eta_i)\mathbf 1_{U_i}+O(\varepsilon)$. A point of $U_{\sigma\setminus k}$ lies in every field of σ except possibly U_k, and since μ(U_σ) = 0 it is a.e. outside U_k, so k is its only (hence least) missing index: $U_{\sigma\setminus k}\subseteq B_k$ a.e., and $\int_{B_k}\prod_{i\ne k}\mathbf 1_{U_i}=\mu(U_{\sigma\setminus k})$. Averaging over gains,
$$q_{x_\sigma}=\sum_k\varepsilon_k\,\mu(U_{\sigma\setminus k})\prod_{i\ne k}(1-\eta_i)\ \mathbb E\Big[\prod_{i\ne k}G_i\Big]+O(\varepsilon^2).$$
With $p_i=a_i\gamma_i(1-\eta_i)+O(\varepsilon)$, dividing term k by $\prod_ip_i$ gives $\frac{\varepsilon_k}{a_k\gamma_k(1-\eta_k)}\cdot\frac{\mu(U_{\sigma\setminus k})}{\prod_{i\ne k}a_i}\cdot\frac{\mathbb E[\prod_{i\ne k}G_i]}{\prod_{i\ne k}\gamma_i}$. The same computation without ε gives the sub-lift. (c) Products of nondecreasing functions of associated variables are positively correlated, so $\mathbb E[\prod G_i]\ge\prod\mathbb E[G_i]$. In the shared model $G_i=H_iC$ with independent H_i and Pr(C = 1) = 1 − s, so $\mathbb E[\prod_SG_i]=(1-s)\prod_S\mathbb E H_i$ and $\prod_S\gamma_i=(1-s)^{|S|}\prod_S\mathbb E H_i$. $\square$

**What it means.** For a pair (|σ| = 2) the sub-assemblies are single cells, Λ = 1, and D7(b) is D4. For a triple of pairwise-overlapping fields with no common point (the typical Type-1 relation on a ring or in 2-D), the false-positive ratio is multiplied by the gain lift of the overlapping pairs: shared dropout makes the plain test **less** tolerant of false positives, the opposite of its effect on containments (D3(a)). The bound (a) needs no knowledge of the gains, because the observed pair lifts already contain Λ.

**Worked example** (check D7, simulation): three arcs of 42 of 90 points on a ring, overlapping pairwise in 12 points, no common point; ε = 0.005, within-field dropout 0.2, 4 × 6,000 passes. The observed triple ratio is 0.0242 with independent gains and 0.0650 with a shared lap dropout s = 0.4; the first-order formula gives 0.0246 and 0.0683 (Λ = 1/(1 − s) = 1.67, and each p_k also falls by 1 − s). At a ratio threshold r = 0.3 this is still far below r, but the tolerated false-positive rate falls by the factor (1 − s)² = 0.36. The population checks confirm (a) over 60 random joint gain laws and (b) by the error falling about 100-fold (88–102) when ε falls 10-fold.

### 8.6 Calibration of the exact paired test under within-zone dropout gradients

*Checked numerically; run `20261209T031049Z-w2-paired-calibration` (`examples/dropout_containment.py --calibration`), 200 simulated sessions per cell of the table.*

**Question.** Theorem D6(b) gives exact level when *j*'s dropout is constant inside each zone. Real dropout changes continuously across a field (CA1: about 0.2 in a cell's most reliable 5 cm zone to about 0.55 in its least reliable one, Section 7.4). How large can zones be before the test rejects true containments too often?

**Design.** 1 cm bins on a 200 cm track. Cell *j* has a 50 cm field with within-lap dropout η₀ + (η₁ − η₀)u², u = distance from the field centre / 25 cm, and independent lap dropout 0.5. Two profiles: (η₀, η₁) = (0.2, 0.55), CA1's median spread, and (0.1, 0.8), a steep one. Cell *i* has a 10 cm field inside *j*'s, either at *j*'s edge (where the gradient is steepest: the worst case) or at its centre. The table gives the share of sessions in which `paired_exact_test(..., zones=z)` rejects the true containment at α = 0.05 (Monte Carlo standard error about 0.015 at 0.05).

| profile | zone | 30 laps, edge / centre | 60 laps, edge / centre | 120 laps, edge / centre |
|---|---|---|---|---|
| 0.2 → 0.55 | 2 cm | 0.055 / 0.03 | 0.04 / 0.015 | 0.015 / 0.015 |
| 0.2 → 0.55 | 5 cm | 0.03 / 0.04 | 0.04 / 0.02 | 0.02 / 0.04 |
| 0.2 → 0.55 | 10 cm | 0.065 / 0.02 | 0.12 / 0.005 | 0.155 / 0.005 |
| 0.1 → 0.8 | 2 cm | 0.035 / 0.04 | 0.05 / 0.015 | 0.02 / 0.02 |
| 0.1 → 0.8 | 5 cm | 0.025 / 0.03 | 0.04 / 0.025 | 0.015 / 0.025 |
| 0.1 → 0.8 | 10 cm | 0.16 / 0.015 | 0.24 / 0.005 | 0.46 / 0.0 |

**Reading.**
1. **At 2 and 5 cm zones the test holds its level** (all 24 cells between 0.015 and 0.055), for both profiles, at the edge and at the centre, with up to 120 laps. 5 cm is what `dropout_containment` uses on CA1.
2. **At 10 cm zones it fails at the edge**, and more so with more laps (0.155 and 0.46 at 120 laps): a bias of fixed size becomes significant as data grow. At the centre the gradient is symmetric about *i*'s field and the test is conservative.
3. **Rule of thumb from these runs:** the zone should be no wider than about a tenth of the field, so that dropout changes by at most about 0.1 inside a zone. This is a computational finding for quadratic profiles; it is not a theorem.
4. **A bug found on the way.** The first version split *j*'s reference bins alternately (first, third, ...). On a fixed path that puts estimation bins at fixed positions, so in 2 cm zones the estimation bins sat on the more reliable half of each zone near *j*'s edge. In the first run of this study (not kept), the steep profile at 2 cm zones rejected 12% of true containments at 60 laps. The split is now random (each reference bin is a selection bin with probability 1/2, independently of the data), which Theorem D6 allows; the CA1 rows in Section 8.4 were re-run with it.
