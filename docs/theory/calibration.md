# Calibrated relation tests for autocorrelated activity

*Research note, 1 December 2026, workstream W1 (open problems OP1 and OP10 of the [research update](research-update-2026-12.md)). Notation follows [`statistical-canonical-form.md`](statistical-canonical-form.md) (Theorems 1–9); the results here are numbered 10–17. Code: [`neurocodes.calibrated`](../../src/neurocodes/calibrated.py). Numerical checks: [`calibration_checks.py`](calibration_checks.py) (about 20 s; `--full` for the numbers quoted below, about 10 minutes); CI runs the short version.*

Status labels are as in the theory notes: *Proved here*, *Known* (cited, used as stated), *Checked numerically*, *Conjecture*.

## Summary

| # | Result | Status | What it means for the software |
|---|---|---|---|
| T10 | With independent bins, the Poisson p-value with the plug-in mean Ê is conservative, for relations of every degree with the product baseline Ê = T∏N_c/T, wherever the test can accept (O ≤ Ê − 1, guaranteed when α ≤ e^{−1/(1−r)}). It does not cover the code's default `baseline="facets"` for degree ≥ 3 (that is T14). | Proved here, from known results (Hoeffding 1956; Grace–Walsh–Szegő) | **Settles OP10.** The original test is valid for independent bins. Its only problem is dependence between bins. |
| T11 | Keeping every s-th bin, with s and the offset fixed in advance, gives a test of level at most α (the Poisson test is conservative, so not exactly α) when activity is stationary and (s−1)-dependent. | Proved here | `method="thinned"` (the default) has a validity proof. |
| T12 | The per-relation circular-shift test has level at most α (exactly ⌊αM⌋/M for M rotations) when the factor vectors are independent and the shifted cells' laws are invariant under rotation, including the version with random cosets used for three or more cells. | Proved here; stationary (non-cyclic) case checked numerically | `method="shift"` is the best-calibrated test in every simulation. |
| P13 | The shift test can never give p below (2g+1)/T when the two cells' activity is separated by g bins. | Proved here | Explains why the shift test has little power on lap data. |
| T14 | For degree ≥ 3, a *leave-one-out* baseline (each factor against the product of the others; the facet ratio ν of the [embedding-dimension note](embedding-dimension.md)) gives valid p-values under every method that has a proof above, against the larger null "some factor is independent of the rest". | Proved here; checked numerically | `baseline="facets"` (default) certifies that three sparse cells never fire together despite false positives, which the independence baseline cannot (Remark E3 there). |
| T15 | Under the hypotheses of Theorems 10, 11 and 14, the exact conditional tail of the violation count given the margins (Fisher's exact test for pairs; a recursion of hypergeometric laws for three or more factors) is a valid p-value. | Proved here; checked numerically | `method="thinned"` now uses it by default (`exact=True`): same validity, much more power (disjoint pair at 40 laps: 0.60 → 0.84; containment at 10 laps: 0.01 → 0.56). |
| P16 | For the leave-one-out test the maximum of the per-factor p-values cannot be replaced by their mean: under "some factor is independent of the rest" the mean can reject with probability near dα. | Proved here by example; checked numerically | The maximum stays. |
| T17 | Thinning under β-mixing: level at most $\alpha+(n-1)\beta(s)$; with the spacing chosen on a separate stretch of data, $\alpha+\beta(g)+\mathbb E[(n-1)\beta(\hat s)]$. For two-state Markov cells the default $\rho_0=0.1$ spacing is not covered (bound > 1); about four times that spacing gives excess ≤ 10⁻³. | Proved here; Markov case checked exactly; default rule checked numerically | Gives `spacing=` a proved rule for mixing activity; the default stays numerical. |
| — | Counting violation *episodes* instead of bins. | Conjecture (Poisson clumping heuristic), checked numerically | `method="episodes"`: conservative in every simulation, the most powerful on short recordings. |

**Recommendation.** Use `relation_tests(..., method="thinned")` (or `relation_test="thinned"` in `analyze_place_cells`). Use `"episodes"` as a second opinion, and `"shift"` for long recordings without a clear episode length. The bin-level Poisson test should no longer be used to report per-relation p-values on binned spike data.

**What to report.** Each accepted relation now comes with κ̂ = O/Ê (for degree ≥ 3 with the default leave-one-out baseline, Ê is the mean of the λ_c of §2a), its p-value, the number of violation episodes observed and expected under independence (`expected_episodes`, the effective number of independent chances to see a violation), the spacing s and n_eff = T/s, and a `fragile` flag (κ̂ > r/2, or p > α/10).

**The practical rule.** A relation can only be certified when the expected number of violation *episodes*, not bins, is at least about ln(1/α) ≈ 7 at α = 10⁻³; in the simulations below, power rises steeply between 10 and 30 expected episodes. On a linear track with 50 ms bins that means roughly 40 laps for two fields of 20% of the track each (with the exact thinned test of Theorem 15), compared with the ≈ 690 bins (10 laps) that the bin-level formula of Proposition 2 suggests.

## 0. Setting

Fix a relation $f=x_\sigma\prod_{j\in\tau}(1-x_j)$ of degree $d=|\sigma|+|\tau|\ge2$ and write its **factors** as $z_c=x_c$ for $c\in\sigma$ and $z_c=1-x_c$ for $c\in\tau$, so $f(W_t)=Y_t=\prod_c z_{c,t}$. Let
$$O=\sum_{t=1}^TY_t,\qquad N_c=\sum_{t=1}^Tz_{c,t},\qquad \hat E=T\prod_c\frac{N_c}{T},$$
which is the $\hat E_f$ of the theory notes, since $1-\hat p_j=N_c/T$ for $c=j\in\tau$. The bin-level test accepts when $O\le r\hat E$ and $F_{\rm Pois}(O;\hat E)\le\alpha$.

**Null hypotheses.** All validity statements are about the null hypothesis that the $d$ cells of $f$ fire **independently within each bin**, which gives $\kappa_f=1$. They do not cover the composite null "$\kappa_f\ge r$". The hypotheses on the time structure differ:

- $H_0^{\rm iid}$: the rows $W_1,\dots,W_T$ (restricted to the cells of $f$) are i.i.d., and within a row the $d$ factors are independent.
- $H_0^{m}$: the process $(W_t)_{t\in\mathbb Z}$ (restricted to the cells of $f$) is strictly stationary and $m$-dependent, and within a row the $d$ factors are independent. Cross-correlations between cells at nonzero lags are allowed. Here $m$-dependence is the standard block notion: $(W_t)_{t\le u}$ is independent of $(W_t)_{t>u+m}$ for every $u$; pairwise independence of rows more than $m$ apart is not enough.
- $H_0^{\rm cyc}$: the factor vectors $Z_c=(z_{c,1},\dots,z_{c,T})$ are independent random vectors, and the laws of $Z_c$ for $c\ne c_1$ (all but the first factor) are invariant under the cyclic rotation $\rho:t\mapsto t+1\bmod T$. This asks more than independence within each bin: the whole vectors must be independent, so it excludes dependence between cells at nonzero lags.

## 1. OP10: the Poisson p-value is conservative for independent bins

**Theorem 10 (Proved here).** Assume $H_0^{\rm iid}$ and let $\hat E=T\prod_cN_c/T$ be the product baseline defined above. Then for every $T$, every relation of degree $d\ge2$, and every integer $k\le\hat E-1$,
$$\Pr(O\le k\mid N_1,\dots,N_d)\ \le\ F_{\rm Pois}(k;\hat E).$$
Consequently:

(a) for every $\alpha$, $\Pr\big(F_{\rm Pois}(O;\hat E)\le\alpha\ \text{and}\ O\le\hat E-1\big)\le\alpha$;

(b) if $\alpha\le e^{-1/(1-r)}$ ($0.24$ for $r=0.3$), the probability that `significant_relations` accepts $f$ is at most $\alpha$.

*Known results used.*
(K1) *Grace–Walsh–Szegő coincidence theorem* (e.g. Wagner, *Multivariate stable polynomials*, Bull. AMS 48 (2011), §2; Borcea–Brändén, *Lee–Yang problems and the geometry of multivariate polynomials*, Lett. Math. Phys. 2008): if $g$ is a symmetric multiaffine polynomial in $T$ variables and $\zeta_1,\dots,\zeta_T$ lie in a convex circular region $C$, there is $\zeta\in C$ with $g(\zeta_1,\dots,\zeta_T)=g(\zeta,\dots,\zeta)$.
(K2) *Stability is preserved by specialisation and diagonalisation* (Wagner 2011, Lemma 2.4): if $g\in\mathbb R[z_1,\dots,z_T]$ is stable (no zeros with all $\operatorname{Im}z_i>0$), then setting a variable to a real number gives a stable polynomial or $0$, and setting $z_i=z_j$ gives a stable polynomial. A univariate real stable polynomial is real-rooted.
(K3) *Hoeffding*, On the distribution of the number of successes in independent trials, Ann. Math. Statist. 27 (1956), Theorem 4: if $S$ is a sum of $n$ independent Bernoulli($p_i$) variables, $p_i\in[0,1]$, $\bar p=\frac1n\sum p_i$, and $0\le k\le n\bar p-1$ is an integer, then $\Pr(S\le k)\le\Pr(\mathrm{Bin}(n,\bar p)\le k)$.

*Proof.* **Step 1 (the conditional law).** Under $H_0^{\rm iid}$ the factor vectors $Z_1,\dots,Z_d$ are independent and each has i.i.d. Bernoulli entries. Given $N_c$, the set $S_c=\{t:z_{c,t}=1\}$ is therefore a uniformly random $N_c$-subset of $[T]$, and the $S_c$ are independent. So, given the margins, $O=|S_1\cap\dots\cap S_d|$ and
$$\mathbb E[O\mid N]=\sum_t\prod_c\Pr(t\in S_c)=T\prod_c\frac{N_c}T=\hat E.$$
**Step 2 ($O$ is a sum of independent Bernoullis given the margins).** Let $X_k=S_1\cap\dots\cap S_k$. We show by induction on $k$ that $X_k$ is exchangeable (its law is invariant under permutations of $[T]$) and that the probability generating function (pgf) of $|X_k|$ is real-rooted. For $k=1$, $|X_1|=N_1$ has pgf $z^{N_1}$. Suppose it holds for $k$. Let $g(z_1,\dots,z_T)=\mathbb E\prod_{t\in X_k}z_t$, a multiaffine polynomial with nonnegative coefficients, symmetric because $X_k$ is exchangeable, with $g(z,\dots,z)$ the pgf of $|X_k|$. A real-rooted polynomial with nonnegative coefficients has all its roots in $(-\infty,0]$, so $g(z,\dots,z)\ne0$ on the open upper half-plane $\mathcal H$, which is a convex circular region. By (K1), $g(\zeta_1,\dots,\zeta_T)=g(\zeta,\dots,\zeta)\ne0$ for all $\zeta_i\in\mathcal H$; that is, $g$ is stable. For a fixed set $S$ with $|S|=s$, $h_S(z)=\mathbb E z^{|X_k\cap S|}$ is obtained from $g$ by setting $z_t=1$ for $t\notin S$ and $z_t=z$ for $t\in S$; by (K2) it is real-rooted ($h_S(1)=1$, so it is not $0$). By exchangeability $h_S$ depends only on $s$. Since $S_{k+1}$ is independent of $X_k$, $|X_{k+1}|=|X_k\cap S_{k+1}|$ has pgf $h_{S}$ with $s=N_{k+1}$, which is real-rooted, and $X_{k+1}$ is exchangeable as the intersection of independent exchangeable random sets. Finally, a pgf with only real roots, all $\le0$, factors as $\prod_i(q_i+p_iz)$ with $p_i\in[0,1]$, $q_i=1-p_i$ (divide each factor $z+\rho_i$ by $1+\rho_i$), which is the pgf of a sum of independent Bernoulli($p_i$) variables.

**Step 3 (comparison with Poisson).** Let $S=O$ given the margins, a sum of $n$ independent Bernoullis with mean $\lambda=\hat E$ (Steps 1–2). Adding Bernoulli($0$) summands, $S$ is also such a sum with $n'$ summands for every $n'\ge n$, still with mean $\lambda$, so (K3) gives $\Pr(S\le k)\le\Pr(\mathrm{Bin}(n',\lambda/n')\le k)$ for all $n'\ge n$ and integers $k\le\lambda-1$. As $n'\to\infty$, $\mathrm{Bin}(n',\lambda/n')\to\mathrm{Poisson}(\lambda)$ pointwise in the pmf, so $\Pr(S\le k)\le F_{\rm Pois}(k;\lambda)$.

(a) Conditional on the margins, $\hat E$ is fixed and $F_{\rm Pois}(k;\hat E)$ increases in $k$. If no integer $k\le\hat E-1$ has $F_{\rm Pois}(k;\hat E)\le\alpha$, the event is empty. Otherwise let $k^*$ be the largest such integer; the event is $\{O\le k^*\}$, and $\Pr(O\le k^*\mid N)\le F_{\rm Pois}(k^*;\hat E)\le\alpha$. Average over $N$.

(b) Acceptance needs $\alpha\ge F_{\rm Pois}(O;\hat E)\ge F_{\rm Pois}(0;\hat E)=e^{-\hat E}$, so $\hat E\ge\ln(1/\alpha)\ge1/(1-r)$, and then $O\le r\hat E=\hat E-(1-r)\hat E\le\hat E-1$. So acceptance lies inside the event of (a). $\square$

**Remarks.** (i) Step 1 shows that the plug-in $\hat E$ is *exactly* the conditional mean of $O$, for every degree, so the plug-in causes no bias; this is the product baseline, and the theorem says nothing about the facet baseline that the code uses by default for degree ≥ 3 (`baseline="facets"`, Theorem 14); the only approximation is the shape of the distribution, and Steps 2–3 show it errs on the safe side. (ii) The exact conditional test (for $d=2$ it is Fisher's exact test, a hypergeometric tail) is valid and more powerful; the Poisson bound is kept for simplicity. (iii) Nothing is claimed for $k>\hat E-1$; the test never needs it. (iv) For the code, `_poisson_p` returns 1 when $O>\hat E-1$, so (a) applies to every method that uses it, whatever $\alpha$ and $r$.

**Checked numerically** (check 1). Exact conditional laws for $d=2$ ($T\le60$) and $d=3$ ($T\le30$) in the full run: the ratio $\Pr(O\le k\mid N)/F_{\rm Pois}(k;\hat E)$ over all margins and all $k\le\hat E-1$ never exceeds 0.88 (492,220 cases); all 1,820 conditional pgfs for $d=3$, $T\le14$, are real-rooted. This checks Steps 2–3 independently of (K1)–(K3).

## 2. Dependent bins

### Thinning

**Theorem 11 (Proved here).** Assume $H_0^{m}$ and let $s\ge m+1$ and an offset $c$ be fixed in advance. The rows $W_c,W_{c+s},W_{c+2s},\dots$ are i.i.d., so Theorem 10 applies to them: the thinned test (Poisson test on the kept rows, with $O_s\le\hat E_s-1$ required) has level at most $\alpha$ (not exactly $\alpha$: Theorem 10 is an inequality), for every relation degree. Accepting only when, in addition, $\hat\kappa\le r$ on the full data keeps the level at most $\alpha$.

*Proof.* Kept rows are at least $m+1$ apart. By $m$-dependence, $\{W_{c+is}\}_{i<j}$ is independent of $W_{c+js}$ for each $j$, so by induction the kept rows are mutually independent; by stationarity they are identically distributed. Within-row independence of the factors is part of $H_0^m$. Adding a further condition to acceptance shrinks the event. $\square$

*In the code* the spacing is chosen from the data: for each relation, the largest over its cells of the first lag at which the cell's autocorrelation falls to $\rho_0=0.1$ (`autocorrelation_times`). A data-chosen spacing is not covered by Theorem 11, and real activity is only approximately $m$-dependent; the calibration with this rule is *checked numerically* (Section 3). Pass `spacing=` to fix it in advance.

The price is power: only $T/s$ bins are used, so the expected count drops from $\hat E$ to about $\hat E/s$. Since the activity is autocorrelated over about $s$ bins anyway, the effective information loss is smaller than the factor $s$ suggests (Section 3).

### Thinning under mixing, and with a data-chosen spacing

Theorem 11 needs exact $m$-dependence with $m$ known in advance. Real activity is at best *mixing* (dependence fades but never stops), and the code picks the spacing from the data. Both gaps are closed here with a quantitative bound; the price is that the bound is honest only for a spacing well above what the code chooses.

**Definition (β-mixing).** For the process $(W_t)$ restricted to the cells of $f$, let
$$\beta(k)=\sup_u\ d_{\rm TV}\Big(\mathcal L\big((W_t)_{t\le u},(W_t)_{t\ge u+k}\big),\ \mathcal L\big((W_t)_{t\le u}\big)\otimes\mathcal L\big((W_t)_{t\ge u+k}\big)\Big),$$
where $d_{\rm TV}(P,Q)=\sup_A|P(A)-Q(A)|$. The process is $m$-dependent exactly when $\beta(k)=0$ for all $k\ge m+1$.

**Theorem 17 (Proved here).** Assume $(W_t)$ is strictly stationary with coefficients $\beta(k)$ and that within each row the factors of $f$ are independent (or, for the leave-one-out $p_c$, that $H_0^{(c)}$ holds within each row). Let $\phi$ be any of the tests on i.i.d. rows that Theorems 10, 14 and 15 show have level at most $\alpha$ (Poisson bound with the cap, exact conditional, leave-one-out maximum).

(a) For a spacing $s$ and offset fixed in advance, with $n$ kept rows $Y_i=W_{c+(i-1)s}$, $d_{\rm TV}\big(\mathcal L(Y_1,\dots,Y_n),\mathcal L(Y_1)^{\otimes n}\big)\le(n-1)\beta(s)$, so the thinned test rejects with probability at most $\alpha+(n-1)\beta(s)$.

(b) *Split rule.* Choose $\hat s$ by any rule from the bins $t\le T_A$ only, with values in a set $S$, and run the thinned test with spacing $\hat s$ and a fixed offset on the bins $t\ge T_A+g$, where $n_B(s)$ rows are kept. Then the test rejects with probability at most $\alpha+\beta(g)+\mathbb E\big[(n_B(\hat s)-1)\beta(\hat s)\big]$.

(c) *Same-data rule.* If $\hat s$ is any function of all the data with values in a finite set $S$, the test rejects with probability at most $\sum_{s\in S}\big(\alpha+(n(s)-1)\beta(s)\big)$.

(d) For $m$-dependent activity: (a) is Theorem 11; in (b), if $g\ge m+1$ and every value of $\hat s$ is at least $m+1$, the level is at most $\alpha$.

*Proof.* (a) Write $P_j=\mathcal L(Y_1,\dots,Y_j)$ and $\mu=\mathcal L(Y_1)$, which is also the law of every $Y_i$ by stationarity. By the triangle inequality,
$$d_{\rm TV}(P_n,\mu^{\otimes n})\le d_{\rm TV}(P_n,P_{n-1}\otimes\mu)+d_{\rm TV}(P_{n-1}\otimes\mu,\mu^{\otimes(n-1)}\otimes\mu).$$
The second term equals $d_{\rm TV}(P_{n-1},\mu^{\otimes(n-1)})$ (a common product factor does not change the distance: couple the common coordinate identically for "$\le$", and use events $A\times\Omega$ for "$\ge$"). In the first term, $(Y_1,\dots,Y_{n-1})$ is a function of $(W_t)_{t\le u}$ with $u=c+(n-2)s$ and $Y_n=W_{u+s}$ is a function of $(W_t)_{t\ge u+s}$; a measurable map cannot increase total variation, so the first term is at most $\beta(s)$. Induction from $d_{\rm TV}(P_1,\mu)=0$ gives $(n-1)\beta(s)$. Under $\mu^{\otimes n}$ the kept rows are i.i.d. with independent factors within a row (the within-row hypothesis is about $\mu$), so $\Pr_{\mu^{\otimes n}}(\phi\text{ rejects})\le\alpha$, and the true probability differs by at most the total variation distance.

(b) Let $A=(W_t)_{t\le T_A}$ and $B=(W_t)_{t\ge T_A+g}$. Replacing the joint law of $(A,B)$ by $\mathcal L(A)\otimes\mathcal L(B)$ changes the probability of any event by at most $\beta(g)$. Under the product law $\hat s$ (a function of $A$) is independent of $B$, so the rejection probability is $\sum_s\Pr(\hat s=s)\Pr(\phi_s(B)\text{ rejects})\le\sum_s\Pr(\hat s=s)\big(\alpha+(n_B(s)-1)\beta(s)\big)$ by (a) applied to $B$, which is stationary with the same coefficients. The law of $\hat s$ is the same under both laws because the marginal of $A$ is unchanged.

(c) $\{\phi_{\hat s}\text{ rejects}\}\subseteq\bigcup_{s\in S}\{\phi_s\text{ rejects}\}$; apply (a) to each $s$.

(d) $\beta(k)=0$ for $k\ge m+1$. $\square$

**Example (two-state Markov cells).** Let each cell of $f$ be an independent stationary two-state Markov chain with $\Pr(\text{on})=\pi_1$, switching rates $a$ (on→off) and $b$ (off→on), mean on-dwell $1/a$, and $\lambda=1-a-b$, so its autocorrelation at lag $k$ is $\lambda^k$. For a Markov chain, the future after $u+k$ depends on the past only through $W_{u+k}$, whose conditional law given the past is $P^k(W_u,\cdot)$; so $\beta(k)=\mathbb E_\pi d_{\rm TV}(P^k(W_u,\cdot),\pi)$. With $P^k(x,y)=\pi_y+\lambda^k(\mathbf 1\{x=y\}-\pi_y)$ this gives
$$\beta_{\rm cell}(k)=2\pi_0\pi_1|\lambda|^k,$$
and for $d$ independent cells $\beta(k)\le\sum_c\beta_c(k)$ (total variation is subadditive over independent coordinates). Check 7 computes the exact total variation distance between the thinned chain and its i.i.d. version for 288 cases ($n\le10$): it never exceeds $(n-1)\beta(s)$, with equality at $n=2$.

*Worked numbers* (check 7). Two such cells with $\pi_1=0.15$ and $T=4000$; the spacing at which the excess level $(n-1)\beta(s)$ falls to $10^{-3}$, compared with the code's default rule (first lag where the autocorrelation is at most $\rho_0=0.1$):

| mean on-dwell | default spacing | bound at default spacing | spacing for excess ≤ 10⁻³ | kept rows |
|---|---|---|---|---|
| 5 bins | 9 | 20.2 (vacuous) | 41 | 97 |
| 20 bins | 38 | 5.30 (vacuous) | 156 | 25 |
| 50 bins | 97 | 2.03 (vacuous) | 359 | 11 |

**What this means.** (i) Theorem 17 gives the first validity statement for thinning without exact $m$-dependence: with a spacing about four times the default, the thinned test has a proved level of $\alpha+10^{-3}$ for Markov-type activity. (ii) The default spacing is *not* covered: the bound there exceeds 1. The bound is a worst case over all events, and the test statistic is far less sensitive to residual dependence than that worst case; in every simulation so far the default rule is calibrated (§3, and check 8 below), so its validity remains *checked numerically*, not proved. (iii) Choosing the spacing from the data adds only $\beta(g)$ if it is chosen on a separate stretch of the recording (part (b), with a gap $g$ between the stretches), at the cost of testing on fewer bins; choosing it from the same data is covered only by the Bonferroni bound (c), which is weak when $S$ is large. (iv) The bound needs $\beta$, which is not observed; plugging in a two-state Markov fit is a heuristic, since activity with a second, slower timescale has larger $\beta$ than the fit suggests.

**Checked numerically** (check 8). A null designed to fool the default rule: each of two independent cells is a fast flicker (on-dwell 1.5 bins, $\Pr(\text{on})=0.3$) OR a rare slow state (on-dwell 8,000 bins, $\Pr(\text{on})=0.045$), so its autocorrelation drops below 0.1 within a few bins but stays near 0.09 for thousands of bins. In the full run (600 relations, Type 1 and Type 2 pairs, $T=100{,}000$; run `20261209T030233Z-w1-calibration-full-t17`) the default rule picks a median spacing of 2 bins, and the exact thinned test rejects 0.010 / 0.038 of the time at nominal 0.01 / 0.05 (ten times the spacing: 0.005 / 0.027). So even dependence that the default rule cannot see did not inflate the level here. This is one stress case, not a proof.

### Circular shifts

The test keeps the first factor fixed, rotates the others, and compares $O$ with the rotated counts. With two factors it uses all $T$ rotations: $p=\#\{k\in\mathbb Z_T:S_k\le S_0\}/T$, where $S_k=\sum_tz_{1,t}z_{2,t+k}$ (indices mod $T$), computed for all $k$ at once with an FFT. With $d\ge3$ factors, let $G=\mathbb Z_T^{d-1}$ act by rotating factors $2,\dots,d$ independently and $H=\{0\}^{d-2}\times\mathbb Z_T$ (rotations of the last factor only). Draw $g_1,\dots,g_B$ i.i.d. uniform on $G$, set $g_0=0$, and use all $(B+1)T$ elements of the cosets $g_b+H$:
$$p=\frac{\#\{(b,h):S(g_b+h)\le S(0)\}}{(B+1)T}.$$

**Theorem 12 (Proved here).** Under $H_0^{\rm cyc}$, $\Pr(p\le\alpha)\le\alpha$ for both versions.

*Proof.* Let $D=(Z_1,\dots,Z_d)$ and let $U$ be uniform on $G$, independent of everything. Under $H_0^{\rm cyc}$, $U\cdot D$ has the same law as $D$ (independence of the factors and rotation invariance of factors $2,\dots,d$). So $p$ has the law of the same statistic computed from $U\cdot D$, which compares $S(U)$ with the values $S(U+g_b+h)$, where now $S$ is computed from $D$. The cosets $C_b=U+g_b+H$ ($b=0,\dots,B$) are i.i.d. uniform on $G/H$, because $U,U+g_1,\dots,U+g_B$ are i.i.d. uniform on $G$ ($G$ is abelian). Given the multiset of cosets and $D$, the observed point $U$ lies in $C_0$, which by exchangeability of the i.i.d. $C_b$ is a uniformly chosen member of the multiset, and within $C_0$ it is uniform. So $U$ is uniform over the $(B+1)T$ points (with multiplicity), and $p$ is the share of points whose value is at most the value at a uniformly chosen point. For any list of $M$ values $v_i$ and $c_i=\#\{j:v_j\le v_i\}$, at most $m$ indices have $c_i\le m$ (if $i^\star$ has the largest value among them, $c_{i^\star}$ is at least their number). Hence $\Pr(p\le\alpha)\le\lfloor\alpha M\rfloor/M\le\alpha$, with $M=(B+1)T$: the level is at most $\alpha$, and equals $\lfloor\alpha M\rfloor/M$ only without ties. The two-factor version is the case $d=2$, where $H=G$ and $B=0$. $\square$

A stationary process on a finite window is not rotation invariant: rotation joins the end of the recording to its start. How much this matters depends on the process; in every simulation in Section 3 the shift test's level is within binomial error of nominal (*checked numerically*). Only factors $2,\dots,d$ need the invariance; the first factor can be anything.

**Proposition 13 (Proved here).** For $d=2$, suppose that whenever $z_{1,t}=1$, also $z_{2,t+j}=0$ for all $|j|\le g$ (indices mod $T$). Then $p\ge\min(2g+1,T)/T$; in particular $p\ge(2g+1)/T$ when $2g+1\le T$.

*Proof.* $S_k=0=S_0$ for all $|k|\le g$, and the residues $-g,\dots,g$ mod $T$ are $\min(2g+1,T)$ distinct rotations, each counted in $\#\{k:S_k\le S_0\}$. $\square$

So with fields separated by $g$ bins the shift test needs $T\ge(2g+1)/\alpha$ bins (a necessary condition, not a sufficient one). Here $g$ is a gap in *time*: no active bin of cell 2 within $g$ bins of any active bin of cell 1, on every pass and across the wrap-around; it depends on running speed, not only on the distance between fields. For $g=16$ at $\alpha=10^{-3}$ that is about 33,000 bins (27.5 minutes of running at 50 ms). Rotations by less than the gap leave the cells disjoint, so under the shift null disjointness is not surprising. This is the ambiguity of Amarasingham, Geman and Harrison (PNAS 2015) in concrete form: the shift null asks whether the *alignment* of two cells is special, and nearby alignments are just as disjoint.

### Episodes

Let an *episode* be a maximal run of consecutive violating bins within a segment (lap or trial), and $O_{\rm ep}$ the number of episodes. If the cells are independent processes, each stationary, the expected number of episode starts is
$$\mathbb E\,O_{\rm ep}=T\pi-n_{\rm pairs}\,\pi^{11},\qquad \pi^{11}=\prod_c\Pr(z_{c,t-1}=z_{c,t}=1),$$
where $n_{\rm pairs}$ is the number of consecutive pairs of bins within segments. (A start at $t$ is "$Y_t=1$ and not $Y_{t-1}=1$", and independence of the cells factorises both probabilities.) The test plugs in empirical frequencies and uses a Poisson tail for $O_{\rm ep}$.

*Conjecture (Poisson clumping heuristic; Aldous 1989).* For rare violations and activity with short memory, episode starts are approximately a Poisson process, so this test is approximately valid. Nothing is proved; in every simulation below it is conservative.

`expected_episodes` is reported for every relation and every method. With zero violation episodes the episode test gives $p=e^{-\hat E_{\rm ep}}$, so the analogue of Proposition 2 is: **a relation is detectable only if $\hat E_{\rm ep}\ge\ln(1/\alpha)$**.

## 2a. Degree ≥ 3: the leave-one-out baseline

The embedding-dimension note (W8, Remark E3) shows that comparing a degree-3 relation with the product of all marginals, $\hat E=T\prod_c\hat p_c$, fails with false positives: if two cells of $\sigma$ overlap strongly, a false-positive rate $\varepsilon_j$ of the third already gives $\kappa\gtrsim\varepsilon_j\mu(U_\rho)/(p_j\prod_{\rho}p_i)$, which exceeds $r$ for sparse cells, so the relation "these three never fire together" is never accepted. The fix is to compare each factor with the *others jointly*. For a factor $c$ let $R_c=\{t:z_{c',t}=1\ \forall c'\ne c\}$, $O_{-c}=|R_c|$ and
$$\lambda_c=\frac{N_c}{T}\,O_{-c},\qquad \hat E^{\rm loo}=\frac1d\sum_c\lambda_c,\qquad \hat\nu=O/\hat E^{\rm loo}.$$
(Here $N_c/T$ is the frequency of the *factor*: $\hat p_j$ for $c=j\in\sigma$ and $1-\hat p_j$ for $c=j\in\tau$.) For Type-1 relations $\hat\nu$ is the ratio $\hat\nu_\sigma$ of that note, whose population version satisfies $\nu_\sigma\le|\sigma|\max_i\varepsilon_i/p_i$ for a true non-face (its Theorem E2(a)), with no geometric loss in $|\sigma|$. For $d=2$ every $\lambda_c$ equals $\hat E$, so nothing changes for pairs. `relation_tests(..., baseline="facets")` (the default) accepts a relation of degree ≥ 3 when $\hat\nu\le r$ and $p^{\rm loo}=\max_cp_c\le\alpha$, where $p_c$ tests "factor $c$ is independent of the others": a Poisson tail with mean $\lambda_c$ (on thinned rows for `"thinned"`), a rotation of factor $c$ against the product of the others for `"shift"`, or an episode count with expectation $T\hat p_c\hat q_{-c}-n_{\rm pairs}\hat p^{11}_c\hat q^{11}_{-c}$ for `"episodes"`.

**Theorem 14 (Proved here).** Let $H_0^{(c)}$ be the hypothesis that, within each bin, factor $c$ is independent of the vector of the other factors (other cells of the relation may depend on each other arbitrarily), and $H_0^{\cup}=\bigcup_cH_0^{(c)}$.
(a) Under i.i.d. rows and $H_0^{(c)}$, for every integer $k\le\lambda_c-1$, $\Pr(O\le k\mid Z_{c'}\,(c'\ne c),\,N_c)\le F_{\rm Pois}(k;\lambda_c)$. Hence the Poisson version of $p_c$, with the cap of Theorem 10(a) ($p_c=1$ unless $O\le\lambda_c-1$; `_poisson_p` does this), satisfies $\Pr(p_c\le\alpha)\le\alpha$, and the thinned version is valid under $H_0^{m}$ with $H_0^{(c)}$ in place of full within-bin independence (Theorem 11's argument).
(b) If the vector $Z_c$ is independent of the other factors' vectors and its law is rotation invariant, the shift version of $p_c$ is valid in finite samples, with level at most $\lfloor\alpha T\rfloor/T\le\alpha$ (Theorem 12 with $d=2$, first factor $\prod_{c'\ne c}Z_{c'}$).
(c) In each case $\Pr(p^{\rm loo}\le\alpha)\le\alpha$ under $H_0^{\cup}$ (with the corresponding time hypotheses).

*Proof.* (a) Under i.i.d. rows and $H_0^{(c)}$, the column $Z_c$ is independent of the other columns and has i.i.d. entries, so given $N_c$ and the other columns, $S_c$ is a uniform $N_c$-subset of $[T]$ independent of the fixed set $R_c$, and $O=|S_c\cap R_c|$ is hypergeometric with mean $N_c|R_c|/T=\lambda_c$. This is the case $X_1=S_c$, $S=R_c$ of Step 2 of Theorem 10, so $O$ is a sum of independent Bernoullis given the conditioning, and Step 3 gives the bound. Validity of the test follows as in Theorem 10(a), and thinning as in Theorem 11. (b) is Theorem 12 applied to the pair $(\prod_{c'\ne c}Z_{c'},Z_c)$. (c) If $H_0^{(c)}$ holds, $\{p^{\rm loo}\le\alpha\}\subseteq\{p_c\le\alpha\}$. $\square$

The null $H_0^{\cup}$ is larger than full independence, so rejecting it says more: *every* cell of the relation fires less often with the others than chance predicts. The price is power when one $O_{-c}$ is small (the smallest $\lambda_c$ drives the maximum).

**Checked numerically** (check 5). Size: three independent cells with 10-bin episodes, Type-1 and Type-2 triples: the leave-one-out p-values are at or below nominal level for all three methods. Power: three cells that overlap pairwise but never all together (atoms $\{0,1\}$: 1.5%, $\{0,2\}$ and $\{1,2\}$: 0.25% each, singletons 1% each), dropout 0.1, false positives 0.001, $10^6$ i.i.d. bins: $\kappa\approx1.8>r$ but $\nu\approx0.18<r$; the triple is certified in 20 of 20 runs with `baseline="facets"` and in 0 of 20 with `"independent"`. (Full run; the leave-one-out p-values were well below nominal level in size, at most 0.006 where 0.05 is allowed, because the maximum over factors is conservative.)

## 2b. Exact conditional p-values

The Poisson bound of Theorem 10 is conservative, and much more so when cells are active in a large share of bins (the conditional law of $O$ has variance well below its mean). The exact conditional law is available.

**Theorem 15 (Proved here).** (a) Under $H_0^{\rm iid}$ let $G(k)=\Pr(|S_1\cap\dots\cap S_d|\le k)$ for independent uniform subsets of $[T]$ of sizes $N_1,\dots,N_d$ (the observed margins). Then $p^{\rm ex}=G(O)$ satisfies $\Pr(p^{\rm ex}\le\alpha)\le\alpha$ for every $\alpha$, and $p^{\rm ex}\le F_{\rm Pois}(O;\hat E)$ whenever $O\le\hat E-1$. (b) Under $H_0^{(c)}$ and i.i.d. rows, $p^{\rm ex}_c=\Pr(\mathrm{Hyp}(T,|R_c|,N_c)\le O)$ is valid, and $p_c^{\rm ex}\le F_{\rm Pois}(O;\lambda_c)$ for $O\le\lambda_c-1$. (c) Both hold on thinned rows under $H_0^m$ (Theorem 11) and give the leave-one-out maximum of Theorem 14(c).

*Proof.* (a) By Step 1 of Theorem 10, $G$ is the conditional distribution function of $O$ given the margins, and for any random variable $X$ with distribution function $G$, $\Pr(G(X)\le\alpha)\le\alpha$ (if no $x$ has $G(x)\le\alpha$ the event is empty; otherwise let $x^*=\max\{x:G(x)\le\alpha\}$, which exists because $G$ is a right-continuous step function on a finite set of integers; then $\{G(X)\le\alpha\}=\{X\le x^*\}$ has probability $G(x^*)\le\alpha$). Average over the margins. The comparison is Steps 2–3. (b) is the same argument with the hypergeometric law of Theorem 14(a). (c) As in Theorems 11 and 14. $\square$

$G$ is computed by a recursion: $M_1=N_1$, and given $M_j$, $M_{j+1}\sim\mathrm{Hyp}(T,M_j,N_{j+1})$. This holds because $S_{j+1}$ is uniform and independent of $S_1,\dots,S_j$, so $|X_j\cap S_{j+1}|$ given $X_j$ depends only on $M_j=|X_j|$; the order of the factors does not matter (the code sorts the sizes); for $d=2$ it is Fisher's exact (one-sided) test. `intersection_cdf` and `hyper_cdf` in `neurocodes.calibrated` implement it with a table of log-factorials; a brute-force enumeration is in the unit tests.

**Proposition 16 (Proved here by example; checked numerically).** In Theorem 14 the maximum cannot be replaced by the mean of the $p_c$. This is shown for the exact conditional $p_c$ of Theorem 15(b), the code's default. *Example.* Three factors with i.i.d. bins: $a\sim$ Bernoulli(0.3) independent of the others, $b\sim$ Bernoulli(0.5), and $c=1-b$ except that with probability 0.1 it copies $b$. $H_0^{(a)}$ holds. Factors $b$ and $c$ are rarely on together, so $\lambda_a=\hat p_a|B\cap C|$ is moderate (about 30 for $T=2000$) and $p_a$ is close to uniform, while $O=|A\cap B\cap C|\approx\lambda_a$ is far below $\lambda_b=\hat p_b|A\cap C|$ and $\lambda_c$, so $p_b,p_c\approx0$. Then $\frac13\sum_cp_c\approx p_a/3$, which is at most $\alpha$ with probability at most about $3\alpha$ (less, because $p_a$ is discrete). Check 6 (full run): at $\alpha=1/60$ the mean rejects in 3.9% of 4,000 runs (2.3α), the maximum in 1.1%. (The rule that twice the mean of valid p-values is valid needs every $p_c$ to be valid, which $H_0^\cup$ does not give. The sum $\sum_cp_c=d\cdot$mean is valid under $H_0^\cup$, since it is at least the valid $p_c$, but it is weaker than the maximum. With the Poisson-bound $p_c$ this example does not show the effect, because with $\hat p_a=0.3$ the Poisson bound is far from the hypergeometric law and $p_a$ is strongly conservative; the independent review of 8 December 2026 reproduced it with a sparse factor $a$ instead.)

## 3. Calibration and power (checked numerically)

Numbers below are from `python docs/theory/calibration_checks.py --full` (checks 1–6 unchanged since 448f47d; checks 7–8 were appended on 9 December 2026 after all random draws of checks 1–6, so those numbers are unchanged). The default run used by CI has fewer repetitions and a different random stream, so it prints different values for the same quantities: for example 0.182 / 0.242 for the bin-level Poisson test at on-dwell 20 bins (full run: 0.168 / 0.232), and 0.184 in check 3 (full run: 0.242). Both runs show the same qualitative result, and the CI assertions are written to hold for both.

**Calibration** (check 2). Independent cells; share of p-values at most 0.01 and 0.05 (nominal 0.01/0.05), 3,000 relations (Type 1 and Type 2 pairs) per row. Markov models have stationary P(on) = 0.15 and 4,000 bins; "lap-locked" is a cell firing on 20% of each lap (laps of 60–100 bins, skipped on 10% of laps) paired with an independent Markov cell with 16-bin episodes.

| Null model | bin Poisson | episodes | thinned, Poisson bound | thinned, exact (default) | shift |
|---|---|---|---|---|---|
| Markov, on-dwell 1 bin | 0.001 / 0.013 | 0.001 / 0.013 | 0.001 / 0.013 | 0.010 / 0.043 | 0.008 / 0.039 |
| Markov, on-dwell 5 bins | **0.035 / 0.085** | 0.000 / 0.006 | 0.001 / 0.006 | 0.004 / 0.036 | 0.006 / 0.040 |
| Markov, on-dwell 20 bins | **0.168 / 0.232** | 0.001 / 0.005 | 0.000 / 0.001 | 0.003 / 0.020 | 0.011 / 0.049 |
| lap-locked + Markov | **0.090 / 0.158** | 0.000 / 0.002 | 0.000 / 0.004 | 0.003 / 0.021 | 0.010 / 0.052 |

**Regression target from the theory notes** (check 3; check 2 of `checks.py`): ten independent neurons, P(on) = 0.05, 20-bin episodes, 4,000 bins, α = 10⁻³, r = 0.3. Share of the 45 pairs called disjoint:

bin Poisson **0.242**; thinned, episodes and shift **0.000** (900 pairs each).

**Power** (check 4). A simulated track: laps of 60–100 bins, four cells with fields [0.10, 0.30), [0.50, 0.70), [0.15, 0.25) and [0.60, 0.95), each skipping its field on 10% of laps, plus flicker (P(on) = 0.01, 3-bin episodes). True relations: U0∩U1 = ∅ (16-bin gap), U0∩U3 = ∅, U2 ⊆ U0. Share of 200 sessions in which the relation is accepted at α = 10⁻³, r = 0.3 (the bin-level Poisson column is shown for reference only; it is not valid):

| Laps | Relation | T | Ê | κ | expected episodes | spacing | bin Poisson | episodes | thinned, Poisson bound | thinned, exact | shift |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10 | U0∩U1=∅ | 795 | 28 | 0.11 | 3.7 | 12 | (0.94) | 0.00 | 0.00 | **0.00** | 0.00 |
| 10 | U0∩U3=∅ | 795 | 48 | 0.08 | 4.9 | 18 | (0.97) | 0.00 | 0.00 | **0.01** | 0.00 |
| 10 | U2⊆U0 | 795 | 64 | 0.20 | 10.4 | 12 | (0.77) | 0.09 | 0.01 | **0.56** | 0.00 |
| 20 | U0∩U1=∅ | 1588 | 56 | 0.10 | 7.4 | 12 | (0.97) | 0.07 | 0.00 | **0.07** | 0.00 |
| 20 | U0∩U3=∅ | 1588 | 97 | 0.08 | 9.8 | 18 | (0.99) | 0.13 | 0.03 | **0.37** | 0.00 |
| 20 | U2⊆U0 | 1588 | 127 | 0.21 | 20.6 | 12 | (0.80) | 0.70 | 0.28 | **0.80** | 0.00 |
| 40 | U0∩U1=∅ | 3184 | 114 | 0.11 | 14.8 | 12 | (0.99) | 0.48 | 0.60 | **0.84** | 0.01 |
| 40 | U0∩U3=∅ | 3184 | 194 | 0.07 | 19.5 | 18 | (1.00) | 0.77 | 0.87 | **0.98** | 0.07 |
| 40 | U2⊆U0 | 3184 | 255 | 0.20 | 41.5 | 12 | (0.93) | 0.93 | 0.90 | **0.93** | 0.04 |
| 80 | U0∩U1=∅ | 6355 | 228 | 0.10 | 29.9 | 12 | (1.00) | 0.97 | 1.00 | **1.00** | 0.07 |
| 80 | U0∩U3=∅ | 6355 | 386 | 0.08 | 39.2 | 18 | (1.00) | 1.00 | 1.00 | **1.00** | 0.07 |
| 80 | U2⊆U0 | 6355 | 507 | 0.21 | 82.5 | 12 | (0.96) | 0.96 | 0.96 | **0.96** | 0.81 |

**Reading the tables.**

- The bin-level Poisson test is anti-conservative as soon as activity is clumped (17% of p-values below 0.01 when 1% is allowed).
- The shift test is calibrated at its nominal level throughout, but on lap data it is the least powerful, as Proposition 13 predicts.
- The episode test and the thinned test with the Poisson bound are conservative (level well below nominal) and have similar power. The exact thinned test (Theorem 15) is close to nominal level for short memory and stays below it for long memory, and it is the most powerful valid test in every row: containment is found in 56% of sessions with 10 laps (Poisson bound: 1%), and disjointness of two 20% fields in 84% with 40 laps (60%).
- Containment detection plateaus at 90–96% because the containing cell skips 10% of its passes, which puts κ̂ above the cutoff in some sessions (Theorem 3); this is the Type-2 barrier, not a calibration issue.

## 4. Consequences and next questions

- **Software.** `neurocodes.calibrated.relation_tests` implements the four methods; `analyze_place_cells(..., relation_test="thinned")` uses it in the pipeline and in `shuffle_test`. The default of `analyze_place_cells` is unchanged (`"poisson"`) so earlier results reproduce; the CA1 (W6) and taste (W7) analyses should switch to `"thinned"`.
- **Detectability.** Proposition 2's bound $T\hat\pi\ge\ln(1/\alpha)$ should be read in episodes: $\hat E_{\rm ep}\ge\ln(1/\alpha)$.
- **Open.** (1) A proof that the episode test is valid under a mixing condition, with a rate. (2) A validity bound for the shift test on stationary, non-cyclic processes (the junction effect), e.g. for $m$-dependent processes. (3) ~~Thinning with a data-chosen spacing~~ Partly done: Theorem 17 (mixing bound; split rule). Still open: a proof for the default $\rho_0$ rule on the same data, or an estimable upper bound on $\beta$. (4) Combining the $s$ residue classes of the thinned test without losing the exactness of Theorem 11 (Bonferroni over classes is valid but weaker). (5) ~~The exact conditional test for degree ≥ 3~~ Done: Theorem 15. (6) Composite nulls $\kappa_f\ge r'$ instead of independence. (7) Power of the leave-one-out test (averaging the $p_c$ is not valid: Proposition 16).

## 5. Audit record

Theorem 15 and Proposition 16 (2 December 2026): the super-uniformity of $G(X)$ for a discrete $X$ was checked at atoms of $G$; the exact laws were checked against brute-force enumeration (unit tests) and against check 1's independent recursion.

Self-review on 1 December 2026 (the same model wrote and reviewed the proofs; not an independent audit). Checked: Step 1's conditional mean for Type-2 factors ($1-\hat p_j=N_c/T$); Step 2's use of (K1) needs a *convex* circular region because $g$ may have degree below $T$ (the half-plane is convex); the specialisation in (K2) cannot give the zero polynomial because $h_S(1)=1$; Theorem 10(b)'s chain $e^{-\hat E}\le\alpha\le e^{-1/(1-r)}$; Theorem 12's coset argument needs $G$ abelian and the observed coset to be one of i.i.d. uniform cosets. External leaves (K1)–(K3) are used as stated in the cited sources and were not re-proved; check 1 tests the conclusion they lead to on 492,220 exact cases. The wording of (K3) for Bernoulli(0) summands was taken from secondary statements, not re-read in the 1956 paper; if it required $p_i>0$, Step 3 would instead combine (K3) with $n$ summands and the Anderson–Samuels (1967) binomial–Poisson comparison, whose condition $k\le\lambda-\lambda/(n+1)$ is implied by $k\le\lambda-1$.

**Independent review, 4 December 2026** (fresh reviewer that saw only §0–§2; record: [`research/reviews/2026-12-04-w4-w1-proof-review.md`](../../research/reviews/2026-12-04-w4-w1-proof-review.md)). T10, T11 and T12 (proof part) confirmed with fixes, which are applied above: T11 and T12 have level *at most* α, not exactly α; T10's "every degree" is for the product baseline, not the code's default facet baseline for degree ≥ 3; $H_0^m$ means block $m$-dependence; $H_0^{\rm cyc}$ needs whole factor vectors independent. Not reviewed: T12's stationary non-cyclic case, T14, T15, §3–§5. The cited steps (K1) and (K3) were applied as the reviewer recalled them, not checked against the sources; a citation check is still open.

**Independent review, 8 December 2026** (three fresh reviewers, each saw only §0, the proofs it depends on and the result under review; text at commit `edf161c`; record: [`research/reviews/2026-12-08-w1-calibration-review.md`](../../research/reviews/2026-12-08-w1-calibration-review.md)). P13, T14, T15 and P16 all *confirmed with fixes*; no step failed. Fixes applied above: P13 needs $2g+1\le T$ (otherwise $p=1$), and the gap $g$ is temporal; T14's $\lambda_c$ uses the factor's frequency $N_c/T$ (which is $1-\hat p_j$ for a Type-2 factor, as the code already computed), its Poisson $p_c$ needs the cap $O\le\lambda_c-1$ of Theorem 10(a), and the shift version has level at most $\lfloor\alpha T\rfloor/T$ rather than "exactly" $\alpha$; T15's super-uniformity argument now covers the case where no $x$ has $G(x)\le\alpha$, and the recursion is justified directly; P16's example is stated for the exact hypergeometric $p_c$, which is what check 6 simulates (with the Poisson bound the example is too conservative to show the effect). Not reviewed: T12's non-cyclic case, the episode test, §3's numbers.

*Citation (K3), 8 December 2026.* The primary source (Hoeffding 1956) could not be loaded (publisher bot protection). A secondary statement, read through an automated text extraction of Pitman, *Probabilistic bounds on the coefficients of polynomials with only real zeros*, J. Combin. Theory Ser. A 77 (1997), §2, gives the comparison for any law of a sum of independent Bernoulli($p_i$) with $0\le p_i\le1$ and integer $0\le b\le\mu-1$, which is the form used in Step 3 (Bernoulli(0) summands allowed). This is a secondary reading, not a check against the 1956 paper; the Anderson–Samuels fallback in the self-review above still covers Step 3 if the original required $p_i>0$. (K1) and (K2) were not re-checked against their sources.
