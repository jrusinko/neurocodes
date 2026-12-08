# Taste codes as Boolean matrices: interval orders and Boolean rank (OP8)

*Workstream W7, December 2026. Status labels as in [statistical-canonical-form.md](statistical-canonical-form.md): **Proved here**, **Known**, **Checked numerically**, **Conjecture**. Every numerical claim is re-run in CI by [`checks_taste.py`](checks_taste.py). Code: `neurocodes.taste`, `neurocodes.boolean`.*

## Summary

| # | Statement | Status | Used for |
|---|---|---|---|
| P1 | The relations of the taste code are the containments and disjointnesses of the neurons' taste sets | Known (specialisation of Curto et al. 2013) | `truth_relations`: the truth code's canonical form without running the CF algorithm on hundreds of neurons |
| P2 | Interval order ⇔ the taste code is realisable by intervals on a line through the tastes | Proved here (elementary) | Meaning of the palatability test |
| P3 | For a fixed order, least (weighted) flips to an interval matrix = row-wise maximum subarray; with log-odds weights it is the maximum-likelihood interval matrix | Proved here | `interval_cost`, weighted order ranking |
| P4 | Exact null for "rows are intervals" given row sizes; averaging identity over orders | Proved here | `violation_null_pvalue`; why the best order needs a Monte Carlo null |
| P5 | Boolean-rank generators may be taken to be intersections of rows; Boolean rank ≤ row rank, with strict inequality possible | Known (first part, standard); second part checked exhaustively for 4 columns | `boolean_rank` |
| P6 | Order recovery under entry noise: the best order is unchanged when fewer than half the "gap" entries are flipped; consistency rate | Proved here | Statistical interval order |
| P7 | Statistical Boolean rank k̂(τ) equals the true rank when flips ≤ τ < Δ − flips | Proved here | Statistical rank; why exact rank is useless on data |
| P8 | Exact test + dropout-corrected ratio for containments: level α under independence whatever the reference; consistent whenever δ_j < 1 − p_j (the plain test needs δ_j < r(1 − p_j)) | Proved here; checked numerically | `exact_corrected_containments` (W1 + W2) |
| P9 | Composite null κ̃ ≥ r as an odds-ratio null; exact for a fixed boundary, nested inside P8's test; plug-in level checked by simulation | Proved here (a–c); checked numerically (d) | `composite_containments` |
| P4d–e | Column-permutation tests of a hypothesised / best common order that keep dependence between neurons; exact (d), Monte Carlo (e) | Proved here; checked numerically | `order_permutation_null`, `best_common_order_null` |
| R | Boolean rank 4 is generic on 4 columns (94% of row families); a few flips push a rank-2 matrix to rank 3–4 | Checked numerically | Report the rank *profile*, not the exact rank |

The open part of OP8 is listed at the end.

## Setup

Let $S=\{1,\dots,m\}$ be the tastes ($m=4$: sucrose, NaCl, citric acid, quinine). Neuron $i$ has a *taste field* $U_i\subseteq S$, the tastes it responds to. Write $M\in\{0,1\}^{n\times m}$, $M_{it}=1$ iff $t\in U_i$. The **taste code** is
$$C_M=\{c_t : t\in S\}\cup\{\emptyset\},\qquad c_t=\{i: t\in U_i\},$$
one codeword per taste (a column of $M$) and the silent word for "no taste". This is the code of the receptive fields $U_i$ in the stimulus space $X=S\cup\{0\}$, where $0$ is "no taste".

## P1. Relations of the taste code (Known)

For disjoint $\sigma,\tau\subseteq[n]$, $x_\sigma\prod_{j\in\tau}(1-x_j)\in J_{C_M}$ iff $\bigcap_{i\in\sigma}U_i\subseteq\bigcup_{j\in\tau}U_j$ and $\sigma\neq\emptyset$.

*Proof.* The pseudo-monomial is 1 at $c_t$ iff $t\in\bigcap_\sigma U_i\setminus\bigcup_\tau U_j$, and 1 at $\emptyset$ iff $\sigma=\emptyset$. It lies in $J_C$ iff it vanishes on every codeword. ∎

This is the receptive-field dictionary of Curto, Itskov, Veliz-Cuba and Youngs (2013) for a finite stimulus space. Since the canonical form is the set of minimal pseudo-monomials in $J_C$, its degree-≤2 part is: $x_i$ for every non-responsive neuron; and, among responsive neurons, $x_ix_j$ when $U_i\cap U_j=\emptyset$ and $x_i(1-x_j)$ when $U_i\subseteq U_j$. `truth_relations` reads these off $M$ in $O(n^2m)$ (check 1 compares with the canonical-form algorithm).

So with 4 tastes the whole relation structure of the truth code is the containment order and disjointness graph of the rows of $M$. Questions about the code are questions about the Boolean matrix.

## P2. Interval orders (Proved here)

An ordering $\pi$ of $S$ is an **interval order** for $M$ if every row's ones are consecutive in $\pi$ (the consecutive-ones property for that order). Placing the tastes at points $x_{\pi(1)}<\dots<x_{\pi(m)}$ of a line, $C_M$ is realised by intervals ($U_i=I_i\cap\{x_t\}$ for intervals $I_i$, with "no taste" outside all of them) iff $\pi$ is an interval order. This is the finite analogue of 1-D convexity for place cells on a track (W5).

**Palatability hypothesis.** If gustatory cortex codes palatability, a neuron's field should be a range of palatability. The order sucrose < NaCl < citric acid < quinine (most to least palatable at the concentrations used) should then be an interval order, at least approximately. For $m=4$ the non-intervals in that order are $\{S,C\},\{S,Q\},\{N,Q\}$ and $\{S,N,Q\},\{S,C,Q\}$.

## P3. Flip cost for a fixed order (Proved here)

For a 0/1 row $r$ (already in the order $\pi$) and weights $w_t>0$, let $s_t=w_t$ if $r_t=1$ and $s_t=-w_t$ if $r_t=0$. The least total weight of entries to flip so that $r$ becomes an interval is
$$\mathrm{cost}_\pi(r)=\sum_{t:r_t=1}w_t-\max\Big(0,\ \max_{a<b}\sum_{a\le t<b}s_t\Big).$$

*Proof.* Turning $r$ into the indicator of $I=[a,b)$ flips the ones outside $I$ and the zeros inside, at cost $\sum_{r_t=1}w_t-\sum_{t\in I}s_t$; the empty interval costs $\sum_{r_t=1}w_t$. Minimise over $I$. ∎

The maximum subarray is found in $O(m)$ (Kadane), so the cost of an order for the whole matrix is $O(nm)$, and with $m=4$ all $m!/2=12$ orders are enumerated.

**Likelihood reading.** Suppose each observed entry $\hat M_{it}$ differs from the true entry independently with probability $e_{it}<1/2$, and the true matrix has interval rows in $\pi$. The log-likelihood of a candidate true matrix $X$ is a constant minus $\sum_{(i,t):X_{it}\neq\hat M_{it}}w_{it}$ with $w_{it}=\log\frac{1-e_{it}}{e_{it}}$. So the weighted flip cost with log-odds weights is minus the profile log-likelihood (up to a constant), the row-wise maximum-subarray solution is the maximum-likelihood interval matrix, and $\min_\pi$ of the total cost is the maximum-likelihood order. In the code the weights are $|z|$ of each entry's test (a proxy for log-odds, since the $e_{it}$ are not known).

## P4. Null distribution (Proved here)

(a) A uniformly random $k$-subset of $m$ points on a line is an interval with probability $(m-k+1)/\binom mk$: there are $m-k+1$ intervals of length $k$. So $q_k=1-(m-k+1)/\binom mk$ is the chance it is *not*; for $m=4$, $q_2=q_3=1/2$ and $q_0=q_1=q_4=0$.

(b) **Test.** Under the null that each row of $M$ is a uniformly random set of its observed size, independently across rows, the number of non-interval rows in a fixed order $\pi$ is a sum of independent Bernoulli($q_{k_i}$): a Poisson-binomial law, computed exactly by convolution. The p-value is $P(V\le V_{\text{obs}})$. The null keeps each neuron's breadth of tuning and asks only whether its tastes sit together in $\pi$. Rows of size 0, 1 or $m$ carry no information.

(c) **Averaging identity.** By symmetry, the fraction of the $m!$ orders in which a fixed $k$-set is not an interval also equals $q_k$. Hence for every $M$
$$\frac{1}{m!}\sum_\pi V_\pi(M)=\sum_i q_{k_i}=\mathbb E_{\text{null}}[V].$$
The average order is exactly as good as chance, so the *best* order always looks better than chance, and a test of "the best order beats chance" must use the null distribution of $\min_\pi V_\pi$ (Monte Carlo, `best_order_null`). The test of a *pre-specified* order (palatability) is exact.

(d) **Column-permutation test (keeps the dependence between neurons).** Tests (b) and (c) resample rows independently, so they treat neurons as independent. Neurons in one field of view share trial-to-trial gain and are not (open problem 2). Here is a test that never resamples rows. Take sessions $s=1,\dots,S$ with matrices $M_s$ ($m$ columns) and a hypothesised order $\pi_s$ for each, fixed before looking at the data. *Null:* the column labels of each session are exchangeable with respect to $M_s$: $\pi_s$ is a uniformly random order, independently across sessions. Equivalently, relabelling the stimuli of a session by a uniform permutation does not change the law of $M_s$. Write $V_s(\pi)$ for the number of non-interval rows of $M_s$ in order $\pi$ and $\Pi$ for the $m!/2$ orders up to reversal ($V_s(\pi)=V_s(\text{reverse }\pi)$).

*Claim.* Under this null, $V=\sum_s V_s(\pi_s)$ has the law of $\sum_s V_s(\sigma_s)$ with $\sigma_1,\dots,\sigma_S$ independent and uniform on $\Pi$. Hence $p=P(V\le V_{\rm obs})$, computed by convolving the $S$ empirical laws $\{V_s(\sigma):\sigma\in\Pi\}$, is an exact p-value: $P(p\le\alpha)\le\alpha$.

*Proof.* Conditionally on the unordered column set of each $M_s$, the null makes $\pi_s$ uniform on the $m!$ orders and independent across sessions; reversal does not change $V_s$, so $V_s(\pi_s)$ is uniform over the multiset $\{V_s(\sigma):\sigma\in\Pi\}$. Independence across sessions gives the convolution. The p-value is the null CDF evaluated at the observed statistic, which is valid (super-uniform) for any discrete law. ∎

What the null does and does not say: it does not assume anything about how the neurons of a session depend on one another, because rows are never resampled. It assumes that the *labels* carry no order information. The price is resolution: one session gives $p\ge 1/|\Pi|=1/12$ for $m=4$, so the test needs many sessions. By the averaging identity (c), the null mean of $V$ equals the same-sizes null mean of (b); only the variance differs, and it is larger when neurons are dependent.

(e) **Best common order.** For the *best* order shared by all sessions, the statistic is $\min_{\pi}\sum_s V_s(\pi)$, and the same null (each session's labels relabelled by an independent uniform permutation) gives its law. `best_common_order_null` draws it by Monte Carlo with p-value $(1+\#\{\text{sim}\le\text{obs}\})/(n_{\rm sim}+1)$, which is valid for i.i.d. draws from the null.

**Worked example (d).** Two sessions, $m=4$ stimuli $a<b<c<d$ on the hypothesised axis.
$M_1$ has rows $\{a,b\},\{b,c\},\{c,d\}$ and $M_2$ has rows $\{a,b\},\{a,b\}$ (two copies of the same neuron: maximal dependence). In the hypothesised order every row is an interval, so $V_{\rm obs}=0$. Over the 12 orders, $\{a,b\}$ is an interval in 6 (a 2-set of 4 points is an interval in half the orders, P4a). For $M_1$ the three rows are the edges of the path $a-b-c-d$; all three are intervals only in the order $abcd$ (and its reverse), so $V_1=0$ in 1 order of 12. For $M_2$ both rows are intervals together or not, so $V_2\in\{0,2\}$ with probability $1/2$ each. Then $p=P(V_1+V_2\le0)=\tfrac1{12}\cdot\tfrac12=1/24$. The same-sizes test (b) treats the two copies in $M_2$ as independent and gives $P(V\le 0)=2^{-5}=1/32$: smaller, because it counts the duplicated neuron twice. With $k$ copies (b) would give $2^{-(3+k)}$ while (d) stays at $1/24$.


## P5. Boolean rank

The Boolean rank of $M$ is the least $k$ with $M=B\circ C$ ($B$ $n\times k$, $C$ $k\times m$, Boolean product). Reading rows: the least number of *generators* $g_1,\dots,g_k\subseteq S$ such that every taste field is a union of generators. For taste, a generator is a "channel" (for example "palatable" = {sucrose} and "aversive" = {NaCl, citric acid, quinine}); rank 2 with those generators means every neuron is driven by the palatable channel, the aversive channel, or both.

(a) *Generators may be taken to be intersections of rows* (Known; the matrix form of "maximal bicliques suffice" for biclique covers). If $g$ is used by some row, replace it by $g'=\bigcap\{r: r\supseteq g\}$. Then $g'\subseteq r$ exactly for the rows $r\supseteq g$, so each row's union of usable generators can only grow and stays inside the row. `boolean_rank` therefore searches the intersection closure of the distinct rows by increasing size (check 4 confirms it against an unrestricted search).

(b) The Boolean rank is at most the number of union-irreducible elements of the union closure of the rows (the "row rank"), because those generate every row. The inequality can be strict: on 4 columns, the exhaustive check over all 32,767 families of rows finds rank < row rank in 22,118 of them (67%), and the smallest example is the rows $\{1\},\{0,1\},\{2\},\{0,2\}$ (rank 3 with generators $\{0\},\{1\},\{2\}$; row rank 4, because $\{0\}$ is not a union of rows).

**Remark R (Checked numerically).** Rank 4 is generic on 4 columns: 30,780 of 32,767 row families have it. A matrix with 4 tastes has rank 4 as soon as its rows include all four singletons, or all four 3-sets, and so on. On data, one false-positive neuron is enough. In check 6, three random flips in a 30-row rank-2 matrix raised its exact rank in every trial. The exact Boolean rank of an estimated matrix is therefore uninformative, and the results report the *rank profile* $k\mapsto$ least flips to rank $\le k$ instead.

## P6. Recovering the order from a noisy matrix (Proved here)

Let $\mathrm{cost}_\pi(M)$ be the least number of flips to make $M$ an interval matrix in $\pi$ (unit weights). It is the Hamming distance from $M$ to the set of $\pi$-interval matrices, so it is 1-Lipschitz: $|\mathrm{cost}_\pi(\hat M)-\mathrm{cost}_\pi(M)|\le d_H(\hat M,M)$.

**Proposition 6.** Let $M$ have interval order $\pi^\*$ (cost 0) and gap $\Gamma=\min_{\pi\neq\pi^\*,\overline{\pi^\*}}\mathrm{cost}_\pi(M)$. If $\hat M$ differs from $M$ in $F<\Gamma/2$ entries, then $\pi^\*$ is the unique best order for $\hat M$.

*Proof.* $\mathrm{cost}_{\pi^\*}(\hat M)\le F<\Gamma-F\le\mathrm{cost}_\pi(\hat M)$ for every other $\pi$. ∎

*Rate.* If entries are flipped independently with probability at most $e$ and $\Gamma\ge(2e+\delta)nm$, then $P(\text{wrong order})\le P(F\ge(e+\delta/2)nm)\le\exp(-nm\delta^2/2)$ by Hoeffding. So the maximum-flip-cost order is consistent as the number of neurons grows, provided the other orders' costs grow linearly in $n$, that is, a positive fraction of neurons have fields of size 2 or 3 that discriminate between orders. The same argument with weights gives the weighted version. Check 5 verifies the deterministic statement on a planted matrix.

## P7. Statistical Boolean rank (Proved here)

Let $\Delta_k(M)$ be the least number of flips to reach Boolean rank $\le k$ (also a Hamming distance to a set, so 1-Lipschitz). For a tolerance $\tau$, define $\hat k(\tau)=\min\{k:\Delta_k(\hat M)\le\tau\}$.

**Proposition 7.** If $M$ has Boolean rank $r$ and $\hat M$ differs from it in $F$ entries with $F\le\tau<\Delta_{r-1}(M)-F$, then $\hat k(\tau)=r$.

*Proof.* $\Delta_r(\hat M)\le\Delta_r(M)+F=F\le\tau$, and $\Delta_{k}(\hat M)\ge\Delta_{r-1}(M)-F>\tau$ for $k<r$ since $\Delta_k\ge\Delta_{r-1}$. ∎

So rank is recoverable when the structure that needs the $r$-th generator is supported by more than $2F$ entries. In the taste data, $\tau$ should be the number of misclassified entries of $\hat M$. False discoveries are bounded by the FDR ($\approx q\cdot$#ones), but misses are not controlled, which is why the results only report $\hat k$ at a few tolerances (see the open problems).

## P8. Combining W1's exact test with W2's dropout correction (Proved here)

Single-trial codes have one row per trial. Take rows $1,\dots,T$ independent and identically distributed, and fix neurons $i\neq j$. Let $V=\#\{t: i\text{ on},\ j\text{ off}\}$, $n_i=\#\{i\text{ on}\}$, $K_j=\#\{j\text{ off}\}$, and $p=P(\mathrm{Hyp}(T,K_j,n_i)\le V)$ (Fisher's exact lower tail; the two-factor case of the calibration note's Theorem 15). Let $\hat\delta_j$ be the share of $j$'s reference trials on which $j$ is off, and
$$\tilde\kappa=\frac{V/T-\hat p_i\hat\delta_j}{\hat p_i(1-\hat p_j-\hat\delta_j)}$$
the dropout-corrected ratio (dropout note, Theorem D1). The test accepts $U_i\subseteq U_j$ when $p\le\alpha$ and $\tilde\kappa\le r$.

**Proposition 8.** (a) If $i$ and $j$ are independent, $P(\text{accept})\le\alpha$, whatever the reference trials and however $\hat\delta_j$ was obtained.
(b) Under the bit-flip model of the dropout note, if $U_i\subseteq U_j$, $j$'s dropout is $\delta_j<1-p_j$, $\hat\delta_j\to\delta_j$ and $p_i>0$, then $P(\text{accept})\to1$ as $T\to\infty$, for every $r>0$ and $\alpha>0$.

*Proof.* (a) Under independence and i.i.d. rows, conditionally on the two margins the set of trials where $i$ is on is a uniform $n_i$-subset, independent of the set where $j$ is off, so $V$ is hypergeometric and $p$ is a valid p-value: $P(p\le\alpha\mid n_i,K_j)\le\alpha$. Acceptance is contained in $\{p\le\alpha\}$. (b) $\tilde\kappa\to0<r$ by Theorem D1 and the law of large numbers. The raw ratio converges to $\delta_j/(1-p_j)<1$, so $V$ falls short of its hypergeometric mean by a constant fraction of $T$, and Fisher's tail $p\to0$ exponentially (Hoeffding's bound holds for the hypergeometric). ∎

So the evidence comes from W1 (an exact, valid test of independence) and the containment criterion from W2 (an effect size that ignores $j$'s dropout). The plain test accepts only when the *raw* ratio is below $r$, so it is blocked for $\delta_j>r(1-p_j)$ (Corollary 3.1 of the main notes); the combined test is not. The cross-fitted reference used for taste does not affect (a); it matters only for (b), through $\hat\delta_j$. Check 7 verifies the level and the power beyond the plain test's barrier by simulation.

## P9. A containment test of the composite null κ̃ ≥ r (Proved here, (d) checked numerically)

P8 tests independence. Its false acceptances on taste data (results-taste §6) are dependent pairs whose fields overlap without nesting, so a test whose null is "the corrected ratio is at least $r$" was the proposed fix. Setting as in P8: rows i.i.d., neurons $i\neq j$, $\pi_{ab}=P(i=a,\ j=b)$, $p_i=P(i\text{ on})$, $p_j=P(j\text{ on})$, $j$'s dropout $\delta_j<1-p_j$.

**Definitions.** The *corrected ratio* is $\tilde\kappa=(\pi_{10}-p_i\delta_j)/(p_i(1-p_j-\delta_j))$ (dropout note, Theorem D1; 0 for a containment, 1 under independence). The *composite null* is $H_r:\tilde\kappa\ge r$. Its *boundary* is $\pi_{10}=b_r:=p_i(\delta_j+r(1-p_j-\delta_j))$. The *odds ratio of the violation cell* is $\omega=\pi_{10}\pi_{01}/(\pi_{11}\pi_{00})$, and $\omega_r$ is its value on the boundary with the margins fixed (`boundary_odds`).

**Proposition 9.** (a) Conditionally on the margins $n_i=\#\{i\text{ on}\}$ and $K_j=\#\{j\text{ off}\}$, the violation count $V$ has Fisher's noncentral hypergeometric law, $P(V=k)\propto\binom{K_j}{k}\binom{T-K_j}{n_i-k}\omega^k$, which is stochastically increasing in $\omega$. So for a fixed $\omega_0$ the p-value $p=P_{\omega_0}(V\le V_{\rm obs})$ is exact for the null $\omega\ge\omega_0$.
(b) With the margins $p_i,p_j$ fixed, $\omega$ is strictly increasing in $\pi_{10}$ on the feasible range $(\max(0,p_i-p_j),\ \min(p_i,1-p_j))$. Hence $H_r\iff\omega\ge\omega_r(p_i,p_j,\delta_j)$, and $\omega_r$ increases with $r$ and with $\delta_j$ (for $r<1$).
(c) For $r<1$, $\omega_r<1$, so the composite p-value is at least Fisher's exact p-value of P8: every pair the composite test accepts at level $\alpha$ is also rejected as independent at level $\alpha$. At $r=1$ and $\delta_j=0$, $\omega_r=1$ and the two tests coincide.
(d) The test used on data plugs in $\hat p_i=n_i/T$, $\hat p_j$ and $\hat\delta_j$, so it is not exact. Under the bit-flip model with $\hat\delta_j$ from $j$'s field trials, its rejection rate on the boundary $\tilde\kappa=r=0.3$ was at most 0.035 at nominal 0.05 over $T\in\{40,80,160\}$, three margin pairs and $\delta\in\{0,0.3,0.5\}$ (400 draws each); Check 8 repeats three of these settings.

*Proof.* (a) Given the margins, the probability of a table with $V=k$ is proportional to $\pi_{10}^k\pi_{11}^{n_i-k}\pi_{00}^{K_j-k}\pi_{01}^{T-K_j-n_i+k}$ times the number of tables, which is $\binom{K_j}{k}\binom{T-K_j}{n_i-k}$ up to a factor free of $k$; collecting the powers of $k$ gives $\omega^k$. The ratio $P_{\omega'}(V=k)/P_\omega(V=k)\propto(\omega'/\omega)^k$ is increasing in $k$ for $\omega'>\omega$ (monotone likelihood ratio), so the lower tail $P_\omega(V\le v)$ is decreasing in $\omega$ and its largest value over $\{\omega\ge\omega_0\}$ is at $\omega_0$ (Lehmann and Romano, *Testing Statistical Hypotheses*, §4.5–4.6, for the conditional test of an odds ratio). (b) With the margins fixed, $\pi_{11}=p_i-\pi_{10}$, $\pi_{01}=p_j-p_i+\pi_{10}$, $\pi_{00}=1-p_j-\pi_{10}$. The numerator $\pi_{10}\pi_{01}$ is increasing and the denominator $\pi_{11}\pi_{00}$ is positive and decreasing in $\pi_{10}$ on the feasible range. $\tilde\kappa$ is increasing in $\pi_{10}$, so $\tilde\kappa\ge r\iff\pi_{10}\ge b_r\iff\omega\ge\omega_r$. $b_r=p_i(r(1-p_j)+(1-r)\delta_j)$ increases in $r$ (because $1-p_j-\delta_j>0$) and in $\delta_j$ (for $r<1$). (c) Independence is $\pi_{10}=p_i(1-p_j)$, where $\omega=1$. $b_r<p_i(1-p_j)\iff(1-r)\delta_j<(1-r)(1-p_j)$, which holds, so $\omega_r<1$ by (b), and by (a) $P_{\omega_r}(V\le v)\ge P_1(V\le v)$. ∎

**Worked example.** $T=40$ trials; neuron $i$ is on in $n_i=10$, $j$ is off in $K_j=24$ (so $\hat p_i=0.25$, $\hat p_j=0.4$), and $V=1$ trial has $i$ on with $j$ off. Take $\hat\delta_j=0.2$ and $r=0.3$. The corrected ratio is $\tilde\kappa=(1/40-0.25\cdot0.2)/(0.25\cdot0.4)=-0.25$, below $r$. The boundary is $b_r=0.25(0.2+0.3\cdot0.4)=0.08$, so $\pi_{11}=0.17$, $\pi_{01}=0.23$, $\pi_{00}=0.52$ and $\omega_r=0.08\cdot0.23/(0.17\cdot0.52)\approx0.208$. Fisher's test (P8) asks how surprising $V\le1$ is when $\omega=1$; the composite test asks how surprising it is when $\omega=0.208$, i.e. when $i$ falls outside $j$'s corrected field on 30% of its trials. Numerically, Fisher's tail is $P_1(V\le1)\approx3.3\cdot10^{-4}$, so P8 accepts at $\alpha=10^{-3}$ (and $\tilde\kappa<r$), while the composite tail is $P_{0.208}(V\le1)\approx0.095$, so the composite test does not: ten trials of $i$ are too few to tell a containment from a 30% overlap. The second tail is larger, so the composite test needs stronger evidence, and it asks the question we want ("is the overlap nearly a containment?") rather than "are they dependent?".

**What happened on data** (results-taste §7): the composite test is more precise than P8 but not by much (persistent relations 87% vs 79%) and recovers 4–9× fewer containments. So most of P8's false acceptances are *not* explained by testing the wrong null. The first step that fails is the assumption that the trial-averaged truth code and the plug-in $\hat\delta_j$ are accurate enough for precision to measure the test; see open problem 5.

## How this enters the software

- `truth_relations(M)` (P1) gives the truth code's relations for the single-trial recovery check.
- `rank_orders(M, weights)` (P3) ranks all 12 orders by flip cost and violations; `violation_null_pvalue` (P4b) tests the palatability order exactly; `best_order_null` (P4c) handles the best order.
- `boolean_rank` (P5a) and `rank_profile` / `best_factorization` (P7) give the exact rank, the profile and the generators.
- `exact_corrected_containments` (P8) combines W1's exact p-value with W2's corrected ratio; `composite_containments` (P9) tests the composite null κ̃ ≥ r; `response_threshold_sweep` runs W1, W2, the combination and (with `tests=`) the composite test across activity thresholds (W3).
- `order_permutation_null` (P4d) and `best_common_order_null` (P4e) are the dependence-preserving order tests.
- `field_noise` estimates each neuron's single-trial dropout δ and false-positive rate ε against its taste field. These are the quantities of Theorem 3 of the main notes, measured directly because trials are labelled (input for W2).

## Open (OP8 continues)

1. **Entry error rates.** P3 and P7 need the misclassification probabilities $e_{it}$ of $\hat M$. False positives are controlled by BH; misses depend on effect size and trial count. Wanted: an estimate of $e_{it}$ (or of the total $F$) from trials, for example from the sign-flip null and a fitted effect-size distribution. This would give log-odds weights and a principled $\tau$.
2. **Dependence across neurons.** P4's null treats rows as independent. *Partly done:* the column-permutation tests P4d–e keep the dependence for the order tests (results-taste §8). Still open: the same for the Boolean-rank profile (P7), and a test with finer resolution than $1/12$ per session.
3. **Graded orders.** *First pass done* (results-taste §8): sucrose-concentration fields are not intervals of concentration beyond chance; sucrose:NaCl mixture fields are, in stimulation trials only. Open: a model of graded fields (monotone vs band) with dropout, and whether the stimulation effect replicates.
4. **Rank under the palatability hypothesis.** If fields are intervals in a 4-point order, the Boolean rank is at most 4 and the generators can be taken to be intervals. Which rank-2 interval factorizations are consistent with a "palatable vs aversive" two-channel model, and is that model testable with the profile $\Delta_k$?
5. **Why the composite test is not more precise.** P9 removes only part of P8's false acceptances (results-taste §7). Two candidate causes, not yet separated: (i) the truth code from trial-averaged fields at BH 0.05 misses weak responses, so some "false" acceptances are true; (ii) the cross-fitted reference over-includes trials, inflating $\hat\delta_j$ and hence $\omega_r$ (P9b), which makes the plug-in test anti-conservative. A check: re-score with a stricter and a looser truth code, and with $\hat\delta_j$ from a held-out third of trials.
