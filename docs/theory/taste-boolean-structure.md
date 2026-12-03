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

## How this enters the software

- `truth_relations(M)` (P1) gives the truth code's relations for the single-trial recovery check.
- `rank_orders(M, weights)` (P3) ranks all 12 orders by flip cost and violations; `violation_null_pvalue` (P4b) tests the palatability order exactly; `best_order_null` (P4c) handles the best order.
- `boolean_rank` (P5a) and `rank_profile` / `best_factorization` (P7) give the exact rank, the profile and the generators.
- `exact_corrected_containments` (P8) combines W1's exact p-value with W2's corrected ratio; `response_threshold_sweep` runs W1, W2 and the combination across activity thresholds (W3).
- `field_noise` estimates each neuron's single-trial dropout δ and false-positive rate ε against its taste field. These are the quantities of Theorem 3 of the main notes, measured directly because trials are labelled (input for W2).

## Open (OP8 continues)

1. **Entry error rates.** P3 and P7 need the misclassification probabilities $e_{it}$ of $\hat M$. False positives are controlled by BH; misses depend on effect size and trial count. Wanted: an estimate of $e_{it}$ (or of the total $F$) from trials, for example from the sign-flip null and a fitted effect-size distribution. This would give log-odds weights and a principled $\tau$.
2. **Dependence across neurons.** P4's null treats rows as independent. Neurons in one field of view share trial-to-trial gain, so the exact p-values are optimistic when pooled. A trial-level permutation that keeps the joint structure is needed for the pooled test.
3. **Graded orders.** With the mixture and concentration sessions of 002009, the stimulus set is a 1-parameter family, so the interval question becomes OP6 for a known order. Test whether fields are intervals of sucrose concentration.
4. **Rank under the palatability hypothesis.** If fields are intervals in a 4-point order, the Boolean rank is at most 4 and the generators can be taken to be intervals. Which rank-2 interval factorizations are consistent with a "palatable vs aversive" two-channel model, and is that model testable with the profile $\Delta_k$?
