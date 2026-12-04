# Chapter 3. Dependence and calibrated tests (W1)

*Source: [theory/calibration.md](../../theory/calibration.md) (Theorems 10–16). PRs #10, #21. Labels as in the [manuscript README](../README.md#status-labels). Worked examples: [`worked_examples.py`](worked_examples.py) `3`; they illustrate the definitions and are not the note's checks.*

## 3.0 Definitions

- **p-value and level.** A test's p-value $P$ is *valid* (or the test is *level $\alpha$*) if $\Pr(P\le\alpha)\le\alpha$ under the null hypothesis for every $\alpha$; *exactly* level $\alpha$ if equality can hold; *conservative* if $\Pr(P\le\alpha)<\alpha$. *Calibration* is the check that the nominal $\alpha$ is the actual false-positive rate.
- **Null hypothesis here.** For a relation $f_{\sigma,\tau}$: the cells' activity patterns are independent (the event "$\sigma$ all on" is independent of "$\tau$ all off"). A small p-value says violations are rarer than independence predicts.
- **Episode.** A maximal run of consecutive bins in which a cell (or a violation pattern) is active. With 0.2 s smoothing and 50 ms bins, one pass through a place field is one episode of tens of bins.
- **$m$-dependent.** Everything up to bin $u$ is independent of everything from bin $u+m+1$ on, for every $u$ (block independence; that each pair of bins more than $m$ apart is independent is not enough).
- **Thinning with spacing $s$.** Keep bins $t\equiv t_0\pmod s$ and test on those only; $n_{\mathrm{eff}}=T/s$ bins remain. The default spacing is chosen from each cell's autocorrelation time.
- **Circular shift.** Rotate one cell's (or one group's) activity in time by a random offset, keeping its internal timing, and recompute the statistic; the shift p-value is the rank of the observed statistic among the shifted ones.
- **Exact conditional p-value.** Condition on the margins (how many bins each factor is on) and compute the exact law of the violation count. For a pair this is the hypergeometric law (Fisher's exact test): with $T$ bins, $K$ bins where cell $i$ is on and $m$ where cell $j$ is on, the co-firing count has $\Pr(X=k)=\binom{K}{k}\binom{T-K}{m-k}/\binom{T}{m}$.
- **Facet (leave-one-out) baseline.** For $f=x_\sigma$ with $|\sigma|\ge3$, compare the count with $N_{\sigma\setminus k}\,\hat p_k$ for each $k\in\sigma$ (co-firing of the others times $k$'s rate), take a p-value for each $k$, and report the largest.
- **Effective sample size.** The number of independent units the data are worth: $T/s$ after thinning, or roughly the number of episodes.

## 3.1 The problem

Spikes are smoothed over 0.2 s and binned at 50 ms, and place cells fire in bursts as the animal crosses the field. Activity therefore comes in episodes of tens of bins. A test that treats each bin as an independent chance to see a violation counts each episode many times, and its p-values are far too small.

> **Worked example 3.A (how a 20-bin episode inflates evidence).** Two independent cells, each on in 5% of $T=4000$ bins. Expected co-firing under independence is $E=Tp^2=10$ bins. Suppose none is observed. The bin-level Poisson p-value is $e^{-10}=4.5\times10^{-5}$: "certified disjoint". But if each cell's activity comes in 20-bin episodes, the data contain only about $E/L=0.5$ expected *co-firing episodes*, and seeing none has probability $e^{-0.5}=0.61$: no evidence at all. The ratio of the two, $e^{E(1-1/L)}=e^{9.5}\approx13{,}360$, is the factor of Theorem 2.9.

**How bad.** Ten independent neurons, $P(\text{on})=0.05$, 20-bin episodes, 4,000 bins, $\alpha=10^{-3}$, $r=0.3$: the bin-level Poisson test calls 24.2% of the 45 pairs "disjoint". Thinned, episode and shift tests call 0.0% (900 pairs each) **[numerical, simulation]** (calibration note §3, check 3).

> **Worked example 3.B (re-running that design).** `worked_examples.py` simulates four copies of this design (180 independent pairs, seed 3). The bin-level Poisson scan calls 56 of 180 pairs (31.1%) disjoint; the default calibrated test (`relation_tests(method="thinned", exact=True)`) calls none. The share differs from the note's 24.2% because this is a smaller run with its own episode model; the order of magnitude is the point.

## 3.2 With independent bins, the old test was fine

**Theorem 3.1 [proved, from Hoeffding 1956 and Grace–Walsh–Szegő] (Theorem 10).** With independent bins, the Poisson p-value with the plug-in mean $\hat E=T\prod_c N_c/T$ (the product of the factors' frequencies, the *product baseline*) is conservative for relations of every degree, wherever the test can accept ($O\le\hat E-1$, which holds when $\alpha\le e^{-1/(1-r)}$).

This settles open problem OP10. The original test's only defect is dependence between bins.

## 3.3 Three valid tests

**Theorem 3.2 [proved] (Theorem 11, thinning).** Keeping every $s$-th bin, with $s$ and the starting bin fixed before looking at the data, gives a test of level at most $\alpha$ when activity is stationary and $(s-1)$-dependent. It is not *exactly* level $\alpha$: it inherits the conservatism of Theorem 3.1. (The code's default spacing is chosen from the data, which the theorem does not cover; its calibration is checked by simulation.)

*Idea.* Bins $s$ apart are independent, so the thinned sequence satisfies the hypotheses of Theorem 3.1. The price is a factor $s$ in sample size: with episodes of 20 bins, 4,000 bins are worth about 200.

**Theorem 3.3 [proved] (Theorem 12, circular shifts).** The per-relation circular-shift test has level at most $\alpha$ when the cells' whole time series are independent of each other (not just within each bin) and the shifted cells' laws are invariant under rotation, including the random-coset version for three or more cells. With $M$ rotations the false-positive probability is at most $\lfloor\alpha M\rfloor/M$, which is below $\alpha$ unless $\alpha M$ is a whole number. The stationary, non-cyclic case is supported by simulation only **[numerical, simulation]**.

> **Worked example 3.F (level at most α, not exactly α).** Two cells, $T=250$ bins, so the two-cell shift test uses $M=250$ rotations, and $\alpha=0.01$. The p-value is the share of rotations whose co-firing count is at most the observed one, so it takes values $1/250,2/250,\dots$. It is $\le0.01$ only when it equals $1/250$ or $2/250$ (since $3/250=0.012$). Under the null the observed alignment is a uniformly chosen one of the 250, so (without ties) the probability of $p\le0.01$ is $2/250=0.008=\lfloor0.01\times250\rfloor/250$: the test rejects true nulls 0.8% of the time, not 1%. With ties it rejects even less often. This is why the theorems say "at most $\alpha$".

**Proposition 3.4 [proved] (Proposition 13).** The shift test can never give $p$ below $(2g+1)/T$ when the two cells' activity is separated by $g$ bins. This is why shifts have little power on lap data, where neighbouring fields are close.

> **Worked example 3.D (the shift floor).** Two cells whose activity is always at least $g=10$ bins apart, in $T=2000$ bins. Every shift by fewer than 10 bins in either direction (and by zero) also produces no co-firing, so at least $2g+1=21$ of the $T$ possible shifts are as extreme as the data, and $p\ge21/2000=0.0105$. At $\alpha=10^{-3}$ the pair can never be certified, however clearly disjoint.

**Theorem 3.5 [proved] (Theorem 15, exact conditional p-values).** Under the hypotheses of Theorems 10, 11 and 14, the exact conditional law of the violation count given the margins is a valid p-value: Fisher's exact test for pairs, a recursion of hypergeometric laws for three or more factors. It is never larger than the Poisson bound where the test can accept.

> **Worked example 3.C (Fisher against Poisson).** $T=200$ bins, each of two cells on in 40, co-firing observed once. Under independence $\hat E=40\times40/200=8$. Poisson: $\Pr(X\le1)=e^{-8}(1+8)=0.00302$. Exact (hypergeometric, `hyper_cdf(1, 200, 40, 40)`): $0.000599$, five times smaller. The Poisson law ignores that the margins are fixed: with only 200 bins and 40 of them taken by cell $i$, there is less room for chance co-firing than a Poisson count allows.

The gain in power is large: on a simulated track, a disjoint pair at 40 laps is certified with probability 0.84 instead of 0.60, and a containment at 10 laps with probability 0.56 instead of 0.01 **[numerical, simulation]**. It is the default (`relation_tests(method="thinned", exact=True)`).

## 3.4 Three or more cells

For a triple, "fires less often together than if independent" can be driven by one cell that rarely fires. The leave-one-out (facet) baseline compares each factor against the product of the others.

> **Worked example 3.E (why the facet baseline).** $T=10{,}000$ bins, three cells each on 10% of the time, never all three together. Cells 1 and 2 almost never co-fire ($N_{12}=5$, their fields barely touch), while 1–3 and 2–3 co-fire 100 times each. Against independence the triple's expected count is $T\,p^3=10$, so $p=e^{-10}=4.5\times10^{-5}$ and $x_1x_2x_3$ is "certified". But the fact is already explained by the near-disjointness of 1 and 2. The facet baseline asks, for each cell $k$, whether $k$ joins the other two less often than its rate predicts: the expected counts are $N_{12}p_3=0.5$, $N_{13}p_2=10$ and $N_{23}p_1=10$. The largest p-value is $e^{-0.5}=0.61$, so the triple is not certified as a relation of its own.

**Theorem 3.6 [proved] (Theorem 14).** For degree ≥ 3 the leave-one-out baseline gives valid p-values under every method above, against the larger null "some factor is independent of the rest". It certifies that three sparse cells never fire together despite false positives, which the independence baseline cannot.

**Proposition 3.7 [proved by example] (Proposition 16).** The maximum of the per-factor p-values cannot be replaced by their mean: the mean can reject with probability near $d\alpha$.

## 3.5 Episodes are the unit of evidence

Counting violation *episodes* rather than bins is conservative in every simulation, and the most powerful method on short recordings, but has no proof **[conjectured]** (Poisson clumping heuristic; checked numerically).

**The practical rule [numerical, simulation].** A relation can be certified only when the expected number of violation episodes under independence is at least about $\ln(1/\alpha)\approx7$ at $\alpha=10^{-3}$, and power rises steeply between 10 and 30 expected episodes. On a linear track with 50 ms bins that is roughly 40 laps for two fields each covering 20% of the track (exact thinned test), against about 10 laps (690 bins) that the bin-level count of Proposition 2.4 suggests.

*Reading the rule.* "7" is the never-violated case of Example 2.D with episodes in place of bins: $e^{-E}\le10^{-3}$ needs $E\ge6.9$. A 1.6 m track at 0.4 m/s gives 80 bins per lap, so 690 bins is about 9 laps (Example 8.D); counted in episodes rather than bins, the requirement is several times larger, which is where the 40 laps come from.

## 3.6 What it did to the data

- **CA1 (DANDI 000044).** The pipeline's accepted relations fell from 5,761 to 115, precision rose from 0.82 to 0.89, strict Type-1 recall fell from 0.25 to 0.03. With exact conditional p-values: 227 relations, precision 0.88, strict Type-1 recall 0.04, still rising with laps **[numerical, data]**. Chapter 8.
- **Taste (DANDI 002009).** On trial-level codes (one row per trial, spacing 1), exact conditional p-values recover 1,483 containments at 88% precision, against 52 for the Poisson test **[numerical, data]**. Chapter 9.
- **Embedding dimension (DANDI 000552).** With calibrated held-out tests no session confirms a dimension above 1; the limit is effective sample size, not the test **[numerical, data]**. Chapter 7.

*Reading.* Recall fell and precision rose on CA1: the old test's extra acceptances were mostly the episode artefact of Example 3.A, and what remains is what 30–50 laps can support. On taste, trials are already independent units (spacing 1), so calibration costs nothing and the exact p-value's extra power (Example 3.C) shows directly.

![Recall vs. laps, calibrated test and dropout-aware containment](../../figures/ca1_recall_vs_laps_calibrated.png)

## 3.7 What to report

Each accepted relation comes with $\hat\kappa$, its p-value, the violation episodes observed and expected, the spacing $s$ and $n_{\mathrm{eff}}=T/s$, and a "fragile" flag ($\hat\kappa>r/2$ or $p>\alpha/10$). A missing relation with few expected episodes means "not enough data", not "absent".

## Exercises

1. In Example 3.A, how many 20-bin episodes of each cell would be needed for a never-violated pair to be certified by the episode count at $\alpha=10^{-3}$?
2. Prove Proposition 3.4 for two cells whose activity is separated by $g$ bins on a circle of $T$ bins.
3. In Example 3.E, change $N_{12}$ to 100. What do the three facet expected counts become, and is the triple certified?

## Open

Validity of the episode test under mixing; a junction bound for shifts of stationary, non-cyclic processes; validity with a data-chosen spacing; an exact conditional test for degree ≥ 3 (as listed in the plan); a test of the composite null $\kappa\ge r'$ (Chapter 9 shows why it matters).
