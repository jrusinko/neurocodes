# Chapter 3. Dependence and calibrated tests (W1)

*Source: [theory/calibration.md](../../theory/calibration.md) (Theorems 10–16). PRs #10, #21. Labels as in the [manuscript README](../README.md#status-labels).*

## 3.1 The problem

Spikes are smoothed over 0.2 s and binned at 50 ms, and place cells fire in bursts as the animal crosses the field. Activity therefore comes in episodes of tens of bins. A test that treats each bin as an independent chance to see a violation counts each episode many times, and its p-values are far too small.

**How bad.** Ten independent neurons, $P(\text{on})=0.05$, 20-bin episodes, 4,000 bins, $\alpha=10^{-3}$, $r=0.3$: the bin-level Poisson test calls 24.2% of the 45 pairs "disjoint". Thinned, episode and shift tests call 0.0% (900 pairs each) **[numerical, simulation]** (calibration note §3, check 3).

## 3.2 With independent bins, the old test was fine

**Theorem 3.1 [proved, from Hoeffding 1956 and Grace–Walsh–Szegő] (Theorem 10).** With independent bins, the Poisson p-value with the plug-in mean $\hat E$ is conservative for relations of every degree, wherever the test can accept ($O\le\hat E-1$, which holds when $\alpha\le e^{-1/(1-r)}$).

This settles open problem OP10. The original test's only defect is dependence between bins.

## 3.3 Three valid tests

**Theorem 3.2 [proved] (Theorem 11, thinning).** Keeping every $s$-th bin gives an exactly level-$\alpha$ test when activity is stationary and $(s-1)$-dependent.

**Theorem 3.3 [proved] (Theorem 12, circular shifts).** The per-relation circular-shift test is exactly level $\alpha$ when the shifted cells' laws are invariant under rotation, including the random-coset version for three or more cells. The stationary, non-cyclic case is supported by simulation only **[numerical, simulation]**.

**Proposition 3.4 [proved] (Proposition 13).** The shift test can never give $p$ below $(2g+1)/T$ when the two cells' activity is separated by $g$ bins. This is why shifts have little power on lap data, where neighbouring fields are close.

**Theorem 3.5 [proved] (Theorem 15, exact conditional p-values).** Under the hypotheses of Theorems 10, 11 and 14, the exact conditional law of the violation count given the margins is a valid p-value: Fisher's exact test for pairs, a recursion of hypergeometric laws for three or more factors. It is never larger than the Poisson bound where the test can accept.

The gain in power is large: on a simulated track, a disjoint pair at 40 laps is certified with probability 0.84 instead of 0.60, and a containment at 10 laps with probability 0.56 instead of 0.01 **[numerical, simulation]**. It is the default (`relation_tests(method="thinned", exact=True)`).

## 3.4 Three or more cells

For a triple, "fires less often together than if independent" can be driven by one cell that rarely fires. The leave-one-out (facet) baseline compares each factor against the product of the others.

**Theorem 3.6 [proved] (Theorem 14).** For degree ≥ 3 the leave-one-out baseline gives valid p-values under every method above, against the larger null "some factor is independent of the rest". It certifies that three sparse cells never fire together despite false positives, which the independence baseline cannot.

**Proposition 3.7 [proved by example] (Proposition 16).** The maximum of the per-factor p-values cannot be replaced by their mean: the mean can reject with probability near $d\alpha$.

## 3.5 Episodes are the unit of evidence

Counting violation *episodes* rather than bins is conservative in every simulation, and the most powerful method on short recordings, but has no proof **[conjectured]** (Poisson clumping heuristic; checked numerically).

**The practical rule [numerical, simulation].** A relation can be certified only when the expected number of violation episodes under independence is at least about $\ln(1/\alpha)\approx7$ at $\alpha=10^{-3}$, and power rises steeply between 10 and 30 expected episodes. On a linear track with 50 ms bins that is roughly 40 laps for two fields each covering 20% of the track (exact thinned test), against about 10 laps (690 bins) that the bin-level count of Proposition 2.4 suggests.

## 3.6 What it did to the data

- **CA1 (DANDI 000044).** The pipeline's accepted relations fell from 5,761 to 115, precision rose from 0.82 to 0.89, strict Type-1 recall fell from 0.25 to 0.03. With exact conditional p-values: 227 relations, precision 0.88, strict Type-1 recall 0.04, still rising with laps **[numerical, data]**. Chapter 8.
- **Taste (DANDI 002009).** On trial-level codes (one row per trial, spacing 1), exact conditional p-values recover 1,483 containments at 88% precision, against 52 for the Poisson test **[numerical, data]**. Chapter 9.
- **Embedding dimension (DANDI 000552).** With calibrated held-out tests no session confirms a dimension above 1; the limit is effective sample size, not the test **[numerical, data]**. Chapter 7.

![Recall vs. laps, calibrated test and dropout-aware containment](../../figures/ca1_recall_vs_laps_calibrated.png)

## 3.7 What to report

Each accepted relation comes with $\hat\kappa$, its p-value, the violation episodes observed and expected, the spacing $s$ and $n_{\mathrm{eff}}=T/s$, and a "fragile" flag ($\hat\kappa>r/2$ or $p>\alpha/10$). A missing relation with few expected episodes means "not enough data", not "absent".

## Open

Validity of the episode test under mixing; a junction bound for shifts of stationary, non-cyclic processes; validity with a data-chosen spacing; an exact conditional test for degree ≥ 3 (as listed in the plan); a test of the composite null $\kappa\ge r'$ (Chapter 9 shows why it matters).
