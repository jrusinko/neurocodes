# Chapter 9. Case study: taste (W7)

*Sources: [results-taste.md](../../results-taste.md), [theory/taste-boolean-structure.md](../../theory/taste-boolean-structure.md), [next-sense-taste.md](../../next-sense-taste.md). PRs #12, #25, #33. The pooled p-values of §9.3–9.4 assume neurons are independent and are provisional. Labels as in the [manuscript README](../README.md#status-labels).*

## 9.1 Taste as a code

**Data.** DANDI 002009: two-photon calcium imaging of mouse gustatory cortex, 26 palatability sessions, 16 mice, 5,038 neurons. Each session has 4 tastants (sucrose, NaCl, citric acid, quinine) × 24 trials, 12 control and 12 with locus-coeruleus (LC) stimulation per tastant; 21 sessions from ChrimsonR mice and 5 from tdTomato (light-only) controls.

**Taste fields.** A neuron's *taste field* is the set of tastes it responds to: an exact one-sided sign-flip test over 12 trials, discoveries at BH-FDR 0.05. Calcium lags spikes, so the epochs are shifted: early 0.5–1.0 s, late 1.0–2.5 s after delivery. The neurons × tastes matrix $M$ is the code of the taste fields.

**Relations.** The relations of this code are the containments and disjointnesses of the neurons' taste sets **[cited]** (specialisation of Curto et al. 2013; P1). So the truth code's canonical form can be read off $M$ directly.

## 9.2 Who responds to what

Calcium-late epoch, control trials: 1,896 of 4,200 ChrimsonR neurons (45%) and 438 of 838 tdTomato neurons (52%) respond to at least one taste. Of responsive ChrimsonR neurons, 37% respond to 3–4 tastes, narrower than the about 66% of Levitan et al. (2019). The most common fields are all four tastes (302), sucrose only (268), citric acid only (176), quinine only (165) **[numerical, data]**.

## 9.3 A one-dimensional order

With four tastes, "receptive fields are intervals on a line" means: some order of the tastes makes every neuron's taste set consecutive.

**Proposition 9.1 [proved] (P2).** $M$ has an interval order iff the taste code is realisable by intervals on a line through the tastes.

**Proposition 9.2 [proved] (P3, P4, P6).** For a fixed order, the fewest (weighted) flips to an interval matrix is a row-wise maximum subarray, and with log-odds weights it is the maximum-likelihood interval matrix. The number of non-interval rows has an exact null given row sizes. The best order is unchanged when fewer than half of the "gap" entries are flipped.

**Finding [numerical, data].** In every epoch, condition and group, the best of the 12 orders is **NaCl – sucrose – citric acid – quinine**, far below the null for the best order (calcium-late ChrimsonR control: 285 non-interval neurons against 428 ± 9, $p\le0.002$). The palatability order (sucrose at one end) beats chance only in the late epoch of ChrimsonR mice, and by much less. The order is stronger late (margin about 16 sd) than early (about 4 sd). Per session it is noisier: best or tied in 7 of 20 ChrimsonR and 2 of 4 tdTomato sessions.

*Reading.* This is a statement about how taste fields intersect, not about hedonic value. Sucrose sits between NaCl and the acids: the common two- and three-taste fields ({NaCl, sucrose}, {sucrose, citric}, {citric, quinine}, ...) are all intervals in this order.

## 9.4 Boolean rank

**Remark 9.3 [numerical, exhaustive] (R).** Boolean rank 4 is generic on 4 columns: 30,780 of 32,767 row families have it, and a few flips push a rank-2 matrix to rank 3–4. Exact rank is uninformative on data; in the late epoch it is 4 in 45 of 50 session-conditions.

**Proposition 9.4 [proved] (P7).** A statistical Boolean rank $\hat k(\tau)$ equals the true rank when the number of flips $F$ satisfies $F\le\tau<\Delta_{r-1}(M)-F$.

**Finding [numerical, data].** Pooled flips needed to reach rank ≤ k, as a share of the ones of $M$ (late, control, ChrimsonR): 100%, 44%, 25%, 12%, 0% for k = 0, …, 4. The best rank-2 factorisation in the late epoch is {sucrose} + {NaCl, citric acid, quinine} in 9 of 20 ChrimsonR sessions, the palatable/aversive split. The early epoch has no dominant pair (closer to an identity code).

## 9.5 Single-trial relations

A neuron is active on a trial when its response exceeds the 95th percentile of its own pre-delivery fluctuations. Single trials are noisy: median dropout 0.48, median false-positive rate 0.20 (ChrimsonR late control), so the plain test is blocked by the barrier of Corollary 2.6 ($\delta_j\approx0.5>0.2$) **[numerical, data]**.

| Test (calcium-late, control, α = 10⁻³) | Containments recovered | Precision |
|---|---|---|
| Poisson test | 52 | 85% |
| W1 exact conditional (Chapter 3) | 1,483 | 88% |
| W2 dropout-aware, cross-fitted reference (Chapter 4) | 2,544 | 84% |
| W2, persistent across activity thresholds (Chapter 5) | 1,282 | 91% |
| W1 + W2 combined, best threshold | 3,803 | 73% |

Out of 107,985 true containments **[numerical, data]**. For the Poisson and W1 rows, precision counts all accepted relations of degree ≤ 2 (Type 1 and Type 2), as in the results page. Recall is low (2.4% for W2): most true containments involve neurons active on few trials.

**Proposition 9.5 [proved] (P8).** The combined test (W1's exact p-value as evidence, W2's corrected ratio as criterion) is level $\alpha$ under independence whatever the reference trials, and consistent whenever $\delta_j<1-p_j$ (the plain test needs $\delta_j<r(1-p_j)$).

Its lower precision is not chance: it tests "are these neurons dependent?", not "is this a containment?", so overlapping but non-nested pairs pass. A test of the composite null $\tilde\kappa\ge r$ would fix this; it is open.

## 9.6 What dimension does taste live in?

For place cells the stimulus space is known and the code's dimension can be checked against it (Chapter 7). For taste, the four tastants are four points of an unknown space, so every taste field is a subset of four points and "convexity" of a field cannot be tested from these sessions alone. What the analyses so far *do* say:

- the intersection pattern of taste fields is far closer to a one-dimensional chain than chance, with the chain NaCl – sucrose – citric acid – quinine;
- the dominant two-generator description late in the response is sucrose against the rest.

Whether there is an overarching taste map in which these four regions sit, the way place fields tile an environment, and whether overlapping firing marks regions *between* the basic tastes rather than two tastes at once, needs stimuli between the tastants: mixtures and concentration series. The project is reworking its analysis plan around this question in a separate thread; this chapter will take up its results.

## Open

Entry error rates for log-odds weights; a trial-permutation null that keeps dependence between neurons; mixture and concentration sessions (interval fields along a known 1-D axis); the composite-null containment test. In the published file, stimulation trials are not in acquisition order, so LC stimulation cannot be separated from time in session.
