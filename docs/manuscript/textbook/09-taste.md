# Chapter 9. Case study: taste (W7)

*Sources: [results-taste.md](../../results-taste.md), [theory/taste-boolean-structure.md](../../theory/taste-boolean-structure.md), [next-sense-taste.md](../../next-sense-taste.md). PRs #12, #25, #33 (W7) and #42 (W10). The pooled p-values of §9.3–9.4 assume neurons are independent and are provisional. Labels as in the [manuscript README](../README.md#status-labels).*

*Worked examples: [`worked_examples.py`](worked_examples.py) `9`, on toy matrices; they are not data.*

## 9.0 Definitions

- **Tastant, trial, epoch.** A tastant is a delivered solution; a trial is one delivery; the *early* (0.5–1.0 s) and *late* (1.0–2.5 s) epochs are windows after delivery, shifted for calcium lag.
- **Response and taste field.** Neuron $i$ *responds* to taste $t$ if its mean response on $t$'s control trials exceeds baseline by the one-sided sign-flip test below, with Benjamini–Hochberg FDR 0.05 across neurons and tastes. Its *taste field* is the set of tastes it responds to.
- **Sign-flip test.** Under the null of no response, each trial's (response − baseline) difference is symmetric about 0, so flipping signs at random gives the null law of the mean; with 12 trials all $2^{12}$ sign patterns can be enumerated, which makes the test exact.
- **Neurons × tastes matrix** $M$: $M_{it}=1$ iff $t$ is in $i$'s taste field. It is the code of the taste fields, one codeword per neuron's field read the other way: rows are neurons, columns are tastes.
- **Interval order.** An order of the four tastes in which every row of $M$ is consecutive (C1P, §7.0). There are $4!/2=12$ orders up to reversal. A *non-interval row* in an order is a neuron whose field has a gap.
- **Boolean rank.** The least $k$ such that every row of $M$ is a union of some of $k$ fixed taste sets (the *factors*). **Statistical Boolean rank** $\hat k(\tau)$: the least $k$ reachable with at most $\tau$ flips.
- **Single-trial code.** One codeword per trial: the neurons whose response on that trial exceeds the 95th percentile of their own pre-delivery fluctuations. Here dropout and false-positive rates are per trial: a responsive neuron silent on a trial of its taste, or active on a trial of another.
- **Noise correlation.** The correlation across trials of the *same* taste between two neurons' responses; it measures shared trial-to-trial variability, not shared tuning.
- **Map model (W10).** Taste fields are regions of an unknown perceptual space; a delivered taste lands at a point that jitters from trial to trial; a neuron fires when the point is in its field. *Field-boundary normal* $n_i$: the outward normal of $i$'s field boundary at the taste's point.

## 9.1 Taste as a code

**Data.** DANDI 002009 [@dandi002009]: miniscope calcium imaging of mouse gustatory cortex, 26 palatability sessions, 16 mice, 5,038 neurons. Each session has 4 tastants (sucrose, NaCl, citric acid, quinine) × 24 trials, 12 control and 12 with locus-coeruleus (LC) stimulation per tastant; 21 sessions from ChrimsonR mice and 5 from tdTomato (light-only) controls.

**Taste fields.** A neuron's *taste field* is the set of tastes it responds to: an exact one-sided sign-flip test over 12 trials, discoveries at BH-FDR 0.05. Calcium lags spikes, so the epochs are shifted: early 0.5–1.0 s, late 1.0–2.5 s after delivery. The neurons × tastes matrix $M$ is the code of the taste fields.

**Relations.** The relations of this code are the containments and disjointnesses of the neurons' taste sets **[cited]** (specialisation of Curto et al. 2013; P1). So the truth code's canonical form can be read off $M$ directly.

## 9.2 Who responds to what

Calcium-late epoch, control trials: 1,896 of 4,200 ChrimsonR neurons (45%) and 438 of 838 tdTomato neurons (52%) respond to at least one taste. Of responsive ChrimsonR neurons, 37% respond to 3–4 tastes, narrower than the about 66% of Levitan et al. (2019). The most common fields are all four tastes (302), sucrose only (268), citric acid only (176), quinine only (165) **[numerical, data]**.

## 9.3 A one-dimensional order

With four tastes, "receptive fields are intervals on a line" means: some order of the tastes makes every neuron's taste set consecutive.

**Proposition 9.1 [proved] (P2).** $M$ has an interval order iff the taste code is realisable by intervals on a line through the tastes.

**Proposition 9.2 [proved] (P3, P4, P6).** For a fixed order, the fewest (weighted) flips to an interval matrix is a row-wise maximum subarray, and with log-odds weights it is the maximum-likelihood interval matrix. The number of non-interval rows has an exact null given row sizes. The best order is unchanged when fewer than half of the "gap" entries are flipped.

> **Worked example 9.A (scoring the 12 orders).** Seven toy neurons with fields {NaCl, sucrose}, {sucrose, citric}, {citric, quinine}, {NaCl, sucrose, citric}, all four, {sucrose} and {quinine} (the kinds of field common in the data). Count the non-interval rows in each order (`order_score(...).violations`):
>
> | order | non-interval rows |
> |---|---|
> | NaCl – sucrose – citric – quinine | **0** |
> | sucrose – NaCl – citric – quinine (palatability, sucrose at one end) | 1 ({sucrose, citric} has a gap at NaCl) |
> | citric – sucrose – NaCl – quinine | 1 ({citric, quinine} has a gap) |
> | the other 9 orders | 2–4 |
>
> On data the same count is compared with its null: shuffle each neuron's field among taste sets of the same size, and ask how many non-interval rows the *best* of the 12 orders has by chance (428 ± 9 for calcium-late ChrimsonR control, against 285 observed).
>
> **Worked example 9.B (the smallest sign-flip p-value).** With 12 trials there are $2^{12}=4096$ sign patterns, so the smallest attainable one-sided p-value is $2^{-12}=2.4\times10^{-4}$, reached when all 12 trials are above baseline and no other pattern gives as large a mean. That is enough to pass FDR 0.05 across thousands of neuron–taste tests only for strong, consistent responses.

**Finding [numerical, data].** In every epoch, condition and group, the best of the 12 orders is **NaCl – sucrose – citric acid – quinine**, far below the null for the best order (calcium-late ChrimsonR control: 285 non-interval neurons against 428 ± 9, $p\le0.002$). The palatability order (sucrose at one end) beats chance only in the late epoch of ChrimsonR mice, and by much less. The order is stronger late (margin about 16 sd) than early (about 4 sd). Per session it is noisier: best or tied in 7 of 20 ChrimsonR and 2 of 4 tdTomato sessions.

*Reading.* This is a statement about how taste fields intersect, not about hedonic value. Sucrose sits between NaCl and the acids: the common two- and three-taste fields ({NaCl, sucrose}, {sucrose, citric}, {citric, quinine}, ...) are all intervals in this order.

## 9.4 Boolean rank

**Remark 9.3 [numerical, exhaustive] (R).** Boolean rank 4 is generic on 4 columns: 30,780 of 32,767 row families have it, and a few flips push a rank-2 matrix to rank 3–4. Exact rank is uninformative on data; in the late epoch it is 4 in 45 of 50 session-conditions.

**Proposition 9.4 [proved] (P7).** A statistical Boolean rank $\hat k(\tau)$ equals the true rank when the number of flips $F$ satisfies $F\le\tau<\Delta_{r-1}(M)-F$.

> **Worked example 9.C (rank 2, and one entry that breaks it).** Rows {sucrose}, {NaCl, citric, quinine}, {NaCl, citric, quinine}, {sucrose}: Boolean rank 2, with factors {sucrose} and {NaCl, citric, quinine} (the palatable/aversive split). Add one neuron with field {NaCl, sucrose}: it is not a union of the two factors (it would need all of {NaCl, citric, quinine}), and the rank becomes 3 (`boolean_rank`). One noisy row is enough, which is why exact rank is uninformative (Remark 9.3) and $\hat k(\tau)$ counts how many flips each rank costs.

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

## 9.6 What dimension does taste live in? (W10)

*Source: [theory/perceptual-space.md](../../theory/perceptual-space.md) (PR #42). Its proofs have not been read by a separate session or a person, and no data analysis has been run yet.*

For place cells the stimulus space is known and the code's dimension can be checked against it (Chapter 7). For taste the space is hidden. "Dimension of a sense" can mean three things:

1. **Channel count**: the number of independent channels, which is what W7's Boolean rank measures (§9.4).
2. **Map dimension**: the dimension of a perceptual map that taste fields tile, as place fields tile a track. Overlapping firing then means "between" rather than "two tastes at once", and the map has a topology, an order and a metric.
3. **Population-state dimension**: the dimension of the cloud of population vectors, which mixes the map with time, behaviour and noise.

The code sees topology and order; angles need trial-to-trial variability.

**Proposition 9.6 [proved] (S1).** Any taste-field matrix on $m$ stimuli is realised by convex fields in $\mathbb R^2$ (stimuli in convex position), and in $\mathbb R^1$ exactly when it has an interval order. So four tastes alone cannot certify a map of dimension 3 or more. The finding of §9.3 says the four landmarks sit on a line more often than chance would allow, not that the map is a line.

**Proposition 9.7 [proved] (S2).** If fields are convex and a mixture of $a$ and $b$ lies on the segment between them, a neuron responding to both $a$ and $b$ responds to the mixture: no holes along a mixture or concentration series.

**Noise correlations measure angles.** Under a jitter model with rotation-invariant noise, the noise covariance of two neurons on one taste is $(\pi/2-\theta)/2\pi$, where $\theta$ is the angle between their field-boundary normals **[proved]** (S3a); for Gaussian jitter with any covariance, its sign is the sign of $n_i^{\top}\Sigma n_j$ **[cited]** (S3b, Plackett's identity). At most $d+1$ vectors in $\mathbb R^d$ have pairwise negative inner products, so $k$ neurons with pairwise negative noise correlations force map dimension at least $k-1$ **[cited]** (S4). A shared gain can hide negative correlations but cannot create them **[proved]** (S5), so negative correlations are not explained by arousal.

> **Worked example 9.D (angles to covariances).** By S3a, two neurons whose fields are left in the same direction ($\theta=0$) have noise covariance $+0.25$; perpendicular boundaries ($\theta=\pi/2$) give 0; $\theta=2\pi/3$ gives $-0.083$; opposite directions ($\theta=\pi$) give $-0.25$. So a negative noise correlation says the two fields lie on opposite sides of the taste's point.
>
> **Worked example 9.E (why $k$ negative correlations force dimension $k-1$).** The four unit vectors $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$ scaled by $1/\sqrt3$ (towards the corners of a tetrahedron) have pairwise inner products $-1/3$: four directions, pairwise "opposite", fit in $\mathbb R^3$. In $\mathbb R^2$ at most three directions can be pairwise at more than 90° (e.g. 120° apart), so four neurons with pairwise negative noise correlations on one taste would show a map of dimension at least 3.

**A betweenness test [numerical, simulation] (S6).** If sucrose lies between NaCl and citric acid (§9.3), then on sucrose trials neurons with fields {NaCl, sucrose} and {sucrose, citric acid} leave sucrose in opposite directions, so their noise correlation should be negative. The pre-specified test has level at most $\alpha$ under labelled lines with shared gain, and useful power when pooled over about 10 sessions; the power depends on the simulation's noise settings.

**Proposition 9.8 [proved] (S7).** On a round sphere (the surface of Henning's tetrahedron) with the four tastes spread around it, no field inside an open hemisphere contains all four tastes. The 302 neurons responding to all four tastes (§9.2) therefore weigh against a hollow-sphere map with hemispherically convex fields.

**What the data can test.** DANDI 002009 also has 20 mixture sessions (sucrose:NaCl 90:10 to 10:90) and 16 sucrose-concentration sessions (500 to 50 mM), 24 trials per stimulus. Neuron identities are per session, so comparisons across session types are at the population level only. The planned analyses (W10 in the plan) are not yet run.

## Exercises

1. In Example 9.A, add a neuron with field {NaCl, quinine}. Which order is now best, and does the table still single out NaCl – sucrose – citric – quinine?
2. Show that every 0/1 matrix with 4 columns has Boolean rank at most 4.
3. Why can a shared gain (all neurons up or down together on a trial) not create a negative noise correlation in the jitter model?

## Open

Entry error rates for log-odds weights; a trial-permutation null that keeps dependence between neurons; mixture and concentration sessions (interval fields along a known 1-D axis); the composite-null containment test. In the published file, stimulation trials are not in acquisition order, so LC stimulation cannot be separated from time in session.
