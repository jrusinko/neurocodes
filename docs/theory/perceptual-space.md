# The "space" of a sense: maps, not only channels (W10)

*Workstream W10, 3 December 2026. Status labels as in [statistical-canonical-form.md](statistical-canonical-form.md): **Proved here**, **Known**, **Checked numerically**, **Conjecture**. Every numerical statement is re-run in CI by [`perceptual_space_checks.py`](perceptual_space_checks.py); each check there has a failure control that must fail. This note adds to W7 ([taste-boolean-structure.md](taste-boolean-structure.md)); it does not replace it. The proofs have not yet been read by a separate session or by a person.*

## The idea in one paragraph

Place cells each fire in one part of the track, but together they form a single map: overlapping firing means "between", and the map has a dimension, a shape and distances. Joe's proposal is to treat taste the same way. Gustatory neurons may tile a continuous mental "taste map", in which sucrose, NaCl, citric acid and quinine are four landmarks. Then a neuron that fires for both sucrose and NaCl need not be "two channels at once": its field may cover the region between those landmarks. The dimension of taste is then the dimension of that map, which is a different number from the count of independent channels (receptor types, or W7's Boolean rank). This note makes that precise, says what four tastes alone can and cannot show, and gives tests that the DANDI 002009 data can run.

## Summary

| # | Statement | Status | Used for |
|---|---|---|---|
| S1 | Any taste-field matrix on *m* sampled stimuli is realised by convex fields in ℝ² (stimuli in convex position); in ℝ¹ exactly when it has an interval order | Proved here (elementary) | Four tastes cannot certify a map of dimension ≥ 3 |
| S2 | Convex fields and mixtures on the segment between their components: a field containing both components contains every mixture ("no holes") | Proved here (elementary) | Mixture-ratio and concentration sessions |
| S3a | Jitter model, rotation-invariant noise, field boundaries through the stimulus point: noise covariance = (π/2 − θ)/2π, θ the angle between boundary normals | Proved here | Angles of the map from trial-to-trial variability |
| S3b | Gaussian jitter with any covariance Σ and any thresholds: sign of noise covariance = sign of n_iᵀΣn_j | Known (Plackett's identity) | Sign test without isotropy |
| S4 | At most d + 1 vectors in ℝᵈ have pairwise negative inner products, so *k* neurons with pairwise negative noise correlations on one taste force map dimension ≥ k − 1 | Known (proof below) | Dimension witnesses from noise correlations |
| S5 | A shared gain (one latent factor with loadings of one sign) can hide negative noise correlations but cannot create them | Proved here | Robustness of S3–S4 to arousal / excitability |
| S5b | Removing one shared factor estimated from a *disjoint* pool of other neurons (partial covariance) cannot make labelled-line pairs negative, and with a large balanced pool returns the map term exactly | Proved here (linear-Gaussian; informal-proof tier until reviewed) | Gain-corrected betweenness test (analysis B2) |
| S6 | The pre-specified "betweenness" test of noise correlations has level ≤ α under labelled lines with shared gain, and useful power when pooled over ≈ 10 sessions | Checked numerically | Analysis B below |
| S7 | On a round sphere with the four tastes spread around it (centre in their convex hull), no field inside an open hemisphere contains all four tastes | Proved here | What W7's 302 "all four tastes" neurons say about a hollow-tetrahedron map |

## 1. Three things "dimension of a sense" can mean

1. **Channel count.** How many independent channels the sense has: receptor types, or the least number of "generators" whose unions give every neuron's field (W7's Boolean rank). This counts *independent stimuli*. It is what W7 has measured so far.
2. **Map dimension** (Joe's notion). The intrinsic dimension of a perceptual space *X* that the neurons' receptive fields tile, as the track (d = 1) or the arena (d = 2) is tiled by place fields. Overlap means "near" or "between", and the map has a topology, an order (betweenness) and a metric (distances and angles).
3. **Population-state dimension.** The dimension of the cloud of population activity vectors (PCA, attribute axes). This mixes the map with time, behaviour and noise. The paper behind DANDI 002009 works at this level, with "palatability, mixture ratio and intensity" axes (Fan, To and Sciolino, Cell Reports 2026; abstract read).

For place cells the three agree because *X* is known: the animal's position is measured. For taste, *X* is hidden and is sampled at the stimuli we deliver. Joe's "angles, locations, repetitions" correspond to the three levels of structure a map has. The combinatorial code sees topology (which fields overlap) and order (which stimulus lies between which). Angles need more than the code: they need trial-to-trial variability (Section 4).

## 2. The model

- A perceptual space *X* ⊆ ℝᵈ, a placement φ of the delivered stimuli in *X*, and an open convex field V_i ⊆ X for each neuron. The taste field of W7 is U_i = {s : φ(s) ∈ V_i}.
- **Map model.** On a trial of stimulus *s*, the brain's perceived point is Y = φ(s) + Z, with Z random (trial-to-trial variability *in the map*). Neuron *i* is active iff Y ∈ V_i, then its bit is flipped with W2's false-positive rate ε_i and dropout δ_i, independently across neurons.
- **Labelled-line model (the null).** Given the stimulus, neurons are independent, apart from a shared gain g (excitability, arousal) that raises or lowers every neuron together.

The two models can produce the same trial averages, so the same truth code *M*. They differ in two places: what happens at stimuli we did not deliver (mixtures, other concentrations), and the *structure* of trial-to-trial variability.

## 3. What four tastes can and cannot show

**S1 (Proved here).** Let U_1, …, U_n be any subsets of m stimuli. (a) Put the stimuli at points in convex position in ℝ² (for example on a circle). For each i let V_i be a thin open neighbourhood of conv{φ(s) : s ∈ U_i}. Each V_i is convex, and no other stimulus lies in it, because a point in convex position is not in the hull of the others. So every taste matrix has a 2-dimensional convex realisation on the sampled points. (b) It has a 1-dimensional one iff some order of the stimuli makes every U_i consecutive (W7's P2).

*Consequence.* With four tastes the "map dimension seen at the stimuli" is 1 or 2, and it is 1 exactly when W7's interval-order test passes. Four points cannot show a 3-dimensional map. The earlier remark that convexity is "degenerate" for taste is a statement about the *sampling*, not about the brain. A map is tested by sampling between the landmarks (mixtures, concentrations) and by trial-to-trial variability, which samples a neighbourhood of each landmark. Check S1 confirms (a) exactly for 4 and 5 points; its control (one point inside the triangle of the others) fails as it must.

*Historical note.* Henning's taste tetrahedron (1916) is this idea for perception: the four qualities at the corners, "whose surface is composed of lines of intermediate taste-qualities" (quoted from a 1916 abstract of Henning's paper in *Mind*; the paper itself was not read). Its surface is topologically a sphere; S7 below uses that.

## 4. Mixtures and concentrations: betweenness along a known axis

**S2 (Proved here).** If V_i is convex and a mixture of *a* and *b* is placed on the segment [φ(a), φ(b)], then a neuron responding to both *a* and *b* responds to the mixture. *Proof:* convexity. ∎

So along a series of mixtures in a known order, every field must be an interval of the series. This is exactly the linear-track test (W5) and W7's interval test with a *pre-specified* order (exact null, P4b). A **hole** is a neuron responding at both ends of the series and missing a middle mixture. Check S2: 0 holes in 400 random convex fields; the annulus control gives 25 of 400.

What each result means:

| Observation along the series | Map model (convex fields, mixtures between components) | Labelled lines |
|---|---|---|
| Many holes | Rejected (fields not convex, or mixtures not between components) | Possible (mixture suppression) |
| No holes, mixture-only fields | Expected: fields that sit between the landmarks | Possible only with non-additive (conjunctive) channels |
| No holes, every field touches an end | Allowed | Expected for monotone channels |

For the **concentration series** (sucrose 50–500 mM), a monotone-gain reading predicts that every field is an *up-set* (it contains the highest concentration). A neuron tuned to a middle concentration (a bounded interval) means intensity is represented as a map coordinate and not only as gain. A palatability that is not monotone in concentration is the alternative explanation.

The honest limit: absence of holes is necessary for the map model but does not single it out. The stronger test is the next section.

## 5. Trial-to-trial variability measures the map's angles

In the map model the perceived point wanders around φ(s) from trial to trial. Two neurons whose fields extend from φ(s) toward NaCl fire together when Y drifts toward NaCl; a neuron whose field extends toward citric acid fires on the other trials. So the **sign of the noise correlation** between two neurons on trials of one taste tells whether their fields leave that taste in similar or in opposite directions. Under labelled lines it is never negative.

**S3a (Proved here).** Let Z be rotation-invariant, and let field i near φ(s) be the half-space {y : ⟨n_i, y − φ(s)⟩ > 0}. Then Cov(1[Y ∈ V_i], 1[Y ∈ V_j] | s) = (π/2 − θ_ij)/2π, with θ_ij the angle between n_i and n_j.
*Proof.* The direction of Z is uniform on the sphere. Both indicators equal 1 iff that direction lies in the intersection of two half-spaces through the origin, which has measure (π − θ)/2π; each alone has probability ½. ∎
So the angle between field boundaries is θ = π/2 − 2π·Cov: noise correlations measure the "angles" of the map. Check S3a: largest error 1.8 Monte Carlo SE over Gaussian and uniform-ball noise in d = 2, 3; the anisotropic control is off by 613 SE.

**S3b (Known).** If Z is Gaussian with any covariance Σ and the thresholds are arbitrary, the sign of the covariance equals the sign of ρ_ij = n_iᵀΣn_j. *Reason:* (⟨n_i, Z⟩, ⟨n_j, Z⟩) is bivariate normal with correlation ρ_ij/(σ_iσ_j); its joint upper-orthant probability is strictly increasing in the correlation (Plackett's identity: its derivative is the bivariate density) and equals the product at correlation 0. So the noise defines the map's metric, and signs are meaningful in that metric. Check S3b: 0 sign mismatches in 58 random cases; the control (using Euclidean cosines and ignoring Σ) has 6 mismatches.

**S4 (Known; short proof).** If v_1, …, v_k ∈ ℝᵈ have pairwise negative inner products, then k ≤ d + 1, with equality for the directions of a regular simplex.
*Proof.* Suppose Σa_iv_i = 0 with the a_i not all 0. Split the indices by the sign of a_i into P (positive) and N (negative); say P ≠ ∅. Let w = Σ_P a_iv_i = Σ_N (−a_j)v_j. Then ‖w‖² = Σ_{i∈P, j∈N} a_i(−a_j)⟨v_i, v_j⟩ ≤ 0, so w = 0. If some index m lies outside P, then 0 = ⟨w, v_m⟩ = Σ_P a_i⟨v_i, v_m⟩ < 0, a contradiction. So every linear dependence among the v_i has support equal to all of them. If k ≥ d + 2, any d + 1 of them are dependent, with support missing an index: contradiction. ∎
*Consequence (Proved here, from S3b and S4).* Under Gaussian jitter, k neurons with pairwise negative noise correlations on trials of one taste force the map to have dimension ≥ k − 1 near that taste. A negative triangle is a witness for a 2-dimensional map. In a 1-dimensional map the normals are ±1, so the sign graph is **balanced**: the neurons split into two camps (fields extending left or right), positive within a camp and negative across. Check S4: the simplex construction works for d = 1…4, and numerical minimisation never pushes d + 2 vectors below 0 (largest inner product 1.0000, 0.0000, 0.0028 for d = 1, 2, 3).

**S5 (Proved here).** A shared gain enters as an extra latent coordinate with loadings c_i of one sign, which adds c_ic_j ≥ 0 to every inner product. It can turn a negative pair non-negative (it hid 396 of 2,000 random negative pairs in check S5) but never the reverse. So negative noise correlations, if found, are not explained by arousal, and the S4 witness stays valid.

**S5b (Proved here; gain correction by a reference pool).** *Setting.* On trials of one taste, after removing the condition means, let neuron i respond r_i = a_iᵀL + e_i, where the latent vector L = (G, Z) collects a shared gain G and the map jitter Z, Cov(L) = K = diag(σ_G², Σ), a_i = (c_i, n_i), and the private noises e_i are independent of L and of each other. A *reference pool* is a set of neurons disjoint from the two neurons i, j being tested; its trial-wise average ĝ = bᵀL + e_ref (b = the pool's average loading vector, e_ref its averaged private noise, Var(e_ref) = τ). The *corrected covariance* of i and j is their partial covariance given ĝ, π_ij = Cov(r_i, r_j) − Cov(r_i, ĝ)Cov(r_j, ĝ)/Var(ĝ).
*Claim.* (i) π_ij = a_iᵀK′a_j with K′ = K − Kb bᵀK/(bᵀKb + τ), and K′ is positive semidefinite. (ii) Under labelled lines (n_i = n_j = 0) with gain loadings of one sign, π_ij ≥ 0. (iii) If the pool loads only on the gain (its normals average to 0) and τ = 0, then π_ij = n_iᵀΣn_j: the map term exactly.
*Proof.* (i) Because e_i, e_j are independent of the pool, Cov(r_i, ĝ) = a_iᵀKb and Cov(r_i, r_j) = a_iᵀKa_j for i ≠ j; substitute. K′ is the conditional covariance of L given the Gaussian variable bᵀL + e_ref (equivalently, the Schur complement of bᵀKb + τ in the joint covariance of (L, ĝ)), so it is positive semidefinite. (ii) With a_i = (c_i, 0), π_ij = c_ic_j K′_GG and K′_GG ≥ 0 by (i). (iii) With b = (β, 0) and τ = 0, K′ = K − σ_G² e_G e_Gᵀ removes exactly the gain coordinate. ∎
*What it does not say.* With a finite pool (τ > 0) part of the gain remains, which only pushes π_ij up (conservative). If the pool's normals do not average out (m = the Z-part of b ≠ 0), the correction also removes the map component along Σm and so weakens, but by (i) still describes in a valid metric K′, the predicted sign. A gain that differs between tastes, or several shared factors, are outside the one-factor setting. The point of using a *disjoint* pool: subtracting a population mean that includes i and j makes independent neurons negatively correlated, by about −1/(N − 1). Check S5b (`perceptual_space_checks.py`): the identity in (i) matches Monte Carlo within 4.5 SE in 20 random cases; 0 negatives in 2,000 random labelled-line cases; K′ positive semidefinite in 500 cases; (iii) exact; the control (a mean that includes the pair) gives −0.20 for N = 6, as −1/(N − 1) predicts. In a linear-Gaussian simulation with a strong shared gain (24 trials, 8 neurons per camp, 60 pool neurons, 10 sessions) the uncorrected pooled test never detects the map's negative sign and the corrected one always does, with no rejections under labelled lines; these rates depend on the simulated noise levels.

*Worked example.* One-dimensional map, gain variance σ_G² = 1, map variance Σ = 0.25. Neuron i has a_i = (1, −1) (gain loading 1, field leaving the taste to the left), neuron j has a_j = (1, +1). Uncorrected: Cov = 1·1·1 + (−1)(1)(0.25) = 0.75 > 0; the gain hides the map. A pool of 60 neurons with gain loading 1 and normals ±1 in equal numbers has b = (1, 0); if each pool neuron has private variance 1, the pool average has τ = 1/60. Then K′_GG = 1 − 1/(1 + 1/60) = 1/61 ≈ 0.016 and K′_ZZ = 0.25, so π_ij = 0.016 − 0.25 = −0.234 < 0: the negative sign of the map reappears.

**Labelled lines.** Under the null, neurons are independent given the stimulus apart from the gain, so (by S5 with d = 0) every noise covariance is ≥ 0. A reliably negative noise correlation between two neurons that both respond to the taste is evidence against labelled lines.

**The betweenness test (S6, Checked numerically).** W7 found the order NaCl – sucrose – citric acid – quinine. The map model reads this as sucrose lying between NaCl and citric acid. Then on *sucrose* trials, neurons with fields {NaCl, sucrose} and neurons with fields {sucrose, citric acid} leave sucrose in opposite directions, so their noise correlation should be negative, and positive within each group. The groups are fixed by the neurons' responses to the *other* tastes (other trials), so there is no selection on the sucrose trials. Simulation with 24 trials per taste, dropout 0.3, false positives 0.1 and a shared gain: one session has power 0.40–0.67 (5–10 neurons per group); pooled over 5 sessions with 5 neurons per group, 0.80; over 10 sessions, 0.92; the rejection rate under labelled lines with shared gain is 0.013 (one session) and 0.00 (pooled), and same-side groups are never called negative. These numbers come from the run of `perceptual_space_checks.py` at this commit and depend on its simulated noise levels.

**A re-reading of W7's single-trial results.** If the map model holds, some single-trial relations that W7 counts as false (they disagree with the trial-averaged truth code) are real structure: an {NaCl, sucrose} cell and a {sucrose, citric} cell both contain sucrose, but on sucrose trials they tend *not* to fire together. A cheap first test: are W7's false Type-1 (disjointness) calls enriched for pairs whose fields leave a shared taste in opposite directions of the order?

Related idea, not re-read for this note: noise that mimics a change of stimulus ("differential" or information-limiting correlations; Moreno-Bote et al., Nat. Neurosci. 2014).

## 6. The whole map without labels

Place-cell work recovers the map's topology from co-firing alone (Dabaghian, Mémoli, Frank and Carlsson, PLoS Comput. Biol. 2012) and its geometry from the order of pairwise correlations (clique topology; Giusti, Pastalkova, Curto and Itskov, PNAS 2015). Both were found by title search only and not re-read here. The same tools apply to taste: W8's co-activity complex, on single-trial words and on within-trial time bins (the population moves through the map after delivery, as a rat moves along a track), and Betti curves of the correlation matrix compared with simulated labelled-line sessions.

**S7 (Proved here).** Take X to be the round sphere (the surface of Henning's tetrahedron, radially projected from its centre), with the four tastes at points whose convex hull contains the centre. Call a field convex if it lies in an open hemisphere {x : ⟨u, x⟩ > 0} (geodesically convex sets without antipodal pairs do). If one contained all four tastes x_1, …, x_4, then ⟨u, Σλ_kx_k⟩ > 0 for the convex weights with Σλ_kx_k = 0, which is impossible. ∎
W7 found 302 neurons responding to all four tastes (16% of responsive ChrimsonR neurons, calcium-late epoch). Under a hollow-sphere map these cannot be quality fields. One reading: they code "something is in the mouth" (a radial, intensity-like coordinate), which turns the sphere into a ball. So the all-taste neurons are themselves a geometric clue. The statement depends on the metric chosen for the sphere; topology alone does not define convexity.

## 7. Other senses

The recipe does not depend on taste: (1) deliver stimuli as landmarks; (2) test convexity along known axes (S2); (3) read angles and dimension witnesses from noise correlations (S3–S5); (4) estimate topology without labels (Section 6); (5) compare the map dimension with the channel count. Smell is the natural next case (DANDI 000785 and 000167, listed in [next-sense-taste.md](../next-sense-taste.md)); a hyperbolic olfactory perceptual space has been proposed (Zhou, Smith and Sharpee, Sci. Adv. 2018; title only). Classical taste psychophysics also built quality spaces by multidimensional scaling (Schiffman and Erickson, Physiol. Behav. 1971; title only).

## 8. What DANDI 002009 can test

Checked in the asset list and in one mixture and one sucrose file (`repository`):

| Sessions | Stimuli | Use |
|---|---|---|
| 26 palatability | sucrose, NaCl, citric acid, quinine; 24 trials each (12 with LC stimulation) | S3–S6: noise-correlation signs and witnesses on each taste; re-read of W7's false relations |
| 20 mixture | sucrose:NaCl 90:10, 65:35, 35:65, 10:90; 24 trials each | S2 along the sucrose–NaCl edge; order recovery from the code alone (W5) |
| 16 sucrose | 500, 250, 100, 50 mM; 24 trials each | S2; up-set versus bounded-interval fields (intensity as gain or as a map coordinate) |

Limits found: neuron ids are per session (`source_neuron_index`), so the same neurons cannot be followed from the four-taste sessions to the mixture sessions; 8 of the 16 mice have all three session types, so comparisons across session types are at the population level only. The files say the original acquisition order is not included, so slow drift cannot be removed by time. A drift artefact should not depend on the taste, while the map model predicts taste-specific sign patterns; that is the control. Not yet checked: the tastant concentrations of the palatability sessions and whether the mixtures keep total molarity fixed.

## 9. Open problems

1. **Identifiability.** From the code, the noise-correlation signs and the delivered landmarks, which features of (X, φ, V_i) are determined? Conjecture: the local dimension at each landmark and the betweenness relations among landmarks, but not distances between landmarks.
2. **Finite-sample witness test.** A held-out test for a negative k-clique with 24 trials per taste (as W8 does for empty simplices), with family-wise control over candidate cliques.
3. **Calcium and continuous responses.** S3 is stated for binary activity. For responses that are locally linear in Y the covariance is n_iᵀΣn_j directly; the effect of calcium smoothing and of thresholding on the signs needs a bound.
4. **Jitter versus dropout.** W2 models a miss as independent dropout. In the map model a miss can be the perceived point leaving the field, which is shared between neighbouring neurons. Does W2's corrected ratio stay unbiased then?
5. **Hollow or solid.** Which statistic of the single-trial complex distinguishes a sphere-like map from a ball-like one with the trial counts available?

## Search log

```
Query: OpenAlex "Henning taste tetrahedron"; "psychophysical model for gustatory quality" (to 1990);
       "clique topology reveals intrinsic geometric structure in neural correlations";
       "topological paradigm hippocampal spatial map formation persistent homology";
       "hyperbolic geometry of the olfactory space"; "information-limiting correlations";
       semantic "gustatory cortex taste representation geometry noise correlations ensemble";
       "taste space dimensionality neural population geometry gustatory" (since 2010; 0 results).
       PubMed "gustatory cortex taste mixture population coding".   Date: 2026-12-03
Opened: abstracts of Fan, To & Sciolino 2026 (Cell Rep.; DANDI 002009's paper), Kogan & Fontanini 2024,
        Lang et al. 2026; the 1916 Mind abstract of Henning. Everything else: titles only.
Blocked: none recorded; full texts were not fetched.
Stopped: yes (a short search for framing, not a review).
Conclusion: none of the opened abstracts uses noise-correlation signs to bound the dimension of a
            taste map; this bounded search is not a novelty claim.
```
