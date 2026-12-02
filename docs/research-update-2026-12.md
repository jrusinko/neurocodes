# Research team update: theory, literature, open problems

*1 December 2026. Covers the place-cell pipeline in PR #1 before the project moves on to taste. Full statements and proofs are in [`theory/statistical-canonical-form.md`](theory/statistical-canonical-form.md); numerical checks in [`theory/checks.py`](theory/checks.py).*

## The short version

1. **We now know what the noise-tolerant pipeline estimates.** With enough independent data it returns the minimal relations whose *violation ratio* κ (violations observed ÷ violations expected if cells fired independently) is below the cutoff r = 0.3. That is the canonical form exactly when the noise is small and the code has no tiny regions (atoms). Otherwise it is a different, well-defined object, and we can say how it differs.
2. **The theory explains the CA1 results.** Disjointness relations are damaged by stray firing (false positives) and are almost immune to a cell skipping laps. Containment relations are the reverse: they are damaged by the *containing* cell skipping its field. There is a hard barrier: if that cell misses more than about r (≈ 30%) of its passes, the containment is never certified, however many laps are recorded. That matches what we saw (Type-1 recall 0.25–0.53, Type-2 poor) and predicts that pooling sessions will help disjointness but not containment.
3. **One real problem found: the per-relation p-values are too optimistic.** The Poisson test treats 50 ms bins as independent, but activity comes in episodes of tens of bins. In a simulation of *independent* neurons with 1-second episodes, 21% of pairs were certified "disjoint" at a nominal error rate of 1 in 1000. The recall comparison against the shuffle null is unaffected, but the individual relation p-values need fixing before taste. This is now the top to-do item.
4. **Thresholding has clean structure.** Disjointness relations form a single filtration as the threshold varies, with a stable, threshold-free summary (persistence). Containment relations cannot be stable across thresholds unless one tuning curve dominates the other everywhere, which almost never happens for place fields. So "report relations stable across thresholds" makes sense for Type 1 and must be replaced by "report the threshold range" for Type 2.
5. **Convexity verdicts need care.** Noise alone turns the raw code into every possible word (why the 2022 pipeline found nothing). Denoising goes the other way and can *create* fake convexity obstructions: we give a convex code made of three intervals that the pipeline would declare non-convex. Obstructions need a margin check before we believe them.
6. **Literature:** the algebra and combinatorics of neural codes is active (convexity is now known to be NP-hard and ∃ℝ-hard to decide; homological invariants of polarized neural ideals; faster canonical-form algorithms), but almost nothing addresses statistical estimation from noisy data. The closest work (Burns & Irwansyah 2022) offers hypothesis tests without a noise model or consistency theory. That gap is where this project can contribute.

## 1. Results proved

All results below are proved in the theory notes; they are elementary, and their value is that they pin down exactly what the software does. "Proved" means a complete proof checked line by line (a self-review, not an independent referee). Formulas were also checked numerically.

| Result | Plain statement | Consequence for the pipeline |
|---|---|---|
| **Lemma 1** | The relation scan returns exactly the minimal accepted relations. | The docstring's caveat ("provided acceptance is inherited by multiples") is unnecessary, and the caveat's assumption is actually false. Logically implied ≠ statistically tested: comparisons with ground truth should say which they use. |
| **Theorem 1 (consistency)** | Each relation is accepted with probability → 1 if κ < r and → 0 if κ > r, exponentially fast in the number of independent bins. | The output converges to a definite population object, `SCF_r`. |
| **Proposition 2** | Without noise, a true relation is accepted iff the expected number of violations under independence, T·π̂, is at least ln(1/α). No test based on violation counts can do better. | The existing `detectable()` is both the acceptance rule and a lower bound. For two fields each covering 10% of the track, that is ≈ 690 *independent* bins at α = 10⁻³. |
| **Theorem 3 (noise and relation types)** | With false-positive rate ε and dropout rate δ: for disjointness, κ ≤ ε_i/p_i + ε_j/p_j (dropout barely matters); for containment U_i ⊆ U_j, κ = δ_j/(1 − p_j) when ε = 0 (only the containing cell's dropout matters). Higher-order disjointness gets harder when the sub-pairs overlap more than chance. | **Type-2 barrier:** containment is certified only if δ_j < r(1 − p_j), about 28% for r = 0.3. Explains the CA1 pattern; predicts more laps help Type 1 only. |
| **Theorem 4 (exact recovery)** | If noise is small and r is below a margin γ (at least the smallest atom's probability), the output equals the canonical form (up to the degree cap) and the denoised code equals the true code. | Conditions under which convexity questions on the denoised code are meaningful. |
| **Proposition 5** | With any false positives and dropout, the raw code eventually contains every word. | The formal version of why the 2022 pipeline returned the full code. |
| **Propositions 6–7** | Removing words can only create local obstructions (when the simplicial complex is unchanged), and for every r there is a convex three-interval code that the pipeline denoises into a code with a local obstruction. | An obstruction must come with the κ̂ of the relation that created it, compared with plausible atom sizes. |
| **Theorem 8 (thresholds)** | Quasi-concave tuning gives a convex code at every threshold. Disjointness of a set σ holds exactly above θ*_σ = max over stimuli of the smallest normalised rate in σ, and θ*_σ moves by at most the sup-norm change in the tuning curves. A pairwise containment holds at all thresholds iff the normalised tuning curves are pointwise ordered; for Gaussian fields it holds only below exp(−Δc²/2(w_j − w_i)²). | Type-1 structure has a stable persistence summary. Type-2 relations should be reported with their threshold interval. |
| **Theorem 9 (dependent bins)** | An exponential bound that holds when bins are m-dependent, with the effective sample size divided by m + 1; and an example where clumping makes the Poisson p-value wrong by a factor e^{E(1−1/L)}. | Fix the calibration (counting episodes, thinning bins, or per-relation shuffles). |

What is **not** proved, and stated as conjecture or open: validity of the Poisson p-value even for independent bins with an estimated mean; behaviour under noise shared across cells (lap-wide gain changes); the boundary-layer noise model for Gaussian smoothing.

## 2. Literature review: recent progress (2022–2026)

Search scope: alphaXiv and OpenAlex, 1 December 2026, queries on neural ideals, combinatorial and convex neural codes, and statistical inference of receptive-field structure. Bounded search; no claim that it is complete.

### Convexity: complexity and classification

- **Deciding convexity is hard.** Kunin, Lienkaemper and Rosen, *Oriented matroids and combinatorial neural codes* (Combinatorial Theory 2023; arXiv:2002.03542): a code is realisable by open polytopes iff it lies below the code of a representable oriented matroid in Jeffs' poset of codes; via Mnëv–Sturmfels universality, deciding convexity is NP-hard and ∃ℝ-hard. Whether it is decidable at all remains open; planar convex codes are decidable (Bukh and Jeffs, arXiv:2207.06290).
- **Poset structure.** Jeffs and Trang, *Covering relations in the poset of combinatorial neural codes* (arXiv:2512.04241, 2025) characterise all covering relations in that poset, a step towards the conjecture that convex = polytope-convex. Geraci, Kunin and Seceleanu, *Adjoints of morphisms of neural codes* (arXiv:2603.10837, 2026) show morphisms are Galois connections, link them to Boolean matrix factorisation and rank, and introduce the *defect* of a code. Geraci's 2026 Nebraska thesis develops Boolean rank via monomial and neural ideals.
- **New obstructions and classifications.** Wheels (Ruys de Perez, Matusevich, Shiu, Adv. Appl. Math. 2023); order-forcing (Jeffs, Lienkaemper, Youngs, Discrete Comput. Geom. 2025), which forces straight lines through atoms in any convex realisation; nondegenerate codes and closed-convexity (Chan, Johnston, Lent, Ruys de Perez, Shiu, SIAM J. Discrete Math. 2023); codes with four maximal codewords, with convexity characterised for 15 of the 20 possible nerves (Ahmed, Crepeau, Flores, Isekenegbe, Perez, Shiu, arXiv:2510.20323, 2025). A 2026 Zenodo preprint (W. Liu) claims a sharp threshold for non-monotonicity of closed convexity; it is not peer reviewed and was not checked.

### Algebra of neural ideals

- **Canonical forms.** Geller and R.G., *Canonical forms of neural ideals* (La Matematica 2024): a simple test for being in canonical form and an improved algorithm. Further algorithms: Zheng, Zhang, Liu (Electronic Research Archive 2024) and a 2026 SSRN preprint on high-dimensional cases.
- **Homological invariants of polarized neural ideals** (polarization per Güntürkün–Jeffries–Sun). Chau (arXiv:2511.19043, 2025) on regularity and projective dimension; Kara and Lew (arXiv:2602.16993, 2026) prove reg ≤ 2n − 1 (equality iff the code is the cube minus an antipodal pair) and pdim ≤ 2n − 3, and classify the extremes via Hamming-cube geometry; Geller, R.G., Seceleanu, Youngs (arXiv:2605.24181, 2026) compute Betti numbers of inductively pierced codes.
- **Neural ring endomorphisms**, Gupta and Suhith (Rocky Mountain J. Math. 2025).

### Data, statistics and applications

- **Burns and Irwansyah**, *Efficient, probabilistic analysis of combinatorial neural codes* (arXiv:2210.10492, 2022): quadratic-time computation of canonical-form generators and information-geometric hypothesis tests for interactions on subsets of ≤ 10 neurons; applied to simulated place cells (RatInABox) and an MNIST network. It is the closest work to ours. It has no noise model, no consistency or error-rate theory, no real recordings with ground truth, and it binarises at the mean.
- **Lienkaemper**, PhD thesis *Combinatorial geometry of neural codes, neural data analysis, and neural networks* (arXiv:2209.07583, 2022).
- **Neural ideals for artificial networks**: Yerrapati, Dixit, Shukla (arXiv:2609.30279, 2026) use neural ideals to interpret hidden-layer features.
- **Our own predecessor**: Boucher, FASEB J. 2022 abstract (the honors thesis this project continues).
- **Background for the statistics**: Amarasingham, Geman and Harrison, *Ambiguity and nonidentifiability in the statistical analysis of neural codes* (PNAS 2015) — a caution that "chance" depends on the null model, directly relevant to choosing shuffle nulls.

**Gap.** We found no results on consistency, sample complexity or noise thresholds for estimating canonical forms or convexity from data. Theorems 1–9 address part of that gap. A literature check of foundations used in the proofs (Curto et al. 2013; Curto et al. 2017, *What makes a neural code convex?*) is recorded in the theory notes.

## 3. Open problems that would support the project

Ordered roughly by how directly they feed the software. Items marked ★ look like good student projects.

1. **Valid p-values for dependent bins.** Prove that a per-relation circular-shift test (or episode counting, or block thinning) controls the error rate for stationary, autocorrelated activity, and give its power. Theorem 9 gives the m-dependent bound; the open part is a test that is both valid and not wasteful. *Update 2 December 2026: thinning and circular shifts now have validity proofs and a power comparison ([theory/calibration.md](theory/calibration.md), Theorems 11–13); validity of the episode test, and of shifts for non-cyclic stationary processes, remains open.*
2. **Dropout-aware containment test.** Under dropout, P(j off | i on) = δ_j exactly when U_i ⊆ U_j (no false positives). With repeated trials (laps, taste deliveries), δ_j can be estimated per cell. Design a test of P(j off | i on) ≤ δ̂_j + margin, prove consistency, and find the minimax sample size. This would remove the Type-2 barrier of Theorem 3.
3. **Shared noise.** Extend Theorem 3 to noise shared across cells (a lap-level gain). Conjecture: disjointness bounds survive with lap-averaged rates, and shared dropout *helps* containment.
4. **Margin estimation and certified obstructions.** Give a confidence lower bound for the margin γ (essentially the smallest atom's probability) from data, and turn it into a certificate that a local obstruction in the denoised code is real (Propositions 6–7).
5. ★ **Persistent canonical form.** Theorem 8 makes Type-1 relations a filtration in the threshold. Define the analogous object for the whole canonical form across thresholds and bin sizes, prove a stability theorem, and decide which summaries are estimable from spikes (rather than from rate maps). *First round done (W3): see [theory/persistent-canonical-form.md](theory/persistent-canonical-form.md); open parts are its conjectures C1–C3.*
4. **Margin estimation and certified obstructions.** Give a confidence lower bound for the margin γ (essentially the smallest atom's probability) from data, and turn it into a certificate that a local obstruction in the denoised code is real (Propositions 6–7). *Progress (W4, 1 Dec 2026):* no nontrivial lower bound for γ exists; a relative certificate replaces it, see [margin-certificates.md](theory/margin-certificates.md).
5. ★ **Persistent canonical form.** Theorem 8 makes Type-1 relations a filtration in the threshold. Define the analogous object for the whole canonical form across thresholds and bin sizes, prove a stability theorem, and decide which summaries are estimable from spikes (rather than from rate maps).
6. ★ **Noisy interval codes.** On a linear track the true code is 1-D convex (Theorem 8a). For exact codes, 1-D convexity is decided in linear time with PQ-trees (Rosen and Zhang, arXiv:1702.06907, via the consecutive-ones property; source checked). The noisy version, "fewest word changes to make the code an interval code", is related to consecutive-ones problems. Find a tractable statistical version and test it on DANDI 000044.
7. **Embedding dimension from noisy codes.** Bounds from the simplicial complex (Helly, Leray dimension) are monotone in the complex. Under what noise and threshold conditions is the estimated Leray dimension consistent? Target: recover dimension 2 for open-field place cells.
8. ★ **Taste as Boolean matrix structure.** With 4 tastants, each neuron's receptive field is a subset of 4 points, and the code is a 0/1 neurons × tastes matrix. Questions: is a palatability ordering a consecutive-ones order of that matrix, and how does the Boolean rank (Geraci 2026; Geraci–Kunin–Seceleanu 2026) change between early and late epochs? Statistical versions of both are open.
9. **Stability of homological invariants.** Are the regularity and projective dimension of the polarized neural ideal (Kara–Lew 2026) stable under the changes noise makes (adding rare words, removing small atoms)? If some Betti numbers are robust, they would be useful data summaries.
10. **Calibration of the Poisson test with independent bins.** Prove (or refute) that the Poisson lower tail with a plug-in mean dominates the binomial lower tail in the region the test uses (an Anderson–Samuels-type inequality), so that the reported p-values are conservative when bins are independent. *Settled 2 December 2026: yes, for relations of every degree wherever the test can accept ([theory/calibration.md](theory/calibration.md), Theorem 10).*

## 4. What changes in the plan

The updated to-do list is in [`plan.md`](plan.md). In short, before taste:

- Fix calibration (open problem 1) and report κ̂ and the effective number of independent episodes for each relation.
- Add a threshold sweep: θ* for every Type-1 relation and threshold intervals for Type-2.
- Add a dropout-aware Type-2 test (open problem 2), since taste has repeated trials per stimulus.
- Add the denoised code with a margin check before any convexity verdict.
- Re-run the CA1 sessions with these changes, and pool sessions to test the prediction that Type-1 recall rises and Type-2 recall does not.
