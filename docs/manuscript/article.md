# What co-firing can certify: receptive-field structure from noisy neural codes, with tests on place cells and taste

*Working draft, 3 December 2026 (repository commit `53d2ab4`, updated for PRs #36–#39, #41–#43 and #45). Every claim carries a status label: **[proved]**, **[cited]**, **[numerical, simulation]**, **[numerical, data]**, **[conjectured]**; see [README](README.md#status-labels). Sources for each claim are in [claims.md](claims.md). Drafted by Claude (Anthropic) in AI sessions of the project; proofs are self-checked by AI sessions and have not had an outside review.*

---

## Abstract

A combinatorial neural code records which neurons fire together. When the neurons' receptive fields are convex, the canonical form of the code's neural ideal lists how the fields intersect and nest, so the code alone carries geometric information about the stimulus space (Curto, Itskov, Veliz-Cuba and Youngs 2013) **[cited]**. Recorded spikes are noisy. With any false-positive and dropout noise, the observed code eventually contains every word, and the exact canonical form is empty **[proved]**. We study a noise-tolerant replacement, the *statistical canonical form*: the minimal relations whose violations are significantly rarer than independent firing would produce. We prove what it estimates, and that the two kinds of relation fail for opposite reasons. Disjointness is limited by false positives. Containment is limited by the dropout of the containing cell, with a barrier that no amount of data crosses **[proved]**. We then repair the three problems this exposes. Bin-level p-values are invalid for autocorrelated activity; thinned, shift-based and exact conditional tests are valid **[proved]**. A dropout-corrected ratio removes the containment barrier **[proved]**. Relations depend on the activity threshold; a canonical margin makes the threshold dependence stable and estimable **[proved]**. For convexity itself, no confidence lower bound for the margin of a code exists, and we replace it by relative certificates **[proved]**.

On hippocampal CA1 recordings, relations recovered from spikes alone beat a circular-shift null in 8 of 10 direction-runs. With calibrated tests and the same cells pooled across a day, disjointness recall rises tenfold with laps in all 16 runs, and dropout-corrected containment recall rises with laps where the plain test stays flat, as the theory predicts **[numerical, data]**. Convexity certificates are vacuous on CA1 at 50 ms bins, because per-bin dropout is 0.4–0.9 **[numerical, data]**. Open-field codes show dimension 2 and track codes dimension 1 under held-out Poisson tests; with calibrated tests, dimension 2 is confirmed in one recording only **[numerical, data]**. In mouse gustatory cortex, the neurons-by-tastes matrix has a strong one-dimensional order, NaCl–sucrose–citric acid–quinine, that is not the palatability order, and a late-epoch rank-2 split of sucrose against the other tastes **[numerical, data]**.

---

## 1. Introduction

The brain's representation of a stimulus space is not directly observable. What can be recorded is which neurons fire when. Combinatorial neural codes formalise the question of how much of the stimulus space's geometry is recoverable from that alone. If neuron $i$ fires exactly when the stimulus lies in its receptive field $U_i$, then the set of co-firing patterns, the *code*, is the set of regions of the Venn diagram of the fields. Algebraic tools turn the code into statements about the fields: the neural ideal and its canonical form list every relation of the form $U_\sigma \subseteq \bigcup_{j\in\tau} U_j$, and convexity of the fields constrains which codes can occur at all **[cited]** (Curto et al. 2013; Curto et al. 2017) [@curto2013neural; @curto2017convex].

Hippocampal place cells are the natural test case, because there the stimulus (position) is recorded, the fields can be measured directly, and the code's predictions can be checked against them. Other senses are the reason to care. For taste there is no measured field to check against, so whatever is concluded about the structure of taste representation has to come from the code with a known error rate.

An earlier pipeline (Boucher 2022 [@boucher2022thesis], continued here) computed exact canonical forms from binned spikes. On real data it returned the full code and no relations. The first result of this project explains why: with any false-positive rate and any dropout, the observed code converges to the whole Boolean cube **[proved]** (Proposition 5). Exact relations are statements that a co-firing pattern *never* occurs, and one stray spike refutes them. So the question becomes statistical: which relations can be certified from finite, noisy, autocorrelated data, at what error rate, and with how much data?

### Contributions

1. **What the noise-tolerant scan estimates.** With independent bins, the scan accepts a relation with probability tending to 1 if its violation ratio $\kappa_f$ is below the cutoff $r$, and to 0 if above **[proved]** (Theorem 1). The output equals the canonical form when the noise is small relative to the code's smallest region **[proved]** (Theorem 4).
2. **Opposite failure modes.** Disjointness (Type 1) is driven by false positives and is nearly immune to dropout. Containment (Type 2) is driven by the containing cell's dropout, and is never certified when $\delta_j \ge r(1-p_j)$ **[proved]** (Theorem 3, Corollary 3.1).
3. **Calibration under dependence.** The bin-level Poisson test is anti-conservative for clumped activity: 24% false "disjoint" calls at nominal $10^{-3}$ in a simulation of independent cells with 20-bin episodes **[numerical, simulation]**. Thinned, circular-shift and exact conditional tests are valid **[proved]** (Theorems 11, 12, 15), and the effective sample size is the number of violation *episodes*, not bins.
4. **A dropout-corrected containment test** whose ratio equals the fields' noise-free ratio, removing the barrier **[proved]** (Theorem D1), with sample-size bounds that match up to constants **[proved]** (Theorem D2), and an account of shared and position-dependent dropout, including a non-identifiability result **[proved]** (D3, H1–H5).
5. **Thresholds and persistence.** A canonical margin per relation that is stable under perturbation of the tuning curves, a translation between temporal smoothing and spatial field width, and the part of this that spikes alone can estimate **[proved]** (persistent-canonical-form note, Theorems 1, 3, 9; Propositions 4–8′).
6. **Convexity certificates.** No nontrivial confidence lower bound for a code's margin exists **[proved]** (Proposition A). Relative certificates, of the form "this obstruction is real unless the true code has an atom of probability at most $\bar m$", are valid and come with a power analysis and a noise floor **[proved]** (Theorem D, Proposition G); pruning of spurious words is proved for a candidate list fixed in advance (Proposition J), not yet for the data-chosen list the software uses.
7. **Dimension.** Tests for one-dimensional (interval) structure that tolerate any dropout below 1 **[proved]** (Theorem H of the interval note), and a consistent estimator of the co-activity complex whose small witnesses bound the embedding dimension from below **[proved]** (Theorems E1–E2).
8. **Algebraic invariants are not noise-stable.** One added word can change the regularity of the polarized neural ideal by $n-1$ and its projective dimension by $n-2$ **[proved]**; multigraded Betti numbers away from the flipped neurons are stable **[proved]** (W9).
9. **Data.** Tests of all of the above on three public datasets of CA1 place cells and one of gustatory cortex (Section 5).

The results are elementary in their mathematics. Their value is that they pin down exactly what the software computes and when to believe it.

## 2. Setting

**Codes and relations.** Neurons are $[n]=\{1,\dots,n\}$. The stimulus space $X$ carries the occupancy distribution $\mu$. Receptive fields are sets $U_i\subseteq X$; for $w\subseteq[n]$ the atom is $A_w=\bigcap_{i\in w}U_i\cap\bigcap_{j\notin w}U_j^c$, and the code is $\mathcal C=\{w:\mu(A_w)>0\}$. A pseudo-monomial $f_{\sigma,\tau}=x_\sigma\prod_{j\in\tau}(1-x_j)$ lies in the neural ideal $J_{\mathcal C}$ iff $\mu(U_\sigma\setminus\bigcup_{j\in\tau}U_j)=0$ **[cited]** (Curto et al. 2013, Lemma 4.2) [@curto2013neural, Lemma 4.2]. *Type 1* relations ($\tau=\emptyset$) say $U_\sigma=\emptyset$: the fields in $\sigma$ do not all overlap. *Type 2* relations ($\sigma,\tau\neq\emptyset$) say $U_\sigma\subseteq\bigcup_\tau U_j$: a containment. The canonical form is the set of minimal pseudo-monomials in $J_{\mathcal C}$ **[cited]**.

**Observation model M1.** Time bins $t=1,\dots,T$ give stimuli $x_t\sim\mu$ and observed words $W_t$. Given $x_t$, neurons fire independently, with *bit-flip noise*: $\Pr(i\in W_t\mid x)=(1-\delta_i)$ inside $U_i$ and $\varepsilon_i$ outside. $\delta_i$ is the dropout rate and $\varepsilon_i$ the false-positive rate.

**Violation ratio.** For a relation $f$, let $q_f$ be the probability that a bin violates it, and $\pi_f$ the same probability if cells fired independently with their observed rates $p_i$. The violation ratio is $\kappa_f=q_f/\pi_f$: 1 under independence, 0 for an exact relation without noise.

**The statistical canonical form.** For a cutoff $r\in(0,1)$ (default 0.3) and level $\alpha$ (default $10^{-3}$), a relation is accepted when its observed violations $O_f$ are at most $r$ times their expected number $\hat E_f$ under independence and a test of independence rejects at level $\alpha$. The output $\mathrm{SCF}$ is the set of minimal accepted relations up to a degree cap. The scan returns exactly those minimal relations **[proved]** (Lemma 1).

**Binarisation.** Bins are laid only inside laps (place cells) or trial windows (taste). Spikes are smoothed with a Gaussian of 0.2 s, and a neuron is active when its rate is at least 30% of its own peak.

## 3. Theory of the statistical canonical form

### 3.1 What the scan converges to

**Theorem 1 [proved].** With i.i.d. bins, a relation is accepted with probability tending to 1 if $\kappa_f<r$ and to 0 if $\kappa_f>r$, exponentially fast in $T$. The output converges to $\mathrm{SCF}_r$, the minimal relations with $\kappa_f<r$, which is not the canonical form in general.

**Proposition 2 [proved].** Without noise, a true relation is accepted iff $T\hat\pi_f\ge\ln(1/\alpha)$, and no test based on the violation count can do better. For two fields each covering 10% of a track this means about 690 independent bins at $\alpha=10^{-3}$.

**Theorem 4 [proved].** If the noise is small enough and $r$ is below a margin $\gamma$ (bounded below by the smallest atom's probability), the output equals the canonical form up to the degree cap, and the *denoised code* $V(\mathrm{SCF})$ equals the true code.

**Proposition 5 [proved].** With any positive false-positive and dropout rates, the raw observed code becomes the full Boolean cube.

### 3.2 Noise acts differently on the two relation types

**Theorem 3 [proved].** Under bit-flip noise, for disjointness $\kappa\le\varepsilon_i/p_i+\varepsilon_j/p_j$, so Type 1 is driven by false positives and is insensitive to dropout. For a containment $U_i\subseteq U_j$ with $\varepsilon=0$, $\kappa=\delta_j/(1-p_j)$: only the containing cell's dropout matters.

**Corollary 3.1 (the containment barrier) [proved].** A containment $U_i\subseteq U_j$ is never certified, however much data there is, when $\delta_j\ge r(1-p_j)$, about 28% at $r=0.3$.

This predicts the pattern seen on CA1 before any of the later work: Type-1 relations recovered, Type-2 relations not, and more laps helping only Type 1 (Section 5.1).

### 3.3 Dependent bins and calibration (W1)

Smoothed spike trains come in episodes of tens of 50 ms bins, so bins are not independent.

**Theorem 9 [proved].** An exponential bound holds for $m$-dependent bins with the effective sample size divided by $m+1$, and clumping can make the Poisson p-value wrong by a factor $e^{E(1-1/L)}$ for episodes of length $L$.

In a simulation of ten *independent* neurons with 20-bin episodes, the bin-level Poisson test called 24.2% of pairs disjoint at nominal $\alpha=10^{-3}$; the thinned, episode and shift tests called 0.0% **[numerical, simulation]**.

**Theorem 10 [proved, from known results of Hoeffding and Grace–Walsh–Szegő [@hoeffding1956successes; @wagner2011stable]].** With independent bins, the Poisson p-value with plug-in mean is conservative for relations of every degree wherever the test can accept. So the original test's only defect is dependence.

**Theorems 11, 12 [proved].** Keeping every $s$-th bin, with the spacing fixed in advance, gives a test of level at most $\alpha$ for stationary $(s-1)$-dependent activity. Per-relation circular shifts have level at most $\alpha$ when the cells' series are independent and the shifted cells' laws are rotation invariant.

**Theorem 15 [proved].** Under the same hypotheses, the exact conditional law of the violation count given the margins (Fisher's exact test for pairs, a hypergeometric recursion for more cells) gives a valid p-value. It adds a great deal of power: in a simulated track, a disjoint pair at 40 laps is certified with probability 0.84 instead of 0.60, and a containment at 10 laps with probability 0.56 instead of 0.01 **[numerical, simulation]**.

**Theorem 14 [proved].** For three or more cells, a leave-one-out (facet) baseline gives valid p-values against the larger null "some factor is independent of the rest", which certifies that three sparse cells never fire together despite false positives. Averaging the leave-one-out p-values instead of taking their maximum is invalid **[proved]** (Proposition 16, by example).

**The practical rule.** A relation can be certified only when the expected number of violation *episodes* under independence is at least about $\ln(1/\alpha)\approx7$; in simulation, power rises steeply between 10 and 30 expected episodes **[numerical, simulation]**. On a 50 ms track code this is roughly 40 laps for two fields of 20% of the track each, against about 10 laps by the bin-level count.

### 3.4 Removing the containment barrier (W2)

With repeated passes through a field (laps, trials), each cell's dropout can be estimated from *reference bins* known to lie in its field.

**Theorem D1 [proved].** Subtracting each cell's dropout gives a corrected ratio $\tilde\kappa$ that equals the fields' noise-free violation ratio; cell $j$'s dropout and false positives cancel exactly. A true containment has $\tilde\kappa=\varepsilon_i/p_i$. The barrier of Corollary 3.1 disappears.

**Theorem D2 [proved].** Telling a containment from an excess $\Delta$ of violations needs $\Theta((\delta+\Delta)\log(1/\alpha)/\Delta^2)$ independent units, with matching upper and lower bounds up to a constant. With $\delta=0.4$ and a 10% field, about 50 independent passes are a floor at $\alpha=10^{-3}$.

**Theorem D3 and Proposition D4 [proved].** If dropout is shared across cells through a lap-level gain, it helps the plain containment test exactly when gains are positively correlated, biases the marginal correction, and is removed exactly by estimating $j$'s dropout only on the laps where $i$ fired. Pairwise disjointness is unaffected.

**Heterogeneous dropout [proved].** When dropout varies inside the field, the corrected ratio has an explicit bias (H1); using the most reliable zone gives a ratio never below the truth (H2, the "robust" mode); and no test based on the code plus rearrangement-invariant per-cell summaries can identify containment in general (H3). For interval fields with *symmetric* unimodal reliability, an edge-dropout correction restores identifiability (H5). The asymmetric version (Conjecture H4) is false, by counterexample **[proved]**.

### 3.5 Thresholds and time scales (W3)

The 30% activity threshold is a choice. For quasi-concave tuning curves the code is convex at every threshold; Type-1 relations form a filtration in the threshold with critical value $\theta^*_\sigma=\max_x\min_{i\in\sigma}\tilde\lambda_i(x)$, which moves by at most the sup-norm change of the tuning curves; and a pairwise containment holds at every threshold iff the normalised tuning curves are pointwise ordered **[proved]** (Theorem 8). So Type-1 structure has a stable threshold-free summary and Type-2 relations are intrinsically threshold dependent.

The *canonical margin* $c_f(\theta)$ of a relation is positive exactly where $f$ is in the canonical form at threshold $\theta$, and moves by at most $\varepsilon$ when every normalised tuning curve moves by $\varepsilon$ **[proved]** (persistent-canonical-form note, Lemma 2 and Theorem 1). Its persistence diagrams are stable in bottleneck distance **[cited]** (stability theorem, applied in Theorem 2 of that note).

**Time scale is spatial width [proved].** Smoothing spikes in time with width $s$ on runs at speed $v$ is smoothing the fields in space with width $vs$. For Gaussian fields of width $w$, the spike code at threshold $\theta$ is the rate-map code at $\theta^{1+(vs/w)^2}$. At the defaults ($s=0.2$ s, $v\approx0.4$ m/s, $w\approx8$ cm), "30% of peak" in spikes is about 9% of peak on the rate map (Theorem 3 of that note).

**What spikes can estimate [proved].** From spikes alone the plug-in critical threshold is inconsistent (Proposition 4); the test-based sweep estimates a mass-weighted threshold $\theta^*_\sigma(m)$ that ignores intersections of tiny measure (Propositions 5, 7). With W2's corrected ratio, containments get threshold intervals from spikes whatever the dropout, including shared dropout (Propositions 8, 8′). Across threshold and time scale together, the Type-1 complexes form a bifiltration only for Gaussian fields, so per-scale profiles rather than multiparameter invariants are the summary; they are stable in the scale, and for Gaussian fields a change of scale is a per-cell shift whose size is estimable from spikes alone (Proposition 10, Theorem 11, Proposition 12). The test-based onset (binarise, then test) cannot be made scale-free: it converges to the onset of a noise-blurred ratio that depends on the smoothing scale, and calibration does not change that limit **[proved]** (Proposition 14). Under a Gaussian pass model (each pass crosses each field once), critical thresholds and containment thresholds have closed forms in field centres and widths that are estimable from spike times within passes, with no smoothing or binarisation **[proved]** (Proposition 13); at 40 laps with speeds varying by lap the estimate has bias ≤ 0.02 and sd ≤ 0.04, while skewed fields bias it by about 0.07 **[numerical, simulation]**. A lap bootstrap gives confidence bands for normalised rate maps; it is asymptotically exact when each cell's map has a single peak bin and fails for tied peaks, where a conservative relative band is valid (Theorem 9). Coverage in simulation: 90% at nominal 90%, width 0.14 at 40 laps; with tied peaks, 0.77 at nominal 0.90 **[numerical, simulation]**.

### 3.6 Convexity certificates (W4)

Removing noisy words can create spurious local obstructions to convexity: for every $r$ there is a convex code of three intervals whose denoised code has one **[proved]** (Propositions 6–7). So an obstruction found in data needs a certificate.

**Proposition A [proved].** The margin $\gamma$ of a code (its smallest atom probability) has no nontrivial confidence lower bound: any valid lower bound is 0 with probability at least $1-\alpha$ whenever the code is not the full code.

**Theorem D [proved].** For an obstruction chosen on separate bins, with probability at least $1-\alpha$: if the true code's margin exceeds a computable $\bar m$ and the star's facets have positive lower bounds, the true code has the same local obstruction, so the code of positive-occupancy atoms is not convex (a statement about that abstract code, not about the fields: an atom of occupancy zero is invisible to data). Companion results give a refutation test (E), noise-rate bounds estimated from inside- and outside-field bins with cross-fitting (F, F′), per-cell episode lengths (I), family-wise control over many obstructions (H), and pruning of spurious words that keeps the certificate valid (J) **[proved]**; J's own guarantee, that every kept word is real, is proved only for a candidate list fixed in advance.

**Proposition G (power and noise floor) [proved].** Certification at resolution $m_0$ is eventually possible iff every pattern behind $\bar m$ has probability below $m_0$ times its noise factor. In a non-convex star the word's region is pure contamination. Dividing by the keep factor cancels the survival of the word's own cells, so for a one-cell obstruction the floor is about $\delta\mu+\varepsilon\,\mu(\emptyset)/(1-\delta)$, for neighbouring atoms of mass $\mu$ and an outside region of mass $\mu(\emptyset)$ (a plug-in estimate, not a confidence statement). An earlier version gave $\delta\mu/(1-\delta)$; an independent review refuted it.

End to end on a simulated 2 m track with 800 laps, $\delta=0.1$ and $\varepsilon=0.001$, a non-convex cell is certified at 10 cm resolution ($m_0=0.047$, $\bar m=0.035$) **[numerical, simulation]**.

### 3.7 Dimension (W5, W8)

**Intervals.** A code is realisable by intervals on a discretised line iff its words can be ordered so every neuron's words are consecutive (the consecutive-ones property) **[cited]** (Rosen and Zhang 2017, source checked) [@rosen2017dimension]. The fewest deletions to reach an interval code is NP-hard **[cited]** (consecutive-ones submatrix, with a one-line reduction); for a fixed order, the fewest bit flips is a maximum-subarray scan per neuron **[proved]**; the frequent-word code is consistent with an explicit sample size when noise per bit is small relative to the smallest atom **[proved]** (Theorem 5). Whether fewest flips over all orders is NP-hard is open **[conjectured]** (C10).

**A Helly-type test [proved].** The overlap of three intervals equals the overlap of two of them (Lemma 11). Hence interval fields satisfy a three-cell inequality under bit-flip noise with *any* dropout below 1, even dropout that varies along the track, and `helly_test` rejects it at level $\alpha$ (Theorem H).

**Embedding dimension.** If fields are convex open sets in $\mathbb R^d$, the code's complex is their nerve, so it is $d$-Leray, and an induced subcomplex with homology in degree $d$ (a *witness*) shows the dimension is at least $d+1$ **[cited]**. A facet-baseline estimate of the co-activity complex is consistent for a thresholded population complex $\Delta_r$ (Theorem E1), which equals the true complex when false positives are rare and overlaps not too small (Theorem E2) **[proved]**. The usual independence ratio is the wrong scale for sets of three or more cells (Remark E3) **[proved]**. Thresholding can create false witnesses: four intervals can give a chordless 4-cycle, a false bound of 2 on a line (Proposition E4) **[proved]**. The Leray number of the whole estimated complex is too fragile to report; in simulation it ranged up to 4 for both an open field and a track **[numerical, simulation]**.

### 3.8 Algebraic invariants are not noise-stable (W9)

Is the regularity or projective dimension of the polarized neural ideal (Kara and Lew 2026) [@kara2026polarized] a usable data summary? No. One added or removed word can move reg by $n-1$ and pdim by $n-2$, for large nondegenerate codes and for words at Hamming distance 1 **[proved]** (families S3, from values in Kara–Lew). About half of all one-word changes at $n=4$ change at least one invariant (exhaustive), and adding one random non-codeword to codes of 5 random intervals changed (pdim, reg) in 73% of 150 trials **[numerical, simulation]**. Whether $n-1$ and $n-2$ are the worst case is open **[conjectured]** (C5). Multigraded Betti numbers in multidegrees that avoid the flipped neurons do not change **[proved]** (S2), and if the denoised code equals the true code with probability tending to 1, so does its whole Betti table **[proved]** (S6).

### 3.9 The space of a sense (W10)

For place cells the stimulus space is measured; for taste it is hidden and sampled only at the delivered stimuli. "Dimension of a sense" can then mean three different things: the number of independent channels (what W7's Boolean rank counts), the dimension of a perceptual *map* that the receptive fields tile as place fields tile a track, or the dimension of the population activity cloud. In the map reading, a neuron firing for both sucrose and NaCl may cover the region between them rather than two channels at once ([perceptual-space note](../theory/perceptual-space.md)).

Four tastes cannot settle the map dimension: any taste-field matrix on $m$ stimuli is realised by convex fields in $\mathbb R^2$, and in $\mathbb R^1$ exactly when it has an interval order **[proved]** (S1). So a higher-dimensional map has to be seen through stimuli between the tastes or through trial-to-trial variability. Convex fields leave no holes along a mixture or concentration series **[proved]** (S2). Under a jitter model the sign of a noise correlation is the sign of an inner product of field-boundary normals, so noise correlations measure the map's angles **[proved]** (S3a; S3b is [cited], Plackett's identity); $k$ neurons with pairwise negative noise correlations force map dimension at least $k-1$ **[cited]** (S4); a shared gain can hide negative noise correlations but not create them **[proved]** (S5). A pre-specified "betweenness" test built on W7's order has level at most $\alpha$ under labelled lines with shared gain and useful power when pooled over about 10 sessions **[numerical, simulation]** (S6). On a hollow-sphere map (Henning's tetrahedron surface) no hemispherically convex field contains all four tastes **[proved]** (S7), which bears on W7's 302 all-four-taste neurons. These proofs have not yet been read by a separate session or a person, and no data analysis has been run yet.

## 4. Data and methods

| Dataset | Content | Used for |
|---|---|---|
| DANDI 000044 (Grosmark and Buzsáki, Buzsáki lab; also CRCNS hc-11) [@dandi000044; @grosmark2016diversity] | Silicon-probe CA1, rats on novel linear tracks; 10 direction-runs with linearised laps | Place-cell pipeline, theory predictions, intervals, certificates |
| DANDI 001958 (Lee, CC-BY-4.0) [@dandi001958] | CA1 on a W-track, 4–7 run epochs per day, units sorted over the whole day; 4 rats × 4 routes, 636 cells | Pooling laps of the *same* cells |
| DANDI 000552 (Huszár et al. 2022) [@dandi000552; @huszar2022preconfigured] | CA1 in mice; 7 open-field sessions, 3 also with a linear track in the same recording | Embedding dimension |
| DANDI 002009 (Sciolino, Fan, To) [@dandi002009; @fan2026locus] | Miniscope calcium imaging of mouse gustatory cortex; 26 palatability sessions, 16 mice, 5,038 neurons, 4 tastants × 24 trials, with locus-coeruleus stimulation | Taste |

Place cells: 50 ms bins inside laps, Gaussian smoothing 0.2 s, active at ≥ 30% of the cell's peak, pyramidal cells with a place field, peak ≥ 1 Hz and ≥ 0.5 bits/spike; each running direction analysed separately. Ground truth: each cell's place field (rate ≥ 30% of the rate-map peak) and the canonical form of the field cover. *Recall* is the share of true relations (degree ≤ 3) implied by the inferred ones; *strict recall* counts only inferences that are themselves true; *precision* is the share of inferred relations that hold for the measured fields. Null: independent circular shifts of each cell's spikes within laps.

Taste: per-trial response is the mean in a window minus a −3 to −1 s baseline; calcium-shifted epochs early 0.5–1.0 s and late 1.0–2.5 s; a neuron responds to a taste when an exact one-sided sign-flip test over 12 trials is a discovery at BH-FDR 0.05; single-trial activity is a response above the 95th percentile of the neuron's own pre-delivery pseudo-responses.

Every analysis has a script in `examples/`; the results pages name it.

## 5. Results on data

### 5.1 CA1 on a linear track: structure from spikes alone (DANDI 000044)

With the original (Poisson) relation test, relations recovered from spikes alone beat the circular-shift null in 8 of 10 direction-runs ($p\le0.015$, mostly at the permutation floor 0.005); the two exceptions have the fewest place cells (5 and 8). Precision is 0.69–1.00 against a null of 0.39–0.65. Overall recall is about a quarter, and Type-1 recall is 0.25–0.53 **[numerical, data]**. In simulation the same pipeline keeps about 90% recall at out-of-field noise up to 0.5 Hz, while the exact canonical form loses every relation at 0.25 Hz **[numerical, simulation]**.

**The containment barrier is visible.** Of 477 single containments $U_i\subseteq U_j$ in the measured fields, only 5% have the containing cell's dropout below the barrier; strict recall is 0.36 for those and 0.05 for the rest. Type-1 recall rises with laps (0.31 → 0.46 from 25% to 100% of laps) while Type-2 recall stays at 0.17 **[numerical, data]**, as Theorem 3 predicts.

**The bit-flip model is right in kind, wrong in size.** It predicts that 5% of true disjointness relations could ever be certified; 63% can. False positives sit in a boundary layer next to the field (P(active) 0.36 inside, 0.14 one 5 cm bin outside, 0.02 at 30–40 cm), so distant fields see far less spurious co-activity than the average $\varepsilon_i$ implies. A model of cells independent given position matches the pooled ratios (Type 1: 0.34 observed, 0.34 predicted; Type 2: 0.71 and 0.74) **[numerical, data]**.

**Calibration removes most of the earlier recall.** With W1's calibrated test the pipeline accepts 115 relations instead of 5,761, precision rises from 0.82 to 0.89, and strict Type-1 recall falls from 0.25 to 0.03; with exact conditional p-values, 227 relations at precision 0.88 and strict Type-1 recall 0.04, still rising with laps **[numerical, data]**. The recordings are short of violation episodes: about 50 laps per run.

**The dropout correction turns the barrier into a sample-size problem.** With W2's test, pairwise containment recall rises with laps, 0.14 at 25% to 0.45 at 100% (precision 0.47 against an 8% base rate), while the plain test stays at 0.03–0.07 **[numerical, data]**. (The results page's prose gives 0.13 for the first value; its table gives 0.14.) The conservative robust mode gives 0.27 at precision 0.58.

### 5.2 Pooling laps of the same cells (DANDI 001958)

000044 cannot pool laps beyond a session, because each session is a different animal. In 001958 the same CA1 cells are seen in every run epoch of a day. Pooled over 4 rats × 4 routes (636 cells), calibrated strict Type-1 recall rises from 0.012 with 25% of traversals (26–47) to 0.119 with all of them (102–189), and rises in every one of the 16 runs. The plain Type-2 test stays at 0.10–0.11; W2's test recovers 0.29 → 0.36 of containments at precision about 0.4 **[numerical, data]**. Caveat: epochs differ in visual condition, so fields need not be identical across them.

This is the clearest confirmation of the theory's sample-size predictions: detectability of disjointness is limited by violation episodes, and supplying laps of the same cells supplies them.

### 5.3 Threshold-free comparison

Using the rate maps' critical thresholds instead of a fixed 30% field (8 direction-runs on the 1.6 m track; 2,888 unordered and 5,776 ordered pairs): the critical threshold ranks spike-certified disjointness with AUC 0.86 (calibrated test); the length of a containment's threshold range ranks W2's acceptances with AUC 0.84; and 79% of W2's containments hold at *some* map threshold, against a base rate of 26% **[numerical, data]**. So most of W2's "false" containments at 30% are threshold dependence, as Theorem 8 predicts. The lap-bootstrap band is 0.5–1.0 on these sessions, so no relation is certified by margin yet **[numerical, data]**. Bringing each rate map to the spike code's time scale (Proposition 12) depends on how the field-crossing time $\tau_i$ is measured. The within-pass SD overstates it about threefold on CA1, because out-of-field spikes form heavy tails; with a robust spread (IQR/1.349, median 0.27 s against 0.2 s smoothing) the correction is large (exponents 0.42 / 0.64 / 0.80) and makes agreement *worse*: Spearman between $\theta^*$ and the calibrated spike onset 0.53 → 0.31, containment AUC 0.84 → 0.77 **[numerical, data]**. So time smoothing matters at this scale, but the Gaussian correction does not close the gap between spike and map thresholds on CA1. The Gaussian pass model (§3.5) does better as an estimator: from spike timing alone, with the robust $\tau$, it recovers the maps' critical thresholds without bias (mean difference −0.01 and +0.02) to a median error of 0.14 on 000044 (1,221 pairs) and 0.12 on 001958 (4,707 pairs), Spearman 0.77 and 0.59 **[numerical, data]**.

### 5.4 Is the track code one-dimensional?

At the 30% threshold the measured fields' code is not an interval code in 7 of 10 runs, because of two-component fields **[numerical, data]**. From spikes alone, without position or bin order, the consecutive-ones order of the code recovers the cells' order along the track where there are enough cells: $|\rho|$ 0.51–0.89 against a null of 0.13–0.25 ($p=0.01$, the floor) in Buddy "out" and both Achilles runs **[numerical, data]**. It fails in Gatsby, where cells firing at both track ends glue the ends together. The Helly test rejects 62 and 60 triples in the two Achilles runs when bins are treated as independent, enriched 2–3× for triples with non-1-D measured fields; with W1's thinning none survive, because the pairs co-fire in only 5–20 separate episodes **[numerical, data]**.

**The map of the track, drawn from spikes.** A dropout-robust co-firing score (the lift, computed only on laps on which both cells fired) gives two pictures without position or bin order: the co-firing nerve and the population manifold (the cloud of 50 ms population vectors). In both Achilles runs (46 and 55 place cells) the population vectors lie on a curve, and reading position off as arc length along it reconstructs the track to a median error of 9 and 8 cm ($|\rho|$ 0.92 and 0.95; a random guess gives about 40 cm on the 1.6 m track); 93–100% of the pairs whose co-firing beats a shift null have overlapping measured fields, though only 8–43% of overlapping pairs are certified at that threshold **[numerical, data]**. With 5–17 cells the nerve layout still orders the cells in 6 of 8 runs, but the manifold collapses into clusters and the reconstruction is at chance (31–41 cm) except in two runs **[numerical, data]**. The barcode does not yet say "line" with confidence: in Achilles the longest H1 bar (0.68–0.73) is above its shuffle's 95th percentile (0.57–0.58), against a null that destroys all structure **[numerical, data]**. Pooling both running directions gives a folded line that closes into a loop only through a thin bridge at one end of the track (Achilles: 42 nearest-neighbour links across that end against 978 between neighbouring 20 cm stretches) **[numerical, data]**.

![The CA1 map of the track from spikes alone, rat Achilles, inbound laps](../figures/topology/Achilles-10252013_in.png)

*Figure 1. Rat Achilles, inbound laps (46 place cells, 49 laps; DANDI 000044). Panels (a) and (f) use the measured fields; everything else is computed from spikes alone, with position used only to shade and grade. (a) fields and dropout; (b) co-firing beyond chance as arcs; (c) layout of the co-firing nerve; (d) the population manifold (Isomap); (e) barcode of the co-firing nerve; (f) barcode of the fields' nerve; (g) position read off the manifold against true position; (h) four single laps. From `examples/track_topology_dandi_000044.py`; see `docs/results/track-topology.md`.*

### 5.5 Embedding dimension: open field against track (DANDI 000552)

With single-field cells and witnesses confirmed on held-out bins by Poisson tests, the open field gives dimension 2 in every session with at least 37 such cells (3 of 3), and the linear tracks give 1 in every direction with enough cells, including the same cells that give 2 in the open field **[numerical, data]**. Searched and reported on the same bins, the bound overshoots to 3.

With calibrated tests the claim is weaker. On whole sessions with cross-fitting, one open-field recording (e15-13f1 220119) confirms 2 on its own, by a chordless 5-cycle with $p=0.012$ after correcting for 20 witnesses; pooled over 5 open-field recordings, $p=0.062$ (min-$p\times5$) or 0.31 (Fisher); every track gives 1 **[numerical, data]**. This rests on a block-bootstrap face test that is only asymptotically valid; with finite-sample KL face bounds nothing is confirmed. The bottleneck is certifying that edges are present, not that non-faces are absent.

### 5.6 Convexity certificates on CA1: a negative result

Run on local stars around the 51 two-field cells of 000044 (and 51 single-field controls), all 87 local obstructions found are inconclusive ($\bar m=1$, $\gamma_L=0$); none is refuted **[numerical, data]**. The cause is dropout: the cross-fitted per-bin dropout bounds have quartiles 0.41 / 0.71 / 0.93, which push every noise-corrected bound to its trivial value. The software's plug-in noise floor on these 87 obstructions is 0 for 56 (no pattern behind $\bar m$ in the holdout), at or above the resolution $m_0$ for 27 and below it for 4 **[numerical, data]**: for about a third, more laps coded this way would not reach $m_0$; for the rest the plug-in does not decide. Coding by field passes lowers dropout (pass-level quartiles 0.17 / 0.43 / 0.69) but multiplies false positives by the pass length **[numerical, data]**. A re-run with pruning of spurious words on 8 whole runs and every star finds no obstruction left, but only because pruning keeps only the empty word, so "no obstruction" says nothing about convexity **[numerical, data]**.

The negative result is informative: at 50 ms resolution, CA1 single-bin codes cannot certify convexity obstructions at any useful resolution, and a coding with small $\delta$ and small $\varepsilon$ is needed first.

### 5.7 Taste (DANDI 002009)

**Taste fields.** In the calcium-late epoch, 1,896 of 4,200 neurons (45%) of ChrimsonR mice respond to at least one taste; 37% of responsive neurons respond to 3–4 tastes, narrower than the about 66% reported by Levitan et al. (2019) [@levitan2019taste] **[numerical, data]**.

**A one-dimensional order that is not palatability.** Counting neurons whose taste set is not an interval in a given order of the four tastes, the best of the 12 orders is NaCl–sucrose–citric acid–quinine in every epoch, condition and group, far below the null for the best order (late ChrimsonR control: 285 violations against 428 ± 9, $p\le0.002$) **[numerical, data]**. The palatability order (sucrose–NaCl–citric–quinine) beats chance only in the late epoch of ChrimsonR mice, and by less. The order is stronger late (margin about 16 sd) than early (about 4 sd). Per session it is noisier: best or tied in 7 of 20 ChrimsonR sessions. Caveat: these pooled p-values assume neurons are independent.

**Boolean rank.** Exact Boolean rank is 4 in 45 of 50 late-epoch session-conditions, which is uninformative because rank 4 is generic on 4 columns **[numerical, simulation]** (30,780 of 32,767 row families). The rank *profile* is informative: flips needed to reach rank ≤ 1, 2, 3 are 44%, 25%, 12% of the ones. The best rank-2 factorisation in the late epoch is {sucrose} + {NaCl, citric acid, quinine} in 9 of 20 ChrimsonR sessions; the early epoch has no dominant pair **[numerical, data]**.

**Single-trial relations.** Single trials are noisy (median dropout 0.48, median false-positive rate 0.20 in ChrimsonR late control), so the plain test is blocked by the barrier ($\delta_j\approx0.5>0.2$). W1's exact conditional test recovers 1,483 containments at 88% precision against 52 for the Poisson test; W2's cross-fitted test recovers 2,544 at 84%. Out of 107,985 true containments, recall stays low (2.4% for W2). Relations accepted at more than half of the activity thresholds are the most precise: W2's persistent set is 1,282 containments at 91% **[numerical, data]**. A combined test (W1's p-value with W2's ratio) is valid against independence **[proved]** but loses precision (73% at its best threshold), because it tests dependence rather than containment.

## 6. Discussion

**What can be certified from co-firing alone.** Disjointness of receptive fields is the robust part of the code: it survives dropout, it rises with data at the rate the theory predicts, and its threshold dependence has a stable summary. Containment is reachable only with an explicit correction for the containing cell's dropout, and then behaves like an ordinary sample-size problem. Convexity obstructions are the fragile part: a confidence bound on the code's margin does not exist, and the relative certificates that replace it need dropout well below what single 50 ms bins of CA1 show.

**Effective sample size is counted in episodes.** The most consequential correction was statistical, not algebraic. Treating smoothed bins as independent inflated the recovered relations by a factor of about 50 on CA1 (5,761 against 115 accepted relations). Valid inference needs tens of violation episodes per relation, which is why pooling laps of the same cells (001958) mattered more than any change to the test.

**Dimension of a sensory map.** For place cells, the code supports the expected dimension (1 on tracks, 2 in the open field) under tests that treat bins as independent, and confirms 2 in one recording under calibrated tests. For taste the analogous question is open. The interval order NaCl–sucrose–citric–quinine says the four taste regions are linked in a chain by neurons responding to neighbouring tastes, and the rank-2 split says sucrose against the rest is the dominant two-generator description late in the response. Whether there is a continuous taste map in which these regions sit, as place fields sit in an environment, is a different question from how many channels taste has (§3.9). Four tastes alone cannot show a map of dimension above 2; the tests that could are along the 20 mixture and 16 sucrose-concentration sessions of DANDI 002009, and in the signs of noise correlations on single tastes. Those analyses are planned (W10), not yet run.

**Algebraic invariants.** Regularity, projective dimension and full Betti tables of neural ideals are not robust to the noise that real codes have. They should be computed only on a denoised code that passes the margin check, and restricted Betti tables are the candidate robust summary.

## 7. Limitations

- Proofs are written and self-checked by AI sessions; none has had an outside review. The margin note (W4) is flagged for human review in the plan.
- Most theorems assume model M1: noise independent across cells given the stimulus, and fields that are fixed sets. CA1 dropout is partly lap-level (shared) and position dependent; W2 treats both for pairs, not triples.
- The novel-track sessions of 000044 are short (about 50 laps per direction). Results on them are often power statements.
- The 001958 pooling mixes epochs with different visual conditions.
- The embedding-dimension result at 2 rests on an asymptotically valid bootstrap for faces.
- The taste pooled tests assume neurons are independent; the order and rank results need a dependence-preserving null. In the published taste file, stimulation trials are not in acquisition order, so stimulation cannot be separated from time in session.
- No novelty claim is made; the literature search was bounded (alphaXiv and OpenAlex, 1 December 2026).

## 8. Reproducibility

Code: the `neurocodes` package (pure Python with NumPy). Theory checks run in CI: `docs/theory/checks.py`, `calibration_checks.py`, `checks_dropout.py`, `persistent_checks.py`, `margin_checks.py`, `interval_checks.py`, `dimension_checks.py`, `checks_taste.py`, `polarized_stability.py`. Data analyses: `examples/place_cells_dandi_000044.py`, `ca1_theory_predictions.py`, `ca1_pooled_epochs.py`, `ca1_threshold_free.py`, `ca1_certify_convexity.py`, `interval_codes_dandi_000044.py`, `embedding_dimension_dandi_000552.py`, `taste_dandi_002009.py`, `taste_threshold_sweep.py`. Data are streamed from DANDI's public S3 manifests.

## Figures

Existing: place fields and pairwise relations (`docs/figures/buddy_out_fields.png`); recall against laps, Poisson and calibrated (`ca1_recall_vs_laps.png`, `ca1_recall_vs_laps_calibrated.png`); predicted against observed $\kappa$ (`ca1_kappa_predicted_vs_observed.png`). Figure 1 (§5.4): the topology of the place-cell map of the track recovered from spikes (`figures/topology/Achilles-10252013_in.png`; both directions pooled in `Achilles-10252013_both.png`). Planned figures are listed in [figures.md](figures.md).

## Disclosure

Drafted by Claude (Anthropic) from the repository's notes and results, which were written by Claude sessions in this project, each working on one workstream, under the direction of Joe Rusinko. Literature searches used the alphaXiv and OpenAlex connectors. No person outside the project has reviewed the text or the proofs.

## References

The bibliography is [`references.bib`](references.bib); [chapter 12](textbook/12-references.md) of the textbook annotates every entry (summary, connection to the project, how far it was read) and records how each was checked. Citations in this article are written `[@key]`. The works cited here:

- [@curto2013neural] Curto, Itskov, Veliz-Cuba, Youngs (2013). The neural ring: an algebraic tool for analyzing the intrinsic structure of neural codes. *Bull. Math. Biol.* 75, 1571–1611. doi:10.1007/s11538-013-9860-3
- [@curto2017convex] Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu, Youngs (2017). What makes a neural code convex? *SIAM J. Appl. Algebra Geom.* 1, 222–238. doi:10.1137/16M1073170
- [@rosen2017dimension] Rosen, Zhang (2017). Convex neural codes in dimension 1. arXiv:1702.06907.
- [@kara2026polarized] Kara, Lew (2026). Neural codes via homological invariants of polarized neural ideals. arXiv:2602.16993.
- [@hoeffding1956successes] Hoeffding (1956). On the distribution of the number of successes in independent trials. *Ann. Math. Statist.* 27, 713–721. doi:10.1214/aoms/1177728178
- [@wagner2011stable] Wagner (2011). Multivariate stable polynomials: theory and applications. *Bull. AMS* 48, 53–84. doi:10.1090/S0273-0979-2010-01321-5
- [@burns2022probabilistic] Burns, Irwansyah (2022). Efficient, probabilistic analysis of combinatorial neural codes. arXiv:2210.10492.
- [@giusti2015clique] Giusti, Pastalkova, Curto, Itskov (2015). Clique topology reveals intrinsic geometric structure in neural correlations. *PNAS* 112, 13455–13460. doi:10.1073/pnas.1506407112
- [@amarasingham2015ambiguity] Amarasingham, Geman, Harrison (2015). Ambiguity and nonidentifiability in the statistical analysis of neural codes. *PNAS* 112, 6455–6460. doi:10.1073/pnas.1506400112
- [@petersen2018sage] Petersen, Youngs, Kruse, Miyata, Garcia, García Puente (2018). Neural ideals in SageMath. ICMS 2018, LNCS, 182–190. doi:10.1007/978-3-319-96418-8_22
- [@levitan2019taste] Levitan, Lin, Wachutka, Mukherjee, Nelson, Katz (2019). Single and population coding of taste in the gustatory cortex of awake mice. *J. Neurophysiol.* 122, 1342–1356. doi:10.1152/jn.00357.2019
- [@grosmark2016diversity] Grosmark, Buzsáki (2016). Diversity in neural firing dynamics supports both rigid and learned hippocampal sequences. *Science* 351, 1440–1443. doi:10.1126/science.aad1935
- [@huszar2022preconfigured] Huszár, Zhang, Blockus, Buzsáki (2022). Preconfigured dynamics in the hippocampus are guided by embryonic birthdate and rate of neurogenesis. *Nat. Neurosci.* 25, 1201–1212. doi:10.1038/s41593-022-01138-x
- [@fan2026locus] Fan, To, Sciolino (2026). Locus coeruleus activation transforms cortical taste representations. *Cell Rep.* 45, 117990. doi:10.1016/j.celrep.2026.117990
- [@boucher2022thesis] Boucher (2022). Honors thesis, Hobart and William Smith Colleges; FASEB J. abstract. *Not verified against a published record.*
- Datasets, by versioned DOI: DANDI 000044 [@dandi000044], 000552 [@dandi000552], 001958 [@dandi001958], 002009 [@dandi002009].

*Unverified details (the Boucher thesis) are marked in chapter 12; check them before submission.*
