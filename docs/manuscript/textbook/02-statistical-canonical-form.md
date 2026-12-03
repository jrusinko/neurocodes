# Chapter 2. The statistical canonical form

*Source: [theory/statistical-canonical-form.md](../../theory/statistical-canonical-form.md) (Lemma 1, Theorems 1–9). Labels as in the [manuscript README](../README.md#status-labels).*

## 2.1 A model of noisy observation

**Model M1.** Bins $t=1,\dots,T$ give i.i.d. stimuli $x_t\sim\mu$ and observed words $W_t$. Given the stimulus, neurons fire independently, with
$$\Pr(i\in W_t\mid x_t=x)=(1-\delta_i)\,\mathbf 1_{U_i}(x)+\varepsilon_i\,\mathbf 1_{U_i^c}(x).$$
$\delta_i$ is the *dropout* rate (silent inside the field) and $\varepsilon_i$ the *false-positive* rate (active outside it). This is *bit-flip noise*.

M1 is deliberately simple. Its two strongest assumptions, that bins are independent and that noise is independent across cells, are relaxed in Chapters 3 and 4.

## 2.2 The violation ratio

For a relation $f=f_{\sigma,\tau}$:
- $q_f=\Pr(f(W)=1)$, the probability a bin violates it;
- $\pi_f=\prod_{\sigma}p_i\prod_\tau(1-p_j)$, the same probability if cells fired independently with their marginal rates $p_i$;
- $\kappa_f=q_f/\pi_f$, the **violation ratio**: 1 under independent firing, 0 for an exact relation without noise.

**The test.** With $O_f$ the observed violations and $\hat E_f$ their expected number under independence (plug-in rates), accept $f$ when $O_f\le r\hat E_f$ and a test of independence rejects at level $\alpha$. Defaults: $r=0.3$, $\alpha=10^{-3}$. The **statistical canonical form** is the set of minimal accepted relations up to a degree cap.

**Lemma 2.1 [proved] (Lemma 1).** The scan returns exactly the minimal accepted relations, whatever the acceptance rule. The docstring's proviso that acceptance be inherited by multiples is unnecessary, and false for this test: a multiple can fail the test while being logically implied. So "implied by the output" and "passes the test" are different, and comparisons with ground truth must say which they use. (This is why Chapter 8 reports *strict* recall.)

## 2.3 What the scan estimates

**Theorem 2.2 [proved] (Theorem 1, consistency).** With i.i.d. bins, $f$ is accepted with probability tending to 1 if $\kappa_f<r$ and to 0 if $\kappa_f>r$, exponentially fast in $T$.

So the output converges to $\mathrm{SCF}_r$, the minimal relations with $\kappa_f<r$. That is a well-defined population object. It is **not** the canonical form in general.

**Theorem 2.3 [proved] (Theorem 4, exact recovery).** If the noise is small enough and $r$ is below a margin $\gamma$, which is bounded below by the smallest atom's probability, the output equals the canonical form (up to the degree cap) and the denoised code $V(\mathrm{SCF})$ equals the true code.

**Proposition 2.4 [proved] (Proposition 2, how much data).** Without noise, a true relation is accepted iff $T\hat\pi_f\ge\ln(1/\alpha)$, and no test based on the violation count can do better. For two fields each covering 10% of a track, that is about 690 *independent* bins at $\alpha=10^{-3}$.

Chapter 3 shows that "independent" is doing a lot of work in that sentence.

## 2.4 Two kinds of relation, two kinds of noise

**Theorem 2.5 [proved] (Theorem 3).** Under bit-flip noise:
1. For disjointness $U_i\cap U_j=\emptyset$: $\kappa\le\varepsilon_i/p_i+\varepsilon_j/p_j$. Type 1 is driven by false positives and hardly at all by dropout.
2. For containment $U_i\subseteq U_j$ with no false positives: $\kappa=\delta_j/(1-p_j)$. Only the dropout of the *containing* cell matters.
3. Higher-order disjointness gets harder when the sub-pairs overlap more than chance.

**Corollary 2.6 [proved] (the containment barrier).** If $\delta_j\ge r(1-p_j)$ (about 28% for $r=0.3$), the containment $U_i\subseteq U_j$ is never certified, however much data is recorded.

*Why.* When $i$ fires, the animal is in $U_i\subseteq U_j$, so $j$ should fire too; it fails to with probability $\delta_j$. Those failures are violations, and there are $\delta_j$ of them per $i$-bin no matter how long one records. The test asks for violations to be below $r$ times chance, and chance is $1-p_j$.

**Prediction.** More laps will raise Type-1 recall and leave Type-2 recall flat. Chapter 8 checks this on CA1 (it holds), and Chapter 4 removes the barrier.

## 2.5 Thresholds

The activity rule "rate ≥ 30% of the cell's peak" is a choice. Theorem 8 says how the code depends on it.

**Theorem 2.7 [proved] (Theorem 8).** Let the tuning curves be quasi-concave. Then:
1. the code is convex at every threshold;
2. Type-1 relations form a filtration: $U_\sigma=\emptyset$ holds exactly for thresholds above $\theta^*_\sigma=\max_x\min_{i\in\sigma}\tilde\lambda_i(x)$ (normalised rates), and $\theta^*_\sigma$ moves by at most the sup-norm change of the tuning curves;
3. a pairwise containment holds at every threshold iff the normalised tuning curves are pointwise ordered. For Gaussian fields it holds only below $\exp(-\Delta c^2/2(w_j-w_i)^2)$.

So Type-1 structure has a stable, threshold-free summary, and Type-2 relations should be reported with the range of thresholds on which they hold. Chapter 5 develops this.

## 2.6 Convexity after denoising

Denoising goes in the opposite direction to noise: it removes words. That can create obstructions the fields do not have.

**Proposition 2.8 [proved] (Propositions 6–7).** Removing words can create local obstructions only when the simplicial complex is unchanged, and for every $r$ there is a convex code of three intervals whose denoised code has a local obstruction.

So a convexity obstruction found in a denoised code is not evidence of non-convexity by itself. Chapter 6 asks what would be.

## 2.7 Dependent bins

**Theorem 2.9 [proved] (Theorem 9).** For $m$-dependent bins an exponential bound holds with the effective sample size divided by $m+1$. When activity comes in clumps of length $L$, the Poisson p-value can be wrong by a factor $e^{E(1-1/L)}$.

In a simulation of independent neurons with 1-second episodes, 21% of pairs were certified "disjoint" at nominal $\alpha=10^{-3}$ **[numerical, simulation]** (theory note, Summary). This was the project's main action item on 1 December, and Chapter 3 is the answer.

## Exercises

1. Show that for $U_i\subseteq U_j$ with no false positives ($\varepsilon_i=\varepsilon_j=0$), $\Pr(j\notin W\mid i\in W)=\delta_j$ exactly. Conclude Corollary 2.6. Where does the argument use $\varepsilon_i=0$?
2. Construct three intervals on a line and a noise level for which the scan, at $r=0.3$, removes a word whose removal creates a local obstruction (Proposition 7 gives one).
3. Why does the median per-relation $\hat\kappa$ for Type 1 on CA1 (0.09) sit far below the pooled ratio (0.34)? (See Chapter 8 and Theorem 2.9.)
