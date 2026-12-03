# Chapter 2. The statistical canonical form

*Source: [theory/statistical-canonical-form.md](../../theory/statistical-canonical-form.md) (Lemma 1, Theorems 1–9). Labels as in the [manuscript README](../README.md#status-labels). Worked examples: [`worked_examples.py`](worked_examples.py) `2`, on the toy track of Example 1.A; they illustrate, they are not results.*

## 2.0 Definitions

- **Bins.** Time is cut into bins $t=1,\dots,T$ (50 ms in the place-cell pipeline). In bin $t$ the stimulus is $x_t$ and the observed word is $W_t\subseteq[n]$.
- **Firing rate of a cell.** $p_i=\Pr(i\in W_t)$, the share of bins in which cell $i$ is active; $\hat p_i$ is the observed share.
- **Field share.** $a_i=\mu(U_i)$, the share of time the stimulus spends in cell $i$'s field.
- **Dropout rate** $\delta_i=\Pr(i\notin W\mid x\in U_i)$ and **false-positive rate** $\varepsilon_i=\Pr(i\in W\mid x\notin U_i)$. Under the model below, $p_i=(1-\delta_i)a_i+\varepsilon_i(1-a_i)$.
- **Violation probability** of a relation $f=f_{\sigma,\tau}$: $q_f=\Pr(f(W)=1)$.
- **Independence baseline**: $\pi_f=\prod_{i\in\sigma}p_i\prod_{j\in\tau}(1-p_j)$, the violation probability if cells fired independently with their own rates.
- **Violation ratio**: $\kappa_f=q_f/\pi_f$. Observed violations $O_f=\#\{t:f(W_t)=1\}$; expected $\hat E_f=T\hat\pi_f$; plug-in ratio $\hat\kappa_f=O_f/\hat E_f$.
- **Acceptance threshold** $r$ (default 0.3) and **level** $\alpha$ (default $10^{-3}$). A relation is *accepted* when $\hat\kappa_f\le r$ and a test of independence rejects at level $\alpha$.
- **Population statistical canonical form** $\mathrm{SCF}_r$: the pseudo-monomials with $\kappa_f<r$ that have no proper divisor with $\kappa<r$, up to a degree cap. The **scan** is the algorithm that returns the minimal accepted relations from data.
- **Denoised code** $V(\mathrm{SCF})$: the words that violate no accepted relation.
- **Recall and precision.** For a set of inferred relations against a true canonical form: *recall* is the share of true relations implied by the inferred ones, *strict recall* counts only implications by inferred relations that are themselves true, and *precision* is the share of inferred relations that hold for the true fields (Example 8.B).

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

The p-value of the original test is the Poisson lower tail, $\Pr(\mathrm{Poisson}(\hat E_f)\le O_f)$. For a relation never violated ($O_f=0$) it is $e^{-\hat E_f}$, so it rejects at level $\alpha$ exactly when $\hat E_f\ge\ln(1/\alpha)\approx6.9$.

> **Worked example 2.A (the ratio of a disjoint pair).** On the toy track ($a_0=a_2=0.4$, $U_0\cap U_2=\emptyset$) let all cells have $\varepsilon=0.01$, $\delta=0.1$. Then $p_0=p_2=0.4\times0.9+0.6\times0.01=0.366$. Both cells fire in a bin when the animal is in one field and the other cell misfires: $q=0.4\times0.9\times0.01+0.4\times0.01\times0.9+0.2\times0.01^2=0.00722$. The baseline is $\pi=0.366^2=0.134$, so $\kappa=0.0539$, far below $r=0.3$. Theorem 2.5 below bounds it by $\varepsilon_0/p_0+\varepsilon_2/p_2=0.0546$, which is nearly tight here. Dropout enters only through $p_i$.

**Lemma 2.1 [proved] (Lemma 1).** The scan returns exactly the minimal accepted relations, whatever the acceptance rule. The docstring's proviso that acceptance be inherited by multiples is unnecessary, and false for this test: a multiple can fail the test while being logically implied. So "implied by the output" and "passes the test" are different, and comparisons with ground truth must say which they use. (This is why Chapter 8 reports *strict* recall.)

*Example of the proviso failing.* In Example 1.A, $x_0x_2$ holds and its multiple $x_0x_1x_2$ is logically implied. But $\pi_{x_0x_1x_2}=p_0p_1p_2$ is smaller than $\pi_{x_0x_2}$, so with few bins its expected count can fall below 6.9 and the multiple is not accepted on its own, although it follows from an accepted relation.

## 2.3 What the scan estimates

**Theorem 2.2 [proved] (Theorem 1, consistency).** With i.i.d. bins, $f$ is accepted with probability tending to 1 if $\kappa_f<r$ and to 0 if $\kappa_f>r$, exponentially fast in $T$.

So the output converges to $\mathrm{SCF}_r$, the minimal relations with $\kappa_f<r$. That is a well-defined population object. It is **not** the canonical form in general.

**Theorem 2.3 [proved] (Theorem 4, exact recovery).** If the noise is small enough and $r$ is below a margin $\gamma$, which is bounded below by the smallest atom's probability, the output equals the canonical form (up to the degree cap) and the denoised code $V(\mathrm{SCF})$ equals the true code.

**Proposition 2.4 [proved] (Proposition 2, how much data).** Without noise, a true relation is accepted iff $T\hat\pi_f\ge\ln(1/\alpha)$, and no test based on the violation count can do better. For two fields each covering 10% of a track, that is about 690 *independent* bins at $\alpha=10^{-3}$.

> **Worked example 2.D (where 690 comes from).** Without noise, $p_i=a_i=0.1$ for both cells, so $\pi=0.1\times0.1=0.01$ and the relation is never violated ($O=0$). The Poisson p-value is $e^{-T\pi}$, which is below $10^{-3}$ once $T\ge\ln(1000)/0.01=690.8$. At 50 ms per bin that is 35 s of data, *if* the bins were independent.

Chapter 3 shows that "independent" is doing a lot of work in that sentence.

## 2.4 Two kinds of relation, two kinds of noise

**Theorem 2.5 [proved] (Theorem 3).** Under bit-flip noise:
1. For disjointness $U_i\cap U_j=\emptyset$: $\kappa\le\varepsilon_i/p_i+\varepsilon_j/p_j$. Type 1 is driven by false positives and hardly at all by dropout.
2. For containment $U_i\subseteq U_j$ with no false positives: $\kappa=\delta_j/(1-p_j)$. Only the dropout of the *containing* cell matters.
3. Higher-order disjointness gets harder when the sub-pairs overlap more than chance.

**Corollary 2.6 [proved] (the containment barrier).** If $\delta_j\ge r(1-p_j)$ (about 28% for $r=0.3$), the containment $U_i\subseteq U_j$ is never certified, however much data is recorded.

*Why.* When $i$ fires, the animal is in $U_i\subseteq U_j$, so $j$ should fire too; it fails to with probability $\delta_j$. Those failures are violations, and there are $\delta_j$ of them per $i$-bin no matter how long one records. The test asks for violations to be below $r$ times chance, and chance is $1-p_j$.

> **Worked example 2.B (the barrier on the toy track).** Take $U_3\subseteq U_0$ ($a_0=0.4$) and no false positives. Then $p_0=0.4(1-\delta_0)$ and $\kappa=\delta_0/(1-p_0)$:
>
> | $\delta_0$ | $p_0$ | $\kappa=\delta_0/(1-p_0)$ | barrier $r(1-p_0)$ | verdict at $r=0.3$ |
> |---|---|---|---|---|
> | 0.15 | 0.340 | 0.227 | 0.198 | certifiable with enough data |
> | 0.30 | 0.280 | 0.417 | 0.216 | never certified |
>
> Since $p_0$ itself depends on $\delta_0$, the barrier solves to $\delta_0<r(1-a_0)/(1-ra_0)=0.2045$ for a field covering 40% of the track.
>
> **Worked example 2.C (the barrier in a simulation).** Draw $T$ i.i.d. positions on the toy track, apply M1 with $\varepsilon=0.01$, and run the scan (`significant_relations`, $r=0.3$, $\alpha=10^{-3}$, degree ≤ 2):
>
> | $\delta$ | $T=100$ | 500 | 5,000 | 50,000 |
> |---|---|---|---|---|
> | 0.1 | $x_0x_2$ only | both | both | both |
> | 0.4 | $x_0x_2$ only | $x_0x_2$ only | $x_0x_2$ only | $x_0x_2$ only |
>
> ("both" = $U_0\cap U_2=\emptyset$ and $U_3\subseteq U_0$.) The disjointness is found with 100 bins at either dropout. The containment needs a few hundred bins at $\delta=0.1$, because $U_3$ is small ($\pi\approx0.06\times0.63$), and is never found at $\delta=0.4$, however long the recording: exactly the pattern Theorem 2.5 predicts.

**Prediction.** More laps will raise Type-1 recall and leave Type-2 recall flat. Chapter 8 checks this on CA1 (it holds), and Chapter 4 removes the barrier.

## 2.5 Thresholds

The activity rule "rate ≥ 30% of the cell's peak" is a choice. Theorem 8 says how the code depends on it.

*Definitions for this section.* A cell's *tuning curve* $\lambda_i:X\to[0,\infty)$ is its mean rate at each stimulus; the *normalised* curve is $\tilde\lambda_i=\lambda_i/\max\lambda_i$. At *threshold* $\theta\in(0,1]$ the field is $U_i(\theta)=\{x:\tilde\lambda_i(x)\ge\theta\}$. A function is *quasi-concave* if all its upper level sets are convex (for a curve on a line: single-peaked). The *critical threshold* of a set $\sigma$ is $\theta^*_\sigma=\max_x\min_{i\in\sigma}\tilde\lambda_i(x)$, the highest threshold at which all fields in $\sigma$ still meet.

**Theorem 2.7 [proved] (Theorem 8).** Let the tuning curves be quasi-concave. Then:
1. the code is convex at every threshold;
2. Type-1 relations form a filtration: $U_\sigma=\emptyset$ holds exactly for thresholds above $\theta^*_\sigma=\max_x\min_{i\in\sigma}\tilde\lambda_i(x)$ (normalised rates), and $\theta^*_\sigma$ moves by at most the sup-norm change of the tuning curves;
3. a pairwise containment holds at every threshold iff the normalised tuning curves are pointwise ordered. For Gaussian fields it holds only below $\exp(-\Delta c^2/2(w_j-w_i)^2)$.

> **Worked example 2.E (critical thresholds of Gaussian fields).** Two Gaussian tuning curves with centres 40 and 60 cm and width $w=8$ cm cross at the midpoint, 50 cm, where each is at $\exp(-10^2/(2\cdot8^2))$. So $\theta^*=\exp(-20^2/(8\cdot8^2))=0.4578$: at thresholds above 46% of peak the two fields are disjoint, below it they overlap. For containment, take a narrow field (centre 50, $w_i=5$) and a wide one (centre 54, $w_j=10$). At threshold $\theta$ the fields are $[50\pm5L]$ and $[54\pm10L]$ with $L=\sqrt{2\ln(1/\theta)}$; the left end needs $50-5L\ge54-10L$, i.e. $L\ge0.8$, i.e. $\theta\le\exp(-4^2/(2\cdot5^2))=0.7261$. A fine-grid check of the two curves gives the same 0.726. So "$U_i\subseteq U_j$" is true at 30% of peak and false at 80%: a containment comes with a range of thresholds.

So Type-1 structure has a stable, threshold-free summary, and Type-2 relations should be reported with the range of thresholds on which they hold. Chapter 5 develops this.

## 2.6 Convexity after denoising

Denoising goes in the opposite direction to noise: it removes words. That can create obstructions the fields do not have.

**Proposition 2.8 [proved] (Propositions 6–7).** Removing words can create local obstructions only when the simplicial complex is unchanged, and for every $r$ there is a convex code of three intervals whose denoised code has a local obstruction.

*How it happens.* Example 1.C is the pattern: if the true code has a small atom $\{0\}$ (a short stretch where cell 0 fires alone, between the regions where it fires with 1 and with 2) and that atom's violation ratio for $x_0(1-x_1)(1-x_2)$ falls below $r$, the scan accepts $U_0\subseteq U_1\cup U_2$, the denoised code drops $\{0\}$, and the obstruction of Example 1.C appears although all three fields are intervals.

So a convexity obstruction found in a denoised code is not evidence of non-convexity by itself. Chapter 6 asks what would be.

## 2.7 Dependent bins

**Theorem 2.9 [proved] (Theorem 9).** For $m$-dependent bins an exponential bound holds with the effective sample size divided by $m+1$. When activity comes in clumps of length $L$, the Poisson p-value can be wrong by a factor $e^{E(1-1/L)}$.

(*$m$-dependent*: bins more than $m$ apart are independent. Example 3.A puts numbers into the factor $e^{E(1-1/L)}$.)

In a simulation of independent neurons with 1-second episodes, 21% of pairs were certified "disjoint" at nominal $\alpha=10^{-3}$ **[numerical, simulation]** (theory note, Summary). This was the project's main action item on 1 December, and Chapter 3 is the answer.

## Exercises

1. Show that for $U_i\subseteq U_j$ with no false positives ($\varepsilon_i=\varepsilon_j=0$), $\Pr(j\notin W\mid i\in W)=\delta_j$ exactly. Conclude Corollary 2.6. Where does the argument use $\varepsilon_i=0$?
2. Construct three intervals on a line and a noise level for which the scan, at $r=0.3$, removes a word whose removal creates a local obstruction (Proposition 7 gives one).
3. Why does the median per-relation $\hat\kappa$ for Type 1 on CA1 (0.09) sit far below the pooled ratio (0.34)? (See Chapter 8 and Theorem 2.9.)
4. In Example 2.A, recompute $\kappa$ with $\delta=0.5$. By how much does it change, and why so little?
