# Chapter 6. Convexity obstructions and their certificates (W4)

*Source: [theory/margin-certificates.md](../../theory/margin-certificates.md) (Propositions A–J, Theorem D, checks M1–M12). PRs #5, #11, #18, #28, #32, #37. The proofs were reviewed by fresh AI reviewers on 4 December 2026 ([record](../../../research/reviews/2026-12-04-w4-w1-proof-review.md)); this chapter carries that review's fixes. A review by a person has not happened yet. Labels as in the [manuscript README](../README.md#status-labels). Worked examples: [`worked_examples.py`](worked_examples.py) `6`; illustrations, not results.*

## 6.0 Definitions

- **Margin of a code** $\gamma$: the smallest probability of an atom that is visited, $\min_{w\in\mathcal C}\mu(A_w)$ (§1.0). A large margin means every true codeword is common.
- **Confidence lower bound.** A statistic $L$ computed from data with $\Pr(L\le\gamma)\ge1-\alpha$ whatever the true code; *nontrivial* if it is positive with non-negligible probability.
- **Chernoff (KL) bounds.** For a count $k$ out of $T$ independent trials, the upper bound is the largest $q$ with $T\cdot\mathrm{KL}(k/T\,\|\,q)\le\ln(1/\alpha)$, and the lower bound the smallest; KL is the Bernoulli relative entropy. With $b$ interleaved subsequences (block $b$), each subsequence is treated separately and the bounds widen.
- **Star and local region of an obstruction.** For a candidate obstruction $\sigma$ (a face missing from the code with non-contractible link), its *star* is the set of codewords containing $\sigma$; its *local region* is the atom $A_\sigma$, which must be empty for the obstruction to be real.
- **Selection and certification bins.** The data are split; the obstruction is chosen on one part and certified on the other.
- **Resolution** $m_0$: the smallest atom probability the user wants to rule out. A certificate says "non-convex unless the true code has an atom of probability at most $\bar m_\sigma$".
- **Keep factor.** The probability that a bin in a given atom is observed as that atom's word (no flips), about $\prod(1-\delta_i)\prod(1-\varepsilon_j)$; observed frequencies are divided by it to bound atom probabilities.
- **Noise floor** $m_{\mathrm{floor}}$: for the patterns behind $\bar m$ (the missing word, each non-face of the link, the word with an outside cell on), with true probabilities $q_i$ and keep factors $\kappa_i$, the number $\max_iq_i/\kappa_i$. It is the resolution below which no amount of data of the same kind brings $\bar m$ under $m_0$, because contamination of those regions by noise is as large as an atom of that size. The software's `noise_floor` is the plug-in version, with observed frequencies for $q_i$.
- **Abstract code of the data** $\mathcal C(p)$: the set of words whose atoms have **positive** occupancy probability. It can differ from the code of the fields as sets, because an atom of occupancy zero (a line in the plane, a point on the track) is invisible to any data.
- **Pruning.** Keeping an observed word only when its atom has a positive lower bound after subtracting what noise could have moved there.

## 6.1 The question

The denoised code $V(\mathrm{SCF})$ may have local obstructions to convexity. Chapter 2 showed that denoising can create them from a convex code (Proposition 2.8). When should an obstruction found in data be believed? The original formulation (open problem OP4) asked for a confidence lower bound on the code's margin $\gamma$, the smallest atom probability: if $\gamma$ is large, Theorem 2.3 says the denoised code is the true code.

## 6.2 That bound does not exist

**Proposition 6.1 [proved] (Proposition A).** The margin $\gamma$ has no nontrivial confidence lower bound: any valid lower bound is 0 with probability at least $1-\alpha$ whenever the code is not the full code.

*Idea.* Add to the code one extra atom of probability $\eta\ll1/T$. The two codes are statistically indistinguishable from $T$ bins, and the new code's margin is at most $\eta$. A valid lower bound has to allow for that.

> **Worked example 6.A (an invisible atom).** With $T=10^4$ bins, an extra atom of probability $\eta=10^{-6}$ is seen at least once with probability $1-(1-10^{-6})^{10^4}=0.00995$. So the data look the same with or without it 99% of the time, and a lower bound valid for both codes must be at most $10^{-6}$ for the first code too; letting $\eta\to0$ forces it to 0.

So OP4 as stated cannot be solved, and any certificate must carry a proviso.

## 6.3 Relative certificates

**Lemma 6.2 [proved] (Lemma B).** Chernoff (KL) confidence bounds for a probability are valid for independent bins and, after splitting into $b$ interleaved subsequences, for $(b-1)$-dependent bins.

> **Worked example 6.B (KL bounds).** A word seen 5 times in $T=1000$ bins has 95% Chernoff bounds $[0.00132,\ 0.01258]$ around the frequency 0.005 (`binomial_lower`, `binomial_upper`). If bins are dependent over 4 bins (block 4), the bounds widen to $[0.00006,\ 0.03135]$: the lower bound, which is what proves an atom is non-empty, drops by a factor of 20.

**Proposition 6.3 [proved] (Proposition C).** Under bit-flip noise with known upper bounds on the noise rates, the probability of each region that matters for an obstruction is bounded above and below by observable frequencies. A sharper lower bound (C(e)) charges each neighbouring region only its own flip rate.

**Theorem 6.4 [proved] (Theorem D, the certificate).** For an obstruction $\sigma$ chosen on bins independent of those used to certify it: with probability at least $1-\alpha$, if the true code's margin exceeds a computed $\bar m_\sigma$ and the star's facets have positive lower bounds, then the true code has the same link at $\sigma$ and lacks $\sigma$, so the abstract code $\mathcal C(p)$ has a local obstruction and is not a convex code. The noise-rate bounds must be fixed in advance or come from the selection bins; bounds estimated on the certifying bins cost an extra $\alpha_{\mathrm{rates}}$ (§6.4).

*What "not convex" means here.* No family of open convex sets has exactly the codewords $\mathcal C(p)$. It does **not** say that the receptive fields are non-convex. Example: in the plane, $U_1=(0,2)\times(0,1)$, $U_2=(0,1)\times(0,1)$, $U_3=(1,2)\times(0,1)$ are open rectangles, but the only points in $U_1$ and in neither of the others form the segment $\{1\}\times(0,1)$, which has area zero, so the data never show the word $\{1\}$. The code the data can see is $\{\emptyset,12,13\}$, which has a local obstruction at $\{1\}$ (its link is two points), though every field is convex.

The verdict is "certified (unless the true code has an atom $\le\bar m$)", "refuted", or "inconclusive". The separate-bins requirement was found in a second pass over the proofs (note §4.1): certificates computed on the bins that selected the obstruction are not valid.

**Proposition 6.5 [proved] (Proposition E, refutation).** A positive lower bound for the word's local region shows that either the word is a true codeword or the true complex has a larger star. This catches the spurious obstruction of Proposition 2.8.

## 6.4 Making it usable

All **[proved]** in the note:

- **Estimated noise rates** (F): rate bounds from bins known to lie inside or outside each field can replace assumed ones; the certificate then holds at level $\alpha+\alpha_{\mathrm{rates}}$. With fields estimated on *other* data (cross-fitting), the bounds stay valid (F′). Fields estimated from the same activity bias dropout down: 0.228 instead of 0.296 at a true 0.30 in check M9 **[numerical, simulation]**.
- **Power and the noise floor** (G): $\Pr(\bar m\ge m_0)$ is bounded explicitly in $T$, and $\bar m<m_0$ eventually holds iff every pattern behind $\bar m$ has probability below $m_0$ times its noise factor. This is for fixed rate bounds and a fixed star; certification also needs $\gamma_L>0$.
- **Many obstructions** (H): family-wise control by splitting $\alpha$, the default.
- **Episode lengths** (I): each bound may use its own block length, chosen on the selection half. That each pattern is dependent only over that length is an assumption; it does not follow from the cells' autocorrelation times.
- **Pruning** (J): an observed word is kept only if its atom has a positive lower bound after subtracting what noise could have moved there; with probability at least $1-\alpha$ every kept word is a true codeword **when the list of candidate words is fixed before the data**. The software takes the observed words as candidates, a list chosen by the data, and for that version the proof has a gap (independent review, 4 December 2026). Pruning on the selection part leaves Theorem D valid either way.

**End to end in simulation.** A simulated 2 m track with 800 laps, $\varepsilon=0.001$, $\delta=0.1$ and five cells: a non-convex cell (two fields, each covered by one of two disjoint cells) is certified at the automatic resolution $m_0=0.047$ (10 cm), with $\bar m=0.035$ **[numerical, simulation]** (check M10).

## 6.5 The noise floor

Suppose the code really is non-convex at $\sigma$, so the atom of $\sigma$ is empty, and take a one-cell obstruction $\sigma=\{0\}$ whose star has facets $\sigma\cup\{j\}$ with atoms of total mass $\mu$. The word $\sigma$ is still observed, for two reasons.

- *Dropout from a neighbour.* In the atom of $\{0,j\}$ the word $\{0\}$ is observed when cell $j$ drops out (probability $\delta$) and cell 0 does not (probability $1-\delta$). This contributes about $\delta(1-\delta)\mu$ to the word's frequency $q$.
- *A false positive from outside the star.* Where no cell of the star is on (mass $\mu(\emptyset)$), the word is observed when cell 0 fires falsely (probability $\varepsilon$). This contributes about $\varepsilon\,\mu(\emptyset)$.

The certificate divides $q$ by the word's keep factor $\kappa\approx1-\delta$ (cell 0 must survive). The factor $1-\delta$ in the first contribution cancels, so
$$m_{\mathrm{floor}}\approx\delta\mu+\frac{\varepsilon\,\mu(\emptyset)}{1-\delta},$$
up to terms with two flips (and the other patterns behind $\bar m$ can raise it further; the exact floor is the maximum over all of them). This is a plug-in estimate (note §5), not a confidence statement.

*Correction.* Earlier versions of this chapter gave $m_{\mathrm{floor}}\approx\delta\mu/(1-\delta)$, about $2.3\mu$ at $\delta=0.7$. That formula divides by the survival factor $1-\delta$ without noticing that $q$ contains it too. The independent review of 4 December 2026 refuted it, and it should not be quoted. The dropout term is $\delta\mu$, never larger than $\mu$; the false-positive term, which the old formula left out, is what can make the floor large.

> **Worked example 6.C (the floor in numbers).** Take the star of $\sigma=\{0\}$ with facets $\{0,1\}$ and $\{0,2\}$, atoms of mass $0.025$ each ($\mu=0.05$), and the rest of the occupancy outside the star ($\mu(\emptyset)=0.95$). Every cell has dropout $\delta$ and false-positive rate $\varepsilon$.
>
> - $\varepsilon=0$, $\delta=0.1$. The word $\{0\}$ comes only from dropout: $q=0.1\times0.9\times0.05=0.0045$. The keep factor is $\kappa=1-0.1=0.9$. So $m_{\mathrm{floor}}=0.0045/0.9=0.005=\delta\mu$.
> - $\varepsilon=0$, $\delta=0.7$. $q=0.7\times0.3\times0.05=0.0105$, $\kappa=0.3$, $m_{\mathrm{floor}}=0.035=\delta\mu$: below the neighbours' mass 0.05, however large $\delta$ is. (The old formula gave $0.117$.)
> - $\varepsilon=0.05$, $\delta=0.7$. Dropout now contributes $0.7\times0.3\times0.95\times0.05=0.0100$ (cell $j$ drops, cell 0 survives, the third cell stays off), and the outside region contributes $0.05\times0.95^2\times0.95=0.0429$ (cell 0 fires, the other two stay off). The keep factor is $0.3\times0.95^2=0.271$. So $m_{\mathrm{floor}}=(0.0100+0.0429)/0.271=0.195$, of which $0.035/0.95=0.037$ is dropout and $0.05\times0.95/0.3=0.158$ is false positives, almost four times the neighbours' mass. A resolution $m_0$ below about 0.2 cannot be reached with these noise rates, however many bins.
>
> `worked_examples.py 6` reproduces all three values from the exact law; check M12 of the note compares the software's `noise_floor` with the exact value on simulated data.
>
> **Worked example 6.D (the obstruction of Example 1.C under dropout).** Take the code $\{\emptyset,1,2,01,02\}$ with atoms $\{0,1\}$ and $\{0,2\}$ of probability 0.1 each, and let cells 1 and 2 drop out with $\delta=0.1$ (cell 0 noise-free and no false positives, for simplicity). In the region $A_{\{0,1\}}$ the observed word is $\{0\}$ whenever cell 1 drops out, so the missing word $\{0\}$ appears with probability $0.1\times0.1+0.1\times0.1=0.02$ per bin, although its atom is empty. The keep factor of the word $\{0\}$ is 1, because cell 0 never drops out and cells 1 and 2 never fire falsely. A true atom $A_{\{0\}}$ of probability $m$ would add about $m$, so the data cannot tell the two apart unless $m$ is clearly above $0.02$: this obstruction can be certified only at resolution $m_0$ above about 0.02. At $\delta=0.7$ the word appears with probability $0.14$, so only above about 0.14, which is larger than either neighbouring atom and is no useful certificate.

## 6.6 A negative result on CA1

On DANDI 000044 (W6, PR #35):

- Whole sessions exceed the link-size limits (461 local obstructions in one run, links of 20–40 vertices), so `certify_convexity` was run on local stars: the 51 cells whose 30% field has two components, each with its six most overlapping neighbours, and 51 single-field control stars **[numerical, data]**.
- 29 two-field stars and 12 control stars have local obstructions, 87 in all. **Every one is inconclusive** ($\bar m=1$, $\gamma_L=0$); none is refuted **[numerical, data]**.
- The cause is dropout. The cross-fitted per-bin dropout bounds have quartiles 0.41 / 0.71 / 0.93 (false positives 0.03 / 0.05 / 0.10). With $\delta$ that large every noise-corrected upper bound is 1 **[numerical, data]**.
- The software's plug-in noise floor on the same 87 obstructions (pruning off; run `20261204T160659Z-w4-ca1-noise-floor-noprune`) is 0 for 56 of them, because no pattern behind $\bar m$ occurs in the 861–1,964 holdout bins; at or above the resolution $m_0$ for 27 (17 at the cap 1); and positive but below $m_0$ for 4 (median $m_0$ 0.059) **[numerical, data]**. So for about a third of the obstructions more laps coded this way would not reach $m_0$; for the rest the plug-in does not decide, since a zero count at this sample size is a point estimate, not a bound. (An earlier version said, from the refuted formula of §6.5, that more laps could not help for any of them.)
- Coding by field passes (one word per spatial bin per lap) lowers dropout to quartiles 0.17 / 0.43 / 0.69, but multiplies false positives by the pass length: about 0.4–0.8 per pass at 16 bins **[numerical, data]**.

A re-run with the round-6 software (pruning, noise floors, whole direction-runs; PR #36) finds no local obstruction left, but only because pruning keeps only the empty word, in all 8 whole runs (424 observed words pruned in Achilles "in") and in every star. With per-bin dropout bounds of 0.43 / 0.75 / 0.93 (quartiles) the data cannot show that any atom is non-empty, so "no obstruction" says nothing about convexity **[numerical, data]**. The convexity report now flags this case as vacuous (PR #37).

*Reading.* This is a statement about the measurement, not about place fields: at 50 ms resolution, single-bin CA1 codes are too unreliable to certify convexity obstructions at any useful resolution. A coding with small $\delta$ and small $\varepsilon$ is needed first, probably via rate thresholds (Chapter 5).

## Exercises

1. In Example 6.D, let cell 0 also have dropout 0.1. Which observed words change, and does the floor change?
2. Why must the obstruction be selected on bins independent of those used to certify it? Give a scenario with many candidate obstructions where using the same bins inflates the false-certification rate.
3. Compute the noise floor of §6.5 for the CA1 per-bin dropout quartiles of §6.6 (0.41 / 0.71 / 0.93), in units of $\mu$, first with $\varepsilon=0$ and then with $\varepsilon=0.05$, $\mu(\emptyset)=0.9$ and $\mu=0.1$. Which term dominates at each dropout level?
4. In the plane example after Theorem 6.4, add a fourth field $U_4=(0.9,1.1)\times(0,1)$. What is the code the data can see now, and does it still have a local obstruction at $\{1\}$?

## Open

A review of the proofs by a person; Proposition J with a data-chosen candidate list (prove the union bound or change `supported_words`); a cheap certificate of contractibility for links that are neither cones nor greedily collapsible (none seen yet); certificates at the level of field passes with out-of-field firing handled; links restricted to the faces that matter, for whole sessions.
