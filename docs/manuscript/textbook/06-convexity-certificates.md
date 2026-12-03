# Chapter 6. Convexity obstructions and their certificates (W4)

*Source: [theory/margin-certificates.md](../../theory/margin-certificates.md) (Propositions A–J, Theorem D, checks M1–M11). PRs #5, #11, #18, #28, #32, #37. The proofs in this note are flagged in the plan for an independent (human) review, which has not happened yet. Labels as in the [manuscript README](../README.md#status-labels).*

## 6.1 The question

The denoised code $V(\mathrm{SCF})$ may have local obstructions to convexity. Chapter 2 showed that denoising can create them from a convex code (Proposition 2.8). When should an obstruction found in data be believed? The original formulation (open problem OP4) asked for a confidence lower bound on the code's margin $\gamma$, the smallest atom probability: if $\gamma$ is large, Theorem 2.3 says the denoised code is the true code.

## 6.2 That bound does not exist

**Proposition 6.1 [proved] (Proposition A).** The margin $\gamma$ has no nontrivial confidence lower bound: any valid lower bound is 0 with probability at least $1-\alpha$ whenever the code is not the full code.

*Idea.* Add to the code one extra atom of probability $\eta\ll1/T$. The two codes are statistically indistinguishable from $T$ bins, and the new code's margin is at most $\eta$. A valid lower bound has to allow for that.

So OP4 as stated cannot be solved, and any certificate must carry a proviso.

## 6.3 Relative certificates

**Lemma 6.2 [proved] (Lemma B).** Chernoff (KL) confidence bounds for a probability are valid for independent bins and, after splitting into $b$ interleaved subsequences, for $(b-1)$-dependent bins.

**Proposition 6.3 [proved] (Proposition C).** Under bit-flip noise with known upper bounds on the noise rates, the probability of each region that matters for an obstruction is bounded above and below by observable frequencies. A sharper lower bound (C(e)) charges each neighbouring region only its own flip rate.

**Theorem 6.4 [proved] (Theorem D, the certificate).** For an obstruction $\sigma$ chosen on bins independent of those used to certify it: with probability at least $1-\alpha$, if the true code's margin exceeds a computed $\bar m_\sigma$ and the star's facets have positive lower bounds, then the true code has the same link at $\sigma$ and lacks $\sigma$, so it has a local obstruction and is not convex.

The verdict is "certified (unless the true code has an atom $\le\bar m$)", "refuted", or "inconclusive". The separate-bins requirement was found in a second pass over the proofs (note §4.1): certificates computed on the bins that selected the obstruction are not valid.

**Proposition 6.5 [proved] (Proposition E, refutation).** A positive lower bound for the word's local region shows that either the word is a true codeword or the true complex has a larger star. This catches the spurious obstruction of Proposition 2.8.

## 6.4 Making it usable

All **[proved]** in the note:

- **Estimated noise rates** (F): rate bounds from bins known to lie inside or outside each field can replace assumed ones; the certificate then holds at level $\alpha+\alpha_{\mathrm{rates}}$. With fields estimated on *other* data (cross-fitting), the bounds stay valid (F′). Fields estimated from the same activity bias dropout down: 0.228 instead of 0.296 at a true 0.30 in check M9 **[numerical, simulation]**.
- **Power and the noise floor** (G): $\Pr(\bar m\ge m_0)$ is bounded explicitly in $T$, and certification at resolution $m_0$ is eventually possible iff every pattern behind $\bar m$ has probability below $m_0$ times its noise factor.
- **Many obstructions** (H): family-wise control by splitting $\alpha$, the default.
- **Episode lengths** (I): each bound may use its own block length, chosen on the selection half.
- **Pruning** (J): an observed word is kept only if its atom has a positive lower bound after subtracting what noise could have moved there; with probability at least $1-\alpha$ every kept word is a true codeword, and pruning on the selection part leaves Theorem D valid.

**End to end in simulation.** A simulated 2 m track with 800 laps, $\varepsilon=0.001$, $\delta=0.1$ and five cells: a non-convex cell (two fields, each covered by one of two disjoint cells) is certified at the automatic resolution $m_0=0.047$ (10 cm), with $\bar m=0.035$ **[numerical, simulation]** (check M10).

## 6.5 The noise floor

In a non-convex star the word's region is pure contamination: its probability is about $\delta\mu$, where $\mu$ is the mass of the neighbouring atoms. The bound divides by a keep factor of about $1-\delta$. So the resolution below which no amount of data certifies is about
$$m_{\mathrm{floor}}\approx\frac{\delta\mu}{1-\delta}.$$
This is a plug-in estimate (note §5, round 6), not a confidence statement. At $\delta=0.1$ it is about $0.11\mu$; at $\delta=0.7$ it is about $2.3\mu$, larger than the neighbouring atoms themselves.

## 6.6 A negative result on CA1

On DANDI 000044 (W6, PR #35):

- Whole sessions exceed the link-size limits (461 local obstructions in one run, links of 20–40 vertices), so `certify_convexity` was run on local stars: the 51 cells whose 30% field has two components, each with its six most overlapping neighbours, and 51 single-field control stars **[numerical, data]**.
- 29 two-field stars and 12 control stars have local obstructions, 87 in all. **Every one is inconclusive** ($\bar m=1$, $\gamma_L=0$); none is refuted **[numerical, data]**.
- The cause is dropout. The cross-fitted per-bin dropout bounds have quartiles 0.41 / 0.71 / 0.93 (false positives 0.03 / 0.05 / 0.10). With $\delta$ that large every noise-corrected upper bound is 1, and the floor of §6.5 is larger than the atoms **[numerical, data]**. More laps of the same kind cannot help.
- Coding by field passes (one word per spatial bin per lap) lowers dropout to quartiles 0.17 / 0.43 / 0.69, but multiplies false positives by the pass length: about 0.4–0.8 per pass at 16 bins **[numerical, data]**.

A re-run with the round-6 software (pruning, noise floors, whole direction-runs; PR #36) finds no local obstruction left, but only because pruning keeps only the empty word, in all 8 whole runs (424 observed words pruned in Achilles "in") and in every star. With per-bin dropout bounds of 0.43 / 0.75 / 0.93 (quartiles) the data cannot show that any atom is non-empty, so "no obstruction" says nothing about convexity **[numerical, data]**. The convexity report now flags this case as vacuous (PR #37).

*Reading.* This is a statement about the measurement, not about place fields: at 50 ms resolution, single-bin CA1 codes are too unreliable to certify convexity obstructions at any useful resolution. A coding with small $\delta$ and small $\varepsilon$ is needed first, probably via rate thresholds (Chapter 5).

## Open

Independent review of the proofs; a cheap certificate of contractibility for links that are neither cones nor greedily collapsible (none seen yet); certificates at the level of field passes with out-of-field firing handled; links restricted to the faces that matter, for whole sessions.
