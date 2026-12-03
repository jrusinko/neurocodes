# Chapter 10. Algebraic invariants under noise (W9)

*Source: [theory/polarized-stability.md](../../theory/polarized-stability.md); computations in [`polarized_stability.py`](../../theory/polarized_stability.py). PR #8. Labels as in the [manuscript README](../README.md#status-labels).*

## 10.1 The question

The polarized neural ideal $P(J_{\mathcal C})$ (polarization in the sense of Güntürkün, Jeffries and Sun) has homological invariants, the Castelnuovo–Mumford regularity and the projective dimension, whose extremes were recently classified via the geometry of the Hamming cube **[cited]** (Kara and Lew 2026: $\mathrm{reg}\le2n-1$ with equality iff the code is the cube minus an antipodal pair, and $\mathrm{pdim}\le2n-3$; as summarised in the [research update](../../research-update-2026-12.md) §2). Could they serve as summaries of a code estimated from data? That requires them to change little when noise adds a rare word or removes a small atom.

## 10.2 Structure

**Proposition 10.1 [proved] (S1).** $P(J_{\mathcal C})+\langle x_1y_1,\dots,x_ny_n\rangle$ is the Stanley–Reisner ideal of the *polar complex* $\Gamma(\mathcal C)$, whose facets are the codewords. Hence adding a word only removes generators and enlarges the complex.

This gives an exact update rule for one-word changes, and with Hochster's formula a pure-Python computation of Betti numbers.

## 10.3 Instability

**Proposition 10.2 [proved, from known values in Kara–Lew; checked for n ≤ 6] (S3).** Three families:
1. $\mathbb F_2^n\setminus\{v,\bar v\}$ plus the word $\bar v$: reg drops from $2n-1$ to $n$.
2. The one-hot code $\{e_1,\dots,e_n\}$ plus the silent word: (pdim, reg) goes from $(n-1,n+1)$ to $(n-2,2)$.
3. $\{v\}$ plus $\bar v$: pdim goes from $n-1$ to $2n-3$.

So one word can move reg by $n-1$ and pdim by $n-2$, for large nondegenerate codes and for words at Hamming distance 1 from the code.

**How often [numerical, simulation].** Over every one-word change of every code at $n=3,4$ (exhaustive), about half change at least one of the two invariants, and the largest changes are exactly $n-1$ and $n-2$. For codes of 5 random intervals on a line (place-cell-like), adding one random non-codeword changed (pdim, reg) in 73% of 150 trials.

**Conjecture 10.3 [conjectured] (C5).** For proper nonempty codes differing in one word, $|\Delta\mathrm{reg}|\le n-1$ and $|\Delta\mathrm{pdim}|\le n-2$. Random and hill-climbing search at $n=5$ found nothing larger; it would be sharp by Proposition 10.2.

## 10.4 What is stable

**Proposition 10.4 [proved] (S2, locality).** Adding $w$ leaves every multigraded Betti number $\beta_{i,W}$ unchanged when $W\cap F_w$ is already a face of $\Gamma(\mathcal C)$. If $w$ is a codeword with the bits in $D$ flipped, only multidegrees containing a flipped variable can change.

**Proposition 10.5 [proved] (S6).** If the denoised code equals the true code with probability tending to 1 (Theorem 2.3), so do its reg, pdim and whole Betti table.

## 10.5 Rule for the pipeline

Compute homological invariants only on a denoised code that passes the margin check of Theorem 2.3, never on a raw or barely denoised code. A *restricted Betti table*, over multidegrees that the data certify well, is the candidate robust summary.

## Open

Prove or refute Conjecture 10.3; define the restricted Betti table and test it on CA1 and taste codes.
