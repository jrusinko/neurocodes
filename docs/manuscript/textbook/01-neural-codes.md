# Chapter 1. Combinatorial neural codes

*Labels as in the [manuscript README](../README.md#status-labels). Claim IDs refer to [claims.md](../claims.md).*

## 1.1 From firing to a code

Record $n$ neurons while a stimulus varies. Cut time into bins and write down, for each bin, the set of neurons that were active. That set is a *codeword*, and the collection of codewords seen is the *code* $\mathcal C\subseteq 2^{[n]}$. The code forgets rates, timing within a bin and the stimulus itself. The question of this book is how much of the stimulus space's shape survives in it anyway.

The model that makes the question precise: each neuron $i$ has a *receptive field* $U_i\subseteq X$, the set of stimuli that make it fire. For place cells $X$ is the environment and $U_i$ is the place field. For taste, $X$ is whatever space taste stimuli live in, and with four tastants all we see is four points of it (Chapter 9).

**Definition 1.1 (atoms and the code of a cover).** For $w\subseteq[n]$, the atom is
$$A_w=\bigcap_{i\in w}U_i\ \cap\bigcap_{j\notin w}U_j^c .$$
With an occupancy distribution $\mu$ on $X$, the code of the cover is $\mathcal C=\{w:\mu(A_w)>0\}$, the regions of the fields' Venn diagram that the stimulus visits.

The measure-theoretic version ignores atoms of measure zero, which no finite sample can see. ([statistical-canonical-form.md](../../theory/statistical-canonical-form.md) §0.)

## 1.2 Receptive-field relations

Write $U_\sigma=\bigcap_{i\in\sigma}U_i$. A *receptive-field relation* says that one region of the Venn diagram is empty:
$$U_\sigma\subseteq\bigcup_{j\in\tau}U_j\qquad(\sigma\cap\tau=\emptyset).$$
- **Type 1** ($\tau=\emptyset$): $U_\sigma=\emptyset$. The fields in $\sigma$ do not all overlap. For a pair, the fields are disjoint.
- **Type 2** ($\sigma,\tau\ne\emptyset$): a containment. For a pair, $U_i\subseteq U_j$.
- **Type 3** ($\sigma=\emptyset$): the fields in $\tau$ cover $X$. When the all-silent word occurs (the ends of a track), no Type-3 relation holds, so the software skips them **[proved]** (Remark 0.2 of the theory note).

## 1.3 The neural ideal and its canonical form

Encode the relation $U_\sigma\subseteq\bigcup_\tau U_j$ as the *pseudo-monomial* $f_{\sigma,\tau}=\prod_{i\in\sigma}x_i\prod_{j\in\tau}(1-x_j)$ over $\mathbb F_2$. It takes the value 1 on a word $w$ exactly when $\sigma\subseteq w$ and $\tau\cap w=\emptyset$, that is, when $w$ *violates* the relation.

**Theorem 1.2 [cited] (Curto, Itskov, Veliz-Cuba, Youngs 2013).** A pseudo-monomial lies in the neural ideal $J_{\mathcal C}$ iff it vanishes on $\mathcal C$, iff the corresponding relation holds for the fields. The *canonical form* $CF(J_{\mathcal C})$, the pseudo-monomials of $J_{\mathcal C}$ with no proper pseudo-monomial divisor in it, generates $J_{\mathcal C}$, and its variety is $\mathcal C$. (Claim F1.)

So the canonical form is the list of minimal receptive-field relations. It is the object the software tries to recover.

**Example 1.3.** For $\mathcal C=\{001,010,110\}$ (neurons 0, 1, 2), the canonical form is $U_0\cap U_2=\emptyset$, $U_0\subseteq U_1$, $U_1\cap U_2=\emptyset$, and $X\subseteq U_1\cup U_2$. (This is the README example of the package; `canonical_form(NeuralCode(["001","010","110"]))`.)

## 1.4 Convexity

Place fields are roughly convex. A code is *convex* if some collection of convex open sets in some $\mathbb R^d$ has it as its code. Convexity constrains codes through *local obstructions*: if a face $\sigma$ of the code's simplicial complex is missing from the code and its link is not contractible, no convex realisation exists. Only intersections of facets need checking **[cited]** (Curto et al. 2017; claim F2). Deciding convexity in general is NP-hard and $\exists\mathbb R$-hard **[cited]** (Kunin, Lienkaemper, Rosen 2023, as summarised in the [research update](../../research-update-2026-12.md) §2).

**Dimension.** If the fields are convex open sets in $\mathbb R^d$, the code's simplicial complex is their nerve, and nerves of convex sets in $\mathbb R^d$ are $d$-Leray: no induced subcomplex has homology in degree $d$ or above **[cited]** (claim F5). An empty triangle (three fields that overlap pairwise but not all together) is impossible for intervals, so it shows $d\ge2$; so does a chordless cycle. Chapter 7 turns these into tests.

**On a line.** A code is realisable by intervals on a discretised line iff its words can be ordered so that each neuron's words are consecutive (the consecutive-ones property) **[cited]** (Rosen and Zhang 2017, source checked; claim F3). This makes one-dimensionality decidable with a PQ-tree.

## 1.5 Why exact codes fail on data

**Proposition 1.4 [proved] (Proposition 5 of the theory note).** If every neuron has a positive false-positive rate and a positive dropout rate, the observed code eventually contains every word of $2^{[n]}$, and its canonical form is empty.

This is why the 2022 pipeline, which computed exact canonical forms, returned the full code on real recordings. The rest of the book replaces "this word never occurs" by "this word occurs significantly less often than chance", and works out what that estimates, when it is valid, and how much data it needs.

## Notes

The algebraic theory is in Curto et al. (2013) and the convexity theory in Curto et al. (2017). The software builds on the *Neural Ideals* SageMath package of Petersen et al. (2018), reimplemented in pure Python. Recent work on the algebra and combinatorics is surveyed in the [research update](../../research-update-2026-12.md) §2 (a bounded search).
