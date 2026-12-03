# Chapter 4. Containment under dropout (W2)

*Source: [theory/dropout-containment.md](../../theory/dropout-containment.md) (D1–D4, H1–H5). PRs #7, #16, #19, #26, #34. Labels as in the [manuscript README](../README.md#status-labels).*

## 4.1 Idea

Corollary 2.6 says a containment $U_i\subseteq U_j$ is invisible when $j$ often fails to fire in its own field. But dropout is not a mystery quantity: with repeated passes through a field (laps for place cells, trials for taste), each cell's dropout can be estimated from *reference bins* known to lie in its field. Subtract it, and what is left of the violations is due to the fields.

## 4.2 The corrected ratio

**Theorem 4.1 [proved] (D1).** Subtracting each cell's dropout gives a corrected violation ratio $\tilde\kappa$ that equals the noise-free violation ratio of the fields. Cell $j$'s noise, dropout and false positives, cancels exactly. For a true pairwise containment, $\tilde\kappa=\varepsilon_i/p_i$.

So the barrier is gone. Containment now has the same noise tolerance as disjointness: it is spoiled by false positives of the *contained* cell, not by dropout of the containing one.

**Theorem 4.2 [proved] (D2, consistency and sample size).** The plug-in test is consistent, and telling a containment from an excess $\Delta$ of violations needs $\Theta((\delta+\Delta)\log(1/\alpha)/\Delta^2)$ independent units, for both the $i$-on units and the reference units, with upper and lower bounds that match up to a constant. With $\delta=0.4$ and a 10% field, about 50 independent passes are a hard floor at $\alpha=10^{-3}$.

**In simulation** (12 place cells, 30 laps, 0.25 Hz noise, each cell skipping its field on 30% of laps): Type-2 recall 0.01 with the plain test, 1.00 with the corrected test **[numerical, simulation]** (note §4).

## 4.3 Shared dropout

Real dropout is partly lap-level: on some laps several cells are quiet together.

**Theorem 4.3 [proved] (D3).** Model shared dropout by a lap-level gain with any joint law across cells.
1. It **helps** the plain test: a true containment's ratio drops from $\delta_j/(1-p_j)$ to $\delta_{j\mid i}/(1-p_j)$ when gains are positively correlated, and gets worse when they are negatively correlated.
2. It **biases** the marginal correction towards accepting false containments, by a computable amount.
3. Estimating $j$'s dropout only on passes where $i$ was up removes the bias exactly. The software does this by default.

**Proposition 4.4 [proved] (D4).** For pairwise disjointness, Theorem 2.5 holds verbatim with each $\delta_i$ replaced by its lap-averaged value. Shared dropout does not affect Type-1 pairs.

## 4.4 Dropout that varies across the field

In CA1, a cell is less reliable at the edges of its field. Then $\Pr(j\text{ off}\mid i\text{ on})$ is $j$'s dropout averaged over where $i$ fires, not over all of $U_j$.

**Proposition 4.5 [proved] (H1).** The corrected ratio has bias $(1-\beta)(\bar\delta_j^{(i)}-\bar\delta_j)/((1-\bar\delta_j)(1-a_j))$, where $\bar\delta_j^{(i)}$ is $j$'s dropout averaged where $i$ fires and $\beta$ is defined in the note (§7).

**Proposition 4.6 [proved] (H2, robust mode).** Using $j$'s dropout in its most reliable zone gives a corrected ratio that is never below the truth, so heterogeneity cannot create false containments.

**Theorem 4.7 [proved] (H3, non-identifiability).** No test that uses the code plus any rearrangement-invariant summary of each cell's own map can tell some containments from non-containments.

**Conjecture H4 is false [proved]** (asymmetric counterexample): interval fields with unimodal reliability do not rescue identifiability.

**Theorem 4.8 [proved] (H5).** For interval fields with *symmetric* unimodal reliability and $a_i\le a_j/2$, the *edge dropout* (the mean of $j$'s least reliable zones covering a share $2a_i/a_j$) makes containment identifiable: $\tilde\kappa\le0$ for containments and $\tilde\kappa\ge\kappa^0$ otherwise.

## 4.5 On data

| Data | Plain test | W2 test | Robust mode | Source |
|---|---|---|---|---|
| CA1, DANDI 000044, recall with all laps | 0.03–0.07 | 0.45 (precision 0.47) | 0.27 (precision 0.58) | `results-ca1-predictions.md`, 2 December |
| CA1, DANDI 001958, 636 cells pooled across epochs | 0.10–0.11 (strict, Type 2) | 0.29 → 0.36 (precision ≈ 0.4) | – | same, 3 December |
| Taste, DANDI 002009, containments recovered | 52 (Poisson) | 2,544 at 84% (cross-fitted) | – | `results-taste.md` §5 |

**[numerical, data]** throughout. On 000044, W2's recall rises with laps (0.14 → 0.45 in the table; the prose there says 0.13), while the plain test stays flat: subtracting the containing cell's dropout turns a barrier into an ordinary sample-size problem, as Theorem 4.1 predicts. The base rate of true containments among pairs is 8%, and many "false" acceptances hold at a slightly different field threshold (Chapter 5: 79% of W2's containments hold at *some* map threshold).

CA1 dropout is about half skipped laps and half within-lap. A per-cell symmetry test (`profile_asymmetry`) finds few CA1 pairs that qualify for the edge correction, so `robust="auto"` behaves like the robust minimum (recall 0.28, precision 0.58) **[numerical, data]** (plan, W2).

## Open

Edge correction past $a_i\le a_j/2$; an exact or conservative p-value that uses the lap pairing, and the minimax rate for the paired design (OP12); containment of a union ($U_i\subseteq U_j\cup U_k$) and triples under shared dropout.
