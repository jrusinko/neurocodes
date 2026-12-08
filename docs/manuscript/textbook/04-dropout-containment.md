# Chapter 4. Containment under dropout (W2)

*Source: [theory/dropout-containment.md](../../theory/dropout-containment.md) (D1–D4, H1–H5). PRs #7, #16, #19, #26, #34. Labels as in the [manuscript README](../README.md#status-labels). Worked examples: [`worked_examples.py`](worked_examples.py) `4`; illustrations, not results.*

## 4.0 Definitions

- **Pass (unit).** One traversal of the stimulus space: a lap of the track for place cells, one trial for taste. Passes are the units that are close to independent.
- **Reference bins of cell $j$.** Bins known (from position, or from trials of a taste in $j$'s taste field) to lie inside $U_j$. In the software, `reference[t, j]` marks them.
- **Estimated dropout.** $\hat\delta_j$ = the share of $j$'s reference bins in which $j$ is off (`estimate_dropout`).
- **Corrected violation ratio** of $U_i\subseteq U_j$ (Theorem D1, `corrected_ratio`):
$$\tilde\kappa=\frac{\overline{\mathbf 1[i\text{ on}]\,(\mathbf 1[j\text{ off}]-\hat\delta_j)}}{\hat p_i\,(1-\hat p_j-\hat\delta_j)},$$
the bar denoting the average over bins. The numerator removes from the observed violations the share $\hat\delta_j$ that dropout alone would produce; the denominator is the matching baseline.
- **Lap gain.** A per-lap random factor $g_{iL}\in[0,1]$ scaling cell $i$'s firing on lap $L$; $g=0$ is a *skipped lap*. Gains may be dependent across cells (*shared dropout*).
- **Conditional dropout.** $\delta_{j\mid i}$, $j$'s dropout estimated only on laps on which $i$ fired (the software's default when lap ids are given).
- **Heterogeneous dropout.** $\delta_j(x)$ varies with the stimulus inside $U_j$ (e.g. higher at the field's edges). $\bar\delta_j$ is its average over $U_j$, $\bar\delta_j^{(i)}$ its average where $i$ fires.
- **Robust mode.** Use $j$'s dropout in its most reliable zone (the minimum over zones), which can only overstate $\tilde\kappa$. **Edge dropout**: the mean of $j$'s least reliable zones covering a share $2a_i/a_j$ of its field.

## 4.1 Idea

Corollary 2.6 says a containment $U_i\subseteq U_j$ is invisible when $j$ often fails to fire in its own field. But dropout is not a mystery quantity: with repeated passes through a field (laps for place cells, trials for taste), each cell's dropout can be estimated from *reference bins* known to lie in its field. Subtract it, and what is left of the violations is due to the fields.

## 4.2 The corrected ratio

**Theorem 4.1 [proved] (D1).** Subtracting each cell's dropout gives a corrected violation ratio $\tilde\kappa$ that equals the noise-free violation ratio of the fields. Cell $j$'s noise, dropout and false positives, cancels exactly. For a true pairwise containment, $\tilde\kappa=\varepsilon_i/p_i$.

*Why $j$'s noise cancels.* Given the stimulus, $\Pr(j\text{ off}\mid x)-\delta_j$ is $0$ inside $U_j$ and $1-\varepsilon_j-\delta_j$ outside. So the numerator is $(1-\varepsilon_j-\delta_j)\Pr(i\text{ on},x\notin U_j)$, and the denominator's $1-p_j-\delta_j$ equals $(1-\varepsilon_j-\delta_j)(1-a_j)$. The common factor cancels, leaving $\Pr(i\text{ on},x\notin U_j)/(p_i(1-a_j))$, which involves $j$ only through its field.

> **Worked example 4.A (the correction at work).** A stimulus of 20 points visited once per pass; $U_i$ = points 8–11 ($a_i=0.2$), $U_j$ = points 4–15 ($a_j=0.6$), so $U_i\subseteq U_j$. Both cells have $\delta=0.4$ and $\varepsilon=0.01$. Population values: $p_i=0.2\times0.6+0.8\times0.01=0.128$, $p_j=0.364$, and the violation probability is $q=\Pr(i\text{ on},j\text{ off})=0.05356$, mostly from dropout of $j$ inside $U_i$ ($0.2\times0.6\times0.4=0.048$).
>
> - Plain ratio: $q/(p_i(1-p_j))=0.658$, far above $r=0.3$. The containment is never accepted (Corollary 2.6).
> - Corrected ratio: $(q-0.4\,p_i)/(p_i(1-p_j-0.4))=0.0781$, which equals $\varepsilon_i/p_i=0.01/0.128$, as Theorem 4.1 says. Accepted.
>
> From simulated passes (`simulate_passes`, `estimate_dropout`, `corrected_ratio`):
>
> | passes | $\hat\delta_j$ | plain $\hat\kappa$ | corrected $\tilde\kappa$ |
> |---|---|---|---|
> | 50 | 0.397 | 0.723 | 0.253 |
> | 1,000 | 0.406 | 0.690 | 0.152 |
> | 20,000 | 0.400 | 0.662 | 0.088 |
>
> The plain ratio is stuck near 0.66. The corrected ratio converges to 0.078, but slowly: its denominator $p_i(1-p_j-\delta_j)=0.030$ is small, so sampling errors of a few thousandths in the violation rate or in $\hat\delta_j$ move it by several hundredths. (At 1,000 passes the observed violation rate is 0.0557 against 0.0536, which alone moves $\tilde\kappa$ by about 0.07.) This is the sample-size cost that Theorem 4.2 quantifies.

So the barrier is gone. Containment now has the same noise tolerance as disjointness: it is spoiled by false positives of the *contained* cell, not by dropout of the containing one.

**Theorem 4.2 [proved] (D2, consistency and sample size).** The plug-in test is consistent, and telling a containment from an excess $\Delta$ of violations needs $\Theta((\delta+\Delta)\log(1/\alpha)/\Delta^2)$ independent units, for both the $i$-on units and the reference units, with upper and lower bounds that match up to a constant. With $\delta=0.4$ and a 10% field, about 50 independent passes are a hard floor at $\alpha=10^{-3}$.

> **Worked example 4.B (the floor of 50 passes).** To separate a containment ($\tilde\kappa=0$) from a relation with corrected ratio $r=0.3$, the gap in $\Pr(j\text{ off}\mid i\text{ on})$ is $\Delta=r(1-\delta_j)(1-a_j)=0.3\times0.6\times0.9=0.162$. `sample_size(0.4, 0.162, 1e-3)` returns a lower bound of 51.8 units (no test can do with fewer) and an upper bound of 5,209 (the plug-in test certainly suffices). The bounds match in their dependence on $\delta$, $\Delta$ and $\alpha$ but not in their constants; the true requirement lies between.

**In simulation** (12 place cells, 30 laps, 0.25 Hz noise, each cell skipping its field on 30% of laps): Type-2 recall 0.01 with the plain test, 1.00 with the corrected test **[numerical, simulation]** (note §4).

## 4.3 Shared dropout

Real dropout is partly lap-level: on some laps several cells are quiet together.

**Theorem 4.3 [proved] (D3).** Model shared dropout by a lap-level gain with any joint law across cells.
1. It **helps** the plain test: a true containment's ratio drops from $\delta_j/(1-p_j)$ to $\delta_{j\mid i}/(1-p_j)$ when gains are positively correlated, and gets worse when they are negatively correlated.
2. It **biases** the marginal correction towards accepting false containments, by a computable amount.
3. Estimating $j$'s dropout only on passes where $i$ was up removes the bias exactly. The software does this by default.

> **Worked example 4.C (conditional dropout).** Suppose on 30% of laps both cells skip together (a shared quiet lap), and otherwise each drops out in 10% of in-field bins. Then $j$'s marginal dropout is $\delta_j=0.3+0.7\times0.1=0.37$, above the barrier for most fields. But a violation needs $i$ to fire, which happens only on laps that were not skipped, where $j$'s dropout is $\delta_{j\mid i}=0.10$. So the plain ratio of the true containment is $0.10/(1-p_j)$, not $0.37/(1-p_j)$: shared quiet laps hide themselves. The marginal correction would subtract 0.37 where only 0.10 is due to dropout, pushing $\tilde\kappa$ below the truth; the conditional estimate subtracts 0.10.

**Proposition 4.4 [proved] (D4).** For pairwise disjointness, Theorem 2.5 holds verbatim with each $\delta_i$ replaced by its lap-averaged value. Shared dropout does not affect Type-1 pairs.

## 4.4 Dropout that varies across the field

In CA1, a cell is less reliable at the edges of its field. Then $\Pr(j\text{ off}\mid i\text{ on})$ is $j$'s dropout averaged over where $i$ fires, not over all of $U_j$.

**Proposition 4.5 [proved] (H1).** The corrected ratio has bias $(1-\beta)(\bar\delta_j^{(i)}-\bar\delta_j)/((1-\bar\delta_j)(1-a_j))$, where $\bar\delta_j^{(i)}$ is $j$'s dropout averaged where $i$ fires and $\beta$ is defined in the note (§7).

*Reading.* If $i$'s field sits in the middle of $j$'s, where $j$ is most reliable, then $\bar\delta_j^{(i)}<\bar\delta_j$: the correction subtracts too much and the bias is negative, towards accepting. If $i$ sits at $j$'s edge, the bias is positive, towards rejecting.

**Proposition 4.6 [proved] (H2, robust mode).** Using $j$'s dropout in its most reliable zone gives a corrected ratio that is never below the truth, so heterogeneity cannot create false containments.

**Theorem 4.7 [proved] (H3, non-identifiability).** No test that uses the code plus any rearrangement-invariant summary of each cell's own map can tell some containments from non-containments.

**Conjecture H4 is false [proved]** (asymmetric counterexample): interval fields with unimodal reliability do not rescue identifiability.

**Theorem 4.8 [proved] (H5).** For interval fields with *symmetric* unimodal reliability and $a_i\le a_j/2$, the *edge dropout* (the mean of $j$'s least reliable zones covering a share $2a_i/a_j$) makes containment identifiable: $\tilde\kappa\le0$ for containments and $\tilde\kappa\ge\kappa^0$ otherwise.

## 4.5 On data

| Data | Plain test | W2 test | Robust mode | Source |
|---|---|---|---|---|
| CA1, DANDI 000044, recall with all laps | 0.03–0.07 | 0.45 (precision 0.47) | 0.27 (precision 0.58) | `results/ca1-predictions.md`, 2 December |
| CA1, DANDI 001958, 636 cells pooled across epochs | 0.10–0.11 (strict, Type 2) | 0.29 → 0.36 (precision ≈ 0.4) | – | same, 3 December |
| Taste, DANDI 002009, containments recovered | 52 (Poisson) | 2,544 at 84% (cross-fitted) | – | `results/taste.md` §5 |

**[numerical, data]** throughout. On 000044, W2's recall rises with laps (0.14 → 0.45 in the table; the prose there says 0.13), while the plain test stays flat: subtracting the containing cell's dropout turns a barrier into an ordinary sample-size problem, as Theorem 4.1 predicts. The base rate of true containments among pairs is 8%, and many "false" acceptances hold at a slightly different field threshold (Chapter 5: 79% of W2's containments hold at *some* map threshold).

*Reading the table.* Recall rising with laps is the signature of Example 4.A (the corrected estimate converging); recall flat at a low level is the signature of Example 2.B (a barrier). A precision of 0.47 against a base rate of 8% means an accepted containment is about six times likelier than a random pair to be a true one. The robust mode trades recall for precision, as Proposition 4.6 predicts: it never subtracts more than the most reliable zone's dropout.

CA1 dropout is about half skipped laps and half within-lap. A per-cell symmetry test (`profile_asymmetry`) finds few CA1 pairs that qualify for the edge correction, so `robust="auto"` behaves like the robust minimum (recall 0.28, precision 0.58) **[numerical, data]** (plan, W2).

## Exercises

1. Verify the cancellation in the proof sketch of Theorem 4.1 for Example 4.A: compute $(1-\varepsilon_j-\delta_j)\Pr(i\text{ on},x\notin U_j)$ and compare with $q-\delta_jp_i$.
2. In Example 4.C, what is the plain ratio of the true containment if $a_j=0.3$? Is it below the barrier?
3. Give a field arrangement where $\bar\delta_j^{(i)}>\bar\delta_j$ and say which way Proposition 4.5's bias goes.

## Open

Edge correction past $a_i\le a_j/2$; an exact or conservative p-value that uses the lap pairing, and the minimax rate for the paired design (OP12); containment of a union ($U_i\subseteq U_j\cup U_k$) and triples under shared dropout.
