# Chapter 11. Open problems

*Collected from [plan.md](../../plan.md) and the [research update](../../theory/research-update-2026-12.md) §3, as of 3 December 2026. ★ marks problems the research update flags as good student projects. Each item is **[open]**; conjectures are labelled.*

*How to read this chapter.* Each problem names the workstream and the chapter where its objects are defined. To make the questions concrete, a few are followed by a small instance computed by [`worked_examples.py`](worked_examples.py) (`11`, and the chapters' own examples); the instances illustrate the question and settle nothing.

## 11.0 Terms used below

- **Composite null.** A null hypothesis that is a set of distributions, here "$\kappa\ge r'$" (the relation is violated at least $r'$ times chance), as opposed to the point null "independence" ($\kappa=1$) that the current tests reject.
- **Minimax sample size.** The least number of units with which some test achieves given error rates for every distribution in the model.
- **Mixing.** Dependence between bins that decays with their distance; weaker than $m$-dependence.
- **Junction bound.** In a circular-shift test, a bound on the error caused by joining the end of a non-cyclic recording to its start.
- **NP-hard.** At least as hard as every problem in NP; no polynomial algorithm is expected.
- **Restricted Betti table.** Betti numbers $\beta_{i,W}$ only over multidegrees $W$ that the data certify (Chapter 10).
- **Identifiability.** A feature of a model is identifiable if two models that differ in it always give different laws of the data.

## Statistics of relations

1. **Episode test (W1).** Prove validity of counting violation episodes under mixing (now **[conjectured]**, conservative in every simulation).
2. **Shifts for stationary processes (W1).** A junction bound for circular shifts of non-cyclic stationary activity.
3. **Data-chosen spacing (W1).** Validity of thinning when the spacing is estimated from the same data.
4. **Composite null (W1, W2).** A test of $\kappa\ge r'$ (or $\tilde\kappa\ge r$) rather than of independence. Chapter 9 shows why: the combined taste test accepts overlapping, non-nested pairs. *Instance:* on a 100 cm track, $U_i=[0,40)$ and $U_j=[20,60)$ overlap without nesting. Without noise the violation probability is $0.2$ against an independence baseline of $0.4\times0.6=0.24$, so the ratio is $0.83$: below 1 (the cells are dependent, and a test of independence rejects with enough trials) but far above $r=0.3$. Only a test of $\tilde\kappa\ge r$ can refuse such a pair.
5. **Paired design (W2, OP12).** The minimax sample size when dropout is lap-level and estimated on the same laps.
6. **Beyond pairs (W2, OP3).** The conditional dropout correction for $U_i\subseteq U_j\cup U_k$ and for triples under shared dropout; edge correction past $a_i\le a_j/2$.
7. **Boundary layer (W6).** A version of Theorem 2.5 with false-positive rates measured on the other cell's field.

## Thresholds and time

8. ★ **Two-parameter persistence (W3, C3).** First answer in Chapter 5.7 (per-scale profiles, stable in the scale).
9. **Scale-free thresholds beyond the Gaussian model (W3, C3′).** Test-based onsets cannot be scale-free (Proposition 5.13); the Gaussian pass model can (5.14). Open: a check of that model on data, a non-parametric version, and cells with two fields.

## Convexity and dimension

10. **Human review of the certificate proofs (W4).**
11. **Pass-level certificates (W4, W6).** Certificates on field passes, with out-of-field firing handled, for codes with small dropout and small false positives.
12. ★ **Fewest flips is NP-hard (W5, C10)** **[conjectured]**. *Instance:* four neurons with taste fields {NaCl, citric}, {citric, sucrose}, {sucrose, quinine}, {quinine, NaCl} form a cycle of pairs. No order of four tastes on a line makes all four consecutive; trying all 24 orders, the fewest flips is 1 (e.g. NaCl – citric – sucrose – quinine, flipping one entry of the {quinine, NaCl} row). On a circle no flip is needed. For four tastes exhaustive search is trivial; the conjecture is about how this scales with the number of stimuli.
13. **Two intervals per cell (W5).** A theory for codes in which each cell has at most two intervals, as many CA1 cells do.
14. **Leray number 3 in the plane (W8, E5).** Can the thresholded complex of planar convex sets have Leray number 3?
15. **A finite-sample face test (W8)** tighter than KL bounds; more open-field recordings to pool.

## Algebra

16. **One-word stability bound (W9, C5)** **[conjectured]**: $|\Delta\mathrm{reg}|\le n-1$, $|\Delta\mathrm{pdim}|\le n-2$. *Instance:* Examples 10.A and 10.B attain $|\Delta\mathrm{pdim}|=1=n-2$ and $|\Delta\mathrm{reg}|=2=n-1$ at $n=3$.
17. **Restricted Betti tables (W9).** Define them over well-certified multidegrees and test them on data.

## Senses

18. ★ **Taste as a space (W7, W10; OP8, OP13).** Run the planned W10 analyses on the mixture and concentration sessions; a dependence-preserving null for the order and rank tests.
19. **Identifiability of a sensory map (W10).** From the code, noise-correlation signs and the delivered landmarks, which features of the map are determined? Conjecture in the note: the local dimension at each landmark and the betweenness relations, not distances.
20. **Witness test for map dimension (W10).** A held-out test for a negative $k$-clique of noise correlations with 24 trials per taste, with family-wise control.
21. **Jitter versus dropout (W10, W2).** In the map model a miss can be the perceived point leaving the field, shared between neighbours. Does W2's corrected ratio stay unbiased?
22. **Hollow or solid (W10).** Which statistic of the single-trial complex distinguishes a sphere-like map from a ball-like one at the available trial counts?
