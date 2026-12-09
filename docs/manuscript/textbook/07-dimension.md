# Chapter 7. Dimension: interval codes and Leray witnesses (W5, W8)

*Sources: [theory/interval-codes.md](../../theory/interval-codes.md) (W5; PRs #9, #17, #23), [theory/embedding-dimension.md](../../theory/embedding-dimension.md) (W8; PRs #15, #27, #31). Data: [results/interval-codes.md](../../results/interval-codes.md), [results/embedding-dimension.md](../../results/embedding-dimension.md). Labels as in the [manuscript README](../README.md#status-labels).*

This chapter asks the question closest to "what space does the brain map?": from the code alone, in how few dimensions can the receptive fields be drawn as convex sets (the *convex embedding dimension*), and is the code one-dimensional? For a straight track or a flat arena this equals the dimension of the stimulus space; for a ring or a torus it does not. The project uses more than twenty notions of "dimension" (number of neurons, Boolean rank, the dimension of the neural ideal's variety, the Leray number, the intrinsic and local dimension, ...); they are defined and compared, with worked examples, in [theory/dimension-notions.md](../../theory/dimension-notions.md).

*Worked examples: [`worked_examples.py`](worked_examples.py) `7`; illustrations, not results.*

## 7.0 Definitions

- **Interval code.** A code realised by intervals $U_i\subseteq\mathbb R$ (each field one interval). *Sensor-sparse*: the line is observed at finitely many points (a discretised track); *sensor-dense*: every point is observed and the intervals are open.
- **Consecutive-ones property (C1P).** A 0/1 matrix (rows = neurons, columns = codewords, or for taste rows = neurons, columns = tastes) has the C1P if its columns can be ordered so that the ones of every row are consecutive. A **PQ-tree** is a compact data structure that stores *all* such orders (P-nodes permute children freely, Q-nodes only reverse them).
- **Circular-ones property.** The same with the columns on a circle (the code of arcs).
- **Flips.** Changing one entry of the binary matrix. The *fewest-flip interval fit* for a given order finds, for each row, the interval minimising the number of entries that disagree with it.
- **Helly property in one dimension.** Lemma 7.2: among any three intervals, the triple overlap equals the overlap of some pair.
- **Simplicial complex terms.** The *induced subcomplex* $\Delta|_W$ on a vertex set $W$ keeps the faces inside $W$. The *reduced Betti number* $\tilde\beta_k$ (over $\mathbb F_2$) counts $k$-dimensional holes ($\tilde\beta_0$ = components minus one, $\tilde\beta_1$ = independent loops, $\tilde\beta_2$ = enclosed cavities).
- **$d$-Leray; Leray number.** $\Delta$ is $d$-Leray if $\tilde\beta_k(\Delta|_W)=0$ for all $W$ and all $k\ge d$. The *Leray number* $L(\Delta)$ is the least such $d$.
- **Witness.** A vertex set $W$ with $\tilde\beta_k(\Delta|_W)\ne0$; it shows $L(\Delta)\ge k+1$ and hence, for convex fields, dimension at least $k+1$. Standard witnesses: the *empty triangle* (three pairwise overlaps without a triple), a *chordless cycle* of length $\ge4$, the *hollow tetrahedron* and the *octahedron*.
- **Co-activity ratio** $\hat\nu_\sigma$: observed co-firing of $\sigma$ over the facet baseline (§3.4); a set is a face of the estimated complex $\Delta_r$ when $\hat\nu_\sigma>r$ significantly.
- **Lift** of a pair: $N_{ij}/E_{ij}$ with $E_{ij}=N_iN_j/N$, the co-firing count over its expectation under independence; the software uses the log-lift $\log((N_{ij}+1)/(E_{ij}+1))$.
- **Population manifold.** The cloud of population vectors (one per 50 ms bin, one coordinate per cell), embedded by nearest-neighbour graph distances (Isomap); *arc length* along it is the decoded coordinate.

## Part A. Is the code one-dimensional?

### 7.1 Exact test

**Theorem 7.1 [cited, source checked] (Rosen and Zhang 2017).** A code is realisable by intervals on a line observed at finitely many points iff its codewords can be ordered so that every neuron's words are consecutive (the consecutive-ones property, C1P). With every point observed and open intervals, every pair of neighbouring incomparable words must also have its intersection in the code.

`neurocodes.interval` decides C1P with a PQ-tree, and the circular version through Tucker's complementation; checked against brute force on small cases **[numerical, simulation]**.

> **Worked example 7.A (one interval code, one non-interval code).** The toy track of Example 1.A is an interval code (`is_interval_code` returns `True`; §1.4 gives the order). The *empty triangle* code $\{0,1,2,01,12,02\}$ is not: each pair of cells fires together, so the three intervals overlap pairwise, and by Lemma 7.2 the triple overlap equals one of the pairwise overlaps, which is non-empty, so the word $012$ would have to occur.

### 7.2 Noisy versions

- Fewest weighted deleted observations to reach an interval code is NP-hard **[cited]** (consecutive-ones submatrix, with a one-line reduction).
- For a fixed order, fewest bit flips is one maximum-subarray scan per neuron **[proved]** (P3). So the hard part is only the order.

> **Worked example 7.B (fewest flips along an order).** A neuron's row along seven stimulus points is $0\,1\,1\,0\,1\,0\,0$. Score each point $+1$ if the neuron is on and $-1$ if off; the best interval is the block with the largest total score (Kadane's maximum-subarray scan). Here the blocks $[1,3)$ (score 2) and $[1,5)$ (score $1+1-1+1=2$) tie; `interval_cost` returns $[1,3)$ with **one** flip (the isolated 1 at point 4 is turned off). The cost is the number of ones outside the block plus zeros inside it.
- Fewest flips over all orders is NP-hard **[conjectured]** (C10).
- Keeping words of frequency at least $\tau$ recovers the true code with probability bounded explicitly, when $e\beta<\tau<\gamma'$ **[proved]** (Theorem 5).
- The greedy interval subcode and its first rejected frequency $\hat\theta$, a threshold-free "distance from 1-D" **[proved]** (Propositions 6–7).
- Along the true order, the fewest-flip interval fit is consistent when $\varepsilon,\delta<\tfrac12$, and the likelihood fit whenever $\varepsilon<1-\delta$ **[proved]** (Theorem 9). With heavy dropout ($\delta>\tfrac12$) use the likelihood version.

### 7.3 A test that tolerates any dropout

**Lemma 7.2 [proved] (Lemma 11).** The overlap of any three intervals equals the overlap of two of them.

> **Worked example 7.C.** For $[0,5]$, $[3,8]$, $[4,10]$ the triple overlap is $[\max(0,3,4),\min(5,8,10)]=[4,5]$, which is exactly the overlap of the first and third. The left end of a triple overlap is set by one interval and the right end by one interval, so two intervals always suffice.

**Theorem 7.3 [proved] (Theorem H).** Hence, under bit-flip noise with any dropout below 1 (even varying along the track), interval fields satisfy a three-cell inequality: if two cells fire together clearly, the third cannot almost never join them. `helly_test` rejects the inequality at level $\alpha$ given bounds on the three cells' noise rates.

In simulation it rejects none of about 1,700–2,100 triples per session on a track at any block size, and about 100 per session in a 2-D arena at block 1 **[numerical, simulation]**.

### 7.4 On CA1 (DANDI 000044)

**[numerical, data]** throughout.
- The measured fields are often not 1-D themselves: at 30% of peak, 8 of 10 runs have cells with two-component fields, and in 7 runs the fields' code fails the exact test.
- From spikes alone, without the time order of the bins, the PQ-tree order recovers the cells' order along the track where there are enough cells: $|\rho|$ 0.51–0.89 against a null of 0.13–0.25 ($p=0.01$) in Buddy "out" and both Achilles runs, for 85–100% of the cells. It fails in Gatsby, where cells firing at both track ends glue the ends together.
- The Helly test, with bins treated as independent, rejects 62 and 60 triples in the two Achilles runs; their measured fields are non-1-D 2–3 times more often than the triples tested. With W1's thinning (Chapter 3) none survive: pairs co-fire in only 5–20 separate episodes, below the 15–20 needed.

*Reading.* Recovering the stimulus order from the code is a stronger and more useful readout than a yes/no convexity verdict on noisy data, and it works with about 15 or more place cells.

### 7.4a Drawing the map

The same question can be asked with pictures (`neurocodes.topology`, [results/track-topology.md](../../results/track-topology.md)). Score each pair of cells by its *lift*, observed co-firing over the co-firing expected under independence, computed only on laps on which both cells fired.

> **Worked example 7.E (a lift).** In $N=4000$ bins cell $i$ is on in 200 and cell $j$ in 150; independence predicts $E_{ij}=200\times150/4000=7.5$ bins of co-firing. They co-fire in 30, a lift of 4. The software's log-lift with prior 1 is $\log(31/8.5)=1.294$. Two cells with overlapping fields have large positive log-lift; cells with distant fields have log-lift near $\log(1/(E+1))<0$; the layout places cells close when their lift is high. If dropout is independent of the other cells and of position, the lift is unchanged by it, and skipped laps (shared or not) are removed by the restriction; dropout shared within a lap is not corrected (module docstring; unit tests **[numerical, simulation]**). The co-firing nerve over cells, and the *population manifold* of 50 ms population vectors, then use neither position nor the order of the bins.

![The CA1 map of the track from spikes alone](../../figures/topology/Achilles-10252013_in.png)

**[numerical, data]** throughout:
- In Achilles (46 and 55 cells) the population vectors lie on a curve, and arc length along it reconstructs position to a median 9 and 8 cm ($|\rho|$ 0.92, 0.95), also on single laps. Chance is about 40 cm on the 1.6 m track.
- Co-firing beyond a shift null is almost always real overlap (93–100% of certified pairs), but only 8–43% of overlapping pairs are certified at the 99% null, so the nerve is still in pieces at that threshold.
- Cells with two fields pull the track's ends together in the nerve layout (Achilles "out": $|\rho|$ 0.44), as with the PQ-tree order in Gatsby; the manifold is not fooled ($|\rho|$ 0.95).
- About 40 or more cells seem needed for the manifold picture: with 5–17 cells it collapses into clusters (31–41 cm error) except in two runs.
- The H1 barcode is not yet a reliable readout: the longest bar in Achilles (0.68–0.73) exceeds the 95th percentile of a structure-destroying shuffle (0.57–0.58). A null that keeps the line is needed.
- **Line or loop?** Both running directions together form a folded line that closes into a loop only through a thin bridge at the near end (Achilles: 42 nearest-neighbour links there, against 978 between neighbouring 20 cm stretches).

![Both directions on the unfolded track](../../figures/topology/Achilles-10252013_both.png)

## Part B. Embedding dimension

### 7.5 Witnesses

If fields are convex open sets in $\mathbb R^d$, the code's complex is their nerve, which is $d$-Leray, so every induced subcomplex with nonzero homology in degree $d$ (a *witness*) shows the dimension is at least $d+1$ **[cited]**. Witnesses used: empty triangles (Helly), chordless cycles (dimension ≥ 2; impossible for intervals), empty tetrahedra and octahedra (≥ 3).

> **Worked example 7.D (witnesses and Leray numbers).** Computed with `reduced_betti` and `leray_number`:
>
> | complex (on 3–4 cells) | reduced Betti numbers | Leray number | dimension bound |
> |---|---|---|---|
> | empty triangle: edges 01, 12, 02 | $\tilde\beta_1=1$ | 2 | $\ge2$ |
> | chordless 4-cycle: edges 01, 12, 23, 03 | $\tilde\beta_1=1$ | 2 | $\ge2$ |
> | 4-cycle with chord: triangles 012, 023 | none | 1 | none beyond 1 |
> | hollow tetrahedron: all four triangles | $\tilde\beta_2=1$ | 3 | $\ge3$ |
>
> Reading the second row: four place fields each overlapping the next around a loop, but 0 not meeting 2 and 1 not meeting 3, can be four discs around a hole in the plane, but not four intervals on a line. Adding one triple overlap (third row) fills the loop and removes the witness, which is why noise that creates a single spurious triple can hide a dimension and why the witness must be confirmed on held-out bins.

### 7.6 Estimating the complex

With noise the raw complex is the full simplex (Proposition 1.4), so it must be estimated.

**Theorem 7.4 [proved] (E1, E2).** A co-activity ratio $\hat\nu_\sigma$ that compares each set with its facets is consistent under M1 for a population complex $\Delta_r$, and $\Delta_r$ equals the true complex when false positives are rare and overlaps are not too small.

**Remark 7.5 [proved; numerical] (E3).** The independence ratio $\hat\kappa_\sigma=O_\sigma/(T\prod\hat p_i)$ is the wrong scale for three or more neurons: with any false-positive rate it calls high-order non-faces faces. (This is why W1 adopted the facet baseline, Chapter 3.)

**Proposition 7.6 [proved, explicit example] (E4).** Thresholding can create witnesses the fields do not have: two large fields with moderate overlap lose their edge, and four intervals can then give a chordless cycle, a false bound of 2 on a line, at $r=0.5$. It was rare in random searches, and no false bound of 3 appeared for convex sets in the plane **[numerical, simulation]**.

The Leray number of the whole estimated complex is not usable: it ranged up to 4 in simulation for both an open field and a track **[numerical, simulation]**. Small, fully decided witnesses confirmed on held-out bins are.

### 7.7 Open field against track (DANDI 000552)

**[numerical, data]** throughout. Single-field cells only (a two-field cell is not convex and can close a cycle even on a line).
- **Held-out Poisson tests:** dimension 2 in every open-field session with at least 37 single-field cells (3 of 3), by chordless cycles of 4–6 cells; dimension 1 on every track direction with enough cells, including the 82–84 cells of a recording that gives 2 in the open field. Same-bin bounds overshoot to 3.
- **Calibrated tests:** held-out confirmation reaches only 1. On whole sessions with cross-fitting, one recording (e15-13f1 220119) confirms 2 alone, by a chordless 5-cycle with $p=0.012$ after correcting for 20 witnesses; pooled over 5 open-field recordings $p=0.062$ (min-$p\times5$) or 0.31 (Fisher); tracks give 1. This uses a block bootstrap for faces, valid only asymptotically; with finite-sample KL bounds nothing is confirmed.
- Without the single-field filter, a track gives 2 from cells with two fields.

*Reading.* The codes behave as the theory says they should, 2 in the plane and 1 on a line, under tests that treat bins as independent. Under calibrated tests the evidence for 2 is one recording at 1.2%, and the bottleneck is certifying that edges are present ($\nu>r$), not that non-faces are absent.

## Exercises

1. Find the PQ-tree of the toy-track code of Example 1.A by hand: which orders of its six codewords have the consecutive-ones property?
2. Show that a chordless 5-cycle of fields can be realised by convex sets in the plane but not by intervals.
3. In Example 7.E, how many co-firing bins would give a log-lift of 0?

## Open

Consistency of the two-step interval estimator under dropout above ½; codes with at most two intervals per cell (CA1 has many two-field cells); a finite-sample face test tighter than KL bounds; more open-field recordings to pool; E5, whether thresholded planar convex sets can have Leray number 3; a spikes-only test for multi-field cells; comparing the estimated complex with W4's denoised code.

*A figure of the recovered map of the track (the code's complex drawn as a line) is expected from the visualisation work; see [figures.md](../figures.md).*
