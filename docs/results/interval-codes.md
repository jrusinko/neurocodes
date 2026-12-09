# Are CA1 spike codes interval codes?

*Workstream W5 (open problem OP6), December 2026; Helly test added 2 December. Theory: [`theory/interval-codes.md`](../theory/interval-codes.md). To reproduce: `python examples/interval_codes_dandi_000044.py --all --shuffles 100 --out docs/results/interval_codes_000044.json` (about 5 minutes). Numbers: [`results/interval_codes_000044.json`](interval_codes_000044.json).*

## The question

On a linear track every place field should be an interval, so the code of the fields should be an **interval code**: its codewords can be ordered along a line so that each cell's words are consecutive. That is decided exactly with a PQ-tree. Spike codes are noisy, so we ask three softer questions, using spikes alone (same 50 ms bins and 30%-of-peak activity as [the place-cell results](place-cells.md)):

1. **How far from 1-D is the spike code?** Keep the most frequent words that are jointly an interval code (greedy). Report the share of observations whose word had to be dropped (*rejected mass*), the frequency at which the frequency-thresholded code stops being an interval code (*interval threshold θ̂*, Proposition 7), and the bit flips per observation needed to make every observation a word of one fitted interval code (an upper bound on the flip distance).
2. **Does the recovered line match the track?** The PQ-tree orders the kept words, and so the cells. Compare that order with the order of the cells' place-field peaks, as |Spearman ρ| inside each block whose order the data fix, averaged over random admissible orders (the PQ-tree leaves some freedom). *Coverage* is the share of cells in such blocks.
3. **Null.** The same, after circularly shifting each cell's spikes within the laps (100 shuffles). p is the one-sided permutation p-value (0.010 is the floor).

## Results (DANDI 000044, the 10 direction-runs with linearised laps)

| session | dir | cells | fields' code is interval? (split fields) | rejected mass (null) | θ̂ | order |ρ| (null, p) | coverage | flips per obs. (null) |
|---|---|---|---|---|---|---|---|---|
| Buddy 06/27 | in | 11 | no (3) | 0.15 (0.24) | 0.037 | 0.63 (0.28, 0.07) | 0.82 | 0.16 (0.29) |
| Buddy 06/27 | out | 17 | no (5) | 0.31 (0.48) | 0.013 | **0.89** (0.25, **0.01**) | 1.00 | 0.64 (0.81) |
| Gatsby 08/02 | in | 12 | no (3) | 0.18 (0.31) | 0.011 | 0.05 (0.31, 0.89) | 1.00 | 0.21 (0.40) |
| Gatsby 08/02 | out | 14 | no (4) | 0.28 (0.41) | 0.007 | 0.07 (0.25, 0.88) | 1.00 | 0.49 (0.62) |
| Cicero 09/17 | in | 8 | no (3) | 0.05 (0.05) | 0.007 | 0.32 (0.33, 0.47) | 1.00 | 0.05 (0.06) |
| Cicero 09/17 | out | 9 | yes (0) | 0.05 (0.07) | 0.006 | 0.13 (0.28, 0.64) | 1.00 | 0.07 (0.08) |
| Achilles 10/25 | in | 46 | no (11) | 0.42 (0.40) | 0.003 | **0.58** (0.14, **0.01**) | 0.85 | 3.03 (4.51) |
| Achilles 10/25 | out | 55 | no (23) | 0.42 (0.42) | 0.003 | **0.51** (0.13, **0.01**) | 0.87 | 4.81 (7.58) |
| Cicero 09/01 | in | 5 | yes (0) | 0.06 (0.03) | 0.013 | 0.72 (0.42, 0.23) | 1.00 | 0.06 (0.04) |
| Cicero 09/01 | out | 5 | yes (2) | 0.01 (0.04) | 0.011 | 0.40 (0.51, 0.63) | 1.00 | 0.01 (0.04) |

No raw spike code is an interval code (as expected: noise adds words, Proposition 5 of the main notes).

## What this shows

1. **The measured place fields are usually not an interval code themselves.** At the 30%-of-peak threshold, 8 of the 10 runs have cells with two-component fields, and in 7 runs the code of the fields fails the exact test. So the honest answer to "is the CA1 code 1-D convex?" is *no, already for the rate maps*; part of this is the threshold (a second, weaker bump crosses 30%), and part is cells that fire at both ends of the track. The question becomes how close to 1-D the code is and whether its 1-D part is the track.
2. **Where there are enough cells, the spike code recovers the track order.** In Buddy "out" and both Achilles runs, the order of cells along the recovered line matches their place-field order (|ρ| 0.51–0.89 against a null of 0.13–0.25, p = 0.01) for 85–100% of the cells, from spikes alone and without the time order of the bins. In Buddy "in" the same holds at p = 0.07. In Gatsby and the small Cicero sessions it does not. In Gatsby the recovered chain runs from cells at one end of the track straight into cells at the other end: cells firing at both ends glue the ends together, so the line is cut in the wrong place. A circular fit (also implemented) did not fix this, so the cause is more likely the two-ended cells than a circular code.
3. **The spike code is closer to an interval code than chance, but the fitted intervals are not better fields.** Rejected mass and flips per observation are below the shuffled null in 7–8 of 10 runs. But disjointness read off the fitted intervals is only slightly more precise than chance: precision 0.24–0.68 against a null of 0.22–0.65, above the null at p ≤ 0.02 in 6 of 10 runs but by only 0.03–0.11, and well below the statistical canonical form's precision (0.50–1.00). The greedy order is driven by the frequent small words (one or two cells), so the fitted intervals are short.
4. **Theorem 5 does not apply to CA1.** It needs every bit to flip less often than about a third of the rarest true word; dropout on this novel track is ≥ 0.3. θ̂ (0.003–0.04) is far below the frequencies of the field-code words, which is why the comparison is against the null rather than a fixed threshold.

## A Helly-type test (no global margin)

*Added 2 December 2026; theory in §3b of the note (Lemma 11, Theorem H).* In 1-D the overlap of three fields equals the overlap of two of them, so if cells p and q fire together inside their overlap, the third cell must be in its field too. `helly_test` turns this into a per-triple test that allows any dropout below 1. It rejects "these three cells have interval fields" when every pair co-fires clearly but all three almost never do. Settings: false-positive bound ε = 0.01, dropout bound δ = 0.5, α = 0.05 per triple; `block` is the dependence correction (1 = bins treated as independent).

| session | dir | cells | triples tested | rejected, block 1 | block 5 | block 20 | rejected triples whose measured fields are not 1-D (base rate) |
|---|---|---|---|---|---|---|---|
| Buddy 06/27 | in / out | 11 / 17 | 31 / 374 | 0 / 0 | 0 | 0 | – |
| Gatsby 08/02 | in / out | 12 / 14 | 182 / 308 | 1 / 6 | 0 | 0 | 0.00 (0.07) / 0.17 (0.13) |
| Cicero 09/17, 09/01 | all | 5–9 | 2–55 | 0 | 0 | 0 | – |
| Achilles 10/25 | in | 46 | 8,798 | **62** | 0 | 0 | **0.42** (0.12) |
| Achilles 10/25 | out | 55 | 18,200 | **60** | 0 | 0 | **0.35** (0.17) |

**Reading.**
**With W1's thinning (the calibrated version).** `helly_test_thinned` tests each triple on every s-th bin, where s is the largest autocorrelation time of its three cells (W1's rule, `neurocodes.calibrated.autocorrelation_times`; Theorem 11 of the calibration note makes the kept bins independent for (s−1)-dependent activity). On CA1 the autocorrelation times are 11–30 bins (median per run), and **no triple is rejected in any run**. The reason is data, not the test: the flagged Achilles triples have their pairs co-firing in only 5–20 separate episodes (runs of consecutive bins), so after thinning each pair co-fires a handful of times, while with δ = 0.5 the test needs roughly 15–20 independent pair co-firings to certify "never all three". This matches W1's finding that about 15–30 violation episodes are needed for a relation to be detectable. Pooling laps across sessions on the same track (W6) is the way to get there.

1. On simulated place cells on a track (same binning, 30% lap dropout, 0.5 Hz noise) the test rejects **none** of about 1,700–2,100 triples per session at any `block`; in a simulated 2-D arena it rejects about 100 per session at `block = 1` (check 8). So `block = 1` is not anti-conservative for smooth simulated fields. Real CA1 bins are more dependent (theta, bursts), and at `block = 5` nothing survives, so the CA1 rejections should be read as strong evidence only under independence (and the thinned test above rejects none).
2. The rejected CA1 triples are real departures from 1-D in a typical form: each pair co-fires in 50–160 bins, but all three in 0 or 1. Their measured fields are not 1-D 2–3 times more often than for the triples tested (0.42 vs 0.12 and 0.35 vs 0.17 in Achilles): two-component fields account for part of them. The rest are cells whose averaged fields overlap but which fire on different laps or at different moments in the same place, the same phenomenon that showed up as "spurious" relations in the place-cell results. The test sees it from spikes alone.
3. In Gatsby "out" the 6 rejections fit the picture of the track ends being glued together by cells that fire at both ends.

## How many fields does each cell have? (7 December 2026)

*Run `20261207T204435Z-w5-fields-per-cell` (record in `research/runs/`; output [`results/interval_fields_000044.json`](interval_fields_000044.json)); `python examples/interval_codes_dandi_000044.py --all --fields`. Theory: [`interval-codes.md`](../theory/interval-codes.md) §3c.*

The exact test fails for the measured fields in 7 of 10 runs because some fields have two components at the 30%-of-peak threshold. Here we ask the spikes, not the averaged map, whether a second field is real. Along the true track position (5 cm bins), each place cell's binary spike code (50 ms bins, as above) is fitted with "firing probability $p_{\rm in}$ on at most $k$ intervals, $p_{\rm out}$ elsewhere" for $k=1,2,3$ (`fit_piecewise_rate`), on the even laps and scored on the odd laps, and the other way round. The chosen $\hat k$ starts at 0 (a constant rate) and moves to $k$ only when $k$ intervals beat the current choice in held-out log-likelihood **on both halves**.

**Controls (simulated tracks, 20 laps per direction, 30% lap dropout, 0.5 Hz noise, 3 seeds).** Single-field cells: $\hat k=1$ for 48 of 48. Cells made by merging the spikes of two cells with distant fields: $\hat k=2$ for 22 of 24 (the other 2 give $\hat k=1$). No control cell got $\hat k=0$ or 3.

**CA1 (DANDI 000044, 10 direction-runs, 182 place cells).**

| | cells |
|---|---|
| $\hat k=1$ (one field) | 128 |
| $\hat k=2$ (two fields) | 15 |
| $\hat k=3$ | 0 |
| $\hat k=0$ (one field does not beat a constant rate on both halves) | 39 |
| measured map field split (≥ 2 components at 30% of peak) | 54 |
| split map and $\hat k\ge2$ | 10 |
| split map but $\hat k\le1$ | 44 |
| single map field but $\hat k\ge2$ | 5 |

Per-run counts and per-cell values are in the JSON; the largest run (Achilles "out", 55 cells) has 23 split map fields and 3 cells with $\hat k=2$.

**What this shows.**
1. Most split map fields are not supported as two fields by held-out spikes: for 44 of the 54 cells with a split map field, a second interval does not improve prediction of the other half of the laps on both halves. The controls show the procedure finds a genuine second field in 22 of 24 simulated cases with fewer laps (20) than any CA1 run has (31–76), so low power is not the main explanation, although real fields are smaller and noisier than the simulated ones. So much of the "measured fields are not 1-D" verdict of the table above comes from the 30% threshold cutting a noisy map, not from cells with two reproducible fields.
2. A minority of cells (15 of 182, about 8%) have two fields that reproduce across laps; 10 of them also have a split map. These are the cells that make the true code a 2-interval code rather than an interval code, and they are where the one-interval methods (PQ-tree, Helly test) should be expected to fail.
3. For 39 cells even one interval does not beat a constant rate on both halves of the laps: their field is not stable between even and odd laps (lap-to-lap variability, drift or remapping within the session). They were selected as place cells from all laps together.

**Caveats.** Time bins within a lap are dependent, so the held-out log-likelihood differences are not calibrated tests; the "both halves" rule is a consistency requirement, not a level-α test. Even/odd laps interleave in time, so slow drift is shared by both halves. The map-split count uses the threshold of the main pipeline; a different threshold would change it.

## Recovering the order when some cells have two fields (9 December 2026)

*Run `20261209T030426Z-w5-order-methods` (record in `research/runs/`; numbers in [`interval_orders_000044.json`](interval_orders_000044.json)); `python examples/interval_codes_dandi_000044.py --all --orders`. The figure was redrawn from that JSON with `--orders --plot-only` after moving the legend.*

**Question.** In Gatsby the spike code alone does not recover the cells' track order (|ρ| 0.05 and 0.07 above). Is that because some cells have two fields, which break the one-interval order? Success criterion set at the start: some spikes-only method raises |ρ| in Gatsby clearly above the random-subset band without lowering it elsewhere.

**Methods compared** (each gives an order of the cells from the spike code; |ρ| is the absolute Spearman correlation with the place-field peaks, computed per PQ-tree block as above for the greedy methods):
- *greedy, all cells*: the method of the table above.
- *greedy, gain-pruned*: drop, one at a time, the cell whose fewest-flip fit along the greedy order improves most with a second interval (share of its active observations explained by the second interval ≥ 0.1, at most 30% of the cells), then re-run greedy. Spikes only.
- *circular, cut*: greedy with arcs of a circle (Tucker), cut at the widest gap between cells. Tests the "glued ends" explanation.
- *spectral*: Fiedler vector of the cosine co-firing similarity (spectral seriation; Atkins, Boman and Hendrickson 1998, *Known*: exact for noise-free consecutive-ones data).
- *greedy, cells with one held-out field*: greedy on the cells with $\hat k=1$ from the field count above. **This uses positions** (to count fields), so it is a diagnostic, not a spikes-only method. Null: 200 random cell subsets of the same size.

![Order recovery by method](../figures/interval-codes/order_methods_000044.png)

*Figure.* One row per direction-run (number of place cells in brackets). Markers: |ρ| per method. Green band: 5–95% of |ρ| over random cell subsets the size of the one-field subset, the null for the green star. Dropout and noise are not modelled here; every method works on the 30%-of-peak binary spike code.

**What this shows.**
1. **No spikes-only method fixes Gatsby or wins overall.** Gain-pruning raises Gatsby to 0.24 / 0.21 and Cicero 09-17 to 0.71 / 0.66, but drops Buddy from 0.63 / 0.89 to 0.00 / 0.17 and Achilles "out" from 0.51 to 0.26. Spectral seriation is best in Achilles "in" (0.78 vs 0.58) but worse in 6 of 10 runs. The circular order does not help in Gatsby (0.01 / 0.16), so "glued ends" is not the explanation there.
2. **Two-field cells are not shown to be the cause.** Keeping only cells with one held-out field gives the highest Gatsby "in" value (0.74), but random subsets of the same size reach 0.39 on average, and p = 0.07; in no run is p below 0.05. Small subsets alone make |ρ| larger and more variable.
3. The success criterion is **not met**. The strongest statement that survives: with 5–55 place cells per run, differences between these order-recovery methods are within the variation from choosing a different subset of cells, so this data set cannot rank them. Comparing methods needs more cells per run (Achilles-sized or larger) or pooled sessions of the same cells (DANDI 001958, W6's loader).

## Takeaways for the project

- The exact test works and is fast; use `is_interval_code` (and `dense=True` for the continuous notion) on any denoised code before calling it 1-D.
- "Recover the stimulus order from the code alone" is a stronger and more useful readout than a yes/no convexity verdict on noisy data. It works with ~15+ place cells.
- For taste (W7, OP8) the same consecutive-ones machinery orders tastes, and trials are closer to independent than time bins, so Theorem 5 and Proposition 7 should apply better there.
- The Helly test is the first 1-D test here that tolerates CA1-sized dropout. Its open issue is the dependence correction for real bins (W1). Further next steps are in the theory note (§5).
- Cells with two fields: there is no exact test (NP-complete for at most two intervals per cell), but along the track the fit is exact and consistent; on CA1 only about 8% of place cells have two fields that reproduce across laps, while most split map fields do not (section above).
