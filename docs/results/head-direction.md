# Results: is the head-direction ring recovered from spikes alone? (DANDI 000939 and 000056)

*Workstreams DATA and TOOL, 4 December 2026. Code: `neurocodes.ring`, `neurocodes.report.ring_report`, `examples/data_survey_hd_ring.py`. Runs: `20261204T212432Z-data-survey-hd-ring` (every session), `20261204T211426Z-tool-ring-report-dandi-000939` and `20261204T212706Z-tool-ring-report-dandi-000056` (full reports). Numbers: `docs/results/data_survey_hd_ring.json` and the report folders named in the run records. Theory: `docs/theory/loop-recovery.md` (T1, Lemma W, L1, P3).*

## Summary for a non-specialist

Head-direction cells fire when the animal's head points one way, like a compass needle that lights up at one bearing. Taken together their activity should trace a **circle**. This is the first check of the tool on data where the true shape is known and is not a line: if the tool cannot find the circle here, it should not be trusted on taste or smell.

What we found, over every session of two public datasets (64 sessions analysed, about 30 minutes of exploration each):

1. **The circle is in the spikes, every time there are enough cells.** Laying out the population's activity from spikes alone (no head direction used) gives a ring, and reading head direction off that ring is off by 16° in a typical session of DANDI 000939 (range 12°–31° over 31 sessions; a guess is off by 90°, shuffled spikes by 60° or more). In 000056, where sessions have fewer cells, the typical error is 26° and the reading passes our bar in 28 of 33 sessions. *Numerical.*
2. **The algebraic readout finds exactly one loop in about two thirds of the larger sessions, and almost never in the small ones.** The co-firing complex (the project's own estimator, W8) has one piece and one loop, the signature of a circle, at two or more neighbouring thresholds in 20 of 31 sessions of 000939 and 5 of 33 sessions of 000056. Shuffled spikes never give a loop in 000939. It works best with about 20 or more sharply tuned cells, and at a threshold near r = 0.5 rather than the project's usual 0.3. *Numerical.*
3. **The theorem behind the readout does not apply to real cells as stated, and we can see why.** Theorem T1 (proved in the project last round, not yet independently reviewed) guarantees the loop when cells fire only inside sharp-edged arcs. Real tuning curves are graded: neighbouring cells co-fire even where their arcs do not overlap, and some overlaps are so thin they almost never co-fire. The theorem's "window" of good thresholds is closed in every session of 000939. The loop is still found in most sessions, by a complex with the same loop but different faces than the theory predicts. So the theorem explains *when to expect trouble* (few cells, thin overlaps, cells that fire outside their field), but it does not certify these results. *Numerical, with the theorem labelled proved (informal).*
4. **Two controls behave as the theory says.** Adding every recorded neuron, including untuned ones whose "fields" cover most of the circle, fills the loop in at every threshold (the good-cover condition L1 fails), while the population layout still finds the ring. Shuffling spikes removes both readings. *Numerical.*
5. **Convex embedding dimension: as expected on one example, not decisive on the other.** A circle of arcs needs the plane to be drawn with convex fields, so the expected lower bound is 2 (the ring's intrinsic dimension is 1; see [theory/dimension-notions.md](../theory/dimension-notions.md)). On the 000056 example the bound is 2, confirmed on held-out bins, while shuffled spikes give 3 in all 20 shuffles. On the 000939 example the bound is 2 on the bins where it was found but only 1 on held-out bins, and shuffles give 2. *Numerical, two sessions only.*

**What this means for the project.** The tool recovers a known circle from real, noisy recordings, which is the validation we wanted before pointing it at senses without a known map. The two readouts play different roles: the population layout is robust; the algebraic loop count is stricter and depends on the number of cells and the threshold. For taste and smell, a report should give both and say how many cells it had.

## Claims on this page

| ID | Claim | Label | Evidence |
|---|---|---|---|
| HD1 | In 000939 the ring coordinate passes the rule (median error ≤ 45° with its 95% interval, below every shuffle) in 31 of 31 sessions (sharp cells; median error 16.4°, range 11.8°–30.7°) | numerical | survey run, §3 |
| HD2 | In 000939 the co-firing complex has β = (1, 1) at ≥ 2 consecutive thresholds (and never in shuffles at those) in 20 of 31 sessions (19 of 30 excluding the exploratory session) | numerical | survey run, §3 |
| HD3 | In 000056 (33 sessions with ≥ 4 sharp cells; median 10 cells): ring coordinate 28 of 33, loop 5 of 33 | numerical | survey run, §3 |
| HD4 | The estimated window of Lemma W is closed in 31 of 31 sessions of 000939; the plug-in conditions (i) and (ii) hold for no r in any of them | numerical | survey run, §4 |
| HD5 | With every unit of the example session (46, including untuned cells), β = (1, 0) at every r: the loop is filled | numerical | report run 000939, §5 |
| HD5b | 000056 example (Mouse28-140312): dimension bound 2 at every r, confirmed on held-out bins; 20 of 20 shuffles give 3 | numerical | report run 000056, §6 |
| HD6 | A loop in the nerve of convex sets forces dimension ≥ 2 | proved (standard: nerve theorem; W8 note) | §6 |
| T1, L1, W | Loop recovery under a good cover and a window | proved (informal, project; awaiting review) | `docs/theory/loop-recovery.md` |
| HD7 | The ring is maintained by a ring attractor | conjectured (not tested here) | — |

## 1. Definitions

- **Head direction** $\theta(t)\in[0,2\pi)$: the horizontal angle of the head, read from the file's head-direction series (radians; degrees are converted when values exceed $2\pi$).
- **Epoch**: the stretch of the recording analysed. By default the awake epoch (label containing *wake*, *open*, *square*, *field*, ...) with the most tracked samples, excluding sleep and stimulation epochs (*opto*, *stim*, *laser*, *light*). Bins are laid only where head direction is tracked (gaps over 0.5 s split the recording).
- **Binary code**: spikes in 100 ms bins, smoothed with a 100 ms Gaussian; a cell is *active* in a bin when its smoothed rate is at least 30% of its own 99th-percentile rate. No head direction is used.
- **Tuning curve** of cell $i$: its mean rate in each of 36 head-direction bins (10°), smoothed by one bin on the circle. **Vector length** $R_i\in[0,1]$: length of the rate-weighted mean of $e^{i\theta}$ (1 = all spikes at one angle). **Preferred direction**: its angle.
- **Field arc** $U_i$: the arc around the tuning curve's peak where the rate is at least $\min+0.3(\max-\min)$; side lobes are dropped (their number is reported).
- **Cell sets.** *Sharp*: $R_i\ge0.6$ and peak ≥ 1 Hz (the primary set; see §2 for how 0.6 was fixed). *Flagged*: the authors' flag (`is_head_direction`, `is_hd_cell`). *All*: every unit. Sets other than *all* keep at most the 40 most tuned cells (cost).
- **Co-firing complex** $\hat\Delta_r$: the output of `estimate_complex(code, max_ratio=r, alpha=1e-3, max_size=3)` (W8): a set of up to 3 cells is a face when its co-firing exceeds $r$ times the facet baseline. **Betti numbers** $(\beta_0,\beta_1)$ over GF(2): pieces and loops; a circle has $(1,1)$. With sets of up to 3 cells only $\beta_0,\beta_1$ are meaningful (T1: $k\le m-2$).
- **Betti curve**: $(\beta_0,\beta_1)$ of $\hat\Delta_r$ for $r=0.1,0.2,\dots,0.9$.
- **Window** (Lemma W, $m=3$): for the nerve $K$ of the measured arcs, $\hat\nu_{\rm out}$ = largest co-firing ratio of a minimal non-face, $\hat\nu_{\rm in}$ = smallest ratio of a face of size 2–3. $\hat\Delta_r = K$ needs $\hat\nu_{\rm out}\le r<\hat\nu_{\rm in}$; the window is *open* when $\hat\nu_{\rm out}<\hat\nu_{\rm in}$.
- **Plug-in conditions (i), (ii)** (`loop-recovery.md` §4): with $\hat\varepsilon_i$ = P(active | outside the arc), $\hat\delta_i$ = P(silent | inside), (i) holds when $r>\max_\sigma|\sigma|\max_i\hat\varepsilon_i/\hat p_i$ over minimal non-faces and (ii) when $r<\min_\sigma\hat\mu(U_\sigma)\prod(1-\hat\delta_i)/\max_i\hat p_i\hat q_{\sigma-i}$ over faces. Averages stand in for the model's pointwise bounds, so this is a reading of the conditions, not a check.
- **Ring coordinate**: Isomap (15 nearest neighbours, cosine similarity) of the square roots of rates smoothed at 250 ms, on 1000 bins drawn at random; the angle of the 2-D layout is compared with head direction after the best rotation and reflection (one angle and one bit fitted). 95% interval: bootstrap over 60 s blocks.
- **Shuffle**: each cell's activity (or rate) circularly shifted by its own random offset over the analysed bins. Keeps each cell's statistics and autocorrelation, removes co-firing.
- **Verdict** (`RING_RULES`): *recovered* if both (a) $\beta=(1,1)$ at ≥ 2 consecutive thresholds where no shuffle gives $(1,1)$, and (b) the ring coordinate's median error and the top of its 95% interval are ≤ 45° and below every shuffled value; *partly* if one holds; *not recovered* if neither.

## 2. Procedure, and what was chosen after looking at data

1. Stream the units table and head-direction series of each NWB file from DANDI (no raw voltage).
2. Choose the epoch, bin, binarize, compute tuning curves and arcs, select the cell set.
3. Compute the Betti curve, the same curve on each quarter of the session and on 5 shuffles, the window and plug-in conditions, the co-firing barcode and cell layout, the ring coordinate with its interval and 10 shuffles; on the example sessions also the dimension bound.

**Choices made on the two exploratory sessions** (000939 A5801-200924 and 000056 Mouse28-140312), before the survey of the other 62 sessions: the *sharp* threshold $R\ge0.6$ (on A5801-200924 the flagged set gave no single loop at any $r$ while $R\ge0.6$ gave $(1,1)$ from $r=0.4$ to $0.9$; $R\ge0.5$ gave three loops and $R\ge0.7$ two pieces); the field arc as the main arc only; the manifold vectors (square-root rates at 250 ms, chosen among 18 variants on both sessions; the plain 100 ms rates gave 47° on A5801-200924). Everything else is the package default or was fixed before any data were read. The survey reports both exploratory sessions and the totals without them.

## 3. Every session

![survey figure](../figures/head_direction/survey_sessions.png)

*a: error of the ring coordinate against the number of sharp cells, marker = whether the co-firing complex has one loop. b: share of sessions with $\beta=(1,1)$ at each threshold.*

| Dandiset, set | Sessions | Recovered / partly / not | Loop in complex | Ring coordinate | Median error (range) | Median cells |
|---|---|---|---|---|---|---|
| 000939, sharp | 31 | 20 / 11 / 0 | 20 | 31 | 16.4° (11.8°–30.7°) | 26 |
| 000939, sharp, without the exploratory session | 30 | 19 / 11 / 0 | 19 | 30 | 16.1° (11.8°–30.7°) | 26.5 |
| 000939, flagged | 31 | 14 / 17 / 0 | 14 | 31 | 14.8° (10.8°–23.4°) | 39 |
| 000056, sharp | 33 | 5 / 23 / 5 | 5 | 28 | 25.9° (14.1°–54.0°) | 10 |
| 000056, sharp, without the exploratory session | 32 | 4 / 23 / 5 | 4 | 27 | 26.1° (14.1°–54.0°) | 10 |
| 000056, flagged | 33 | 10 / 19 / 4 | 11 | 28 | 23.0° (13.3°–52.1°) | 11 |

Of the 42 sessions of 000056, 3 have no head-direction series under `processing/behavior` (Mouse28-140314, Mouse32-140820, Mouse32-140822; the known loader gap, `docs/surveys/head-direction-grid.md` §3) and 6 have fewer than 4 sharp cells. All 31 sessions of 000939 were analysed.

**Reading.** (1) The ring coordinate is reliable: in 000939 every session passes, with errors of 12°–31° against shuffles of 60° or more (the smallest shuffled median over all sessions). (2) The loop count needs cells: in 000939, sessions with 20–40 sharp cells give the loop in 14 of 22, sessions with 10–19 in 6 of 8; in 000056, where most sessions have under 20 sharp cells, 5 of 33. (3) The best threshold is near $r=0.5$ (17 of 31 sessions of 000939 have $(1,1)$ there, 8 of 31 at the project's usual $r=0.3$). (4) In 000056, shuffled spikes gave a loop at some threshold in 3 sessions, all with 4–6 sharp cells; in 000939, never.

**How the loop count fails** (sessions of 000939 without the loop, sharp set): in 8 of 11 the complex is $(1,1)$ at a single threshold only; in 3 it jumps from no loop (filled at low $r$) to two or more loops (thin overlaps lost at high $r$). In 000056 the commonest failure is a complex with no loop at any threshold (11 of 28), then a single threshold (10), then a broken circle (4: always more than one piece, from gaps in coverage).

## 4. Do the conditions of Theorem T1 hold?

- **(G), the good cover (L1).** On the sharp set, the measured arcs are single arcs of at most 180° that cover the circle in 21 of 31 sessions of 000939 and 8 of 33 of 000056; the nerve of the measured arcs is itself a circle, $\beta=(1,1)$, in 19 of 31 and 5 of 33. Where it is not, the cells do not tile the circle well enough for T1 to apply even in principle.
- **(W), the window.** Closed in all 31 sessions of 000939 and open in 7 of 33 of 000056 (small cell sets, few constraints); the loop was found in none of those 7. The plug-in conditions (i) and (ii) hold for no $r$ in 000939 and for some $r$ in 10 sessions of 000056. Typical noise levels: cells fire outside their arcs in 1.0% (000939) and 1.5% (000056) of bins and are silent inside them in 59% and 51% of bins (medians over sessions).
- **Why the window closes** (example session, sharp set, worked out in the report): the smallest face ratio is $\hat\nu_{\rm in}=0.00$, a triple of arcs whose common part is a thin sliver that the animal's head almost never crosses with all three cells active (the thin-overlap failure of `loop-recovery.md` §6), and the largest non-face ratio is $\hat\nu_{\rm out}=2.77$, two neighbouring cells whose arcs just miss each other but whose graded tuning curves overlap (a false positive relative to the arcs). Both are artefacts of describing a graded tuning curve by an arc; T1 is a statement about arcs.
- **Dropout.** Cells are silent in about half of the bins inside their arcs. By P3 this alone does not change the co-firing ratios; it lengthens the recording needed. Dropout shared within a pass (not corrected) is not measured here.

**Consequence.** T1 does not certify any of these results: they are numerical. A version of T1 for graded tuning (a field defined by a level set, with an error term for the tails), or a window read off the Betti curve itself (T4/T5 of the framing note), is the next theory question this page raises.

## 5. Worked example: DANDI 000939, session A5801-200924

![ring figure, sharp cells](../figures/head_direction/000939_A5801-200924_ring_sharp.png)

*Panels: a tuning curves sorted by preferred direction, field arcs in orange; b arcs on the circle; c Betti curve (spikes) and the largest $\beta_1$ in 20 shuffles; d H1 bars of the lift nerve against the shuffle; e cells laid out by co-firing, coloured by preferred direction; f population activity (Isomap) coloured by true head direction; g angle read off f against true head direction; h conditions of T1, estimated.*

1. **Data.** 46 units, 26 flagged by the authors; epoch `wake_square`, 2411 s with head direction tracked; 24,106 bins of 100 ms.
2. **Cells.** 15 sharp cells (vector length ≥ 0.6, median 0.85). Arcs of median width 60° (widest 120°), none over 180°, no part of the circle uncovered; largest gap between preferred directions 52°. The nerve of the arcs has $\beta=(1,1)$: by L1 and the nerve theorem the arcs are a good cover of the circle.
3. **Co-firing complex.** From spikes alone, $\beta$ at $r=0.1,\dots,0.9$ is $(1,1),(1,2),(1,3),(1,1),(1,1),(1,1),(1,1),(1,1),(1,1)$. One loop at $r=0.1$ and from $0.4$ to $0.9$; two and three loops at $0.2$ and $0.3$, where extra co-firing edges create small spurious cycles. No shuffle gives a loop at any $r$ (each gives $(1,0)$). On each quarter of the session (about 10 minutes) the curve is less stable: the first quarter gives $(1,1)$ at 8 of 9 thresholds, the second and fourth give 2–4 loops, the third loses the loop above $r=0.3$. T1 is a statement about long recordings; 10 minutes is not enough for this set of 15 cells.
4. **Conditions.** Window $(\hat\nu_{\rm out},\hat\nu_{\rm in})=(2.77,0.00)$, closed; (i) needs $r>0.96$ and (ii) $r<0.35$. T1 does not apply (§4).
5. **Ring coordinate.** Median error 17.4° (95% interval 15.7°–19.0°); shuffles 81°–88°. The top two Isomap eigenvalues are comparable (ratio 0.95) and the third is much smaller (ratio 0.31): a ring. Verdict: **recovered**.
6. **Cell layout.** The spectral layout of the co-firing lift keeps 8 of the 15 cells in one connected graph; their angles match preferred directions within 15° (median). The H1 bar of the lift nerve (0.13) is *below* the shuffle's 95th percentile (0.30): this readout, built for place cells, does not see the ring with 15 cells.
7. **Controls on the same session.** *Flagged cells* (26): ring coordinate 16.3°, but $\beta_1=0$ up to $r=0.3$ and 2–7 loops above; 8 of 26 tuning curves have side lobes. *All units* (46, of which 8 have arcs over 180°): $\beta=(1,0)$ at every $r$ in the whole session and in every quarter: the untuned cells co-fire with everyone and fill the loop, as L1 predicts when fields exceed half the circle; the ring coordinate (14.1°) is unaffected.

![ring figure, all units](../figures/head_direction/000939_A5801-200924_ring_all.png)

**Second example: DANDI 000056, session Mouse28-140312** (epoch `open_field`, 2021 s). 18 sharp cells, arcs none over 180°, arc nerve $\beta=(1,1)$, window $(1.49, 0.00)$ closed. Betti curve: $(1,0)$ at $r=0.1,0.2$, $(1,1)$ at $0.3$–$0.5$, $(1,2)$ from $0.6$: here the loop sits in a band of thresholds below the one in 000939. Ring coordinate 19.6° (17.5°–22.2°; shuffles 75.7° or more). Verdict **recovered**. The 24 flagged cells give $(1,1)$ only at $r=0.7$–$0.9$; all 61 units (14 with arcs over 180°) give $(1,0)$ at every $r$, again filled, with the ring coordinate at 17.7°.

![ring figure, 000056 sharp cells](../figures/head_direction/000056_Mouse28-140312_ring_sharp.png)

## 6. Dimension

A loop in the nerve of convex sets of $\mathbb R^d$ forces $d\ge2$: intervals of a line are a good cover of their union, which has no loops, so by the nerve theorem their nerve has none (W8 note; *proved*, standard). The expected lower bound for a ring of arcs is therefore 2.

On the example session (sharp cells, $r=0.1,0.2,0.3,0.5$, sets of up to 4 cells) the bound found and tested on the same bins is 2, 1, 2, 1 (consensus 2, from chordless 4- or 5-cycles), and 1 at every threshold when confirmed on held-out bins. Shuffled spikes give 2 in 19 of 20 shuffles. So the bound is consistent with a ring but does not separate it from chance co-firing; with 15 cells and 40 minutes the held-out halves are too short to confirm the cycles. *Numerical.*

On the 000056 example (18 sharp cells) the bound is 2 at every threshold on the same bins, and 1, 2, 1, 2 on held-out bins (consensus 2); all 20 shuffles give 3. Here the data need fewer dimensions than chance co-firing and exactly the expected 2. *Numerical.* Two sessions are not enough to say which behaviour is typical; the survey did not compute the bound (cost).

| Session | same bins (r = 0.1, 0.2, 0.3, 0.5) | held out | shuffles |
|---|---|---|---|
| 000939 A5801-200924 | 2, 1, 2, 1 | 1, 1, 1, 1 | 2 (19 of 20), 0 (1) |
| 000056 Mouse28-140312 | 2, 2, 2, 2 | 1, 2, 1, 2 | 3 (20 of 20) |

![dimension, 000939](../figures/head_direction/000939_A5801-200924_dimension.png) ![dimension, 000056](../figures/head_direction/000056_Mouse28-140312_dimension.png)

## 7. Limits

- Head direction is used to choose the cells and to grade; only the two ring readings use spikes alone. A fully blind version would choose cells by co-firing structure.
- The verdict rules were fixed before the survey, but the cell threshold and manifold vectors were tuned on the two exploratory sessions (§2); the held-out totals exclude them.
- 5 shuffles for the Betti-curve null in the survey (20 in the full reports): "never in shuffles" means never in 5.
- At most 40 cells per set (cost); sessions of 000939 with more sharp cells used the 40 most tuned.
- Awake exploration only. Whether the ring persists in sleep (internally generated activity, 000056) is not tested.
- The co-firing barcode and cell layout of `neurocodes.topology` were built for place cells and are weak here (§5, point 6); they are reported, not used in the verdict.

## 8. Next steps

1. **Theory:** a loop-recovery statement for graded tuning curves (level-set fields with a tail term), or a data-driven window from the Betti curve (T4/T5). Ask the math track.
2. **Data:** read head direction from `acquisition` (3 sessions of 000056, all of 000987); sleep epochs of 000056; the calcium set 001676.
3. **Tool:** choose the threshold from the Betti curve's longest stable stretch instead of a fixed grid rule; blind cell selection.

## Reproduce

```bash
pip install -e ".[data,viz]"
OMP_NUM_THREADS=1 python examples/data_survey_hd_ring.py --out results/hd_ring --cache cache_hd/ --workers 3
python examples/data_survey_hd_ring.py --figure docs/figures/head_direction/survey_sessions.png
neurocodes report dandi:000939 --cell-sets sharp,flagged,all --out results/reports/hd_000939
neurocodes report dandi:000056 --cell-sets sharp,flagged,all --out results/reports/hd_000056
```

Set `OMP_NUM_THREADS=1` when running several workers: with the default thread count each worker's linear algebra competes for every core and the survey runs about ten times slower.
