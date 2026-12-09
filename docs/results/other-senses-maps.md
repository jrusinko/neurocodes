# Results: first map readouts for senses other than place and head direction (hearing, arm position, touch, vision)

*Workstream DATA, 9 December 2026. Code: `examples/data_survey_stimulus_maps.py`. Run: `20261209T081549Z-data-survey-stimulus-maps` (exit 0, commit 58469d1). Numbers: `docs/results/data_survey_stimulus_maps.json`. Figures: `docs/figures/other_senses/`. Datasets chosen from the tier-A list of [`docs/surveys/other-senses.md`](../surveys/other-senses.md). One session per dataset.*

## Summary for a non-specialist

Place cells tile a track and head-direction cells tile a circle. Here we asked the same question of four other senses, each with a stimulus whose "shape" we know in advance. Hearing: five tone pitches lie on a line. Arm position in a monkey: eight directions of a push or reach lie on a circle. Vision: gratings at four orientations lie on a circle, and squares flashed on a 9 × 9 grid cover a flat patch of the visual field. Touch: a wall moved to three distances from a mouse's whiskers lies on a line. For each we asked whether the shape can be read from the neurons alone, without using the stimulus.

1. **The overall layout of each sense shows up in the averaged population responses.** If we average each neuron's response to each stimulus and lay the stimuli out from those averages alone, the eight arm directions come out in the right circular order (8 of 8 neighbours kept, for passive bumps and for active reaches). The five tones come out in order along a bent line (rank correlation 0.9 with pitch). The 81 visual-field positions come out as a recognisable but folded sheet (Procrustes R² = 0.716 against the true grid). Single trials carry the stimulus well: tones 93% correct (chance 20%), arm bumps 91% and reaches 93% (chance 12.5%), grating orientation 98% (chance 25%), grid position 26% (chance 1.2%; mean error 20.4° of visual field).
2. **The project's algebraic readout does not yet see these shapes from single trials.** The co-firing complex built from single-trial on/off patterns (the estimator used for head direction) is one connected piece with no loop at every threshold, in every dataset, including the two circles. The reason is visible in its counts: most candidate edges and triangles cannot be decided from a few hundred trials, and the default rule counts an undecided set as present, so the complex fills in. With only the decided sets kept, the circle datasets show no loop at low thresholds and scattered spurious loops at high ones (section 3). This is the same failure seen when untuned cells were added to the head-direction data: a complex that is too connected hides the loop.
3. **The tuning curves alone show why the circle is hard to see combinatorially here.** In area 2 the half-maximum "fields" cover a median 3 of the 8 directions, but some cells respond broadly. The nerve of the fields has no loop at half maximum. A loop appears only when fields are cut at 70% of the peak or higher, where 20–25% of fields are no longer one unbroken arc (section 2).
4. **Where the model space has no natural reading, the output still has a shape.** At half maximum the tone fields give a nerve with one loop, although pitch is a line. The loop comes from cells that answer two non-neighbouring pitches: only 74% of tone fields are one unbroken interval. A loop in this readout is therefore not evidence for a circular pitch space; it marks multi-peaked tuning (or noise in it).

## 1. What was computed (definitions)

- **Trial, event, window.** Each stimulus presentation is a trial. Its *event* is the stimulus onset, or for reaches the movement onset. A unit's *response* is its spike count in the response window after the event, and its *baseline* is its count in a window before it. The windows are given per dataset in the table below.
- **Responsive unit.** At least one stimulus value whose responses exceed the unit's baseline rates (one-sided Mann–Whitney, normal approximation, p < 0.01/k for k stimulus values).
- **Tuning curve, field.** A unit's *tuning curve* is its mean evoked rate (response rate minus mean baseline rate) at each stimulus value. Its *field at level θ* is the set of values where the curve is at least θ times its peak (and positive). The default level is θ = 0.5 (half maximum).
- **Field nerve.** The simplicial complex whose vertices are units and whose faces are sets of units with a common stimulus value in their fields, computed up to triangles. Its Betti numbers (b0 = pieces, b1 = loops) are the shape the tuning curves alone imply on the sampled stimuli. It is computed on the same ≤ 60 most strongly responding units as the co-firing complex.
- **Active on a trial.** The response count exceeds the 95th percentile of the unit's baseline counts.
- **Co-firing complex.** `neurocodes.ring.betti_curve`, i.e. the W8 estimator (`estimate_complex`, max size 3, α = 10⁻³) applied to the single-trial active/inactive words of the ≤ 60 strongest units. This is the default, in which undecided sets count as faces. *Decided only* is the same estimator with undecided sets counted as non-faces. No stimulus label is used.
- **Population map.** For each stimulus value, the mean z-scored response vector of the responsive units. Correlation distance between these vectors is embedded in 2-D by classical MDS. It is graded against the stimulus: |Spearman ρ| of the first axis with the value (line), the number of MDS-angle neighbours that are true neighbours (circle), or Procrustes R² against (x, y) (grid).
- **Decoding.** Leave-one-trial-out nearest-centroid decoding (correlation similarity) of the stimulus from the z-scored trial vectors. It is compared with 200 label shuffles. Errors are measured in stimulus steps (grid: degrees of visual field).

## 2. Results per dataset

All numbers are copied from `docs/results/data_survey_stimulus_maps.json`. "Nerve by level" lists (b0, b1) at θ = 0.5, 0.6, 0.7, 0.8, 0.9. "Contiguous" is the share of fields that are a single interval or arc at θ = 0.5 and 0.9.

| Condition | Dataset, file | Stimulus (k values) | Windows (s) | Units responsive / sorted | Trials | Decoding (chance; shuffle 95%) | Population map | Nerve by level | Contiguous |
|---|---|---|---|---|---|---|---|---|---|
| tones | 000986, `sub-LA11_ses-3` | tone frequency, 2–32 kHz, one level (5) | 0–0.1 / −0.1–0 | 74 / 107 | 7,448 | 0.932 (0.2; 0.209) | ρ = 0.9 | (1,1) (1,1) (1,1) (1,1) (2,0) | 0.743, 0.946 |
| bump | 000127, `sub-Han_desc-train` | passive bump direction (8) | 0–0.15 / −0.1–0 | 52 / 65 | 259 | 0.907 (0.125; 0.166) | 8 of 8 neighbours | (1,0) (1,0) (1,1) (1,3) (2,1) | 0.75, 0.923 |
| reach | same file | reach target direction, rewarded trials (8) | −0.1–0.3 from movement onset / 0.3 s before target onset | 45 / 65 | 193 | 0.927 (0.125; 0.181) | 8 of 8 neighbours | (1,0) (1,0) (1,1) (1,3) (1,3) | 0.889, 0.889 |
| whisker | 000301, `sub-M45` | wall location index (3: 1, 3, 4) | 0–0.4 / −0.5–0 | 14 / 68 | 165 | 0.576 (0.333; 0.406) | ρ = 0.5 (3 points) | (1,0) (2,0) (2,0) (2,0) (3,0) | 0.857, 1.0 |
| gratings | 001568, `sub-816308` | drifting-grating orientation, 0–135° (4) | 0.05–1.0 / −0.25–0 | 1,272 / 1,539 (default_qc) | 1,500 | 0.981 (0.25; 0.275) | 4 of 4 neighbours | (1,0) (1,0) (1,0) (1,1) (1,0) | 0.937, 0.976 |
| rf_grid | same file | grating patch position, 9 × 9 grid, −40° to 40° (81) | 0.03–0.25 / −0.1–0 | 1,131 / 1,539 | 4,860 | 0.26 (0.012; 0.015), mean error 20.4° | Procrustes R² 0.716 | (3,0) (5,0) (6,1) (7,2) (9,1) | — |

Every decoding p-value is 0.005, the smallest possible with 200 shuffles.

Co-firing complex (default rule): (b0, b1) = (1, 0) at r = 0.1, 0.2, 0.3 and 0.5 in all six conditions. Its edges cover almost all pairs, for example 1,767 of the 1,770 possible pairs among the 60 tone units at r = 0.1, with 18,396 sets left undecided. *Decided only* (r = 0.1 → 0.5):

| Condition | (b0, b1) at r = 0.1, 0.2, 0.3, 0.5 |
|---|---|
| tones | (1,2) (1,6) (1,7) (1,8) |
| bump | (1,0) (2,1) (2,3) (5,12) |
| reach | (1,0) (1,0) (1,0) (4,2) |
| whisker | (6,0) (10,1) (11,0) (12,0) |
| gratings | (1,0) (1,0) (1,0) (1,0) |
| rf_grid | (1,4) (1,5) (1,11) (1,7) |

Figures (tuning sorted by preferred value; population map with the true order in grey; confusion matrix of decoding):

![Tones](../figures/other_senses/tones.png)
![Arm bumps](../figures/other_senses/bump.png)
![Reaches](../figures/other_senses/reach.png)
![Whisker wall](../figures/other_senses/whisker.png)
![Grating orientation](../figures/other_senses/gratings.png)
![Visual-field grid](../figures/other_senses/rf_grid.png)

## 3. Worked example: reading the arm-bump circle (000127, passive bumps)

1. **Data.** 259 trials in which the monkey's arm was pushed in one of 8 directions (0°, 45°, …, 315°) while it held still. There are 21–39 trials per direction and 65 sorted units recorded together.
2. **Responses.** For each unit we count spikes 0–0.15 s after the bump and 0.1 s before it. 52 units respond to at least one direction.
3. **Tuning and fields.** Each unit's mean evoked rate per direction gives a tuning curve (left panel of the figure). Preferred directions cover all 8 values (3 to 12 units each). At half maximum the median field is 3 of 8 directions (0.375 of the circle), and 75% of fields are one unbroken arc.
4. **Nerve.** Two units share a face when their fields share a direction. At half maximum this complex is one piece with no loop, (1, 0). A broad field (more than half the circle) adds an edge across the circle and fills in the cycle, which is the good-cover condition of the head-direction work (`docs/results/head-direction.md`). Cutting fields at 70% of the peak gives (1, 1), one loop. At 80% the nerve has three loops, as fields split.
5. **From responses alone.** The mean response vectors of the 8 directions, laid out by MDS, fall on a closed curve in the true cyclic order: all 8 MDS-angle neighbours are true neighbours (middle panel). Single trials decode to the right direction 90.7% of the time, against a shuffle 95th percentile of 16.6%. Errors fall almost only on the neighbouring direction (right panel; mean error 0.093 steps).
6. **Single-trial complex.** Units are active on a median 25% of trials. The default co-firing complex is (1, 0) at every r, with 1,322 of the 1,326 possible edges among 52 units at r = 0.1 and 12,664 sets undecided. With only decided sets kept it goes (1,0) → (2,1) → (2,3) → (5,12) as r rises, which is no stable single loop.
7. **Reading.** The circle is in the averaged population geometry. It is in the nerve only at a high field level, and it is not in the single-trial co-firing complex at this trial count. All three are *numerical* statements about one session.

## 4. Limits

- **One session per dataset.** Nothing here is replicated across animals or sessions.
- **Few stimulus values.** A loop on 4 orientations, or a line through 3 wall positions, is a statement about very few points. The 4-point "circle" of grating orientation is satisfied by any non-crossing quadrilateral, and |ρ| on 3 points can only be 0.5 or 1. The grid (81 values) and the 8 directions are the informative cases.
- **No area or quality selection for 000986, 000127 and 000301.** All sorted units were used. In 001568 the units passing `default_qc` from all probes and areas were pooled, so "visual cortex" is approximate.
- **Windows were fixed by hand** from the stimulus durations, not tuned. The reach window spans movement, so it mixes proprioceptive and motor signals.
- **The single-trial complex is under-powered**, not shown to be wrong. With a few hundred trials most triples are undecided. The head-direction sessions had tens of thousands of time bins.
- **Decoding and MDS use the stimulus labels to average.** They show that the geometry is in the data, not that the project's label-free estimators recover it.
- **Earlier attempts.** The first two launches of this run were killed for memory: the field nerve over all ~1,000 responsive vision units. The nerve was then restricted to the same ≤ 60 strongest units as the co-firing complex, and the final run is the one cited. The tone nerve at half maximum changed from (1, 0) on all 74 units to (1, 1) on the 60 strongest, so this number depends on the unit choice.

## 5. Next steps (proposed)

1. Pool trials across sessions (8 directions × many sessions in 000127-like data) or use time bins within a trial. Then check whether the co-firing complex reaches the trial counts at which head-direction loops appeared.
2. Add a trial-based source to `neurocodes report` (a TOOL change) so these readouts run with one command.
3. Use the 81-position visual grid as the 2-D benchmark: its fields are small (median 6% of positions), so the nerve should be a disc (b0 = 1, b1 = 0) once enough units cover it. Test how many units that takes.
