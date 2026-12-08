# Results: ring or horseshoe? Does the head-direction code close its circle?

*Workstream DATA, 8 December 2026, at Joe's question. Theory: [theory/ring-or-arc.md](theory/ring-or-arc.md) (Theorem G; informal proof, project, unreviewed; checks G1–G7 pass). Code: `neurocodes.ring_gap`. Runs: `20261208T172128Z-data-survey-hd-gap` (73 sessions), `20261208T173843Z-data-survey-hd-gap-sham` (control), `20261208T174730Z-data-survey-hd-sleep-matched` (control), `20261208T171546Z-data-survey-hd-gap-simulations` (1,560 simulated recordings). Numbers: `docs/results/data_survey_hd_gap*.json`, `docs/results/data_survey_hd_sleep_matched.json`. Earlier ring results on the same data: [results-head-direction.md](results-head-direction.md).*

## Summary for a non-specialist

**The question.** A mouse cannot twist its head round and round on its neck, so is its sense of direction a full circle, where "all the way round to the left" meets "all the way round to the right", or a horseshoe with two ends that never meet?

**The short answer.** For head-direction cells the circle is real, for three reasons.

1. **What the cells encode is the direction of the head in the room, not the angle of the head on the body.** To face every direction, the mouse turns its whole body. In these recordings the mice turned through 4 to 39 full turns of net rotation in a single session (median 12.7 in DANDI 000939, 7.5 in 000056). So the input itself is a circle, and the animal does turn round and round in the same direction. The head's angle *relative to the body* is the variable that is limited, and cells that encode it exist in other brain areas (posterior parietal and motor cortex, Mimica et al. 2018). For those cells a horseshoe is the expected shape. *Cited; numerical for the turn counts.*
2. **A loop in the code means that some neuron joins the two ends.** We proved that a population whose receptive fields are arcs has one loop exactly when, wherever you cut the circle, some single cell fires on both sides of the cut (Theorem G). The co-firing complex of the recorded cells has that loop in 20 of 31 sessions of 000939, as found before. *Theorem: informal proof (project); data: numerical.*
3. **The code does not count turns.** Each cell's tuning is the same after the head has turned several full turns further to the left as after it has turned further to the right. In all 64 sessions the difference is within what the first and second halves of a session differ by anyway. A code that counted cumulative rotation (a "helix") would differ, and would have no loop at all. *Numerical.*

**How big a gap could we have seen?** We cut arcs of directions out of real recordings to imitate a horseshoe. A cut of 60° breaks the loop in 74% of the cases where the loop was there before, a cut of 90° in 90%, and the theorem predicts from the measured fields which cuts will break it (case by case it is right in 69%–100% of cuts of 60° or more, 54%–70% of narrower ones). Deleting the same amount of time *unrelated* to direction breaks the loop far less often (24% and 28%). So the tools would see a horseshoe whose gap is wider than about one field width (60° in these mice); a gap narrower than the overlap between neighbouring fields is invisible by theorem. *Numerical, with the theorem labelled informal proof.*

**Sleep.** Without head movements, during REM sleep and slow-wave sleep, the loop shows up about as often as in waking stretches of the same length (4, 8 and 4 of 31 sessions of 000056, which has few cells per session). This agrees with published work that the head-direction ring is generated inside the network (Peyrache et al. 2015; Chaudhuri et al. 2019), but our numbers alone are weak evidence. *Numerical.*

**What we cannot tell.** Whether the animal *perceives* the two ends as the same (behaviour), whether a narrow gap exists (invisible by Theorem G if narrower than the overlaps), and anything about head-on-body or pitch cells, which are not in these datasets.

## Claims on this page

| ID | Claim | Label | Evidence |
|---|---|---|---|
| RA1 | A code whose fields are arcs ≤ half the circle covering it has one loop after removing a closed gap iff some field contains the gap (Theorem G); corollaries G1–G4, A, H | informal proof (project, unreviewed) | [theory note](theory/ring-or-arc.md), checks G1–G7 |
| RA2 | In 000939 and 000056 the head turned through a net span of 5.7–39.3 and 3.8–25.0 full turns per session (medians 12.7 and 7.5) | numerical | survey run, §6 |
| RA3 | Tuning after net turns left vs right differs no more than first vs second half of the session: 95% interval of the difference covers 0 in 31 of 31 (000939) and 33 of 33 (000056) sessions | numerical | survey run, §6 |
| RA4 | Virtual gaps with a 0.5 s margin (000939, 20 sessions with the loop, 8 positions): the loop survives in 117, 89, 42, 16, 0 of 160 cases at 10°, 30°, 60°, 90°, 180°; sham deletions of the same time: 136, 129, 121, 116, 99 | numerical | survey and sham runs, §5 |
| RA5 | Theorem G's prediction from measured 30%-level arcs agrees with the observed loop in 112, 88, 110, 140, 160 of 160 cases at 10°, 30°, 60°, 90°, 180° (000939, margin 0.5 s) | numerical | survey run, §5 |
| RA6 | Without the margin, the loop survives far wider gaps (55 of 160 at 90°, 25 at 120°): fast turns through the gap bridge it in time | numerical | survey run, §5 |
| RA7 | Simulations: in most runs the loop survives a gap the head never enters up to about 1.3 times the 30%-level field width (50 of 60 at 120° for 91° fields; 48 of 60 at 60° and 15 of 60 at 90° for 64° fields), and never 180°; arc and helix codes give 4 false loops in 480 runs; the bridge is made by cells preferring directions inside the gap (check G7) | numerical | simulation run, §4 |
| RA8 | Sleep (000056, 31 sessions, cells chosen in wake): loop in REM 4, slow-wave sleep 9 (8 when cut to REM's length), wake of REM's length 4, whole wake epoch 5 | numerical | survey and sleep-matched runs, §7 |
| RA9 | The head-direction ring is internally generated (present in REM sleep) | cited (Peyrache et al. 2015; Chaudhuri et al. 2019; Rubin et al. 2019) | §1 |

## 1. What the biology says

| Finding | Source (checked 8 December 2026) | Bearing on ring vs horseshoe |
|---|---|---|
| Head-direction cells in the postsubiculum of freely moving rats fire when the head points in one direction in the room, whatever the location; rotating a cue card rotates the preferred directions | Taube, Muller & Ranck 1990, *J Neurosci* 10:420–435 and 436–447 | The variable is the direction in the room (azimuth), a circle; not the angle on the neck |
| Ring-attractor models: a network wired as a ring with no ends holds a bump of activity that moves with angular head velocity | Skaggs et al. 1995 (NIPS 7); Zhang 1996, *J Neurosci* 16:2112–2126 (not re-read) | The theory of the system is a closed ring |
| In mice (ADn and postsubiculum: this is DANDI 000056), the activity packet keeps its structure in sleep; in REM it drifts as in waking, in slow-wave sleep about ten times faster | Peyrache, Lacroix, Petersen & Buzsáki 2015, *Nat Neurosci* 18:569–575 | The ring exists without sensory input or head movement |
| Persistent homology of the same recordings: a 1-D ring in waking and REM, "essentially identical"; no persistent ring in non-REM sleep (a higher-dimensional, conical manifold with a firing-rate coordinate) | Chaudhuri, Gerçek, Pandey, Peyrache & Fiete 2019, *Nat Neurosci* 22:1512–1520 | The ring's topology is intrinsic to the circuit; state matters |
| A ring found from ADn/postsubiculum spikes alone in wake and REM; REM-derived tuning decodes waking head direction | Rubin et al. 2019, *Nat Commun* 10:4745 | Same, by another method |
| Fruit fly: a bump in the ring-shaped ellipsoid body rotates as the fly turns, also in darkness; a 270° visual arena was mapped onto the full 360° of the ring | Seelig & Jayaraman 2015, *Nature* 521:186–191 | The brain's ring can be closed even when the visible stimulus is an arc |
| Fly E-PG neurons: one bump; optogenetically placed bumps persist and drift around the ring | Kim, Rouault, Druckmann & Jayaraman 2017, *Science* 356:849–853 | Ring-attractor dynamics shown directly |
| Model of the fly circuit: a linear array (protocerebral bridge) feeds a circular one (ellipsoid body) | Su, Lee, Huang, Wang & Lo 2017, *Nat Commun* (doi 10.1038/s41467-017-00191-6) | A line of neurons whose ends are wired together implements a circle: anatomy alone can look like a horseshoe |
| Bats: presubiculum cells tuned to pitch over the full 360° when bats crawl round a vertical ring; on the floor (pitch ±45°) the tuning looks like a ramp, a clipped circle; azimuth × pitch is a torus | Finkelstein et al. 2015, *Nature* 517:159–164 | A variable the animal *can* turn through fully is coded as a circle; with limited sampling the same code looks like an arc |
| Rats walking upside down on a ceiling: 47% of ADn head-direction cells lose their tuning | Calton & Taube 2005, *J Neurosci* 25:2420–2428 | The ring is a ring of azimuth in a horizontal frame; outside it the code degrades |
| Head-fixed mice rotated through up to ±720°: most rotation-selective retrosplenial cells also carry head direction; in a rotating chamber, heading cells tile the whole circle | Hennestad et al. 2021, *Cell Rep* 37:110134; Sit & Goard 2023, *Nat Commun* 14:1992 | The circle is kept when the head cannot move on its own |
| Cells in posterior parietal and secondary motor cortex encode the posture of the head relative to the body | Mimica, Dunn, Tombaz, Bojja & Whitlock 2018, *Science* 362:584–589 | This is the bounded variable of Joe's question: an interval, where a horseshoe is expected |

**Reading.** Joe's premise is right about the head on the body and wrong about head direction: an animal cannot spin its head on its neck, but it reaches every direction in the room by turning, and does so repeatedly in the same direction. Everything known says the head-direction code is a closed ring generated by the network, even when the visible world covers only part of the circle (flies) and even in sleep (mice). The interesting horseshoe candidates are other variables: head-on-body angle, pitch in animals that never go upside down, and the visible arc of a cue.

## 2. Definitions

- **Head direction** $\theta(t)\in[0°,360°)$ and the binary code (100 ms bins, smoothed 100 ms, a cell active when its smoothed rate is at least 30% of its own 99th percentile), the *sharp* cell set (tuning vector length ≥ 0.6, peak ≥ 1 Hz, at most 40 cells) and the **measured field arc** (main arc where the tuning curve is at least min + 0.3 (max − min), in 10° bins): as in [results-head-direction.md](results-head-direction.md) §1.
- **Co-firing complex and loop.** The estimated complex `estimate_complex(code, max_ratio=r, max_size=3)` at $r=0.1,\dots,0.9$. A **loop is detected** when its Betti numbers are $(1,1)$ at two or more neighbouring thresholds. On this page the virtual-gap and simulation readings use this rule without a shuffle null (the earlier survey found no shuffle loops in 000939); the sleep readings add the 5-shuffle null of the earlier survey (no $(1,1)$ in any shuffle at those thresholds).
- **Gap, straddle** (Theorem G): a closed arc $G$ of directions; a cell straddles $G$ when its field contains $G$. **Discrete straddle** for measured arcs: every 10° bin meeting $G$ and the two bins just outside it lie in the cell's arc (`field_straddles`).
- **Virtual gap.** On a recording, delete every bin whose head direction lies in $G$ (*no margin*), or also every bin within 0.5 s of such a bin (*margin*), and recompute the complex. Widths 10°–180°, centred at 0°, 45°, …, 315°. **Predicted loop**: some measured arc straddles $G$. **Sham gap**: the deletion mask is computed from the head-direction series shifted by half the session, so the same share of time is deleted in pieces of the same lengths, unrelated to the current direction.
- **Cumulative rotation** $\varphi(t)$: head direction unwrapped over full turns (across tracking gaps, the smallest turn is assumed). **Net turn span**: $(\max\varphi-\min\varphi)/360°$.
- **Winding statistic.** Split the bins at the median of $\varphi$ ("turned further left" vs "turned further right"), compute each cell's tuning curve in each half, and take $1-$ Pearson $r$ over angle bins with at least 2 s in both halves; median over cells. The **time control** does the same with the first and second halves of the session. The reported 95% interval is a block bootstrap (60 s blocks) of the difference, winding minus time.
- **Sleep states**: the paper's scoring in 000056 (`processing/behavior/sleep_states`: REM, SWS). Cells are the sharp set chosen in wake; the sleep code is binarized relative to each cell's 99th percentile within that state.
- **Simulated models** (`simulate_gap`): *ring*; *stimulus gap* (the head never enters an arc of width $g$: a random walk reflected at its edges, von Mises tuning on the whole circle); *neural arc* (cells tile an interval of $360°-g$ with Gaussian tuning that does not wrap); *helix* (cells tuned to cumulative rotation). Field width at 30% of the peak: $2\arccos(1+\ln 0.3/\kappa)$, i.e. 91° for $\kappa=4$ and 64° for $\kappa=8$.

## 3. What the mathematics says each reading can tell

From the theory note (all informal proofs, project):

- **Loop count.** A ring code has one loop; a neural-arc or helix code has none, whatever the head does (Proposition A, Corollary H). A ring that the head never turns through over a gap $G$ keeps its loop **iff some cell's field contains $G$** (Theorem G): always if $G$ is shorter than every overlap of fields (G1), never if it is at least as long as every field (G2), and with probability $\min(1,n(L-g)^+)$ for $n$ evenly spaced fields of width $L$ at a random position (G3). With noise and dropout the same holds for long recordings when the threshold is in T1's window (G4).
- **So the loop count cannot see a gap narrower than the field overlaps.** Such a gap changes no face of the complex. It sees wider gaps, and the width at which it starts to see them is set by the field width and the number of cells.
- **Winding** separates a ring from a helix directly, using the animal's own repeated turning.
- **Sleep** removes the stimulus: a loop there is made by the network.
- **Finite data** (theory note §6): thin field pieces next to a gap lose the loop early; fast turns through a gap plus time smoothing bridge it (hence the margin); graded tuning makes measured 30% arcs an approximate stand-in for the fields the complex responds to.

## 4. Simulations

![simulations](figures/head_direction/ring_or_arc_simulations.png)

*Share of 5 runs with one loop, by gap width, for 10, 20 and 40 cells (lines overlap in panel a). Dashed: Corollary G3 with fields at 30% of the peak. Squares: neural arc (at its gap); triangles: helix.*

Totals over all 24 settings (cells, length, $\kappa$, dropout), 60 runs per entry:

| Model | $\kappa=4$ (fields 91°) | $\kappa=8$ (fields 64°) |
|---|---|---|
| ring | 60 | 60 |
| stimulus gap 10°–45° | 60 each | 60 each |
| stimulus gap 60° | 60 | 48 |
| stimulus gap 90° | 59 | 15 |
| stimulus gap 120° | 50 | 1 |
| stimulus gap 180° | 0 | 0 |
| neural arc (gaps 0°, 30°, 90°) | 0, 0, 0 | 4, 0, 0 |
| helix | 0 | 0 |

**Reading.** (1) The loop count separates a ring from an arc code and from a helix: 120 of 120 ring runs have the loop, 4 of 480 arc or helix runs do (all four with $\kappa=8$, 10 minutes, 50% dropout, the 360° interval whose two ends sit next to each other in the recorded angle). (2) A stimulus gap breaks the loop later than the 30%-level fields predict: up to about 120° for 91° fields and 60°–90° for 64° fields. Check G7 shows why: the cells that prefer directions *inside* the gap fire weakly at both of its edges, and because each cell is binarized relative to its own peak, they become active there. They are Theorem G's straddlers, with fields at a much lower level than 30% of the peak. Without them the loop is gone (0 of 4 runs). In a real brain such cells are exactly what "the code identifies the two ends" means; it also shows that "field width" for this question is set by the binarization, not by a fixed fraction of the peak. (3) Dropout and shorter recordings move the transition only slightly (panel c). (4) The winding test never flags the ring (0 of 120 runs) and flags the helix in 51 of 120 (20 of 60 at 10 minutes, 31 of 60 at 30 minutes): it is specific but has limited power, and for a helix the loop count is the stronger test.

## 5. Virtual gaps on the recordings

![data](figures/head_direction/ring_or_arc_data.png)

*a, b: share of (session, gap position) with one loop, among sessions that have the loop with no gap (000939: 20 sessions, 160 cases per width; 000056: 5 sessions, 40 cases). Dashed: bins in the gap deleted. Solid: and bins within 0.5 s. Orange: Theorem G's prediction from the measured arcs. Grey (000939 only): sham deletions. c: winding statistic against the time control, one point per session.*

**000939** (31 sessions, median 26 sharp cells, median field 60° wide):

| Gap width | 10° | 20° | 30° | 45° | 60° | 90° | 120° | 180° |
|---|---|---|---|---|---|---|---|---|
| Loop kept, margin 0.5 s (of 160) | 117 | 107 | 89 | 62 | 42 | 16 | 1 | 0 |
| Loop kept, sham (of 160) | 136 | 128 | 129 | 124 | 121 | 116 | 106 | 99 |
| Loop kept, no margin (of 160) | 138 | 128 | 122 | 113 | 97 | 55 | 25 | 1 |
| Predicted by Theorem G (of 160) | 149 | 138 | 133 | 74 | 40 | 8 | 4 | 0 |
| Prediction = observation, margin (of 160) | 112 | 97 | 88 | 86 | 110 | 140 | 155 | 160 |
| Bins kept, median (of about 24,000) | 16,122 | 15,400 | 14,846 | 14,057 | 13,287 | 11,672 | 10,116 | 7,032 |

**Reading.** (1) **Direction matters, not just data.** The sham deletes the same time (the median bins kept match to within 0.3%) and keeps the loop in 99 of 160 cases even at 180°; the real gap keeps it in none. From 45° on, the gap breaks the loop two to four times as often as the sham. (2) **The theorem predicts the transition.** In aggregate the predicted and observed counts cross at the same place (74 vs 62 at 45°, 40 vs 42 at 60°, 8 vs 16 at 90°). Case by case the agreement is 54%–70% at 10°–45° and 69%–100% from 60° on. At small widths the loop is lost more often than predicted (27% and 33% of cases at 10° and 20°): about half of that is the cost of deleting a third of the recording (the sham loses 15% and 20%), the rest is consistent with thin pieces of straddling fields next to the gap (theory note §6). (3) **Without the margin**, the loop survives gaps far wider than any field (55 of 160 at 90°, 25 at 120°): bins next to the gap still carry activity from both sides because the head swept through it within the bin or the smoothing window. A real animal that turns through a gap is bridged this way; that is a property of turning, not an artefact to be removed, and it is why a virtual gap needs the margin to imitate a horseshoe.

**000056** (33 sessions, median 10 sharp cells, median field 80°; only 5 sessions have the loop without a gap): with the margin the loop is kept in 27, 26, 19, 12, 8, 2 of 40 cases at 10°, 30°, 60°, 90°, 120°, 180°; Theorem G predicts 31, 26, 9, 1, 0, 0. With so few cells and sessions the gap is seen later than predicted; we do not read more into it.

**What this says about the recorded code.** The loop count would have seen a horseshoe in these mice if its gap were wider than about one field width (60° in 000939). Since the loop is present in 20 of 31 sessions, no gap of that size exists in those codes; a gap narrower than the overlaps (Corollary G1) cannot be excluded by this method.

## 6. Winding: is the code a circle or a helix?

| Dandiset | Sessions | Net turn span, median (range) | Tuning change, left vs right wound | Tuning change, first vs second half | 95% interval of the difference covers 0 |
|---|---|---|---|---|---|
| 000939 | 31 | 12.7 turns (5.7–39.3) | 0.028 | 0.026 | 31 of 31 |
| 000056 | 33 | 7.5 turns (3.8–25.0) | 0.021 | 0.019 | 33 of 33 |

(Tuning change: median over cells of $1-r$; medians over sessions.)

**Reading.** The mice did turn many full turns in one direction (up to 39 net turns in one session), so the "cannot go more than one revolution" premise does not hold for head direction. After those turns, tuning curves are as similar as two halves of a session are (panel c lies on the diagonal). A helix code would differ (simulations §4), and would have no loop. Both readings say the code identifies a direction with the same direction one turn later. *Numerical. Power is limited (51 of 120 simulated helices flagged), so the winding test alone could miss a weak dependence on turns.*

## 7. Sleep

| State (000056, 31 sessions) | Median length | Loop (with shuffle null) |
|---|---|---|
| REM | 1,492 s | 4 |
| Slow-wave sleep, all | 9,966 s | 9 |
| Slow-wave sleep, cut to REM's length | as REM | 8 |
| Wake, cut to REM's length | 1,468 s | 4 |
| Wake, whole epoch | 1,845 s | 5 |

**Reading.** With a median of 10 sharp cells the loop count rarely finds the ring even in waking (5 of 31), so these counts are small. The loop is found in sleep at least as often as in waking stretches of the same length, including REM, where published analyses with population-level methods find the same ring as in waking (§1). Slow-wave sleep gives the loop *more* often here, while Chaudhuri et al. found no persistent ring in non-REM sleep with persistent homology of population activity. We do not interpret this: in slow-wave sleep cells fire together in up-states, a shared gain that breaks the conditional independence the co-firing ratios assume (T1, "what T1 does not say" (b)), so a loop there is not evidence of a ring without a gain correction. The example session Mouse28-140312 (18 cells) has the loop in REM ($r=0.3$–$0.4$), in slow-wave sleep ($r=0.6$–$0.8$) and in waking of REM's length ($r=0.4$–$0.5$). *Numerical.*

## 8. Worked example: DANDI 000939, session A5801-200924

1. **Data.** 15 sharp cells, epoch `wake_square`, 2411 s with head direction tracked (24,106 bins). Measured arcs 50°–120° wide (median 60°). Net turn span 18.6 turns (from 15.6 turns to the left to 3.1 to the right of the median heading). Co-firing complex with no gap: $\beta_1$ = 1, 2, 3, 1, 1, 1, 1, 1, 1 at $r=0.1,\dots,0.9$ and $\beta_0=1$ throughout: one loop from $r=0.4$ on. **Ring.**
2. **Winding.** Tuning change left vs right wound 0.029, first vs second half 0.033; the 95% interval of the difference is −0.031 to 0.024, which covers 0. **Not a helix.**
3. **A 45° gap at 45°** ($G=[22.5°, 67.5°]$), margin 0.5 s: 17,225 bins left. Cell 18 has the arc 0°–120°, which contains $G$ with a bin to spare on each side: it straddles, so Theorem G predicts a loop. Observed $\beta_1$ = 2, 2, 1, 1, 0, 0, 0, 0, 0: $(1,1)$ at $r=0.3$ and $0.4$. **Loop kept, as predicted.** Cell 18 is the one neuron that still fires both at 20° and at 70° although no bin between them is kept.
4. **The same gap at 90°** ($G=[67.5°, 112.5°]$): 17,713 bins left. The arcs reaching into it (cell 18, 0°–120°; cells 39 and 28, 50°–120°) all end at 120°, one bin short of the spare bin, and nothing else contains $G$: Theorem G predicts no loop. Observed $\beta_1$ = 2, 1, 0, 0, 0, 0, 0, 0, 0: $(1,1)$ at $r=0.2$ only. **No loop, as predicted.** Same width, different place: the answer depends on whether one field is wide enough *there* (theory note §7, item 3).
5. **A 90° gap**, margin 0.5 s, any of the 8 positions: no loop (predicted: none of the arcs is wider than 120° at the right place). **Without the margin** the same 90° gaps keep the loop at 5 of 8 positions: the time bridge of §5.
6. **Sham deletions** of the same amount of time keep the loop (see `docs/results/data_survey_hd_gap_sham.json`, `per_session`).

## 9. What we can and cannot tell

| Question | Answer | Basis |
|---|---|---|
| Is the head-direction stimulus a circle? | Yes: the animal turns its body, many full turns in one direction | RA2, biology |
| Does the recorded code identify the two ends? | Yes in sessions with enough cells: one loop (20 of 31 sessions of 000939), and every cut is bridged by some cell | RA1, earlier survey |
| Could the loop come from counting turns? | No: tuning does not depend on net turns, and a helix code has no loop | RA3, Corollary H |
| Is there a gap in the code? | None wider than about one field width (60°) in sessions with the loop; narrower gaps are invisible to this method | RA4, RA5, Corollary G1 |
| Is the ring made by the network? | Consistent (loop in REM as often as in matched wake); published work says yes | RA8, RA9 |
| Does the animal *perceive* left-all-the-way = right-all-the-way? | Not tested: needs behaviour | — |
| Where is a horseshoe expected? | Head-on-body angle, pitch in animals that do not invert, the visible arc of a cue | §1 |

## 10. Limits and next steps

- Theorem G and its corollaries are informal proofs by the thread that found them; they need an independent review (the review queue in `research/EVIDENCE.md`).
- The virtual-gap and simulation readings use the loop rule without a shuffle null; the earlier survey found no shuffle loops in 000939, but 000056 had 3 sessions with shuffle loops at 4–6 cells.
- Real tuning is graded, so "field" is a modelling choice; the agreement with measured 30%-level arcs (§5) is empirical, and the simulations show that the binarization can lower the effective level (§4).
- The winding split assumes no full turn is hidden in a tracking gap.
- Slow-wave sleep needs a gain-corrected co-firing estimator before its loop count means anything.
- **Next data:** a dataset with head-on-body angle (posture cells, Mimica et al. 2018) is where a horseshoe is predicted; finding one on DANDI or elsewhere would test the method on a known arc. A bat pitch dataset would test a known circle on a variable that rodents only sample as an arc.

## Reproduce

```bash
pip install -e ".[data,viz]"
OMP_NUM_THREADS=1 python examples/data_survey_hd_gap.py --cache cache_hd/ --out results/hd_gap --workers 2
OMP_NUM_THREADS=1 python examples/data_survey_hd_gap_sham.py --cache cache_hd/ --out results/hd_gap_sham --workers 2
OMP_NUM_THREADS=1 python examples/data_survey_hd_sleep_matched.py --cache cache_hd/ --workers 4
OMP_NUM_THREADS=1 python examples/data_survey_hd_gap_simulations.py --workers 3
python examples/data_survey_hd_gap_figures.py
python docs/theory/ring_or_arc_checks.py
```
