# Proposed experiments: testing the geometry of sensory maps (living list)

*Started 4 December 2026 at Joe's request. Owner: EXP (see [`research/ownership.json`](../../research/ownership.json)). This page lists hypotheses about the shape and dimension of neural maps that the project's results predict, and experiments that would test them. **Nothing here is a result and nothing here is scheduled.** The experiments are proposals for this project's later data analyses or for collaborators with a lab; the project does not plan to run the new recordings itself. Add, revise or retire entries freely; keep each entry in the format of Section 2 and keep the evidence tiers in step with the [claim register](../manuscript/claims.md).*

## Plain-language summary

The project's mathematics makes concrete, checkable predictions about the *shape* of the space a population of neurons describes: a ring for head-direction cells, a torus for a grid-cell module, a line or a plane for place cells, and, for taste and smell, a possible continuous "perceptual map" whose shape and dimension nobody knows. Each prediction below says what the theory expects, which experiment would show it, and what result would prove it wrong.

The list has three parts.

1. **Known-geometry checks (Section 4).** Ring, torus, line, plane, and a 3-dimensional space. Here the answer is known from behaviour, so a failure means the *method* is wrong, not the brain. These come first, because they decide how much to trust the method on taste and smell.
2. **Taste (Section 5).** The first data test of the taste map (W10, analysis B, [results page](../results/perceptual-betweenness.md), PR #74) looked for a specific sign of "betweenness" in trial-to-trial co-variation and did **not** find it. The likely reason is a shared up-and-down of the whole circuit from trial to trial that hides the signal. That result is the main motivation for cleaner designs: stimuli that move *continuously* through taste space (mixtures, concentrations), many more trials per stimulus, and recordings of the confounds (licking, arousal).
3. **Smell and beyond (Section 6).** The same recipe, with the warning that a headline such as "mice smell in three dimensions" must say which dimension is meant and must rest on continuously varied stimuli.

Section 7 collects design rules that follow from the theory and apply to every entry; Section 8 is a worked example.

A companion page, [brainstorm-model-space.md](brainstorm-model-space.md) (7 December 2026), brainstorms what the map could mean for other senses (including senses humans lack) and for non-sensory activity, with a dictionary for reading the report when there is no natural space, new math questions Q1–Q12 and proposed experiments E-ori to E-sleep.

---

## 1. Definitions

The terms below are used throughout. Each points to the note that defines it precisely; [`research/CONVENTIONS.md`](../../research/CONVENTIONS.md) is the index.

- **Stimulus space** $X$ and **field.** $X$ is the set of stimuli the population responds to (track positions, head directions, tastes and their mixtures). Neuron $i$'s field $U_i\subseteq X$ is the set of stimuli at which it is active.
- **Neural code.** The set of codewords: the sets of neurons active together in one time bin or trial.
- **Co-firing complex** $\hat\Delta_T$. The simplicial complex estimated from spikes alone: a set of neurons is a face when its co-firing ratio $\nu$ (observed co-activity over the baseline expected from its sub-faces) exceeds a threshold $r$ ([theory/embedding-dimension.md](../theory/embedding-dimension.md), E1).
- **Nerve.** The complex with a face for every set of fields that share a point. **Good cover:** every nonempty overlap of fields is a single blob without holes (contractible); then the nerve has the same loops and hollows as the region the fields cover (nerve theorem, cited).
- **Window.** The range of thresholds $r$ for which every true overlap co-fires above $r$ and every non-overlap at or below it; inside it, the co-firing complex converges to the nerve ([theory/loop-recovery.md](../theory/loop-recovery.md), Lemma W).
- **Betti numbers** $(\beta_0,\beta_1,\beta_2)$: number of pieces, independent loops, hollows. Ring $(1,1)$; torus $(1,2,1)$; sphere $(1,0,1)$; line or disc $(1,0,0)$.
- **Intrinsic (local) dimension.** The dimension of the space the fields cover (1 for a ring, 2 for a torus), read from holes in vertex links of the code complex; it needs groups of $d+2$ cells (`max_size` $=d+2$) to see dimension $d$, and with a good cover it never exceeds the true value ([theory/intrinsic-dimension.md](../theory/intrinsic-dimension.md), T2).
- **Euclidean (convex) dimension.** The smallest $d$ in which the fields can be drawn as convex sets. A **witness** (empty triangle, chordless cycle, empty tetrahedron) forces a lower bound ([theory/embedding-dimension.md](../theory/embedding-dimension.md)). A ring has intrinsic dimension 1 but Euclidean convex dimension at least 2.
- **Dropout** $\delta$: the probability that a neuron is silent inside its field. **False positive** $\varepsilon$: activity outside the field. Independent, steady dropout of whole active bins leaves the co-firing ratios unchanged; false positives do not (loop-recovery P3, P3′).
- **Interval code / hole along a series.** Along stimuli in a known order (track positions, mixture ratios, concentrations), a field is an interval when it has no gaps; a *hole* is a neuron active at both ends of a stretch and silent at a stimulus in between ([theory/perceptual-space.md](../theory/perceptual-space.md), S2).
- **Noise correlation.** The correlation of two neurons' responses across repeated trials of the *same* stimulus. **Betweenness camps:** around a target taste, the neurons whose fields extend towards its left neighbour and those extending towards its right neighbour ([results/perceptual-betweenness.md](../results/perceptual-betweenness.md)).
- **Shared gain.** One latent factor that scales all neurons in the same direction from trial to trial (arousal, licking vigour); it can hide negative noise correlations but cannot create them (perceptual-space S5).

## 2. Format of an entry

Each entry gives:

| Field | Content |
|---|---|
| **Claim and tier** | The project claim the hypothesis rests on, with its register ID and evidence tier (formal, proof-reviewed, informal-proof, cited, computational, conjecture, open, unverified). A hypothesis *derived* here from a model, and not in the register, is labelled *derived here (unreviewed)*. |
| **Prediction** | What the data should show if the hypothesis is true. |
| **Experiment** | Stimuli, recording, and sample size where the project has a number for it (copied from the source, never recomputed here). "Existing data" means a public dataset can test it without a new recording. |
| **Falsified by** | The result that would count against the hypothesis, and what else it could mean. |
| **Noise and dropout caveats** | What noise does to the readout, and what the analysis must report. |

## 3. Overview

| ID | Hypothesis | System | Rests on (tier) | Existing data? | Order |
|---|---|---|---|---|---|
| G1 | Head-direction cells code a ring: Betti $(1,1)$, local dimension 1 | HD cells | MATH T1 (proof-reviewed, not yet in the register), T2 (informal-proof) | Yes: DANDI 000939, 000056 | 1 |
| G2 | A grid module codes a torus: Betti $(1,2,1)$, local dimension 2 | Grid cells | MATH T1, T2; example C1 (computational) | Partly: Gardner et al. 2022 (Figshare, unverified) | 2 |
| G3 | Same CA1 cells: dimension 2 in an open field, 1 on a track | Place cells | D12 (computational); W8.1 (informal-proof; review confirms with a fix) | Yes, underpowered: DANDI 000552 | 3 |
| G4 | Running both directions of a track: a line or a loop? | Place cells | D13 (computational) | Ambiguous: 000044, 001958 | 4 |
| G5 | A branching maze gives a tree-shaped map | Place cells | MATH T1 | Yes: DANDI 001958 | 5 |
| G6 | 3-D navigation gives local dimension 3 | Place cells | MATH T2-m (informal-proof) | Not checked | 6 |
| T-a | Sucrose lies between NaCl and citric acid (negative noise correlations) | Taste | W10.3–W10.7 (informal-proof, cited, computational) | **Tested: not seen** ([results](../results/perceptual-betweenness.md)) | — |
| T-b | No holes along a mixture series | Taste | W10.2 (informal-proof) | Yes: 002009 mixture sessions | 1 |
| T-c | A 1-D taste map predicts that some NaCl:citric mixture activates sucrose-only cells | Taste | W10.1, T2, T7 (derived here, unreviewed) | No | 2 |
| T-d | Concentration as gain (up-set fields) or as a map coordinate (bounded intervals) | Taste | W10.2 (informal-proof) | Yes: 002009 sucrose sessions | 1 |
| T-e | All-taste neurons code intensity, which rules out a hollow-sphere map | Taste | W10.8 (informal-proof) | Partly | 3 |
| T-f | Taste map dimension from negative-correlation cliques | Taste | W10.5 (cited), W10.6 (informal-proof) | No (too few trials) | 4 |
| T-g | Map dimension differs from the channel count (Boolean rank) | Taste | W10.1, T4 (computational) | No (four landmarks only) | 3 |
| O-a | Odour mixtures: interval fields along a mixture series | Smell | W10.2 | Partly: DANDI 000785, 000167 (panels only) | 1 |
| O-b | Intrinsic dimension of the odour map | Smell | MATH T2 | No | 2 |

"Order" is a suggested order within each section, by cost and by what each result unblocks.

---

## 4. Known-geometry checks (does the method find the shape we already know?)

### G1. Head-direction cells describe a ring

- **Claim and tier.** MATH T1 ([loop-recovery.md](../theory/loop-recovery.md)): under a good cover and a threshold in the window, the estimated complex recovers the loops and hollows of the covered region; informal proof, confirmed by an independent in-project review ([EVIDENCE.md](../../research/EVIDENCE.md), review of 4 December 2026). MATH T2: local dimension equals the space's dimension for closed manifolds; informal proof, awaiting review.
- **Prediction.** Co-firing complex with Betti numbers $(1,1)$ for a window of thresholds; local dimension 1 with `max_size=4` (a reading of 2 would say "not a ring"). The ring should persist in sleep, when the input is internally generated.
- **Experiment.** *Existing data:* DANDI 000939 (mouse postsubiculum, 42–185 neurons per session, open field and sleep) and 000056 (anterodorsal thalamus and postsubiculum, up to 278 neurons; wake and sleep). The data survey found preferred directions covering the circle with no gap larger than 39° and 31° in one session each ([data survey](../surveys/head-direction-grid.md) §1). *New experiment, if wanted:* the same recordings in darkness and after a cue rotation (DANDI 001699 has cue rotation), to separate a ring set by landmarks from an internal ring.
- **Falsified by.** No persistent loop in sessions where the window conditions can be checked (enough cells with generous overlaps, low false-positive rate), or local dimension 2. A missing loop in a session with few tuned cells or thin overlaps is not a falsification: T1's failure mode (Section 6 of the note) is thin overlaps, which give false loops or break the ring.
- **Noise and dropout caveats.** Report the false-positive rate per cell; P3′ says dropout acts only by making false positives relatively larger. Spike-level dropout (losing single spikes rather than whole bins) is not covered by P3 and can lose a loop (review R1–R2). Sleep epochs have different firing rates; the dropout rate must be steady within the epoch analysed (review R3).

### G2. A grid-cell module describes a torus

- **Claim and tier.** MATH T1 and T2 as in G1. Example C1 (computational, [loop-recovery.md](../theory/loop-recovery.md) §6): nine fields on a $3\times3$ lattice of the torus are a good cover but their diagonal overlaps are slivers, so at $r=0.3$ the estimator sees ten false loops; sixteen fields on a $4\times4$ lattice recover $(1,2,1)$ in 8 of 8 simulated runs.
- **Prediction.** For one module: Betti $(1,2,1)$ with `max_size=4` (the hollow needs groups of 4), local dimension 2. Cells from two modules pooled should not give a single torus.
- **Experiment.** *Existing data:* Gardner et al. 2022 (*Toroidal topology of population activity in grid cells*; Figshare; format and size not checked, unverified). DANDI grid data is thin: 000582 has a median of 4 cells at once, too few ([data survey](../surveys/head-direction-grid.md) §1). *New experiment:* high-density recordings of medial entorhinal cortex in an open field, with modules identified by grid spacing, long enough for the co-firing ratios of diagonal neighbours to be certified. The number of cells needed is the open theory question T3 ([framing note](../theory/embeddability-framing.md) §7); C1 says 9 evenly spaced fields can fail and 16 succeed in simulation.
- **Falsified by.** Within one well-sampled module, a stable $(1,10,0)$-type grid graph or no $\beta_2$ at any threshold, with the window conditions met. Without the window conditions, such a result says the overlaps are too thin, not that the module is not a torus.
- **Noise and dropout caveats.** False positives of 0.3% per bin already close the window for the nine-field example (C1). Report how many cells per module, the overlap ratios of nearest and diagonal neighbours, and the estimated false-positive rate.

### G3. The same place cells: dimension 2 in an open field, 1 on a track

- **Claim and tier.** D12 (computational, [results/embedding-dimension.md](../results/embedding-dimension.md)): DANDI 000552 gives dimension 2 in 3 of 3 open-field sessions with at least 37 single-field cells under Poisson held-out tests, and 1 on tracks; with calibrated tests only one recording confirms 2 on its own (p = 0.012), pooled 0.062. W8.1 (E1, E2: the estimator is consistent; informal-proof in the register, confirmed with a fix by the review of 4 December 2026 in [EVIDENCE.md](../../research/EVIDENCE.md)).
- **Prediction.** With enough held-out data, calibrated tests confirm a dimension-2 witness in the open field and none on a linear track, *for the same cells*.
- **Experiment.** *Existing data:* DANDI 000552 (the result above). *New experiment:* longer open-field sessions with the same cells also run on a track. The results page names the bottleneck: certifying an edge ($\nu>0.3$) from the 300–400 effectively independent bins of a session; it does not give a target duration, so the needed length is an open number (W8's finite-sample face test).
- **Falsified by.** A calibrated witness of dimension 2 on a linear track in single-field cells, or no witness in a long, cell-rich open-field session.
- **Noise and dropout caveats.** Activity comes in 1–2 s episodes, so Poisson p-values are too small; use W1's calibrated tests. Cells with two fields close cycles even on a line; the single-field filter uses position and should be reported.

### G4. Both running directions of a linear track: a line or a loop?

- **Claim and tier.** D13 (computational, [results/track-topology.md](../results/track-topology.md)): pooling both directions, the map joins smoothly at the far end and only weakly at the near end; the H1 bar is at or barely above its shuffle threshold, so "line or loop" is not settled.
- **Prediction (two competing).** (a) Folded line: a persistent loop never appears. (b) Loop through a thin bridge: a loop appears at coarse scale and its persistence grows with the number of turn-around events recorded.
- **Experiment.** *Existing data:* DANDI 001958 (laps of the same cells pooled across a day), with a 1-D-preserving null (the next step listed on the results page). *New experiment:* the same animals on a linear track and on a circular track of the same length. The circular track must give a loop; the comparison shows what a real loop looks like in this pipeline at the same cell count.
- **Falsified by.** For the method: no loop on the circular track. For hypothesis (b): no loop on the linear track at any scale with many turn-arounds.
- **Noise and dropout caveats.** Place cells with fields at both ends glue the ends together and mimic a loop ([results/interval-codes.md](../results/interval-codes.md)); report how many such cells there are.

### G5. A branching maze gives a tree-shaped map

- **Claim and tier.** MATH T1 applies to any covered region. The branching prediction is *derived here (unreviewed)* from the link reading of T2: a W-maze's arms joined at a junction form a tree (Betti $(1,0)$), but the *shape* (branching) is visible in the layout and the vertex links, not in Betti numbers.
- **Prediction.** Near the junction, a cell's link has three groups of neighbours that never co-fire (three directions out), not two; along an arm, two.
- **Experiment.** *Existing data:* DANDI 001958 (W-track; listed in [plan.md](../plan.md) under Visualization).
- **Falsified by.** Links at the junction that are indistinguishable from links along an arm, with enough cells near the junction.
- **Noise and dropout caveats.** Directional place cells split each arm into two copies; analyse one direction at a time or pool with care (G4).

### G6. A 3-dimensional space gives local dimension 3

- **Claim and tier.** MATH T2-m (informal proof, awaiting review): seeing dimension $d$ needs `max_size` $=d+2$; with groups that are too small the reading can be far too low (a 3-sphere covered by 5 cells reads 0 with groups of 4 and 3 with groups of 5; computational, X1).
- **Prediction.** Place cells recorded in animals moving through 3-D space read local dimension 3 with `max_size=5` and never more. This is the only known-geometry test of a "3" before any claim of three dimensions for a sense.
- **Experiment.** *Existing data:* not checked. Recordings of hippocampal neurons during 3-D navigation exist in the literature (for example in flying bats); a literature and data check is needed before naming one.
- **Falsified by.** Local dimension above 3 under a good cover (T2(a) says this cannot happen), or a stable reading of 2 with many cells and `max_size=5`.
- **Noise and dropout caveats.** Groups of 5 need many more co-firing events than pairs; the face-certification bottleneck of G3 is worse here.

---

## 5. Taste

DANDI 002009 (one-photon calcium imaging of mouse gustatory cortex; 26 four-taste sessions, 20 mixture sessions, 16 sucrose-concentration sessions; 24 trials per stimulus; neuron identities are per session) is the existing data for every entry marked "existing".

### Why the first taste test motivates cleaner designs (the negative result)

The map model predicts that on sucrose trials, neurons whose fields reach from sucrose towards NaCl and those reaching towards citric acid should be *negatively* noise-correlated (W10.3–W10.6). [PR #74](https://github.com/jrusinko/neurocodes/pull/74) tested this, pre-registered, in all 26 sessions ([results/perceptual-betweenness.md](../results/perceptual-betweenness.md)). The cross-camp mean was **+0.030** (95% session-bootstrap interval 0.009 to 0.057), opposite to the prediction; a sucrose-specific component (sucrose trials minus other tastes) was +0.007 (−0.006 to 0.020); the test had power ≈ 1 at the effect size the W10 simulation predicted. The positive correlation before delivery (+0.0527) shows a shared positive component in these recordings, which the theory (S5) says can hide negative correlations. (Numbers copied from that results page, §1 and §3.)

What this means for design: a test that relies on the *sign* of trial-to-trial co-variation is fragile when a shared gain is present and not measured, when there are only 24 trials per taste, when the four stimuli are discrete landmarks, and when one-photon imaging can add shared background. The entries below prefer **stimuli that vary continuously** (mixtures, concentrations), where convexity can be tested directly (T-b, T-c, T-d), and, where noise correlations are still used, **recorded confounds and many more trials** (T-a revised, T-f).

### T-a (revised). Betweenness from noise correlations, with the shared gain measured

- **Claim and tier.** W10.3 (informal-proof), W10.4 and W10.5 (cited), W10.6 (informal-proof: a shared gain hides but cannot create negative correlations), W10.7 (computational: level ≤ α and useful power pooled over ≈ 10 sessions in simulation).
- **Prediction.** After removing a measured shared factor, cross-camp noise correlations on sucrose trials are negative and more negative than on other tastes' trials.
- **Experiment.** *Existing data (analysis only):* the gain-corrected statistic proposed on the results page (next step 1) (needs a theory addition first: subtracting a common mean itself makes correlations negative by about −1/(N−1)). *New experiment:* the four-taste paradigm with (i) lick timing and pupil or facial video recorded on every trial, so the gain can be regressed out with an observed variable rather than estimated from the same neurons; (ii) many more trials per taste than 24 (the number needed is not computed; perceptual-space open problem 2); (iii) trial order randomised and recorded, so drift can be removed by time; (iv) electrophysiology or two-photon imaging, which avoid one-photon background shared by nearby cells.
- **Falsified by.** Non-negative cross-camp correlations after removing a measured gain, with power at the simulated effect size. Even then, the map model is not refuted in general: the jitter model of S3 (perceived point varies, fields fixed) may be the wrong noise model.
- **Noise and dropout caveats.** Calcium smoothing and thresholding are not covered by S3 (open problem 3). Camps chosen by significance contain misassigned cells, which dilute the effect. Sessions of one mouse are not independent; use a mouse-level bootstrap.

### T-b. No holes along a mixture series

- **Claim and tier.** W10.2 (informal-proof): if fields are convex and a mixture lies on the segment between its components, a neuron responding to both components responds to every mixture between them.
- **Prediction.** Along sucrose, 90:10, 65:35, 35:65, 10:90, NaCl, every neuron's set of responsive stimuli is an interval of the series. Mixture-only neurons (responding to middle mixtures and to neither pure taste) are expected under the map model and are hard to explain with additive labelled lines (table in perceptual-space §4).
- **Experiment.** *Existing data:* the 20 mixture sessions of DANDI 002009 (analysis A in [plan.md](../plan.md), W10). A limitation: the pure tastes were delivered in *other* sessions and neuron identities are per session, so the endpoints of a neuron's series are not observed. *New experiment:* in one session, deliver the pure endpoints and at least five mixture ratios interleaved, with total molarity held fixed (not yet checked for the existing data, perceptual-space §8), at least 24 trials each.
- **Falsified by.** More holes than dropout explains. W5's Helly-type test (L11, TH: level α under any dropout below 1) is the right test, since plain hole counts are inflated by dropout.
- **Noise and dropout caveats.** Single-trial dropout in 002009 is about 0.5 (T5, median δ 0.48), so a single silent trial in the middle is not a hole; use trial-pooled fields with an FDR rule, or the Helly test. Absence of holes is necessary for the map model but does not single it out (monotone channels also give no holes).

### T-c. A 1-D taste map predicts that some NaCl:citric mixture activates sucrose-only cells

- **Claim and tier.** *Derived here (unreviewed)* from three register claims: T2 (computational: the best interval order of the four tastes is NaCl–sucrose–citric–quinine), W10.1 (informal-proof: a code on four stimuli is realisable in ℝ¹ exactly when it has an interval order) and the mixture model of W10.2 (mixtures lie on the segment between components). If the map is 1-dimensional with that order, the segment from NaCl to citric acid passes through sucrose's point, so as the NaCl:citric ratio varies the mixture passes through sucrose's location. Section 8 works this out.
- **Prediction.** Some NaCl:citric ratio activates neurons that respond to sucrose and to neither NaCl nor citric acid, and that mixture is behaviourally confused with sucrose. In a 2-D map the segment generically misses sucrose's point, so no such ratio need exist.
- **Experiment.** *New experiment:* a fine NaCl:citric mixture series (for example 7–9 ratios) interleaved with pure sucrose, NaCl and citric acid in the same session, with sucrose-only neurons identified on pure trials. Behavioural arm: generalisation of a conditioned taste aversion from sucrose to each mixture.
- **Falsified by.** No mixture ratio activates sucrose-only neurons beyond the rate on NaCl or citric trials, with enough sucrose-only neurons and trials to detect it. That would argue against a 1-D map with this order (or against mixtures lying on segments), and is informative either way.
- **Noise and dropout caveats.** Mixture suppression and receptor-level interactions can move a mixture off the segment; the behavioural arm helps tell this apart. The derivation assumes the order NaCl–sucrose–citric–quinine is the map's order; T2's pooled p assumes independent neurons and the order is best or tied in only 7 of 20 sessions.

### T-d. Concentration: gain or map coordinate?

- **Claim and tier.** W10.2 (informal-proof) applied to a concentration series (perceptual-space §4).
- **Prediction.** If intensity is gain only, every field along 50–100–250–500 mM sucrose is an *up-set* (contains the highest concentration). Neurons with a bounded interval (tuned to a middle concentration) mean intensity is a map coordinate.
- **Experiment.** *Existing data:* the 16 sucrose-concentration sessions of DANDI 002009. *New experiment:* a wider and finer series (including near-threshold concentrations) for each of the four tastes, so that T-e can be tested too.
- **Falsified by.** Up-sets only (gain), or bounded intervals at rates no different from a null that keeps each neuron's response count. Non-monotone palatability in concentration is the competing explanation for bounded intervals and should be checked behaviourally.
- **Noise and dropout caveats.** As in T-b.

### T-e. All-taste neurons code intensity (no hollow-sphere map)

- **Claim and tier.** W10.8 (informal-proof): on a round-sphere map with the four tastes spread around it, no hemispherically convex field contains all four. W7 found 302 neurons responding to all four tastes ([results/taste.md](../results/taste.md) §1).
- **Prediction.** If the map is sphere-like, the all-taste neurons are not quality fields; one reading is that they code "something is in the mouth", a radial (intensity) coordinate that turns the sphere into a ball. Then their response should scale with concentration for every taste and should be present for water or a tasteless stimulus delivered the same way.
- **Experiment.** *Partly existing:* the sucrose-concentration sessions show the scaling for sucrose only. *New experiment:* concentration series of all four tastes plus water and artificial saliva, in one session.
- **Falsified by.** All-taste neurons that do not scale with concentration and do not respond to water: then they are quality fields and the hollow-sphere map is ruled out in its round-sphere form.
- **Noise and dropout caveats.** S7 depends on the metric chosen for the sphere; topology alone does not define convexity. A shared gain or one-photon background can make a neuron look broadly tuned.

### T-f. Taste-map dimension from cliques of negative noise correlations

- **Claim and tier.** W10.5 (cited): at most $d+1$ vectors in ℝᵈ have pairwise negative inner products, so $k$ neurons with pairwise negative noise correlations on one stimulus force map dimension at least $k-1$. W10.6 (informal-proof): a shared gain cannot create them.
- **Prediction.** If taste is a map of dimension $d$, groups of up to $d+1$ neurons with pairwise negative noise correlations exist on a single taste, and none larger.
- **Experiment.** *New experiment only:* many trials of one stimulus per session with the gain measured (as in T-a). The finite-sample test with family-wise control is open problem 2 of [perceptual-space.md](../theory/perceptual-space.md), so the number of trials is not known yet.
- **Falsified by.** Not cleanly: absence of negative cliques can be a shared gain (S5). A clique larger than $d+1$ for a claimed $d$ refutes that $d$.
- **Noise and dropout caveats.** PR #74 found positive, not negative, correlations in the existing data, so this needs the cleaner design first.

### T-g. Map dimension is not the channel count

- **Claim and tier.** W10.1 (informal-proof): any taste-field matrix on four stimuli is realisable by convex fields in ℝ², so four tastes cannot show a map of dimension 3 or more ([framing note](../theory/embeddability-framing.md) §3.1). T4 (computational): best Boolean rank-2 split {sucrose} versus {NaCl, citric, quinine} in 9 of 20 sessions (late).
- **Prediction.** With continuously varied stimuli, the intrinsic dimension of the taste map (T2, read from the single-trial complex) is smaller than the number of independent channels (receptor types or Boolean rank).
- **Experiment.** *New experiment:* a panel that spans taste space continuously: binary and ternary mixtures among the basic tastes, concentration series, and umami, at many points, in one session. Read the intrinsic dimension with `max_size` $=d+2$ for the dimension claimed.
- **Falsified by.** Map dimension equal to the channel count with a good cover; or no consistent map at all (many holes along mixture series, T-b).
- **Noise and dropout caveats.** As for G6: higher `max_size` needs many more trials; a reading is a lower bound unless `max_size` is large enough.

---

## 6. Smell and other senses

### O-a. Interval fields along an odour mixture series

- **Claim and tier.** W10.2 (informal-proof), as T-b.
- **Prediction.** Along a binary odour mixture series, piriform neurons' fields are intervals, with some mixture-only neurons.
- **Experiment.** *Existing data (first look):* DANDI 000785 (two-photon piriform cortex, passive odours and a go/no-go task) and 000167 (passive odour presentation), listed in [surveys/taste.md](../surveys/taste.md); whether they contain mixture series has not been checked. *New experiment:* binary mixture series at fixed total concentration, interleaved with the pure odours, in one session.
- **Falsified by.** Holes beyond dropout (Helly test).
- **Noise and dropout caveats.** As T-b; odour delivery adds slow concentration transients.

### O-b. Intrinsic dimension of the odour map ("mice smell in d dimensions")

- **Claim and tier.** MATH T2 (informal-proof); the framing note recommends that headlines use intrinsic dimension and state it ([framing note](../theory/embeddability-framing.md), summary and §7, decision 1). A hyperbolic olfactory perceptual space has been proposed in the literature (Zhou, Smith and Sharpee 2018; title only, not re-read).
- **Prediction.** Not specified by the project; the experiment measures it. A reading of 3 is a lower bound that a 2-dimensional map with a good cover cannot produce (intrinsic-dimension, "what this means", item 2).
- **Experiment.** *New experiment:* many odours and mixtures varied continuously, large populations, `max_size=5`; run G6 first so that a "3" from this pipeline is known to mean 3.
- **Falsified by.** For a claimed $d$: a reading above $d$ under a good cover.
- **Noise and dropout caveats.** Discrete odour panels alone cannot show dimension (W10.1 applies to any sense). False positives, not dropout, are what distort the complex.

### Later: non-sensory maps

Mental navigation among landmarks (DANDI 000897 and 001275, no sorted units in the files read) and working-memory datasets are listed in the [data survey](../surveys/head-direction-grid.md) §5. Entries can be added here once the sensory cases are settled. A first brainstorm of non-sensory cases (time cells, evidence accumulation, working memory, concepts, task state spaces, sleep) is in [brainstorm-model-space.md](brainstorm-model-space.md) §5.3 and §7.

---

## 7. Design rules that follow from the theory

These apply to every entry above and are worth giving to any collaborator who records for this project.

1. **Vary the stimulus continuously.** A finite set of discrete stimuli can always be drawn in 2 dimensions (W10.1, framing note §3.1). Dimension and betweenness need mixtures, concentrations, movement, or trial-to-trial variability.
2. **Cover the space generously.** Thin overlaps between fields are the main failure mode of shape recovery, not dropout (loop-recovery §6, C1). More cells with overlapping fields beat longer recordings of few cells.
3. **Measure and report false positives.** Independent, steady dropout of active bins does not change the co-firing ratios (P3); false positives do (P3′). An experiment should estimate each cell's activity outside its field.
4. **Record the shared gain.** Licking, pupil, movement and arousal measured per trial let a shared factor be removed with an observed variable (lesson of PR #74).
5. **Randomise and record the trial order.** Drift can then be removed by time; in DANDI 002009 the acquisition order is not in the files.
6. **Keep neuron identities across conditions.** Mixture and pure-taste trials in one session, or registered across sessions; DANDI 002009's identities are per session.
7. **Choose `max_size` for the claim.** Loops need groups of 3, hollows and dimension 2 need 4, dimension 3 needs 5 (loop-recovery, intrinsic-dimension).
8. **Run the known geometry first.** Every claim about an unknown map should cite a known-geometry run (Section 4) at a similar cell count and noise level.
9. **Pre-register.** Fix the statistic, the camps or windows, and the sign of the prediction before looking, as PR #74 did.

---

## 8. Worked example: why a 1-dimensional taste map predicts T-c

Take a 1-dimensional map $X=\mathbb R$ with the four tastes at the points W7's best order suggests: NaCl at 0, sucrose at 1, citric acid at 2, quinine at 3.

**Fields.** Let neuron $a$ be a sucrose-only neuron with field $U_a=(0.6,\,1.4)$: it contains 1 (sucrose) and neither 0 nor 2. Let neuron $b$ have field $U_b=(-0.5,\,1.5)$: it responds to NaCl and sucrose (a {NaCl, sucrose} neuron, a field type W7 found in 129 neurons).

**Mixtures.** The mixture model of W10.2 places a NaCl:citric mixture with citric fraction $\lambda\in[0,1]$ at the point $\varphi(\lambda)=(1-\lambda)\cdot 0+\lambda\cdot 2=2\lambda$ on the segment from NaCl to citric acid. (S2 needs only that the mixture lies somewhere on the segment; the linear placement is for concreteness.)

**Step 1: some mixture lands on sucrose.** At $\lambda=0.5$, $\varphi=1$, which is sucrose's point. More generally, for any continuous placement of the ratio series along the segment, the path starts at 0 and ends at 2, so by the intermediate value theorem it passes through 1.

**Step 2: neuron $a$ responds to it.** $\varphi(\lambda)\in U_a$ exactly when $0.6<2\lambda<1.4$, that is $0.3<\lambda<0.7$. So the sucrose-only neuron fires on the 35:65 and 65:35 NaCl:citric mixtures, though it fires on neither pure component.

**Step 3: neuron $b$ behaves like an interval.** $\varphi(\lambda)\in U_b$ when $2\lambda<1.5$, that is $\lambda<0.75$. Along the series NaCl, 90:10, 65:35, 35:65, 10:90, citric acid ($\lambda=0,\,0.1,\,0.35,\,0.65,\,0.9,\,1$, so $\varphi=0,\,0.2,\,0.7,\,1.3,\,1.8,\,2$), neuron $b$ responds to the first four and not to the last two: an interval of the series, as T-b requires. Neuron $a$ responds to the 65:35 and 35:65 mixtures only ($\varphi=0.7$ and $1.3$).

**Step 4: in two dimensions the prediction disappears.** Put the tastes in the plane at NaCl $(0,0)$, sucrose $(1,1)$, citric $(2,0)$. The segment from NaCl to citric acid is the $x$-axis; its closest point to sucrose is $(1,0)$, at distance 1. A sucrose-only field of radius 0.4 around $(1,1)$ misses the whole segment, so no NaCl:citric mixture activates it.

**Reading.** Observing sucrose-only neurons that fire for a middle NaCl:citric mixture (and not for either pure taste) supports a 1-D map with sucrose between NaCl and citric acid; their absence, with enough neurons and trials, argues for a map of dimension at least 2 or for mixtures that do not lie on segments. Either outcome is informative, which is what makes T-c a good experiment. The noise caveat of T-b applies: with single-trial dropout near 0.5, the comparison must use trial-pooled fields or the Helly test, not single silent trials.

---

## 9. Changelog

| Date | Change |
|---|---|
| 2026-12-04 | First version: G1–G6, T-a–T-g, O-a, O-b; design rules; worked example for T-c. |
| 2026-12-07 | Links to the companion brainstorm [brainstorm-model-space.md](brainstorm-model-space.md) (other senses, non-sensory data, Q1–Q12, E-entries). |
