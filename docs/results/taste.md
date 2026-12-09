# Taste codes in gustatory cortex (DANDI 002009): first results

*Workstream W7, December 2026. Single-trial relations now use W1's calibrated test (`relation_tests`, method "thinned") and W2's dropout-aware containment test. **Still provisional:** the pooled p-values of sections 2–3 assume neurons are independent (see the theory note, open problem 2). Re-run with `examples/taste_dandi_002009.py`. Theory: [theory/taste-boolean-structure.md](../theory/taste-boolean-structure.md).*

## Data and method

- **Data.** All 26 *palatability* sessions of DANDI 002009: 16 mice, 21 sessions from ChrimsonR mice (LC stimulation) and 5 from tdTomato controls (light only), 5,038 neurons in all. Each session has 4 tastants × 24 trials, 12 control and 12 stimulation trials per tastant, in ΔF/noise units at 10 Hz.
- **Taste fields (truth code).** Per trial, the response is the mean in a window minus the mean in a baseline of −3 to −1 s. The baseline ends 1 s early because phasic LC stimulation starts about 0.5–1 s before delivery and lowers activity. Neuron *i* responds to taste *t* when an exact one-sided sign-flip test over the 12 trials is a discovery at BH-FDR 0.05 across all neuron × taste pairs of the session. This gives the neurons × tastes matrix *M*, one per session, window and condition.
- **Windows.** Calcium lags spikes. The population response starts 0.3–0.6 s after delivery, so the nominal early epoch (0–0.5 s) holds almost no signal: 25 of 4,200 ChrimsonR neurons respond in it. The results therefore use calcium-shifted epochs, *early* 0.5–1.0 s and *late* 1.0–2.5 s. The nominal late epoch (0.5–2 s) is also reported. Calcium decay also smears early activity into the late window, so the identity-to-palatability switch reported for spikes is blurred here.
- **Single-trial codes.** A neuron is active on a trial when its response exceeds the 95th percentile of its own pre-delivery pseudo-responses. There is one codeword per control trial (48 per session), on the responsive neurons.

## 1. Taste fields

Calcium-late epoch, control trials, pooled over sessions:

| Group | Responsive / all | 1 taste | 2 | 3 | 4 |
|---|---|---|---|---|---|
| ChrimsonR | 1,896 / 4,200 (45%) | 688 | 504 | 402 | 302 |
| tdTomato | 438 / 838 (52%) | 154 | 114 | 80 | 90 |

Tuning is narrower than the ~66% of neurons responding to 3–4 tastes in Levitan et al. (2019): here 37% respond to 3–4. The most common fields are all four tastes (302), sucrose only (268), citric acid only (176), quinine only (165), {citric acid, quinine} (140), {sucrose, citric acid, quinine} (135) and {sucrose, NaCl} (129).

## 2. Interval order (OP8): is there a palatability axis?

The table counts neurons whose taste field is *not* an interval in a given order of the 4 tastes, pooled over sessions. "Expected" is the exact same-sizes null (P4). The palatability order is sucrose–NaCl–citric acid–quinine. The best of the 12 orders is tested against the Monte Carlo null of the minimum (P4c, 500 draws, p-floor 0.002).

| Epoch, condition | Group | Palatability order: violations / expected (p) | Best order | Best: violations (null min ± sd, p) |
|---|---|---|---|---|
| calcium-late, control | ChrimsonR | 398 / 453 (**1.4·10⁻⁴**) | NaCl–sucrose–citric–quinine | 285 (428 ± 9, **≤0.002**) |
| calcium-late, stim | ChrimsonR | 342 / 410 (**1.4·10⁻⁶**) | NaCl–sucrose–citric–quinine | 279 (386 ± 8, ≤0.002) |
| calcium-late, control | tdTomato | 101 / 97 (0.74) | NaCl–sucrose–citric–quinine | 44 (86 ± 4, ≤0.002) |
| calcium-early, control | ChrimsonR | 252 / 232 (0.97) | NaCl–sucrose–citric–quinine | 191 (215 ± 6, 0.006) |
| nominal-late, control | ChrimsonR | 390 / 403 (0.20) | NaCl–sucrose–citric–quinine | 275 (379 ± 8, ≤0.002) |

Findings:

1. **There is a strong one-dimensional order, but it is not the palatability order.** In every epoch, condition and group the best order is **NaCl – sucrose – citric acid – quinine**, far below the null for the best order. In this order the common fields {NaCl, sucrose}, {sucrose, citric}, {citric, quinine}, {NaCl, sucrose, citric} and {sucrose, citric, quinine} are all intervals. Sucrose sits *between* NaCl and the acids. The usual palatability order (sucrose at one end) beats chance only in the late epoch of ChrimsonR mice, and by much less.
2. **The order is stronger late than early.** The best order's margin over the null is 143 neurons (about 16 sd) late and 24 (about 4 sd) early.
3. **Per session it is noisier.** NaCl–sucrose–citric–quinine is the best order (or tied) in 7 of 20 ChrimsonR sessions and 2 of 4 tdTomato sessions with responsive neurons in the late epoch. The pooled result rests on many sessions agreeing weakly.

This is a statement about the *intersection pattern* of fields, not about hedonic value. One reading: NaCl at this concentration is the most distinct taste and sucrose shares neurons with both NaCl and the acids. Testing this needs the mixture and concentration sessions (open problem 3).

## 3. Boolean rank

In the late epoch the exact Boolean rank is 4 in 45 of the 50 session-conditions with responsive neurons (3 in four, 2 in one). As the theory predicts (Remark R), this is uninformative, because one stray row is enough. The **rank profile** is informative: pooled flips needed to reach rank ≤ k, as a share of the ones of *M* (calcium-late, control, ChrimsonR):

| k | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| flips / ones | 100% | 44% | 25% | 12% | 0% |

The **best rank-2 generators** are the most interpretable output:

- Late epoch: **{sucrose} + {NaCl, citric acid, quinine}** is the best rank-2 factorisation in 9 of 20 ChrimsonR sessions (7 of 21 with stimulation). The next most common are {sucrose} + {citric, quinine} and {quinine} + {sucrose, NaCl, citric}. This is the palatable/aversive split the hedonic hypothesis predicts.
- Early epoch: no dominant pair. The leading pairs are {citric} + {quinine} and {NaCl} + {quinine}, with 3 sessions each, which is closer to an identity code.

So the two OP8 statistics agree on the epoch effect (more structure late) but answer different questions. Rank 2 says the main split is sucrose versus the rest. The interval order says how the neurons that are not one-taste or all-taste link the tastes in a chain.

## 4. LC stimulation

Comparing stimulation with control trials of the same neurons (calcium-late, ChrimsonR): 1,825 vs 1,896 responsive neurons, the same best order and a similar rank profile. The palatability order fits stimulation trials somewhat better (p 1.4·10⁻⁶ vs 1.4·10⁻⁴). In tdTomato controls the palatability order is not supported in either condition. **Caveat:** in the published file stimulation trials are trials 13–24 of each tastant in an analysis order, not acquisition order, so stimulation cannot be separated from time in session. Light-only controls are 5 sessions from 3 mice, too few for a group comparison yet.

## 5. Single-trial relation recovery

Type-2 (containment) relations, calcium-late epoch, all 26 sessions:

| Test | Condition | Truth relations | Recovered | Accepted | Precision |
|---|---|---|---|---|---|
| Old Poisson test (`significant_relations`, α = 10⁻³) | control | 107,985 | 52 | 67 | 85%* |
| **W1 calibrated test** (`relation_tests`, thinned, exact conditional p, α = 10⁻³) | control | 107,985 | **1,483** | 1,855 | 88%* |
| W1 calibrated test, α = 10⁻² | control | 107,985 | 2,914 | 4,022 | 87%* |
| W2 dropout-aware test, reference = M (reuses the tested trials) | control | 107,985 | 4,228 | 4,836 | 87% |
| **W2 dropout-aware test, cross-fitted reference** | control | 107,985 | **2,544** | **3,034** | **84%** |
| W2, cross-fitted | stimulation | 100,113 | 2,505 | 2,806 | 89% |

The W2 test is `neurocodes.dropout.containment_test` (PR #7, merged), with one group per trial, κ̃ ≤ 0.3, α = 10⁻³, at least 8 field trials and 200 bootstrap draws, called through `neurocodes.taste.containment_recovery`. In the **cross-fitted** run, the 12 trials of each taste are split into halves. The reference (which trials count as in a neuron's field) for one half comes from fields measured on the other half, so a trial's own activity never decides whether it is a field trial. Cross-fitting removes 40% of the recoveries of the reused run, which is the size of the optimism in the first estimate. Precision stays the same. Per group (control trials, cross-fitted): ChrimsonR 1,392 of 86,092 (precision 78%), tdTomato 1,152 of 21,893 (precision 93%); 19 of 21 and 4 of 5 sessions recover at least one.

\*For the W1 and Poisson rows, "Accepted" and precision count all accepted relations of degree ≤ 2 (Type 1 and Type 2); "Recovered" is Type 2 only.

**W1's exact conditional p-values (PR #21) are much more powerful on trial-level codes.** Each row of the code is one trial, so the test runs with `spacing=1` (no thinning; the rows are stored in analysis order, not time order, so the default autocorrelation-based spacing is overridden). Before #21 the thinned test at spacing 1 reduced to the Poisson test and gave identical relations. With exact conditional p-values it recovers about 30 times more containments than the Poisson test at α = 10⁻³ (1,483 vs 52) at the same precision, and 149 disjoint pairs (Type 1) where the Poisson test found 5. Results by condition (Type-2 recovered / accepted relations, α = 10⁻³): ChrimsonR late control 1,016 / 1,324, late stimulation 1,036 / 1,342, early control 382 / 468; tdTomato late control 467 / 531. The late epoch again carries more structure than the early one.

**W1 and W2 now give comparable Type-2 recovery** (1,483 vs 2,544 cross-fitted, both 84–88% precise). They correct different things: W1 the calibration of the independence test, W2 the dropout of the containing neuron. Combining them (a dropout-corrected ratio with an exact conditional p-value) is a natural next step for W1/W2.

Type-1 (disjoint fields): 149 of 27,835 recovered by W1 at α = 10⁻³ (5 by the Poisson test). W2 does not address Type-1.

- **Single trials are very noisy relative to the fields.** The median dropout (field taste, neuron off) is 0.48 and the median false-positive rate (non-field taste, neuron on) is 0.20 in ChrimsonR late control. With 48 trials the plain test is blocked exactly as Corollary 3.1 predicts: a containment is never accepted once δ_j > r(1 − p_j), and here δ_j ≈ 0.5 > 0.2.
- **W2's correction lifts Type-2 recovery about 50-fold over the Poisson test at the same precision,** even with the cross-fitted reference. Recall is still low (2.4%). Most true containments involve neurons active on few trials, and the test needs at least 8 field trials for the containing neuron.
- Type-1 recovery stays low (0.5%). Broadly tuned neurons are rarely disjoint, and the narrowly tuned ones are active on few trials, so the expected violations are below the detection floor ln(1/α) ≈ 6.9 (`detectable`).

## 6. Thresholds and the combined test (W3, W1 + W2)

The single-trial codes above use one activity threshold (the 95th percentile of each neuron's pre-delivery fluctuations). Following W3, `response_threshold_sweep` instead makes a neuron active on a trial when its response is at least θ times its own peak response, for θ = 0.1, …, 0.6, and runs three tests at each θ: W1's calibrated test, W2's dropout-aware test (through W3's `containment_sweep`, cross-fitted reference), and a new **combined test** that uses W1's exact p-value as evidence and W2's dropout-corrected ratio as the containment criterion (`exact_corrected_containments`; theory note, Proposition 8). A relation is *persistent* when it is accepted at more than half of the thresholds. Calcium-late epoch, control trials, all 26 sessions (107,985 true containments, 27,835 true disjoint pairs):

| Test | Best θ: containments recovered (precision) | Persistent: containments (precision) | Disjoint pairs, best θ |
|---|---|---|---|
| W1 calibrated | 1,725 at θ = 0.2 (87%) | 265 (93%) | 253 |
| W2 dropout-aware | 3,195 at θ = 0.3 (79%) | 1,282 (91%) | — |
| W1 + W2 combined | 3,803 at θ = 0.2 (73%) | 806 (79%) | — |

Precision counts every accepted relation (for W1 including disjoint pairs). Stimulation trials give the same pattern (W2 persistent: 1,029 at 90%; combined: 3,466 at θ = 0.2, 72%).

- **The combined test recovers the most containments but is the least precise.** It is valid against independence (Proposition 8a; checked at the 1% level), so its false acceptances are not chance. They are dependent pairs whose fields overlap without one containing the other: once δ_j is subtracted, a large overlap can look like containment. The exact test answers "are these neurons dependent?", not "is this a containment?". A test of the composite null κ̃ ≥ r, rather than of independence, would fix this. That is an open problem for W1/W2.
- **Persistence across thresholds is a strong filter.** For every test, the relations accepted at most thresholds are more precise (W1 93%, W2 91%) than those at any single threshold. W2's persistent set is the best trade-off: 1,282 containments at 91%.
- **The threshold matters.** W1 peaks at θ = 0.2 and W2 at θ = 0.3–0.4; all tests lose precision as θ rises above 0.4, where only the strongest trials count and dropout grows. Disjoint pairs (Type 1) are found only at low θ (W1: 253 at θ = 0.2, about 1 at θ ≥ 0.5).

## 7. Testing "nearly a containment" instead of independence (composite null, P9)

**Question.** The combined test of §6 accepts many dependent pairs whose fields overlap without nesting. Does a test whose null is "the corrected ratio κ̃ is at least r" (theory note, P9) remove them?

**Definitions.** For a pair (i, j), κ̃ is the dropout-corrected ratio of §6 (0 for a containment, 1 for independence). The *composite test* rejects κ̃ ≥ r = 0.3 at α = 10⁻³ using the noncentral hypergeometric law of the violation count at the boundary κ̃ = r; δ̂_j comes from the same cross-fitted reference as §6 (*plug-in*) or from a one-sided lower confidence bound at level α (*lower*). *Precision* is the share of accepted relations that hold in the truth code; *persistent* means accepted at more than half of the six thresholds. Everything else is as in §6 (calcium-late epoch, all 26 sessions, θ = 0.1, …, 0.6). Run `20261208T011809Z-w7-taste-composite-null` (`examples/taste_composite_null.py`); the W1 + W2 row reproduces §6.

Control trials (107,985 true containments):

| Test | Best θ: containments (precision) | Persistent: containments (precision) |
|---|---|---|
| W1 + W2 combined (null: independence) | 3,803 at θ = 0.2 (73%) | 806 (79%) |
| Composite, plug-in δ̂ | 831 at θ = 0.3 (79%) | 88 (87%) |
| Composite, lower bound on δ | 43 at θ = 0.4 (96%) | 1 (100%) |

Stimulation trials (100,113): combined 3,466 at θ = 0.2 (72%), persistent 656 (73%); composite 731 at θ = 0.3 (76%), persistent 83 (83%); lower bound 47 at θ = 0.4 (84%).

**Worked example (one pair).** In the theory note's P9 example (40 trials, i on in 10, one violation, δ̂_j = 0.2), Fisher's p is 3.3·10⁻⁴ and κ̃ = −0.25, so the combined test accepts; the composite p is 0.095, so the composite test does not. The composite test asks for enough of i's trials to rule out a 30% overlap, which 10 trials cannot do. Across the data this is why it accepts 4–9× fewer containments.

**Findings.**

- **The composite null helps precision only a little.** In control trials it is 1–16 points more precise than the combined test at every threshold (77–82% vs 64–76%); in stimulation trials 4–15 points more at θ ≥ 0.2 but 4 points less at θ = 0.1. Persistent relations go from 79% to 87% (control). About a fifth of its acceptances still disagree with the truth code.
- **So testing the wrong null was not the main source of false acceptances.** §6's explanation (overlap that looks like containment once δ is subtracted) accounts for part of them. The rest has another source. Two candidates, not yet separated: the trial-averaged truth code misses weak responses, or the cross-fitted reference inflates δ̂_j, which moves the boundary and makes the plug-in test lenient (theory note, open problem 5).
- **W2's persistent set is still the best trade-off** (1,282 at 91%, §6). The lower-bound variant reaches 90–96% at θ = 0.3–0.5 but finds only about 40 containments.
- **Level check.** In simulations of the bit-flip model at the boundary κ̃ = r, the plug-in test rejected at most 3.5% at nominal 5% (theory note, P9d, Check 8). Power is low when j's dropout is high: at δ = 0.5 and 160 trials, 18–25% for an exact containment.

## 8. Fields along a known stimulus axis, and order tests that keep the dependence between neurons

**Question.** (i) In the sucrose-concentration and sucrose:NaCl mixture sessions of DANDI 002009 the four stimuli lie on a known line. Are taste fields intervals of that line, as a place field is an interval of the track? (ii) Do the order results of §2 survive a test that does not treat neurons as independent?

**Data.** 16 *sucrose* sessions (50, 100, 250, 500 mM) and 20 *mixture* sessions (sucrose:NaCl 10:90, 35:65, 65:35, 90:10), all ChrimsonR mice, 96 trials each (24 per stimulus, half with LC stimulation), and the 26 palatability sessions for (ii). Fields as in §1 (sign-flip test, BH-FDR 0.05) in the calcium-early (0.5–1.0 s) and calcium-late (1.0–2.5 s) epochs. Run `20261208T012228Z-w7-taste-graded-axis` (`examples/taste_graded_axis.py`).

**Definitions.** A field is an *interval* of the axis when its stimuli are consecutive. An interval field is *up* when it contains the top of the axis (500 mM; 90% sucrose) but not all four, *down* when it contains the bottom, *interior* when it touches neither end, and *all* when it has all four. Two tests of the hypothesised order:

- *Same-sizes test* (P4b): each neuron's field is replaced by a random set of the same size, independently across neurons. Exact, but it treats neurons as independent.
- *Column-permutation test* (P4d): each session's four stimulus labels are shuffled together, so whole matrices are compared and the dependence between neurons is kept. Null: the labels carry no order information. Exact, but one session can give at best p = 1/12.
- *Best common order* (P4e): the single order with fewest non-intervals over all sessions, against the same column-permutation null (2,000 draws).

**Worked example (P4d vs P4b).** With two sessions, one holding the fields {a,b}, {b,c}, {c,d} and the other two copies of the same neuron {a,b}, every field is an interval in the order a<b<c<d. The column-permutation p-value is 1/12 · 1/2 = 1/24. The same-sizes test counts the copied neuron twice and gives 1/32; with k copies it gives 2^−(3+k), however many copies there are, while the permutation test stays at 1/24. Correlated neurons make the same-sizes test overconfident in exactly this way (theory note, P4d).

Non-interval fields in the axis order (observed / expected under both nulls; the means agree by the averaging identity P4c):

| Sessions, condition, epoch | Responsive | Fields: up / down / interior / all / non-interval | Same-sizes p | Column-perm. p | Axis best in |
|---|---|---|---|---|---|
| Sucrose, control, late | 1,287 | 239 / 221 / 219 / 367 / 241 (exp. 272) | 0.0044 | 0.24 | 5 of 16 |
| Sucrose, stim, late | 1,269 | 235 / 256 / 195 / 354 / 229 (exp. 266) | 7.6·10⁻⁴ | 0.098 | 4 of 16 |
| Sucrose, control, early | 851 | 96 / 204 / 167 / 178 / 206 (exp. 178.5) | 1 | 0.85 | 5 of 16 |
| Mixture, control, late | 1,385 | 284 / 229 / 268 / 317 / 287 (exp. 287.5) | 0.5 | 0.5 | 4 of 20 |
| Mixture, stim, late | 1,415 | 391 / 163 / 278 / 364 / 219 (exp. 303) | 4.3·10⁻¹² | **0.0048** | 7 of 20 |
| Mixture, control, early | 1,022 | 178 / 262 / 238 / 142 / 202 (exp. 237) | 7.5·10⁻⁴ | 0.19 | 7 of 20 |
| Mixture, stim, early | 1,009 | 192 / 174 / 325 / 174 / 144 (exp. 212) | 1.9·10⁻¹¹ | **0.004** | 8 of 20 |
| Palatability order, control, late | 2,334 | — / — / — / 392 / 499 (exp. 550) | 0.0012 | 0.18 | 7 of 26 |
| Palatability order, stim, late | 2,270 | — / — / — / 385 / 460 (exp. 505) | 0.0025 | 0.18 | 6 of 26 |

("Responsive" counts neurons with a non-empty field; "axis best" counts sessions where the hypothesised order has the fewest non-intervals, ties included. The sucrose stim-early row is in the run output: column-permutation p = 0.70.)

Best common order against the column-permutation null:

| Sessions, condition, epoch | Best common order | Non-intervals (null mean ± sd) | p |
|---|---|---|---|
| Palatability, control, late | NaCl – sucrose – citric – quinine | 329 (463 ± 30) | 0.001 |
| Palatability, stim, late | NaCl – sucrose – citric – quinine | 325 (430 ± 26) | 0.0005 |
| Palatability, control, early | NaCl – sucrose – citric – quinine | 227 (232 ± 20) | 0.39 |
| Mixture, stim, early | the axis, 10:90 – 35:65 – 65:35 – 90:10 | 144 (170 ± 15) | 0.055 |
| Sucrose, stim, late | 100 – 50 – 250 – 500 mM | 184 (222 ± 15) | 0.009 |

**Findings.**

- **Sucrose concentration is not an interval axis for these fields.** Pooled with neurons treated as independent, late fields look interval-like (p = 0.004), but the dependence-preserving test does not support it (p = 0.24 control, 0.098 stim), and the concentration order is the best order in only 4–5 of 16 sessions. Many neurons respond to all four concentrations (29%).
- **Sucrose:NaCl mixtures are an interval axis in stimulation trials only.** With LC stimulation, the mixture order beats relabelled orders in both epochs (column-permutation p = 0.004 and 0.005); in control trials it does not (0.19, 0.5). These are 2 of the 8 graded-axis tests in the table; Bonferroni over 8 gives 0.03 and 0.04. Provisional: control and stimulation trials come from the same sessions, and this needs a replication (another dataset or a held-out half of trials) before it is read as an effect of LC.
- **The palatability-order result of §2 does not survive the dependence-preserving test** (p = 0.18 in both conditions, against 0.0012 and 0.0025 when neurons are treated as independent). Register claim T2 already flags this assumption.
- **The best common order NaCl–sucrose–citric–quinine does survive it** in the late epoch (p = 0.001 control, 0.0005 stim), but the margin is about 4–4.5 null sd, not the 16 sd of §2 (whose null resamples neurons independently). It does not hold in the early epoch (p = 0.39).
- **Shapes.** Along the mixture axis in stimulation trials, "up" fields (containing 90% sucrose) outnumber "down" fields 391 to 163 in the late epoch; along the concentration axis up and down are balanced (239 vs 221, control late). Interior (band) fields are common everywhere (15–32% of responsive neurons), so monotone "more sucrose, more response" coding is not the only pattern.

This is a statement about which stimuli share neurons, with fields measured from trial averages. It does not measure tuning curves, and with four stimuli per axis an interval test has little room: only fields of 2 or 3 stimuli can fail it.

## 9. Does the mixture-axis result replicate?

**Question.** §8 found that sucrose:NaCl mixture fields are intervals of the sucrose-share axis in LC-stimulation trials (column-permutation p = 0.004 early, 0.005 late) but not in control trials. That hypothesis was picked after looking at 8 tests. Does it hold on parts of the data analysed separately?

**Definitions.** The test is the column-permutation test of §8 (theory note P4d) for the fixed order 10:90 < 35:65 < 65:35 < 90:10: *V* is the number of responsive neurons whose field is not an interval in that order, *E* its null mean, and p = P(V ≤ observed) when each session's stimulus labels are shuffled. A *split* is a part of the data chosen before this run:

- *Session type:* the 12 phasic-stimulation sessions and the 8 tonic-stimulation sessions. These are different sessions (the tonic ones are later sessions of some of the same mice), with a different stimulation protocol.
- *Trial halves:* within each session, the first and the second 6 trials of each tastant in time order. With 6 trials the smallest sign-flip p is 1/64 and BH-FDR finds no fields, so on halves a field is every taste with one-sided p ≤ 0.05, uncorrected. The same rule is used for control halves, so stimulation and control are compared at equal trial counts.

Run `20261209T030453Z-w7-taste-mixture-replication` (`examples/taste_mixture_replication.py`).

**Worked example.** Tonic sessions, stimulation trials, late epoch: 488 responsive neurons, of which 58 have a field that is not an interval of the sucrose-share axis. If the four labels carried no order, the 8 sessions would average 103.5 such neurons; a total of 58 or fewer happens with probability 0.0089 over the 12⁸ equally likely relabellings (exact convolution, P4d).

| Split | Stimulation: V / E (p) | Control: V / E (p) |
|---|---|---|
| Phasic sessions, early | 88 / 128.0 (**0.031**) | 117 / 148.0 (0.20) |
| Tonic sessions, early | 56 / 84.0 (**0.038**) | 85 / 89.0 (0.43) |
| Phasic sessions, late | 161 / 199.5 (0.069) | 159 / 170.0 (0.34) |
| Tonic sessions, late | 58 / 103.5 (**0.0089**) | 128 / 117.5 (0.68) |
| First trial halves, early | 283 / 335.5 (0.075) | 287 / 331.0 (0.12) |
| Second trial halves, early | 260 / 303.5 (0.079) | 309 / 321.5 (0.40) |
| First trial halves, late | 335 / 397.0 (0.058) | 379 / 405.5 (0.29) |
| Second trial halves, late | 351 / 408.5 (0.086) | 383 / 377.0 (0.57) |

**Findings.**

- **The direction replicates everywhere; the strength does not.** In all 8 stimulation splits V is below its null mean, by 14–44%, with p between 0.009 and 0.086. In control trials V is closer to the mean (from 21% below to 9% above) and p ranges from 0.12 to 0.68.
- **Independent session sets agree.** Phasic and tonic sessions share no session and use different stimulation, and both show the effect in the early epoch (p = 0.031, 0.038) and the tonic sessions in the late epoch (0.0089). Each set alone is small (8 or 12 sessions, so p cannot go below 1/12 per session).
- **Halves are weaker.** On 6-trial halves no split reaches 0.05 (0.058–0.086), as expected with fewer trials and a looser field rule. The two halves of the same sessions agree with each other, so the effect is not confined to early or late trials of a session.
- **What this does and does not show.** The splits are not independent tests (halves and session types are cuts of the same 20 sessions), so they should not be combined into one p-value. The result is a consistent direction, not a decisive replication. A new dataset with mixtures and stimulation would decide it. Stimulation and control trials are interleaved in the same sessions, so a difference in field shape between them points to LC stimulation or to something else that differs between those trials (for example arousal after stimulation); this run cannot separate the two.

## Next

1. Separate the two candidate sources of the composite test's remaining false acceptances (theory note, open problem 5): re-score with stricter and looser truth codes, and estimate δ̂_j on held-out trials.
2. Model graded fields (monotone vs band) with dropout; look for a second dataset with taste mixtures and stimulation to test §9's direction (the internal splits agree but are weak).
3. A dependence-preserving test for the Boolean-rank profile (§3), as P4d does for orders; entry error rates for log-odds weights and τ (open problem 1).
