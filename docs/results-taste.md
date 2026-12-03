# Taste codes in gustatory cortex (DANDI 002009): first results

*Workstream W7, December 2026. Single-trial relations now use W1's calibrated test (`relation_tests`, method "thinned") and W2's dropout-aware containment test. **Still provisional:** the pooled p-values of sections 2–3 assume neurons are independent (see the theory note, open problem 2). Re-run with `examples/taste_dandi_002009.py`. Theory: [theory/taste-boolean-structure.md](theory/taste-boolean-structure.md).*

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

## Next

1. A containment test of the composite null κ̃ ≥ r (dropout-corrected), to remove the overlapping-but-not-nested false acceptances of the combined test (open problem for W1/W2).
2. Mixture and sucrose-concentration sessions: interval fields along a known 1-D stimulus (OP6/OP8).
3. A trial-permutation null that keeps the dependence between neurons for the pooled order and rank tests (theory note, open problem 2).
