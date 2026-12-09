# Project plan

*Updated 1 December 2026; W10 added 3 December 2026. The project now runs as parallel **workstreams**. Each pairs software with the mathematics behind it, and math results feed straight into the software and the taste analysis. Theorem and problem numbers refer to [`theory/statistical-canonical-form.md`](theory/statistical-canonical-form.md) (T1–T9) and the open problems in the [research update](theory/research-update-2026-12.md#3-open-problems-that-would-support-the-project) (OP1–OP10).*

## How the workstreams fit together

```
W1 Calibrated tests ──────────┬──> W6 CA1 predictions (final numbers)
  (OP1, OP10, T9)             ├──> W7 Taste: single-trial relations
W2 Dropout-aware containment ─┤
  (OP2, OP3, T3)              │
W3 Threshold sweep / persistence (OP5, T8) ──> W6, W7
W4 Certified obstructions (OP4, T4, P6–P7) ──> W5, W8
W5 Noisy interval codes on the track (OP6) ──> W6
W8 Embedding dimension, open field (OP7)
W9 Stability of homological invariants (OP9)   [pure math, lower priority]
W10 Perceptual map of a sense (OP13) <── W7 (taste fields, order), W5 (order recovery), W8 (complex)
    ──> W7 (re-reads its single-trial "false" relations); generalises to smell
W7 Taste: loader, taste fields, Boolean-matrix analysis (OP8) starts now;
   its single-trial relation tests switch to W1's calibrated test when W1 lands.
```

All of W1–W5 and W7–W9 can start now. W6 can start now with the current pipeline and re-runs its numbers as W1–W3 land.

## Rules for every workstream

The rules (deliverables, integration, visualization, ongoing work, threads) are in [`AGENTS.md`](../AGENTS.md#workstream-rules), the one place for standing rules. Each workstream edits only its own section below: its status line and checkboxes.

## Done

- [x] Pure-Python package: codes with counts, neural ideal, canonical form, RF relations (PR #1).
- [x] Noise handling: lap-restricted bins, 30%-of-peak activity, statistical canonical form (PR #1).
- [x] Place-cell validation on DANDI 000044 and simulations, with circular-shift null (PR #1).
- [x] Theory T1–T9, literature review 2022–2026, open-problem list (PRs #2–#3).
- [x] Docstring fixes for `scan_relations` and `detectable`; theory checks run in CI (PR #3).

## Visualization (all workstreams)

*Status: started 3 December 2026 with the topology of the CA1 track map ([results](results/track-topology.md), `neurocodes.topology`, `viz.plot_track_topology`). Standing item: each workstream adds its figures here as it produces results.*

- [x] **Place cells (W6): the picture of the track map.** For each CA1 run on DANDI 000044: measured fields with cover and dropout along the track; co-firing beyond chance as arcs; layout of the co-firing nerve; population manifold (Isomap); barcodes of the co-firing nerve (with shuffle threshold) and of the field nerve across thresholds (W3); position reconstructed from spikes alone vs the true track. Both directions pooled on the unfolded track (line or loop?).
- [ ] Place cells: the same on DANDI 001958 (W-track, laps pooled across a day): does the map show the maze's junction (a tree, not a line)?
- [ ] W1/W2: violation episodes and κ̃ along the track for a few relations (where on the track a relation is tested and fails).
- [ ] W3: threshold sweep as a picture: Type-1 and Type-2 relations as bars over θ, next to the bootstrap band.
- [ ] W4: certified obstructions drawn as links in the code complex, with the margin certificate.
- [ ] W5: recovered PQ-tree order of cells vs field order, and Helly-rejected triples on the track.
- [ ] W7 (taste): the "taste map": population manifold and co-firing nerve of single-trial taste responses, laid out the same way as the track map, with tastes as colours; barcodes vs shuffled trials. Compare with the four-point (disjoint) picture.
- [ ] W8: open-field population manifold (2-D sheet expected) and the witnesses for dimension 2 drawn in the arena.
- [ ] W9: Betti tables before/after a one-word change (small examples).
- [x] **Overlap pictures (Joe, 8 Dec 2026; like Figure 14 of Boucher's 2022 honors thesis).** Draw a small code as overlapping convex receptive fields, each region labelled with its codeword, in dimension 1, 2 and 3 (4 and up cannot be drawn). Two steps: `neurocodes.overlap.realize_code` searches for open convex sets in R^d whose code is the given code; `viz.plot_realization` draws them. Command `neurocodes overlap`. *Success:* the thesis's five-neuron code and simulated open-field codes come out with a realization whose code is checked to equal the target (exactly in 1-D and 2-D, on a dense sample in 3-D); every "impossible" answer carries a proof (local obstruction, Leray number above d, or the 1-D interval test) and never co-occurs with a found realization on all codes on 3 neurons. *Failure:* a "found" realization whose code differs from the target, or "no realization" reported as a proof when only the search failed. *Done 9 Dec 2026 ([results](results/overlap-pictures.md), user guide §7d):* thesis code `impossible` on a line (Rosen–Zhang), realized in the plane and as prisms in space; hollow tetrahedron impossible in the plane (Leray 3), realized in space; simulated open field realized in the plane from the true code and from spikes. Next: a report section for the most active cells of a recording; an exact 3-D check without prisms.

## W1. Calibrated relation tests (OP1, OP10, T9)

*Status: PRs #10 and #21 merged (calibrated tests, T10–P16); T10–P16 independently reviewed (4 and 8 December 2026); math stays open with the questions below.* Software and math. **Priority: highest; W6 and W7 depend on it.** Note: [`theory/calibration.md`](theory/calibration.md) (Theorems 10–16).

- [x] Episode-based and thinned-bin versions of the relation test; per-relation circular-shift p-values (`neurocodes.calibrated.relation_tests`; `relation_test=` option in `analyze_place_cells`).
- [x] Validity proved: thinning has level at most α for stationary m-dependent activity with the spacing fixed in advance (T11); circular shifts have level at most α for independent, rotation-invariant factor vectors (T12). Both confirmed with these wording fixes by the independent review of 4 December 2026. Power compared on a simulated track: thinned ≈ episodes ≫ shift (P13 explains why).
- [x] Report per relation: κ̂, p-value, violation episodes observed and expected, spacing and n_eff, fragility flag (κ̂ > r/2 or p > α/10).
- [x] Regression target: at 20-bin episodes the false-disjoint share is 0.000 for all three tests (bin-level Poisson: 0.242).
- [x] OP10 settled: the Poisson p-value with plug-in Ê is conservative for independent bins, all degrees, wherever the test can accept (T10).
- [x] Degree ≥ 3 (hand-off from W8): leave-one-out (facet) baseline, `baseline="facets"` by default, valid against "some factor is independent of the rest" (T14).
- [x] Exact conditional p-values for the thinned test (Fisher's exact test for pairs, a hypergeometric recursion for 3+ cells), now the default: much more power at the same validity (T15). Averaging leave-one-out p-values is invalid; the maximum stays (P16).
- [x] Independent proof reviews of P13, T14, T15, P16 (8 December 2026): all confirmed with wording fixes, applied in the note ([review record](../research/reviews/2026-12-08-w1-calibration-review.md)). Hoeffding's comparison (used in T10) checked against a secondary statement only.
- [x] Thinning without exact m-dependence and with a data-chosen spacing (9 December 2026): Theorem 17 bounds the level by α + (n−1)β(s) for β-mixing activity and covers a spacing chosen on a separate stretch of data. For Markov-type cells the default ρ₀ = 0.1 spacing is not covered (about 4× that spacing is); a stress test with hidden long memory found no level inflation of the default (numerical).
- [ ] Next: validity of the episode test under mixing; a junction bound for shifts of stationary (non-cyclic) processes; a proof for the default same-data spacing rule (or an estimable bound on β); combining the s residue classes of the thinned test; composite null κ ≥ r'; primary-source check of the cited steps (K1)–(K3).

## W2. Dropout-aware containment test (OP2, OP3, T3)

*Status: PRs #7, #16, #19, #26, #34, #48 merged; H6, D5, D6, D2p in review (8 Dec 2026, checkpoint `research/checkpoints/2026-12-08-w2-h6-paired.md`). Next: exact paired test with W1's calibration study; H5/H6 under mild asymmetry; triples under shared dropout.* Math and software.

- [x] Estimator of each cell's dropout δ̂_j from reference bins (field passes on laps, or trials); conditional on the other cell's laps when dropout is shared.
- [x] Corrected ratio κ̃ (Theorem D1): equals the fields' noise-free ratio, removes the barrier δ_j < r(1 − p_j); true containment gives κ̃ = ε_i/p_i.
- [x] Consistency (D2a) and sample size Θ((δ+Δ) log(1/α)/Δ²) with matching upper and lower bounds (D2), for two independent samples.
- [x] OP3: shared dropout helps the plain test iff lap gains are positively correlated (D3a); biases the marginal correction (D3b); the conditional correction is exact (D3c). Type-1 pairs unaffected (D4).
- [x] Simulations: Type-2 recall 0.01 → 1.00 at 30% lap dropout. CA1 (DANDI 000044, 10 runs): pairwise Type-2 recall 0.07 → 0.44, precision 0.47 against an 8% base rate.
- [x] Heterogeneous dropout δ_j(x): bias formula (H1), conservative `robust=True` mode (H2), and non-identifiability from per-cell summaries (H3). CA1 dropout is about half skipped laps, half within-lap (zones 0.2–0.55). Robust mode: precision 0.47 → 0.57, recall 0.44 → 0.26.
- [x] Conjecture H4 (interval fields + unimodal reliability) refuted by an asymmetric counterexample.
- [x] Conjecture H4′ proved (Theorem H5): edge dropout makes containment identifiable for symmetric unimodal reliability on interval fields; `robust="edge"`. On CA1 it keeps recall (0.43) but lowers precision (0.39), so it is not the default.
- [x] Per-cell symmetry test (`profile_asymmetry`, best mirror axis) and `robust="auto"` (edge only where symmetric and a_i ≤ a_j/2). Few CA1 pairs qualify, so auto ≈ min (recall 0.28, precision 0.58); no consistent skew against running direction (note 7.6).
- [x] Edge correction past a_i ≤ a_j/2: Theorem H6 (a_j/2 < a_i ≤ a_j; note 8.1). The H5 separation does not extend and the old field-mean fallback was unsound there. On CA1 edge mode recall 0.33, auto ≈ min (0.27 vs 0.26): no recall gain.
- [x] Exact lap-paired tests (Theorem D6: Fisher, zone-stratified, Berger–Boos certification; `paired_exact_test`) and the paired sample size (Prop. D2p: rate set by within-lap dropout η_j). CA1 exact certified recall 0.23 at precision 0.55 (bootstrap-certified min: 0.03).
- [x] Conditional correction for |τ| ≥ 2 under shared dropout (Theorem D5, back-substitution, `union_violation_share`); the conditional product formula is biased where fields of τ overlap.
- [ ] Triples under shared dropout in the disjointness direction (D4 for overlapping pairs).
- [x] Hand to W7 (taste) and W6 (CA1): both re-ran with W2's test (W6 item 'Re-run with W1's calibrated test and W2's containment test'; W7 `containment_recovery`). New hand-off: `paired_exact_test(..., share=b)` is the composite-null (κ̃ ≥ r) test in W7's next action.
- [ ] Calibrate the exact paired test against W1's study; H5/H6 under mild asymmetry and in 2-D.

## W3. Threshold sweep and persistent canonical form (OP5, T8)

*Status: rounds 1–8 merged (PRs #6, #13, #20, #24, #30, #38, #41, #47, #87); round 9 (speed-aware passes) in review (9 Dec 2026); open: C3‴ (non-parametric version, mixture consistency, CA1 run).* Software and math. Note: [theory/persistent-canonical-form.md](theory/persistent-canonical-form.md).

- [x] Critical threshold θ*_σ for each Type-1 relation, from rate maps (`threshold_sweep`, exact) and from spike data (`spike_threshold_sweep`, `multiscale_spike_sweep`, test-based); exact threshold intervals for Type-2 relations.
- [x] Persistence diagram of the Type-1 filtration (`type1_persistence`), bottleneck distance, and its stability check (CI).
- [x] OP5 first round: persistent canonical form defined via the canonical margin c_f(θ); stability theorem (sup-norm ε moves every margin by ≤ ε); time scale = spatial widening of fields (spike code at 30% with 0.2 s smoothing ≈ rate-map code at about 9%); from spikes the plug-in max is inconsistent and the test-based sweep estimates a mass-weighted θ*_σ(m); with position, rate maps estimate everything with margin above ε_T.
- [x] C1: Type-2 relations from spikes across thresholds (`containment_sweep` runs W2's dropout-corrected test at each threshold; Proposition 8: accepted where the rate maps' containment has margin u, whatever the dropout, rejected where violations have mass above m_θ; plain ratio stays ≥ δ_j/(1 − p_j)). Round 5 (Proposition 8′) extends this to dropout shared across cells, using the conditional dropout estimate.
- [x] C2: mass-weighted margin for all relations (`mass_canonical_margin`, Proposition 7: stable in the tuning curves and in the occupancy); lap-bootstrap band for rate maps (`bootstrap_band`, 90% coverage in simulation, width 0.14 at 40 laps) with certified relations.
- [x] B1: lap bootstrap proved asymptotically exact when each cell's rate map has a single peak bin (Theorem 9a); tied peaks break it (coverage 0.77 at nominal 0.90), so `bootstrap_band(method="relative")` gives a tie-robust conservative band (Theorem 9b). Use the relative band for cells with two fields of similar height.
- [x] C3 (round 6): the threshold × time-scale family is a bifiltration only for Gaussian-like fields (Proposition 10), so the summary is the per-scale Type-1 profiles and their vineyard (`scale_profile`), stable in the scale (Theorem 11). For Gaussian fields a change of scale is a per-cell shift in log(−log θ), with the crossing time τᵢ estimable from spike times alone (`pass_time_scales`, `scale_exponents`, `rescale_values`; Proposition 12).
- [x] C3, round 7: the test-based onsets cannot be made scale-free; their large-sample limit depends on s through spike noise, and calibration does not change the limit (Proposition 14). Instead, the Gaussian pass model estimates θ*_σ and containment thresholds from spike times alone, with no time scale (`gaussian_pass_model`; Proposition 13; bias ≤ 0.02, sd ≤ 0.04 at 40 laps).
- [x] Robust τ and pass centres for real data with stray spikes (`robust=True`; Section 12.1; W6's CA1 bias +0.34 came from the plain τ).
- [x] C3′, round 8 (Section 13): Gaussian-plus-background mixture fit by EM (`pass_mixture_fit`, `gaussian_pass_model(..., robust="mixture")`; θ* bias ≤ 0.08 up to 2 Hz background, trimming 0.56); cells with two fields per pass (`max_fields=2`, BIC; Lemma 15: θ*_σ = max_t min_i f_i(t)); spike-only model check (`pass_model_check`, PIT and skewness with a parametric bootstrap; false flags about 0.06 at α = 0.05, skewed fields flagged at 100 laps).
- [x] C3″ (part), round 9 (Section 14): speed-aware passes (`rescale_passes`, `rescale=True`; Proposition 16: exact for complete passes). At 0.2–0.6 m/s the worst θ* bias fell from 0.22 to 0.03 and the model check's false flags from 0.36 to 0.
- [ ] C3‴: a non-parametric (deconvolution) version of the onset limit (Proposition 14); consistency of the mixture fit with per-pass centres; run the mixture fit and check (with `rescale=True`) on CA1 with W6.
- **Outputs for other workstreams.** W6: compare spike relations with rate maps smoothed at the matching spatial width v·s, or put spike-scale maps on the rate-map scale with `rescale_values(values, scale_exponents(pass_time_scales(spikes, laps), s))`, or compare sweeps; report each relation's margin and whether it clears the lap-bootstrap band. W7 (trials play the role of laps): use `spike_threshold_sweep` across thresholds instead of one fixed threshold, and report relations with their threshold intervals.

## W4. Certified convexity obstructions (OP4, T4, Propositions 6–7)

*Status: rounds 1–6 merged (PRs #5, #11, #18, #28, #32, #37); review fixes merged (PR #72); round 7 (Proposition J′, pruning with data-chosen words) in review. Open with the next questions in [`theory/margin-certificates.md`](theory/margin-certificates.md), Section 9.* Software and math.

- [x] Denoised code V(SCF) and local-obstruction check via mandatory codewords (links in the code's simplicial complex): `denoised_code`, `local_obstructions`.
- [x] For each obstruction, the κ̂ of the relation that removed the mandatory word (flagged fragile when κ̂ > r/2), and a margin certificate: `certify_obstruction`, `convexity_report`.
- [x] OP4: a confidence lower bound for the margin γ is impossible (Proposition A); replaced by a certificate "real unless the true code has an atom ≤ m̄" with noise-aware bounds (Theorem D) and a refutation test that catches Proposition 7 (Proposition E).
- [x] Re-check of the proofs (round 2): certificates must be computed on bins not used to select the obstruction; `split_bins` and `convexity_report(..., holdout=)` added (Section 4.1).
- [x] Sharper refutation under dropout (Proposition C(e)).
- [x] Estimated noise rates from inside/outside-field bins (Proposition F, `noise_rate_bounds`; uses W2's reference-bin idea).
- [x] Resolution m₀ (`resolution_mass`, `resolution_length`) and power / sample size with a noise floor (Proposition G, `required_bins`).
- [x] Family-wise control across obstructions (Proposition H, default in `convexity_report`).
- [x] Rate bounds with activity-picked reference bins: valid by cross-fitting (Proposition F′, `cross_fitted_reference`); same-data marking biases dropout down by about 25% in check M9.
- [x] W1's calibration: relations from `relation_tests(method="thinned")`, per-cell episode lengths from `autocorrelation_times` on the selection half (Proposition I); `certify_convexity` runs the whole chain.
- [x] Spurious co-firing words in the observed-only denoised code: `supported_words` keeps only words whose atom has a positive noise-corrected lower bound (Proposition J, Section 4.5); on by default in `certify_convexity`, using the selection part only, so certificates stay valid. Check M11.
- [x] Usable on whole CA1 sessions: no vertex limit for links, oversized links reported as "undetermined", and a per-certificate estimated noise floor (`noise_floor`, `certifiable`) that says when more data cannot help (margin note, Section 5). On CA1 at 50 ms bins it is above useful resolutions (W6, PR #35).
- [ ] Independent (human) review of the margin note's proofs. A fresh-AI review was done on 4 December 2026 and its fixes applied (Theorem D's "not convex" is about the abstract code; Proposition J proved for a candidate list fixed in advance, gap for the software's data-chosen list; §5 floor formula corrected, check M12; CA1 per-star floors recomputed, run `20261204T160659Z-w4-ca1-noise-floor-noprune`). Still open: a review by a person. **Outputs to:** W8 (denoised code for open-field data).
- [x] Proposition J for a data-chosen list (round 7, 8 December 2026): Proposition J′ gives every word a bound at a level fixed in advance by its size (α·ω_s/C(n,s)), so testing the observed words is covered; neighbours at distance 2 come free and double the share of true words kept at δ = 0.1 (check M13: 0.81 vs 0.42 for the round-5 rule). Now the default of `supported_words` and `certify_convexity`; the round-5 rule stays as `family="observed"`, unproved. Independent AI review: confirmed with wording fixes ([record](../research/reviews/2026-12-08-w4-prop-jprime-review.md)).
- [ ] Pruning power at high dropout: at δ = 0.3 no true word with atom ≥ 0.5% survives (the far term η₃ swamps it), so on CA1 (δ ≈ 0.7) pruning stays vacuous. Next: an upper bound on the far mass from the near words' lower bounds, or distance 3.

## W5. Noisy interval codes on the track (OP6)

*Status: first results in PRs #9 and #17, two-field cells added 7 December ([note](theory/interval-codes.md), [CA1 results](results/interval-codes.md)); stays open.* Math and software.

- [x] Exact 1-D convexity test (consecutive-ones / PQ-tree, Rosen–Zhang 2017) for codes: `neurocodes.interval` (line, open intervals on ℝ, and circle via Tucker's reduction), checked against brute force.
- [x] OP6: fewest deletions is NP-hard (Known); fewest flips along a fixed order is exact by maximum subarray (P3); plug-in consistency with an explicit bound (T5); the interval threshold θ̂ (P6–P7); consistency of the interval fit along the true order, with a likelihood version for dropout > ½ (T9). Checks in `docs/theory/interval_checks.py` (CI).
- [x] Applied to DANDI 000044: the measured fields' code is not an interval code in 7 of 10 runs (split fields); with ≥ 15 cells the spike code alone recovers the cells' track order (|ρ| 0.51–0.89 vs null ≈ 0.2, p = 0.01); fails in Gatsby, where cells firing at both track ends glue the ends.
- [x] Helly-type test (Lemma 11, Theorem H): level α under any dropout < 1, consistent; no false rejections on simulated tracks; on CA1 122 triples rejected in Achilles at block 1 (enriched 2–3× for non-1-D measured fields), none at block 5. With W1's thinning (`helly_test_thinned`) none survive: pairs co-fire in only 5–20 episodes, below the ~15–20 needed; needs pooled sessions (W6).
- [x] Cells with more than one field ("at most k intervals per cell", note §3c): recognising such codes is NP-complete for k ≥ 2 (Known, Goldberg et al. 1995); along a fixed order the fewest-flip and likelihood fits are exact by an O(mk) recursion (P12) and consistent along the true order for every k ≥ the true number of fields (T13). On CA1 (DANDI 000044, 182 place cells, held-out laps): 15 cells have two fields that reproduce across laps; 44 of the 54 split map fields are not supported as two fields; 39 cells have no field stable between even and odd laps. Controls: 48/48 single-field and 22/24 merged two-field simulated cells classified right.
- [x] Order recovery with two-field cells, four methods on CA1 (run 20261209T030426Z-w5-order-methods): gain-pruning, circular cut, spectral seriation, one-field cells only. None beats random cell subsets of the same size (best: Gatsby "in" one-field cells 0.74 vs subsets 0.39, p = 0.07); the 5–55 cells per run cannot rank methods. Gatsby's failure is not explained by glued ends (circular 0.01 / 0.16).
- [ ] Next: consistency of the two-step estimator under dropout > ½; order recovery with two-field cells in simulation with known truth, then on pooled sessions of the same cells (DANDI 001958); Conjecture 10 (NP-hardness of fewest flips). For W7: consecutive-ones order of tastes with trials.

## W6. Test the theory's predictions on CA1 (T3, T9)

*Status: re-runs with W1 and W2 and the threshold-free comparison done (PRs #14, #22, #29; [results](results/ca1-predictions.md)); laps of the same cells pooled across a day on DANDI 001958, and W4's certificates tried on CA1 (PR for 3 December); per-cell certified bands and the episode extrapolation (8 December). Next: a per-relation band; certificates at the level of field passes (with W4); the boundary-layer theory item.* Data analysis.

- [x] Pool laps across sessions on the same track. Cells cannot be matched across sessions in DANDI 000044, so laps are subsampled within sessions and relations are pooled across the four 1.6 m sessions. Result: Type-1 recall rises with laps (0.31 → 0.46; ceiling 0.63) and Type-2 does not (0.17 flat; ceiling 0.22). Prediction confirmed.
- [x] Estimate ε_i and δ_i per cell from the measured fields; compare predicted κ with observed κ̂ for every true relation (`neurocodes.predictions`). The Type-2 barrier separates recoverable containments (strict recall 0.36) from the rest (0.05). The bit-flip model overstates Type-1 noise, because false positives sit at field edges. Independence given position matches the pooled ratios.
- [x] Strict recall (implied by *true* inferred relations only) added. About half of the lenient recall came through spurious divisors.
- [x] Re-run with W1's calibrated test and W2's containment test. Calibrated Type-1 recall falls to 0.04 (strict 0.03; 115 relations, precision 0.89) and still rises with laps; these sessions are short of violation episodes. With W2's test, pairwise containment recall rises with laps (0.13 → 0.45, precision 0.47), so the dropout barrier is removed, as Theorem D1 predicts. Robust mode: 0.05 → 0.27, precision 0.58.
- [x] Re-run with W1's exact conditional p-values (PR #21): 227 relations, precision 0.88, strict Type-1 recall 0.04 (still rising with laps); plain Type-2 unchanged (barrier), W2 numbers unchanged.
- [x] Re-run the plug-in extrapolation with the calibrated test's effective sample size (episodes, not bins). With E/m (m = autocorrelation spacing, median 13 bins) the plug-in rule predicts calibrated Type-1 recall 0.036 at full data against 0.044 observed (strict); the bin rule said 0.28. Predicted 0.15 at 4× and 0.31 at 16× the laps (`examples/ca1_episode_extrapolation.py`, 8 Dec 2026).
- [x] Comparison across thresholds with W3's sweep (`threshold_free_comparison`, `examples/ca1_threshold_free.py`): map θ* ranks spike disjointness (AUC 0.86), map containment persistence ranks W2 acceptances (AUC 0.84), and 79% of W2 containments hold at some map threshold (base rate 26%). The lap-bootstrap band is 0.5–1.0 on CA1, so nothing is certified yet.
- [x] Pool laps of the *same* cells across run epochs (DANDI 001958, open CC-BY; shared loader `neurocodes.data.trajectories` for W5 and W8). Over 4 rats × 4 routes (636 cells), calibrated strict Type-1 recall rises tenfold with traversals, 0.012 → 0.119 (26–47 → 102–189 laps), in all 16 runs; plain Type-2 flat at 0.10; W2 recall 0.29 → 0.36 (precision 0.4). Epochs differ in visual condition (caveat).
- [x] W4's `certify_convexity` on 000044 (local stars around the 51 two-field cells, plus controls): all 87 obstructions inconclusive (m̄ = 1, γ_L = 0). Per-bin dropout bounds 0.4–0.9 make the Proposition C bounds vacuous; whole sessions exceed the link-size limits. Field-pass certificates might help for reliable cells only (pass dropout median 0.43). Re-run with W4's round 6 (PR #32): with pruning on, the data support no word at all (only the empty word is kept), so no obstruction remains; a code with small δ and ε is needed first.
- [x] Maps at the spike time scale (W3, PR #38: `threshold_free_comparison(scale_correction=True)`): CA1 field crossings take τ ≈ 0.9 s ≫ 0.2 s smoothing, so the correction is small (exponents 0.89–0.98) and changes the comparison by less than 0.01 AUC; the spike–map threshold gap is not from time smoothing. **Corrected:** that τ (within-lap SD) is inflated ~3× by out-of-field spikes; with a robust τ (IQR) the correction is large (1/κ 0.42–0.80) and makes agreement worse (Gaussian tails don't fit).
- [x] W3's Gaussian pass model (PR #41, `examples/ca1_pass_model.py`): with a robust τ, θ* from spike timing alone matches map θ* for single-field pairs without bias (`robust=True`, PR #47: mean −0.03 / +0.00, median error 0.14 / 0.11 on 000044 / 001958); the SD-based τ biases it by +0.34 / +0.52.
- [x] Certified intervals with W3's relative band (PR #24): the global relative band certifies nothing on either dataset (0.6–3.2). A per-cell band, simultaneous over cells (`cell_bands`, coverage 1.00 at nominal 0.90 in simulation), certifies 201 disjoint pairs and 3 containments on DANDI 001958 (102–189 laps) and none on 000044 (31–76 laps); the calibrated spike test accepts 80% of the certified pairs (`examples/ca1_certified_bands.py`, 8 Dec 2026).
- [ ] Next for certificates: a band valid per relation with a multiplicity correction (narrower than simultaneous over all cells); precision against certified truth needs relations certified *out*, which the current three-way rule almost never gives. The hybrid band (normalised error for single-peak cells) certifies 2,898 pairs on 001958 but its coverage is only checked numerically (0.89 at 150 laps, 0.79 at 40).
- [ ] Theory follow-up: a version of Theorem 3(a) with ε_i measured on U_j (boundary layer), and an interval for the small "shared variability helps containment" effect (OP3).

## W7. Taste (DANDI 002009) and Boolean-matrix structure (OP8)

*Status: first results in (provisional); math ongoing.* Data analysis and math. See [surveys/taste.md](surveys/taste.md), [results/taste.md](results/taste.md), [theory/taste-boolean-structure.md](theory/taste-boolean-structure.md).

- [x] Loader for trial-aligned calcium activity and tastant labels (`neurocodes.data.taste`); all 26 palatability sessions analysed.
- [x] Taste fields from trial-averaged responses (exact sign-flip test, BH-FDR); the truth code and its relations read off M (P1).
- [x] Neurons × tastes matrices by epoch (nominal and calcium-shifted) and by LC stimulation; OP8: interval orders with exact and best-order nulls (P3–P4, P6), Boolean rank, rank profile and statistical rank (P5, P7). Finding: a strong order NaCl–sucrose–citric–quinine (not the palatability order); rank-2 split {sucrose} vs the rest in the late epoch.
- [x] Single-trial codes and relation recovery (provisional, plain Poisson test).
- [x] W2's dropout-aware containment test (merged) on taste, with cross-fitted reference fields (`containment_recovery`): Type-2 recovery ~50× the plain test at the same precision (84%).
- [x] Single-trial tests switched to W1's calibrated test (thinned, spacing 1: one row per trial). With exact conditional p-values (#21): Type-2 recovery ~30× the Poisson test (1,483 vs 52) at 88% precision; comparable to W2's cross-fitted test.
- [x] W3 threshold sweep on trial responses (`response_threshold_sweep`, via `containment_sweep`) and the combined W1 + W2 test (`exact_corrected_containments`, P8). Persistent relations are the most precise (W2: 1,282 containments at 91%). Next: a test of the composite null κ̃ ≥ r.
- [x] Composite null κ̃ ≥ r (P9, `composite_containments`): valid in simulation, but only slightly more precise than the combined test (persistent 87% vs 79%), 4–9× less recall (results-taste §7).
- [x] Dependence-preserving column-permutation order tests (P4d–e). The palatability order no longer beats chance (p = 0.18); the best common order NaCl–sucrose–citric–quinine still does, late epoch (p = 0.001) (results-taste §8).
- [x] Sucrose-concentration (16) and mixture (20) sessions: concentration fields are not intervals beyond chance; mixture fields are, in stimulation trials only (column-permutation p = 0.004–0.005; provisional) (results-taste §8).
- [x] Mixture-axis replication (results/taste §9): same direction in all 8 pre-set stimulation splits (p 0.009–0.086), none in control (0.12–0.68); phasic and tonic sessions both p < 0.04 early. Consistent but not decisive.
- [ ] OP8 next: why the composite test keeps ~20% false acceptances (truth code vs δ̂; theory note open problem 5); a second dataset for the mixture/stimulation direction; dependence-preserving test for the rank profile; entry error rates for log-odds weights and τ.

## W8. Embedding dimension from noisy codes (OP7)

*Status: first results in (PR #15, 2 Dec 2026); open with the next questions below.* Math and data analysis. Note: [theory/embedding-dimension.md](theory/embedding-dimension.md); results: [results/embedding-dimension.md](results/embedding-dimension.md).

- [x] Estimator of the co-activity complex with a facet baseline ν̂ (`neurocodes.dimension`); consistency under M1 (Theorem E1) and conditions for recovering the true complex (Theorem E2). Witness-based bounds (empty simplices, chordless cycles, octahedra) with held-out confirmation.
- [x] Thresholding can inflate the bound (Proposition E4: four intervals give a chordless cycle at r = 0.5); the whole-complex Leray number is too fragile to report.
- [x] Open-field place cells, DANDI 000552: dimension 2 in all 3 sessions with ≥ 37 single-field cells with Poisson held-out tests; linear tracks 1 (same cells). Same-bin bounds overshoot to 3.
- [x] Calibrated held-out confirmation (W1's thinned and shift tests, PR #27): valid, but confirms only 1 on these data.
- [x] Whole-session cross-fitted confirmation with pooling across recordings (`session_evidence`, `fisher_combine`): e15-13f1 220119 confirms 2 alone (p = 0.012, corrected over 20 witnesses); pooled over 5 open-field recordings p = 0.06 (min-p × n) or 0.31 (Fisher); tracks p = 1. Faces use a block bootstrap (asymptotic); with finite-sample KL face bounds nothing is confirmed.
- [x] A finite-sample face test tighter than KL bounds: betting e-value on a lag-paired statistic (Proposition E6, `face_test="evalue"`). Best 220119 witness p = 0.023 (KL: 1), but 0.45 after correction; nothing confirmed at a finite-sample level. Its lag assumption is shaky on place cells (lagged co-activity ratio 0.39–2.49).
- [ ] More open-field recordings to pool (finite-sample evidence needs more data, not a better face test); a lag-robust version of E6 (e.g. lag chosen on the search half, or a bound on the lagged ratio).
- [ ] E5: can the thresholded complex of planar convex sets have Leray number 3? Construct or rule out.
- [ ] Calibrated search step (W1's leave-one-out p-value in place of the averaged ratio).
- [ ] A spikes-only test for multi-field cells (they create false cycles); then drop the position-based single-field filter.
- [x] W1 uses a leave-one-out facet baseline for degree ≥ 3 (its Theorem 14), consistent with Remark E3.
- [ ] Compare the estimated complex with W4's denoised-code complex; use W4's certificates for witnesses that are local obstructions.

## W9. Stability of homological invariants of polarized neural ideals (OP9)

*Status: first result in [`theory/polarized-stability.md`](theory/polarized-stability.md); polar-complex bound and restricted Betti tables added 8 Dec 2026. Open, next questions listed.* Pure math, lower priority.

- [x] Are regularity and projective dimension of the polarized neural ideal (Kara–Lew 2026) stable under adding rare words and removing small atoms? **No.** One word can move reg by n − 1 and pdim by n − 2 (proved families, including a large nondegenerate code and a distance-1 word); about half of one-word changes at n = 4 and 73% of noise words added to n = 5 interval codes change them. Multigraded Betti numbers are stable away from the flipped neurons' variables (proved). Computations: exhaustive n = 3, 4, search at n = 5.
- [x] Pipeline rule: compute homological invariants only on the denoised code after the T4 margin check (no code change needed today).
- [ ] Prove or refute the conjecture |Δreg| ≤ n − 1, |Δpdim| ≤ n − 2 for one-word changes. *Progress 8 Dec 2026 (note §6, S7): for the polar complex, one added word raises reg(P(J_C) + ⟨x_i y_i⟩) by at most 1 (proved); it can lower it by 2 (n = 4). The open step is the passage from P + B to P.*
- [x] Define a "restricted Betti table" over well-certified multidegrees and test it on CA1 and taste codes. *Done 8 Dec 2026 (note §7, R1–R5; [results/restricted-betti.md](results/restricted-betti.md)): exact on certified multidegrees for the code at resolution m0 (0 errors in simulation); on CA1 (bin level, median dropout 0.70) and taste (48 control trials) it certifies no nonzero Betti number.*
- [ ] Is reg I_Γ(C) two-sidedly stable up to a constant? (candidate noise-robust homological summary)
- [ ] Restricted Betti tables on better-sampled codes: lap- or episode-level CA1 codes, pooled sessions, or a larger taste dataset.

## W10. The perceptual map of a sense: taste as a space, not only channels (OP13)

*Status: theory note and checks in (3 Dec 2026); B run 4 Dec 2026 (predicted negative sign not seen); A and B2 run 8 Dec 2026 (no support for the map reading either way; the gain explains B's positive sign but no negative sign appears).* Math and data analysis. Note: [theory/perceptual-space.md](theory/perceptual-space.md). Adds to W7; W7's channel analysis (interval order, Boolean rank) stays. Idea (Joe): as place cells tile one mental map of the track, taste cells may tile one continuous "taste map", so overlapping firing can mean a region *between* tastes, not two independent tastes at once. The dimension of a sense is then the dimension of that map, not the number of independent channels.

- [x] Three meanings of "dimension of a sense" (channel count, map dimension, population-state dimension) and the map / labelled-line models.
- [x] S1: four landmarks show map dimension 1 or 2 only (1 iff W7's interval order); higher dimension needs mixtures or trial-to-trial variability.
- [x] S2: convex fields have no "holes" along a mixture or concentration series; up-set versus bounded-interval fields for concentration.
- [x] S3–S5: under a jitter model, noise-correlation signs are signs of inner products of field-boundary normals (angles of the map); k pairwise negative neurons force dimension ≥ k − 1; a shared gain cannot create negatives; labelled lines never give negatives.
- [x] S6: simulated level and power of the pre-specified betweenness test (pooled power 0.92 over 10 sessions in the simulation's noise model). S7: a hollow-sphere map cannot have quality fields covering all four tastes.
- [x] **A. Known axes (mixture, 20 sessions; sucrose concentration, 16 sessions).** Interval test along the known order (W7 P4b, exact), order ranks, interior-only fields, graded peak/dip test with label-shuffle null, mouse-level bootstrap. *Done 8 Dec 2026, [results/perceptual-axis.md](results/perceptual-axis.md): fewer holes than random sets (pooled, all trials) but 13–21% of responsive neurons have one; the delivered order ranks 2nd of 12 in both series; interior-tuned fields not above chance; peaks/dips confined to 1–3 sessions (numerical). Overlaps W7 results-taste §8, with which it agrees where the pipelines coincide.*
- [x] **A2. Holes beyond detection noise.** Held-out halves: holes found on half the trials, tested on the other half. *Done 9 Dec 2026, [results/perceptual-holdout-holes.md](results/perceptual-holdout-holes.md): gap fill fraction sucrose 0.720 (mouse-level 0.568, 0.903), mostly missed detections; mixture 0.605 (0.342, 0.857), undecided; two-stimulus gap fields fill least (numerical).*
- [ ] **A3. Graded fields.** Held-out unimodality test of response profiles along each axis (graded S2); list two-stimulus gap fields stable on both halves (mixture).
- [x] **B. Betweenness by noise correlations (26 palatability sessions).** Groups fixed by responses to the other tastes; on sucrose trials {NaCl, sucrose} versus {sucrose, citric} cells (predicted negative), likewise around citric acid; controls: taste-specificity (drift), LC stimulation versus control trials, light-only mice. *Done 4 Dec 2026, [results/perceptual-betweenness.md](results/perceptual-betweenness.md): cross-camp correlation positive in every variant, no taste-specific negative component, power ≈ 1 at the S6 effect size (numerical).*
- [x] **B2. Gain-corrected betweenness test** (remove a per-trial shared factor without creating negatives; theory addition to S5), mouse-level bootstrap. *Done 8 Dec 2026: S5b in the note (partial covariance given a disjoint pool cannot make labelled-line pairs negative; checks pass); [results/perceptual-gain-corrected.md](results/perceptual-gain-corrected.md): corrected cross-camp mean +0.0020 (mouse-level −0.0161, 0.0275), no sucrose-specific component (numerical).*
- [ ] **B3. NaCl-trial negatives.** Both camp pairs are negative on NaCl trials after correction (not pre-registered); find which map/order predicts this and test it on held-out data.
- [ ] **C. Re-read W7.** Are W7's false single-trial Type-1 calls enriched for pairs whose fields leave a shared taste in opposite directions of the order NaCl–sucrose–citric–quinine?
- [ ] **D. Dimension witnesses.** Negative k-cliques with held-out confirmation (needs open problem 2 of the note); balanced sign graph test for a 1-D map at each taste.
- [ ] **E. Map without labels.** W8's co-activity complex on single-trial words and within-trial time bins; clique-topology Betti curves; compare with simulated labelled-line sessions. Hollow (sphere-like) versus solid (ball-like) map.
- [ ] **F. Pictures.** A drawing of the inferred taste map for each session type (landmarks, mixture path, sign graph of noise correlations), to sit next to the place-cell track pictures.
- [ ] **G. Other senses.** Same recipe on smell (DANDI 000785, 000167).
- [ ] Math next: identifiability of the map from codes plus noise signs; finite-sample negative-clique test; calcium smoothing; whether W2's dropout correction stays unbiased when misses are shared jitter (note, Section 9).

## TOOL. One-command report tool

*Status: report tool (PR #62) and packaging (PR #67) merged; release v0.2.0 (4 Dec 2026); loop counts with confidence (7 Dec 2026, PR open).* Software. Goal (Joe): other labs can run the pipeline on a DANDI-style dataset with one command and get a report with the map shape, dimension estimates, uncertainty and figures, with options for what to run and what to output. Guide: [tool/user-guide.md](tool/user-guide.md). Code: `neurocodes.report`, `neurocodes.cli`. The tool calls existing methods with the package defaults and adds no statistic; the one pending default (`relation_test`, Q-1 in `research/DECISIONS.md`) is an option.

- [x] `neurocodes report`: sources (DANDI, NWB file, simulation), sections `map`, `relations`, `dimension`, report folder with plain-language summary, technical details, uncertainty table, figures, options and software versions; saved `config.json` repeats a run.
- [x] User guide with a worked example on DANDI 000044 (committed report in `docs/tool/example-report/`).
- [x] Installable package for other labs (4 Dec 2026, Joe's rule: an importable package with the command as a thin layer): one version source, extras `data`/`viz`/`report`/`all`/`dev`, an sdist without research files, a documented public API ([tool/api.md](tool/api.md), reference generated from docstrings), [documentation home](tool/README.md), [changelog and versioning policy](tool/CHANGELOG.md), `check_install.py`, and a CI job that installs the built package outside the checkout (Linux and Windows).
- [x] Release `v0.2.0` (Joe, 4 Dec 2026: tag releases to keep things organized).
- [ ] PyPI: Joe wants it there once the package is complete, not before.
- [x] Second source (done by DATA/TOOL, 4–5 Dec 2026): head-direction ring report (DANDI 000939, 000056; user guide §7a) and open-field torus report (Figshare 16764508, `simulated-torus`; §7b).
- [x] Loop counts with confidence, both options of T4 (`docs/theory/barcode-band.md`) side by side (Joe, 7 Dec 2026: show both until their mathematics is better understood): exact KL box (independent bins) and lap/block bootstrap, certified and possible counts and matched bars, for the ratio filtration of groups ≤ 3 cells; track maps and ring report; figure, table, summary sentence, all labelled provisional (`neurocodes.report.bands`, guide §7c, checked against `barcode_band_checks.py`).
- [x] Bands for the map figure's own barcode (lap-conditioned lift, flag complex; note Section 10, MATH PR 94), both options, with the two conditions of Theorem B4-F labelled (8 Dec 2026).
- [ ] Bands for the open-field report; a loop test that keeps the track's structure.
- [ ] Sources and sections for other senses (taste trials instead of laps, W7/W10) once those results are settled; non-sensory tasks last.
- [ ] A single-file HTML rendering of the report, and a progress bar for long runs.


## MATH. Math track: embeddability, topology and persistence under noise

*Status: framing, T1, P3, T2 and T4 are tracked in [theory/embeddability-framing.md](theory/embeddability-framing.md) and the MATH row of `research/STATE.md`; items below were added here from 8 December 2026.*

- [x] Persistent varieties (Joe's question 2, 8 Dec 2026): literature review, definitions, Propositions 1–3, 7, 8 and Theorem 5, worked example, `neurocodes.varieties`, figure ([note](theory/persistent-varieties.md), checks V1–V8).
- [ ] Independent review of the persistent-varieties proofs (separate thread).
- [ ] Persistent variety on data: CA1 rate maps with W3's lap band (with W6), head-direction rings (with DATA); certified components and dimension.
- [ ] Open problem 14 (a)–(c) of the research update: zigzag/sheaf structure and whole-barcode stability, a spike-only version, the ball dimension bound.

### Time-persistent homology, relations and varieties (Joe, 8 Dec 2026)

*Status: theory note [`theory/time-persistence.md`](theory/time-persistence.md) (definitions D1–D7, Z1–Z3, B1–B2, S1–S3, V3, D1), checks `time_persistence_checks.py`, module `neurocodes.timepersist`, CA1 results [`results/time-persistence.md`](results/time-persistence.md) (8 Dec 2026). Unreviewed.*

- [x] Definitions: time zigzag at a fixed threshold, learning (cumulative) filtration, time × threshold object, time-persistent relations, codewords and varieties; zigzag barcode algorithm (generalised rank + Möbius inversion).
- [x] Stability: sandwich theorem S2 (full-length bars for features with margin), instability of the fixed-threshold zigzag S3; pooling creates variety components (V3).
- [x] Lap-permutation drift tests on DANDI 000044 (10 session-directions), with controls (first laps removed; permutations within lap-duration strata).
- [ ] Independent review of Z2, Z3, B1, B2, S2, S3, V3 (another thread).
- [ ] Component time bars of the persistent variety with `neurocodes.varieties` (PR #100, merged) (per-window component margins with a per-window band).
- [ ] A stable time barcode (zigzag of ε-thickened per-window persistent images) and a converse to S2 under drift (note §9).
- [ ] Separate learning from speed and recording drift (stratified or covariate-adjusted drift test); apply to DANDI 001958 (pooled epochs) and other lap data.
