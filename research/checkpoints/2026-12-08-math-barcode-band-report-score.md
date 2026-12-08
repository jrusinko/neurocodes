# MATH: T4 §10, the barcode band for the report's lap-conditioned lift (2026-12-08)

- **Thread / PR:** [Math] Build barcode confidence band; branch `claude/project-thread-b92xc8` (see the PR)
- **Commit at checkpoint:** based on `3ff95c0` (main); see the PR for the commit
- **Goal of this session:** Joe (7 Dec) decided the report shows both bands (exact and lap bootstrap); (8 Dec) asked to extend the proofs to the score the report actually draws (`neurocodes.topology.lap_lift` + `nerve_persistence`, flag complex, floor at log-lift 0, prior 1).

## Outcome

- `docs/theory/barcode-band.md` §10 (new), plain-language Answer 4, claims and check map rows. **P6:** for i.i.d. laps, whole-lap silence cancels exactly, and λ = ℓ′ · w_A/((1−a_i)(1−a_j)) exactly (identity, not just bounds); = per-bin lift on full laps; zero pattern preserved. **Lemma F / F1 / B4-F:** flag filtration = nerve in the pair window iff the nerve is flag; arcs with no pairwise-intersecting subfamily covering the circle give a flag nerve; 3 arcs covering the circle lose the loop in the flag filtration. **B6:** exact KL box on lap fractions (Hoeffding Thm 1 for [0,1] variables). **Prop. L:** any exact upper bound on all-zero data ≥ 1 − α′^{1/Λ}; heuristic lap count ~16,700 for the ring at t = 0.3. **B7:** lap bootstrap for λ. **Prior lemma:** |Δ log-score| ≤ π/min(N, E). All informal proofs, unreviewed.
- `docs/theory/barcode_band_checks.py` B7b, B8–B12 added; ALL PASS in ~27 s; stable on three more seeds. Key numbers: λ/ℓ′ = 1.0000 on ring laps, 0.768–1.359 on torus runs; pair windows (0.123, 0.610) ring, (0.162, 0.741) torus, spanning flag bars 1 and {2, 1}; bootstrap ring coverage 0.865–0.900 (η 0.122), loop pinned 200/200 on [0.3, 0.45]; torus 32 strong pairs coverage 0.85–0.95 (η 0.187), control covers the per-bin lift 0/40; exact lap box missed 0/200 and certified 0/200; check's λ equals `lap_lift(prior=0)` to 2e-16; prior 1 moves scores ≤ 0.069.
- Finding for TOOL: the report's floor (log-lift 0) means its barcode never reaches the window when true overlaps have λ < 1 (ring second neighbours 0.61); its loop is then right only by luck.

## What failed or was ruled out

- Betting (hedged-capital) intervals were tried for the exact lap box: about 3× tighter on the lower side, but the upper side for rare co-firing is capped by the [0,1] range (Prop. L), so certification still failed at 2000 laps; not used.
- A bin-resampling control for the lap-conditioned score is ill-defined (conditioning needs laps); replaced by the per-bin-lift control on torus runs.

## State of files

- Changed: `docs/theory/barcode-band.md`, `docs/theory/barcode_band_checks.py`, `research/STATE.md` (MATH row), this checkpoint
- Uncommitted or on disk only: none
- Long runs still going: none

## Next bounded action

TOOL: show both bands on the report's barcode using §10 (bootstrap via lap resampling of the four per-pair lap sums; exact via `lap_lift_box`), with labels for the floor and flag conditions. MATH: independent review of §10 together with the rest of T4; then T5.

## Open questions for Joe

- Lower the report's floor below log-lift 0 (so the window can be reached), or keep it and print the assumption λ_in > 1?
