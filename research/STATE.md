# Research state (live dashboard)

Last reconciled: 2026-12-03 at commit `6c3b328` (main after PR #43). Run `python scripts/resume.py` to see what merged since.

This is the one live status file. It holds the current position of each workstream in one row, the blockers and the next actions. It does not hold results, proofs or history. Results and their evidence tiers are in the claim register (`docs/manuscript/claims.md`, query with `scripts/claims.py`). Proofs are in `docs/theory/`, measurements are in `docs/results-*.md`, and the to-do detail is in `docs/plan.md`. Earlier checkpoints are in `research/checkpoints/`.

**Edit rule.** Each workstream edits only its own row; `scripts/ownership.py` checks this. When a row changes, change "Last reconciled" only if you reconciled every row.

## Workstreams

| WS | Position (merged work only) | Open PR | Next bounded action | Claims |
|---|---|---|---|---|
| W1 | Checkpoint 2026-12-03, thread closed. Merged: T10 (OP10 settled, Poisson plug-in conservative for iid bins), T11 thinning, T12 shifts, P13 shift power limit, T14 facet baseline for degree ≥ 3, T15 exact conditional p-values (default for thinned, all degrees), P16 (mean of leave-one-out p-values invalid); PRs #10, #21, #49 | none | Open (calibration.md §4): episode-test validity under mixing (conjecture); shift junction bound for stationary non-cyclic data; data-chosen spacing; combining residue classes; composite null κ ≥ r'; leave-one-out power; re-check Hoeffding wording for p_i = 0; Q-1 package default `relation_test="poisson"` (Joe) | W1.1–W1.10 |
| W2 | Dropout-corrected containment (D1–D4), heterogeneous dropout (H1–H5), `robust="auto"` (PR #34) | none | Edge correction past a_i ≤ a_j/2; paired-design p-value with W1 | W2.1–W2.8 |
| W3 | Rounds 1–7 and robust τ merged (PRs #6, #13, #20, #24, #30, #38, #41, #47); spike-only θ* via the Gaussian pass model, `robust=True` for real data (matches CA1 maps, W6 #52) | none | **Parked by Joe 3 Dec 2026 (fresh start).** C3′ when resumed: (1) spike-only check that the Gaussian model fits; (2) Gaussian-plus-background mixture fit (EM) to remove the trim trade-off; (3) cells with two fields per pass. See `docs/theory/persistent-canonical-form.md` §12 | W3.1–W3.10 |
| W4 | Rounds 1–6 merged (to PR #37): certificates, pruning (Prop. J), noise floor | none | Independent (human) review of the margin note's proofs | W4.* |
| W5 | Exact 1-D test, OP6 theory (P3, T5, T9), Helly test; CA1 order recovery (PRs #9, #17) | none | Two-step estimator under dropout > ½; "two intervals per cell" codes | W5.* |
| W6 | CA1 re-runs with W1/W2/W3/W4 (PRs #14, #22, #29, #35, #36, #39, #45); DANDI 001958 pooled laps; W3 pass model θ* matches maps with robust τ (median error 0.11–0.14) | #52 (robust pass model from W3 #47) | W3's relative band on CA1; plug-in extrapolation in episodes. Certificates on hold until W4 has a code with small δ and ε | D1–D12 |
| W7 | Taste loader, taste fields, interval order, Boolean rank, single-trial relations with W1+W2+W3 (PRs #12, #25, #33) | none | (1) Containment test of the composite null κ̃ ≥ r, to remove the combined W1+W2 test's overlapping-not-nested acceptances (results-taste §6); (2) mixture and sucrose-concentration sessions of DANDI 002009: interval fields on a known 1-D axis (OP6/OP8); (3) dependence-preserving (trial-permutation) null for the pooled interval-order and rank tests (taste note, open problem 2) | T1–T7 |
| W8 | Co-activity complex, witnesses, whole-session pooling (PR #31) | none | Finite-sample face test tighter than KL bounds | W8.* |
| W9 | reg/pdim of polarized ideals not noise-stable (PR #8) | none | Prove or refute the one-word bounds |Δreg| ≤ n − 1, |Δpdim| ≤ n − 2 | W9.* |
| W10 | Theory note S1–S7 and checks (PR #42); no data analysis merged yet | #74 analysis B: predicted negative noise-correlation sign not seen (numerical) | A: interval test on mixture and sucrose-concentration sessions (loader check first) | none yet |
| VIZ | CA1 track-map topology, 15 runs (PR #43) | none | DANDI 001958 W-track junction; taste map for W7/W10 | none yet |
| MS | Article, 12 chapters, claim register, Figure 1, PRs #1–#45 folded in (PRs #40, #44, #51); textbook definitions and worked examples (PR #59); bibliography `docs/manuscript/references.bib` (106 entries, 94 verified) with checker `references_check.py` and chapter 12 (annotated references) | references system (this PR) | Fold in W3 PR #47 (robust τ) and the W6 re-run that follows; convert older notes' author–year citations to `[@key]` when they are next edited | register |
| DATA | Survey of HD/grid datasets (PR #61); **ring recovered from spikes** on DANDI 000939 and 000056 (`docs/results-head-direction.md`, run `20261204T212432Z-data-survey-hd-ring`): ring coordinate 31/31 sessions of 000939, one loop in the co-firing complex 20/31; 000056 (fewer cells) 28/33 and 5/33; T1's window closed in every 000939 session (numerical) | this PR | (1) read head direction from `acquisition` (3 sessions of 000056, all of 000987); (2) sleep epochs of 000056; (3) calcium reader for 001676; (4) Joe: Figshare adapter for the torus (Gardner et al. 2022)? | HD1–HD7 (results page) |
| ARCH | Instructions, skills, agents, scripts, this file (PR #46); model assignments (`research/ASSIGNMENTS.md`, PR #58); first independent reviews W4.1–W4.8, W1.1–W1.3 (PR #65); CI records checks (PR #66): claims and links blocking, ownership warn-only (`records.yml`) | #72: review fixes applied to W1, W4, W6 and manuscript text, CA1 floors recomputed (run `20261204T160659Z-w4-ca1-noise-floor-noprune`) | Review the next *proved* rows (W1.4–W1.7, W2.*); citation check of T10's Hoeffding/GWS steps; switch `ci_mode` to `"block"` when the five latest merged PRs show no ownership warning (DECISIONS A-2026-12-04-a); token measurement vs `research/TOKENS.md` | none |
| TOOL | `neurocodes report` (PR #62 merged): track sections, report folder, user guide; head-direction (ring) report `neurocodes report dandi:000939` (this PR: `neurocodes.ring`, `report/ring_report.py`, user guide §7a) | this PR | Threshold from the Betti curve's longest stable stretch; lap-resampling intervals and HTML output; grid/torus source | none |
| MATH | Framing note (PR #60); T1 + P3 (`docs/theory/loop-recovery.md`, K1–K7, PR #63; independent review PR #64: all confirmed). T2 (`docs/theory/intrinsic-dimension.md`, D1–D5, PR #70): link holes give intrinsic dimension (≤ d for a good cover, = d with enclosure; needs max_size ≥ d+2). T4 (`docs/theory/barcode-band.md`, checks `barcode_band_checks.py` B1–B7): a box covering every entry level sandwiches the co-firing complexes and bounds every persistent Betti number (certified/possible loop counts, any thresholds, one probability); exact finite-sample KL box for i.i.d. bins (B2), empirical-Bernstein box for i.i.d. laps (valid, very conservative), lap bootstrap (approximate; ring coverage 0.86–0.91 at nominal 0.90, bin bootstrap 0.51–0.53). Inside T1's window the counts equal β_k of the space (ring 1; torus 2, 1 pinned at T = 500k with dropout 0.5 + false positives); outside it certified bars can be false (four intervals: false loop [0.479, 1.073) certified at T = 10^6; 16-disc torus: 15 false loops certified) | this PR (T4) | Independent review of Lemma S, B1, B2, B2′, B4, B5 in another thread; then T5 (when can false bars appear above the window?); hand the box to TOOL for the flag/lift barcode (not done: lap-conditioned estimator) | T1, P3, P3′, L1–L3, N, W: proof-reviewed (EVIDENCE.md rows, 4 Dec); T2 family and T4 (S, B1, B2, B2′, B4, B5): informal proof (project), unreviewed; B1′ cited; B3 asymptotic sketch from cited theory, coverage computational; P5, X1 computational |

## Blockers and waiting items

- W3 threshold sweep: paused awaiting Joe (per the coordinator, 3 December).
- W4: no human has reviewed the margin note's proofs; until then all W4 "proved" claims are tier *informal proof* (see `research/EVIDENCE.md`).
- Every "proved" claim in the register is AI-written and self-checked only (59 rows at the evening of 3 December). None has an independent review logged yet.
- `docs/plan.md` status lines lag the merges (manuscript README, discrepancy 3). This file is the current summary; each workstream updates its own plan section when it next touches it.

## Next actions across workstreams (in order)

1. Start the fresh threads from `research/ASSIGNMENTS.md`, one bounded task per thread on the model the table names.
2. Pick the first claims for independent proof review (W4 margin note first, as the plan asks), using the `nc-theorem-verify` skill and the `nc-prover-auditor` agent. Log each verdict in `research/EVIDENCE.md`.
3. New experiment runs go through `scripts/run.py` so that every number on a results page has a run record (`research/REPRODUCIBILITY.md`).
4. Decide whether the package default `relation_test="poisson"` should change (decision for Joe and W1; see `research/DECISIONS.md` Q-1).

## Decisions pending from Joe (3 December 2026)

1. **Unused plugins.** Disable the 13 plugins marked "Disable" in `research/TOOLS.md` (up to about 13,000 start-up tokens per request; account setting, only Joe can change it).
2. **Package default test.** Switch `pipeline.DEFAULTS["relation_test"]` from `"poisson"` to `"thinned"`? Four example calls would then report different numbers (`research/DECISIONS.md` Q-1). Owner once decided: W1.
3. **First independent proof reviews.** Which notes go first? Suggested: the W4 margin note (`research/ASSIGNMENTS.md`, review queue).
