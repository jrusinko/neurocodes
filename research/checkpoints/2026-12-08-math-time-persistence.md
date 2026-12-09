# MATH: time-persistent homology, relations and varieties; CA1 maps drift across laps while the map's shape persists (2026-12-08)

- **Thread / PR:** Formalize time-persistent homology and varieties, PR #107 (open), branch `claude/project-thread-yy76vm`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** Joe's question (8 Dec): do time-persistent homology/varieties and a time × threshold persistence make sense; formalise, prove basic properties, implement, run on lap-resolved CA1.

## Outcome

- Definitions D1–D7 in `docs/theory/time-persistence.md`: lap windows, time zigzag (union/intersection), learning filtration, time × threshold object, time-persistent relations/codewords, time-persistent varieties (notation of PR #100). Informal proof (project), unreviewed.
- Z2 (set zigzags = presence runs), Z3 (zigzag bars by generalised rank + Möbius inversion, algorithm in `neurocodes.timepersist.zigzag_barcode`), B1 (per-window family is not a bifiltration; cumulative is), B2 (cumulative inflates), S1–S3 (stability; sandwich theorem; fixed-θ zigzag unstable), V3 (pooling creates components over ℝ, criterion): informal proof (project); checks T1–T6 computational (`time_persistence_checks.py`, ALL PASS).
- D1 lap-permutation test: cited (randomisation tests); size 0.055 / power 1.00 in simulation (T7), gain-only drift rejection 0.08 (T8): computational.
- DANDI 000044 (10 session-directions): map drift p = 0.005 in 10/10 (run 20261208T222518Z-math-time-persistence-000044); without first 10 laps p ≤ 0.034, within lap-duration strata p ≤ 0.004 (run 20261208T222313Z-math-time-persistence-controls-000044); edge drift p ≤ 0.05 in 6/10; no consistent centre shift; time zigzag: one full-length H0 and no H1 at θ = 0.2 (10/10) and 0.3 (8/10); flickering short H1 at 0.5. Computational; `docs/results/time-persistence.md`.
- Literature: zigzag on neural data exists (Gardinazzi et al. 2026, visual cortex); cumulative learning filtration is Dabaghian et al. 2012; Babichev–Dabaghian sliding windows (simulated). Access labels in note §8.

## What failed or was ruled out

- A bifiltration for windows (B1(b)); a stable fixed-θ zigzag (S3). Kim–Mémoli §4 (zigzag case) did not load; Z3 is proved directly instead.

## State of files

- Changed: `src/neurocodes/timepersist.py` (new), `src/neurocodes/viz.py` (core: `plot_time_persistence`, `plot_drift_summary` added), `tests/test_timepersist.py`, `examples/time_persistence_*.py`, `docs/theory/time-persistence.md`, `docs/theory/time_persistence_checks.py`, `docs/results/time-persistence.md` + JSON, `docs/figures/time-persistence/`, `docs/README.md`, `docs/plan.md` (MATH section), `docs/theory/research-update-2026-12.md` (open problem 14), `research/ownership.json`, `research/STATE.md` (MATH row), run records.
- On disk only: `cache044/` (pickled sessions), `results/runs/2026120822*`.
- Long runs still going: none.

## Next bounded action

Independent review (another thread) of Z3 and S2: success = "no gap" or a first failing step recorded in `research/EVIDENCE.md`; failure = a counterexample from `time_persistence_checks.py`-style search.

## Open questions for Joe

- Should the next step be (a) separating learning from recording drift (e.g. DANDI 001958 with several epochs per day), or (b) a stable time barcode (note §9.1)?
