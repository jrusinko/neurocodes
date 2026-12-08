# TOOL: bands for the map figure's own barcode (lap-conditioned lift), both options (2026-12-08)

- **Thread / PR:** [Tool] same thread, branch `claude/project-thread-25mhke`, lift-bands PR (open). Depends on MATH PR #94 (note Section 10 and its reference code).
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** carry Joe's "show both options" (7 Dec 2026) to the barcode the map figure draws, using the math thread's Section 10 (relayed by the coordinator, 8 Dec).

## Outcome

- `neurocodes.report.bands.lift_bands`: per-lap sums of every pair (`lap_pair_sums`), prior-free lift, flag entry (`Family.flag_entry`), barcode down to lift 1; exact lap box (Theorem B6, `lap_lift_box`, L_max = longest unit) and lap/block bootstrap (Proposition B7, `lift_bootstrap_eta`); certified/possible counts over each bar's middle third; matched ranges; `prior_gap` = max prior/min(N, E) over pairs above the floor (Lemma of 10.4).
- Report: track `map` and ring report get a second subsection, figure `loops_lift_<run>`, a summary sentence; the exact column says "not certified (valid, but needs of order 10^4 laps: Proposition L)"; the two B4-F conditions (floor needs true overlaps above chance; flag complex can fill a real loop) and P6 are labelled.
- Tests: package = PR #94 reference for pair sums, box, bootstrap η (same seed), flag entry (run locally against PR #94's script: 5 passed; on main they skip until #94 merges); prior-free lift = `topology.lap_lift(prior=0)`; prior gap bound; Lemma F three-arc example; ring and track integration. Full suite 650 passed, 1 skipped.
- Runs 20261208T123357Z-tool-lift-bands-ring-600 and 20261208T123405Z-tool-lift-bands-ring-1800 (guide §7c worked example 4): bootstrap η 0.41 → 0.23; at 30 min at least 1 loop (1.94 → 1.39); exact box never certifies.

## What failed or was ruled out

- A first test ring (arcs overlapping 17%) gave neighbour lifts ≈ 1, at the report's floor, and no loop: exactly the floor condition. The test now uses wider arcs; the observation is the reason the condition is labelled.

## State of files

- Changed: `src/neurocodes/report/{bands,__init__,analyses,figures,render,ring_report,runner,summary}.py`, `tests/test_report_bands.py`, `tests/test_report_ring.py`, `docs/tool/{user-guide,api,CHANGELOG}.md`, `docs/plan.md` (TOOL), `research/STATE.md` (TOOL row), run records.
- On disk only: `results/tool-lift-bands/ring{600,1800}/`.

## Next bounded action

Bands for the open-field report (sets of 4 for H2; subsets). Merge after PR #94 so the reference tests run.
