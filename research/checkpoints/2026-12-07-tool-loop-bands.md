# TOOL: loop counts with confidence in the report, both T4 options (2026-12-07)

- **Thread / PR:** [Tool] Turn neurocodes into a polished package (same thread), branch `claude/project-thread-25mhke`, loop-bands PR (open)
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** Joe's decision of 7 Dec 2026 ("For now let's have it show both options, at least until we understand the mathematics of these options in more depth"): the report shows both loop-count options of `docs/theory/barcode-band.md` (T4). Also: main was red after the PR #79 merge; PR #80 (merged) restored the open-field options and route.

## Outcome

- `neurocodes.report.bands`: ratio filtration of groups of up to 3 cells (ν, entry level g, log scale clipped to [0.2, 20]), all analysed bins; exact KL box (Theorem B2, union bound over all groups) and unit bootstrap η (Proposition B3; laps on a track, 60 s blocks for head direction); certified/possible counts (Theorem B1) over the middle third of each of the 3 longest H1 bars; matched range [b − η, d + η] for bars longer than 2η (Corollary B1′). Skipped above `band_max_cells` (60).
- Report: track `map` section and ring report; figure `loops_<run>`, technical subsection "Loops with confidence (provisional)", one summary sentence, `loop_bands` in results.json. All labelled provisional; text says it is not the lift barcode of the map figure, that exact assumes independent bins, that bootstrap is approximate, and that certified ≠ stimulus loop (P5, B4 window).
- Tests `tests/test_report_bands.py` (9): Family, ν, entry, ν box, KL intervals, KL η, bootstrap η (same rng), certified/possible ranks on random boxes all equal the reference `docs/theory/barcode_band_checks.py`; worked example 1 (three 150° arcs: ν_ij = 0.48, one H1 bar 0.48 → 0.2); report integration. Ring end-to-end test checks the block bootstrap section.
- Runs 20261207T204556Z-tool-loop-bands-ring-600 and 20261207T204706Z-tool-loop-bands-ring-1800 (simulated, 20 HD cells): 600 s exact ≥1 ≤?, bootstrap ≥0 ≤? (η 0.77 / 1.07); 1800 s both exactly 1 from ratio 1.14 to 0.48 (η 0.45 / 0.49). Quoted in guide §7c as a worked example of the tool, not as a result.
- Full pytest before the docs commit: 619 passed, 2 failed (api reference stale; regenerated, `tests/test_report_package.py` then 16 passed).

## What failed or was ruled out

- The note's lift-barcode question is not addressed: the bands are for the ratio filtration, which the note covers; the lift barcode needs MATH's lap-conditioned estimator.
- A matched bar can have certified count 0 over the middle third (600 s run, bootstrap); the report explains the matched range instead of changing the counting range, which follows the note's check B4.

## State of files

- Changed: `src/neurocodes/report/{bands (new),__init__,analyses,config,figures,render,ring_report,runner,summary}.py`, `src/neurocodes/cli.py`, `tests/test_report_bands.py` (new), `tests/test_report_ring.py`, `docs/tool/{user-guide,api,CHANGELOG}.md`, `docs/plan.md` (TOOL section), `research/STATE.md` (TOOL row), run records in `research/runs/`.
- On disk only: `results/tool-loop-bands/ring{600,1800}/`.
- Long runs still going: none.

## Next bounded action

Bands for the open-field report (unit: time blocks; sets of 4 needed for H2, so cost grows as n^4: subsets) or, once MATH has the lap-conditioned estimator, for the lift barcode. Success: the same table for `simulated-torus` pins H1 = 2.

## Open questions for Joe

- Which option becomes the default once the T4 proofs are reviewed and the dependence question is understood (show both until then, as decided).
