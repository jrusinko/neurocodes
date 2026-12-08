# TOOL: the map's barcode goes below co-firing ratio 1 (2026-12-08)

- **Thread / PR:** [Tool] same thread, branch `claude/barcode-floor-17967494239163`, barcode-floor PR (open)
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** Joe, 8 Dec 2026: "allow the barcode co-firing ratio to go below 1" (Theorem B4-F needs a level inside the pair window; true overlaps can have lift below 1).

## Outcome

- `neurocodes.topology.track_topology(floor=...)` (VIZ-owned file; new keyword, default 0 = unchanged for other callers): data and shuffled barcodes run down to `floor`; `TrackTopology.floor`; stats `barcode_floor`, `never_cofire_above_floor`. `viz.plot_barcodes` draws to the floor with a dotted line at independence.
- Report: `ReportConfig.barcode_floor` / `--barcode-floor` (default 0.2, range [0.2, 1]); lift bands use the same floor and report pairs that never co-fire but the prior lifts above it. Shuffle threshold and the counts at it unchanged.
- Effect on the simulated track (5 shuffles): shuffled H1 95% 1.03/1.14 → 2.64/2.67 (in/out); data h1_longest 0.00/0.04 → 0.04/0.08; loops at the shuffle threshold unchanged. Not a recorded run: a check of the option, not a result.
- Full pytest before the pause: 651 passed, 1 skipped.

## Not done

- The ring report's barcode (`neurocodes.ring`, DATA-owned) still stops at lift 1.
