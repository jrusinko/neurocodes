# DATA: ring or horseshoe for head direction: Theorem G, winding, virtual gaps, sleep (2026-12-08)

- **Thread / PR:** "Ring or horseshoe for head direction", PR pending (opened after the ARCH reorganisation PR #97 merges), branch `claude/project-thread-ge2n6g`
- **Commit at checkpoint:** see the PR
- **Goal of this session:** answer Joe's question whether the head-direction map is a closed ring or a horseshoe, with biology, theory, simulations and the DANDI 000939/000056 data.

## Outcome

- Theorem G (informal proof, project, unreviewed): arcs ≤ ½ covering the circle, closed gap G: nerve of the visited fields is (1,1) iff some field contains G, else (1,0); corollaries G1 (gap < every overlap: nerve unchanged), G2 (gap ≥ every field: no loop), G3 (evenly spaced: P(loop) = min(1, n(L−g)+)), G4 (with T1's window, from spikes), A/H (interval and helix codes: no loop). `docs/theory/ring-or-arc.md`, checks G1–G7 (`ring_or_arc_checks.py`).
- Winding (numerical): mice turned net 3.8–39.3 turns per session; tuning left- vs right-wound differs no more than first vs second half in 64/64 sessions. Results page §6, run `20261208T172128Z-data-survey-hd-gap`.
- Virtual gaps (numerical, 000939): with a 0.5 s margin the loop is kept in 42/160 cases at 60°, 16/160 at 90°; sham deletions 121 and 116; Theorem G from measured 30% arcs predicts 40 and 8. Results page §5; sham run `20261208T173843Z-data-survey-hd-gap-sham`.
- Sleep (numerical, 000056, 31 sessions): loop in REM 4, SWS 9 (8 length-matched), wake length-matched 4. Run `20261208T174730Z-data-survey-hd-sleep-matched`.
- Simulations (numerical, 1,560 runs): arc/helix codes 4 false loops in 480; stimulus gaps break the loop at ~1.3× the 30%-level width because gap-preferring cells straddle (check G7). Run `20261208T171546Z-data-survey-hd-gap-simulations`.

## What failed or was ruled out

- A virtual gap without a time margin does not imitate a horseshoe: fast turns through the gap bridge it within a bin/smoothing window (loop kept at 90° in 55/160 cases).
- Measured 30% arcs do not predict the transition for a *stimulus* gap in simulation (the binarization makes gap-preferring cells active at both edges); they do predict it for virtual gaps on real data.
- Slow-wave-sleep loop counts are not interpretable without a gain correction (up-states break conditional independence).
- No Rips persistence was computed (no library installed; installing needs Joe's approval).

## State of files

- Changed: `src/neurocodes/ring_gap.py`, `tests/test_ring_gap.py`, `examples/data_survey_hd_gap*.py`, `examples/data_survey_hd_sleep_matched.py`, `docs/theory/ring-or-arc.md`, `docs/theory/ring_or_arc_checks.py`, `docs/results/ring-or-arc.md`, `docs/results/data_survey_hd_gap*.json`, `docs/results/data_survey_hd_sleep_matched.json`, `docs/figures/head_direction/ring_or_arc_*.png`, `research/runs/20261208T17*-data-survey-hd-*.json`, `research/ownership.json` (DATA owns the new files), STATE DATA row.
- On disk only: `cache_hd/` (73 sessions, ~4 GB), `results/hd_gap*/`.
- Long runs still going: none.

## Next bounded action

Independent review of Theorem G (`nc-theorem-verify`): success = no gap found in steps 1–4 of the proof; failure = first failing step recorded.

## Open questions for Joe

- Look for a head-on-body (posture) dataset to test a known horseshoe?
