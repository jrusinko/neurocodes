# DATA: head-direction ring recovered from spikes on DANDI 000939 and 000056 (2026-12-05)

- **Thread / PR:** [Data] Run reports on head-direction datasets, PR #78 (open), branch `claude/project-thread-jykctt`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** run the report on the head-direction datasets (ring expected), adding a head-direction source to the package.

## Outcome

- Package: `neurocodes.ring` (circular recordings, tuning, arcs, Betti curve, Lemma W window and plug-in conditions (i)/(ii), ring coordinate, dimension), `neurocodes.report.ring_report`, CLI `--variable/--cell-sets/--epoch/--angle-series/--ring-param`, simulated ring; tests `tests/test_ring.py`, `tests/test_report_ring.py`.
- Computational (run `20261204T212432Z-data-survey-hd-ring`, `docs/results-head-direction.md` §3): ring coordinate passes in 31/31 sessions of 000939 (median 16.4°), co-firing complex β = (1,1) at ≥ 2 thresholds in 20/31; 000056: 28/33 and 5/33 (median 10 sharp cells).
- Computational (§4): Lemma W's window, estimated on the measured arcs, is closed in 31/31 sessions of 000939; T1 does not certify any result. Cause: graded tuning curves (thin triple overlaps, neighbouring cells co-firing outside arcs).
- Computational (§5–6, runs `...-tool-ring-report-dandi-000939`, `...-000056`): all units fill the loop (L1 fails); dimension bound 2 confirmed on 000056 example (shuffles 3), 1 held-out on 000939 (shuffles 2).

## What failed or was ruled out

- Flagged cell set on the exploratory session never gives one loop (side lobes, broad cells); sharp threshold R ≥ 0.6 fixed there before the survey.
- The lift barcode / cell layout of `neurocodes.topology` (built for place cells) are weak for 15-cell rings.
- Running workers with default BLAS threads made the survey ~10× slower: use `OMP_NUM_THREADS=1`.

## State of files

- Changed: `src/neurocodes/ring.py`, `src/neurocodes/report/{ring_report,config,sources,runner}.py`, `src/neurocodes/cli.py`, `examples/data_survey_hd_ring.py`, tests, `docs/results-head-direction.md`, `docs/results/data_survey_hd_ring.json`, `docs/figures/head_direction/*`, `docs/tool/user-guide.md` §7a.
- On disk only: `results/hd_ring/` (per-session JSON), `results/reports/hd_000939`, `results/reports/hd_000056`, `cache_hd/`.
- Long runs still going: none.

## Next bounded action

Read head direction from `acquisition` in `load_session` (core file, own PR) and rerun the 3 skipped 000056 sessions; success = they load and appear in the survey table.

## Open questions for Joe

- New files are not in `research/ownership.json`; proposed owner DATA for `src/neurocodes/ring.py`, `tests/test_ring.py`, `examples/data_survey_hd_ring.py`, `docs/results-head-direction.md`, `docs/figures/head_direction/*`, `docs/results/data_survey_hd_ring.json` (ARCH edits the map).
