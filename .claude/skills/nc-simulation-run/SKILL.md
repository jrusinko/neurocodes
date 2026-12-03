---
name: nc-simulation-run
description: Plan, launch, track and summarise a neurocodes simulation or data run with provenance (scripts/run.py), keeping outputs and logs on disk and returning a short summary.
---

# Simulation and data runs (neurocodes)

Use for any run whose numbers will be quoted: simulations for a theory note, analyses of DANDI data, threshold sweeps, bootstrap bands.

## Steps

1. **Pre-register in three lines** (in the thread or the checkpoint): question, success criterion, failure criterion; parameters and seeds; expected run time.
2. **Check that it is not already done.** `python scripts/run.py list` and the results page. Do not rerun a finished experiment unless the task is reproduction (`nc-reproduce`).
3. **Smoke test** on the smallest input (one session, few laps, few seeds) under a few minutes.
4. **Launch with provenance:**
   `python scripts/run.py start --name <ws>-<what> --data "<DANDI id and sessions>" --seed <s> --outputs "results/<ws>/<what>*" -- python examples/<script>.py --cache cache/ --out results/<ws>/<what>.json`
   Long runs: start in the background and end the turn; do not poll in a loop. Where long runs go is a project decision (memory, "long runs").
5. **Summarise from disk:** `python scripts/peek.py log results/runs/<run-id>/stdout.log`, `peek.py json <output> --depth 2`. Quote numbers from the output file, with the run id.
6. **Commit** the small run record `research/runs/<run-id>.json`, any small summary JSON under `docs/results/`, and the results-page text that cites "run <run-id>". Never commit caches, NWB files or large outputs.
7. **Figure:** every result ships with a figure from the data with the null or ground truth next to it (plan, "Visualization").

## Rules

- Seeds fixed and recorded. Runs from a dirty tree are flagged in the record; prefer a clean commit.
- Do not interrupt a run another thread started; check `results/runs/` and ask that thread.

## Evals

- Should trigger: "run the threshold sweep on all 000044 sessions", "simulate 200 tracks at 30% dropout".
- Should not trigger: "re-run run X to check it" (use `nc-reproduce`).
- Behaviour check: the thread's reply contains the run id, exit code, three to ten summary lines and the record path, not the raw log.
