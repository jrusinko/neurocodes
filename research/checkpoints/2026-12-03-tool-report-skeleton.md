# TOOL: one-command report skeleton runs end to end on DANDI 000044 (2026-12-03)

- **Thread / PR:** [Tool] Build one-command report skeleton, PR #TBD (open), branch `claude/project-thread-ljvwl2`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** a command-line entry point that takes one recording to a report folder, with options, a user guide and a worked example.

## Outcome

- `neurocodes report DATASET` (`neurocodes.cli`, `neurocodes.report`): sources DANDI (S3 manifest, streamed tables), local NWB file, simulation; sections `map`, `relations`, `dimension`; writes `report.md` (plain-language summary first), `results.json`, `config.json`, `provenance.json`, `figures/`. Computational; no new statistic, no default changed.
- The relation test is an option (`--relation-test poisson,thinned`); the default stays the package's `poisson` (Q-1 in `research/DECISIONS.md` is still open). The report says so.
- Worked example, run `20261203T235539Z-tool-example-dandi-000044` (clean tree): DANDI 000044 Achilles 2013-10-25, inbound laps; numbers equal the Achilles "in" row of `docs/results-track-topology.md` (46 cells, 9 cm, |ρ| 0.86 vs 0.13, H1 0.73 vs 0.58). New numbers from the tool: confirmed dimension bound 1 (unconfirmed 2); relation recall 20% (poisson) and 3% (thinned) against 5% and 0% for shuffles.
- Tests: `tests/test_report.py`, 25 offline tests.
- Found: DANDI's own metadata names 000044 as Grosmark and Buzsáki, while the docstring of `examples/place_cells_dandi_000044.py` says "Huszár et al." (the authors of 000552). The tool prints DANDI's citation and leaves those files to W6.

## What failed or was ruled out

- `track_topology` raises `IndexError` (not `ValueError`) with exactly 3 place cells; the tool skips runs below `min_cells` (default 4) before calling it. The package function is unchanged (VIZ owns it).
- The unfolded `both` run of the simulation is not a line (simulated cells fire in both directions), so it is skipped with a warning for simulated data.
- The `both` run on DANDI 000044 is slow (relations about 11 min per test, map 2.5 min), so the committed example uses inbound laps only.

## State of files

- Changed: `src/neurocodes/{cli,__main__}.py`, `src/neurocodes/report/*`, `tests/test_report.py`, `docs/tool/*`, `docs/plan.md` (TOOL), `research/STATE.md` (TOOL row), `research/ownership.json` (TOOL entry, ARCH-owned file), `README.md` and `pyproject.toml` (core, named in the PR: console script, per-file E501 ignore for the new modules).
- On disk only: `cache044/` (downloaded session pickle), `results/runs/` (logs).
- Long runs still going: none.

## Next bounded action

Second source with a known geometry: a head-direction or grid-cell DANDI dataset (ring or torus). Success: `neurocodes report dandi:<id>` produces a report whose map and dimension are graded against the ring; failure: no DANDI dataset has the position series and cell labels the loader needs, which is itself the finding. Needs a circular-position section first.

## Open questions for Joe

- Run the `both` (unfolded) analysis by default? It is the slowest part and the most ambiguous (line or loop depending on scale). The tool keeps it in the default for continuity with the track-map results.
