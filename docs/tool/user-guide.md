# User guide: the `neurocodes` report tool

*TOOL workstream, 3 December 2026. Code: `neurocodes.cli`, `neurocodes.report`. Tests: `tests/test_report.py`.*

This guide is for someone who has a recording and wants to know what shape the population of neurons draws, how many dimensions that shape needs, and how sure the answer is, without reading the code. It assumes you can use a terminal and know what a spike time is. No part of the tool is new mathematics: it calls the methods documented in `docs/theory/` and `docs/results-*.md` with the package's own defaults and writes the answer down in one folder.

## 1. What one run does

```
recording --> binary code of the cells --> sections --> report folder
(DANDI session,        (50 ms bins inside      map         report.md      <- start here
 NWB file, or          the laps; a cell is     relations   results.json
 simulation)           active near its peak)   dimension   config.json, provenance.json
                                                           figures/
```

You give it one recording. It analyses each *run* of the recording (the laps in one direction, and both directions together on an unfolded track), applies the sections you chose, and writes a report whose first page is plain language and whose later pages carry the technical detail.

The three sections:

| Section | Question | Method (module) |
|---|---|---|
| `map` | What shape does the population activity draw: line, loop, something else? | co-firing nerve, barcodes, layout, population manifold, reconstruction of position from spikes alone (`neurocodes.topology`; results page `docs/results-track-topology.md`) |
| `relations` | Can the receptive-field structure (which fields are inside which, which are disjoint) be recovered from spikes alone? | statistical canonical form with a choice of test (`neurocodes.pipeline`, `neurocodes.calibrated`) |
| `dimension` | How many dimensions must convex receptive fields have to produce this co-firing? | lower bound from witnesses, confirmed on held-out data (`neurocodes.dimension`; note `docs/theory/embedding-dimension.md`) |

### Terms used in the report

- **Place cell.** A neuron that fires when the animal is in one stretch of the track (its *field*). The tool analyses the place cells of the recording, chosen from position as in the rest of the project.
- **Run.** One set of laps on one axis: `in` and `out` are the two running directions; `both` puts the two on one *unfolded* axis (0 to L inbound, L to 2L outbound).
- **Co-firing nerve.** A graph with one vertex per cell and an edge between cells that fire together more than chance. If the fields are intervals on a line the nerve has the shape of a line.
- **Shuffled spikes (null).** Each cell's spikes shifted by its own random amount with the laps joined end to end. Each cell keeps its firing statistics; all alignment between cells is destroyed. Every headline number is set beside the shuffled value.
- **Dimension lower bound.** If the receptive fields are convex sets in d-dimensional space, the co-firing complex cannot have certain features unless d is large enough. A *confirmed* bound counts only features found on one half of the time blocks and re-tested on the other half.
- **Known geometry.** For a dataset the tool knows by name (see §7) the true shape of the space is recorded, and the report checks its answer against it. For other data the report says that nothing is graded.

The glossary at the end of every report repeats these in short form.

## 2. Install

```bash
git clone https://github.com/jrusinko/neurocodes && cd neurocodes
pip install -e ".[data,viz]"        # data: reading NWB files and streaming from DANDI; viz: figures
neurocodes --version
neurocodes sections                 # what can be run
neurocodes datasets                 # datasets known by name
```

Python 3.10 or later. Without the `data` extra only the simulation source works; without `viz` there are no figures (use `--figures none`).

## 3. Quick start

```bash
# 1. No download, about a minute: a simulated linear track with known fields
neurocodes report simulated --quick --directions in,out --out demo/

# 2. See what a real run would do, without running it
neurocodes report dandi:000044 --dry-run

# 3. A real session from DANDI (streams a few MB of tables from a 10 GB file), inbound laps only
neurocodes report dandi:000044 --directions in --out report/
```

Run time on the machine used for the worked example (4 CPU cores): about 5 minutes for one direction with one relation test, and the unfolded `both` run is the slow one (the map alone about 2.5 minutes, the relations about 11 minutes per relation test, because two directions' place cells are pooled). Start with `--directions in`, or `--sections map,dimension`, and add the rest when the first report looks right.

Open `report/report.md`. `python -m neurocodes ...` is the same as `neurocodes ...`.

@@WORKED@@

## 5. What is in the report folder

| File | Contents |
|---|---|
| `report.md` | The report. *Summary in plain language*, *Key numbers*, *How to read the summary* (the rules behind every yes/no reading); then *Technical details*: 1. the map, 2. relations, 3. dimension, 4. how sure are we (every headline number beside its shuffled value), 5. what was run (command, every option, pipeline parameters, data identity, software versions), and a glossary. |
| `results.json` | Every number, per run and section (`status` is `ok`, `skipped` with a reason, or `error`); the readings of the map rules. Valid JSON (no `NaN`). |
| `config.json` | The resolved options. `neurocodes report --config config.json --out again/` repeats the run. |
| `provenance.json` | The command line, software versions, the git commit and whether the tree was modified, the data's identity (DANDI dandiset and asset, file digest, URL, citation), warnings, seconds per section, and the sha256 of every other file in the folder. |
| `figures/` | `map_<run>.png` (eight panels), `relations_<run>_<test>.png` and `relations_null_<run>_<test>.png`, `dimension.png`. |

**How the summary is written.** Every sentence is a template whose numbers are copied from `results.json`. The only yes/no readings are the four rules printed under *How to read the summary* (enough cells, better than guessing, loop longer than shuffled, confirmed dimension bound). The tool never calls a map "a loop" or "a sphere": the H1 test against a shuffle is weak (`docs/results-track-topology.md`, point 3), and a lower bound is not an estimate. Where the rules cannot decide, the summary says *inconclusive* and why.

## 6. Choosing what to run and what to write

### What to run

| Want | Option |
|---|---|
| Only some analyses | `--sections map,dimension` (default `all`) |
| Only some runs | `--directions in` or `in,out`; `both` is the unfolded track; `all` takes every lap as one run (for tracks without direction labels) |
| Another session of a dandiset | `--session Buddy` (a part of the asset path; the error lists the sessions if it is ambiguous) |
| Compare relation tests | `--relation-test poisson,thinned` (side by side; one of `poisson`, `thinned`, `episodes`, `shift`) |
| Different dimension thresholds | `--ratios 0.2,0.3,0.4`, `--dimension-max-size 3`, `--all-cells` |
| Change a pipeline parameter | `--param max_degree=2 --param alpha=0.01` (anything in `neurocodes.pipeline.DEFAULTS`); changed values are marked in the report |
| Fewer shuffles for a quick look | `--quick` (5 everywhere); or `--shuffles`, `--relation-shuffles`, `--dimension-shuffles`; `--seed` |

**The relation test is an option because its default is not settled.** The package default is `poisson`, the bin-level Poisson test, which treats time bins as independent and can accept too many relations when activity comes in bursts. W1's calibrated test is `thinned` (`docs/theory/calibration.md`). Which one should be the default is open (`research/DECISIONS.md`, Q-1). The tool leaves the default as the package has it and says so in the report; run both to see the difference on your data.

### What to write

| Want | Option |
|---|---|
| Output folder | `--out report/` |
| Figures | `--figures all` (default), `main` (map and dimension only) or `none`; `--figure-format svg`, `--dpi 150` |
| Silence | `--quiet` prints only the path of `report.md` |
| Reuse downloads | `--cache cache/` keeps each downloaded session as a pickle and reads it next time. Pickles can run code when loaded: point `--cache` only at a folder you made yourself. |

### Every option

`neurocodes report --help` is the full list. The same options can be set in Python:

```python
from neurocodes.report import ReportConfig, run_report

cfg = ReportConfig(dataset="simulated", sections=("map", "dimension"), directions=("in", "out"),
                   shuffles=5, dimension_shuffles=5, out="demo")
folder, all_ok = run_report(cfg)
```

Exit status of the command: 0 on success; 1 if some section failed (the report is still written, the failure is in it and in `provenance.json`); 2 for an option or data problem (nothing is written).

## 7. Using your own data

Any recording that can be reduced to **spike times of cells, one coordinate along a track, and a table of laps** works. From an NWB file, name the three things the tool needs:

```bash
neurocodes report path/to/session.nwb \
    --cell-column cell_type --cell-value "pyramidal cell" \
    --position-series linearized_position \
    --intervals-table trials --direction-column direction \
    --track-length 1.6 --out report/
```

| The file must have | Option | Default for `dandi:000044` |
|---|---|---|
| a units table with `spike_times`, and a column marking the cells to analyse (omit both options to use all units) | `--cell-column`, `--cell-value` | `cell_type`, `pyramidal cell` |
| a 1-D position series (a `SpatialSeries` under `processing/behavior`) | `--position-series` | `linearized_position` |
| a table with `start_time` and `stop_time` per lap, and optionally a column of running directions (`in`, `out`) | `--intervals-table`, `--direction-column` | `trials`, `direction` |
| the track length, to set the spatial bins and the error of a random guess | `--track-length` (metres) | 1.6; otherwise the largest position |

If a name is wrong the error lists what the file has. Two-dimensional arenas, circular tracks and recordings without laps are not supported yet (see §10); the tool says so rather than guessing.

**Datasets known by name.** `neurocodes datasets` lists them. A known dataset carries the table names above, a default session, and its true geometry, which the report grades against. To add one, add a `KnownDataset` to `KNOWN` in `src/neurocodes/report/sources.py`; nothing else changes. Today only DANDI 000044 is registered. DANDI's own manifest supplies the dataset's title, citation and licence, which the report prints; the tool does not copy citations by hand.

**Streaming.** For DANDI the tool reads the public asset manifest from DANDI's S3 bucket and streams only the units, position and interval tables from the NWB file, so a 10 GB session costs a few MB and a few minutes. It sends no project data anywhere.

## 8. Reproducibility

- A report is reproducible from its folder: `config.json` holds every option, `provenance.json` the command, software versions, commit and the data's DANDI asset id and sha256.
- All randomness is seeded (`--seed`, default 0). Two runs with the same options and software give the same numbers (`tests/test_report.py` checks this on the simulation); figures may differ in the last pixel across platforms.
- To put a run's numbers on a results page, start it through `scripts/run.py` (project rule, `research/REPRODUCIBILITY.md`): `python scripts/run.py start --name <name> --data "<dataset>" --outputs "<folder>/**" -- neurocodes report ...`. The record in `research/runs/` then holds the output hashes. The example report in this folder was made that way.
- DANDI's `draft` version of a dandiset can change. The asset's sha256 in `provenance.json` says whether the file is the one you analysed.

## 9. Reading the output with care

| If the report says | It means | It does not mean |
|---|---|---|
| *curve* | The population manifold reconstructs position much better than guessing, with at least 40 place cells. | The map is exactly a line; or that other sessions behave alike. |
| *inconclusive* | Too few cells, or reconstruction near chance. | The map has no structure. |
| a loop-like feature longer than shuffled | The longest H1 bar passes the 95th percentile of a structure-free shuffle. | A loop. The shuffle null is weak; look at the figure and at panels e and f. |
| confirmed dimension bound d | At least d dimensions are needed if fields are convex, and the evidence survives held-out re-testing. | The map has dimension d. A *higher* bound than the known geometry usually points to cells with several fields, noise, or a short session. |
| unconfirmed bound higher than confirmed | Witnesses were found and tested on the same bins. | Evidence: that is selection (`docs/theory/embedding-dimension.md`). |
| relation recall close to the shuffled recall | The test cannot tell the structure from sparsity (far-apart fields never co-fire). | That the code has no receptive-field structure. |
| `skipped` | Too few place cells in that run (`--min-cells`), or the run could not be built. | A failure; the reason is in the report. |

Troubleshooting: `no session ... contains ...` — list the sessions with `neurocodes report dandi:<id> --session xyz` (the error names some). `the units table has no column ...` — name the column with `--cell-column`. `no position series` / `no table of laps` — name them with `--position-series` / `--intervals-table`. `reading NWB files needs the data extras` — `pip install -e ".[data]"`. Slow `thinned` runs — each shuffle re-infers every relation; use `--relation-shuffles 5` for a first look.

## 10. Limits and roadmap

What the tool does **not** do yet (also listed in `docs/plan.md`, section TOOL):

- **Geometry.** One-dimensional tracks only. Head-direction (a ring) and grid cells (a torus) are the next sources, because their geometry is known; then senses without a known geometry (taste, smell); non-sensory tasks last.
- **Uncertainty.** Every number is compared with shuffled spikes. There are no confidence intervals from resampling laps yet, and no loop test that keeps the track's structure.
- **Output.** Markdown, JSON and images. A single-file HTML report is planned.
- **Scale.** One session per run. Pooling sessions (as `examples/embedding_dimension_dandi_000552.py` does with Fisher's method) is not in the tool.

Everything the report states is a restatement of a documented result: the weak points listed in `docs/results-track-topology.md` (small sessions, cells with two fields, the H1 shuffle) apply to the tool's output unchanged.

## 11. For developers

- Add a **section**: write `run_<name>(rec, run, cfg) -> SectionResult` in `report/analyses.py`, add it to `SECTIONS` in `report/config.py`, call it in `report/runner.py`, and render it in `report/render.py`. A section calls an existing method; a new statistic belongs in its own module and workstream first.
- Add a **source**: return a `TrackRecording` from `report/sources.py` (spikes, labels, position along the axis, laps with direction, track length, known geometry).
- Defaults come from `neurocodes.pipeline.DEFAULTS`; the tool never copies them (`tests/test_report.py::test_config_defaults_follow_the_package`).
- Tests run offline on a simulated session: `pytest tests/test_report.py -q`.
