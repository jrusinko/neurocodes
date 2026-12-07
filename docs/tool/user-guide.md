# User guide: the `neurocodes` report tool

*TOOL workstream, 3 December 2026 (install section updated 4 December). Code: `neurocodes.cli`, `neurocodes.report`. Tests: `tests/test_report.py`, `tests/test_report_package.py`. Documentation home: [README.md](README.md); Python API: [api.md](api.md).*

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
pip install "neurocodes[report] @ git+https://github.com/jrusinko/neurocodes"   # report = data + viz extras
neurocodes --version
neurocodes sections                 # what can be run
neurocodes datasets                 # datasets known by name
```

Python 3.10 or later. The extras, a check of the installation (`check_install.py`) and an editable install for working on the code are on the [documentation home](README.md#install). Without the `data` extra only the simulation source works; without `viz` there are no figures, so run with `--figures none`. If an extra a run needs is missing, the tool stops at once, before loading anything, and prints the `pip install` line that fixes it; `--dry-run` lists it too.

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

## 4. Worked example: one session of DANDI 000044

DANDI 000044 holds recordings from rat hippocampal area CA1 while rats ran back and forth on a 1.6 m linear track, so the true geometry is a line and the report can be graded. This example takes the tool's default session (rat Achilles, 25 October 2013), the inbound laps, and runs both relation tests so that the option is visible:

```bash
neurocodes report dandi:000044 --directions in --relation-test poisson,thinned --cache cache044 --out docs/tool/example-report
```

It took 290 s on 4 cores (map 14 s, relations 34 s with `poisson` and 174 s with `thinned`, dimension 63 s). The whole report is in [`example-report/`](example-report/report.md), made through `scripts/run.py` (run record `research/runs/20261203T235539Z-tool-example-dandi-000044.json`, clean working tree). To check it, `python scripts/run.py reproduce 20261203T235539Z-tool-example-dandi-000044`.

**Step 1: read the summary (first page of `report.md`).** It says that 120 pyramidal cells were recorded, 46 of them place cells in the inbound laps (49 laps), and gives three answers:

1. *Shape.* "The population's activity lies along a curve: reading position off that curve, with no use of position or time order, is off by 9 cm (median), against about 40 cm for a random guess." The rule behind this reading is printed under *How to read the summary*: at least 40 place cells (46 here) and an error at most half that of guessing (9 cm against 40 cm). The cell order recovered from co-firing alone matches the order of the fields (|ρ| = 0.86, against 0.13 for shuffled spikes).
2. *Loops.* "A loop-like feature in the co-firing nerve is longer than in shuffled data (0.73 against 0.58)", followed by the warning that the shuffle null is weak. Look at panels e and f of the map figure: the field nerve (f) has one piece and no loop at the 30% threshold, and the long H1 bar in the spikes is the case `docs/results-track-topology.md` (point 3) describes. The summary does not say "loop".
3. *Dimension.* The confirmed lower bound is **1**, consistent with the known line, while the same cells tested without held-out confirmation give 2. That gap is the reason the report keeps both: witnesses found and tested on the same bins overstate.

**Step 2: check the numbers against the project's results page.** These numbers are the Achilles inbound row of `docs/results-track-topology.md` (46 cells, 49 laps, 9 cm, |ρ| 0.86 against 0.13, longest H1 bar 0.73 against 0.58), because the tool calls the same code with the same seed. A report that disagrees with a results page for the same session should be treated as a bug.

![The map, inbound laps](example-report/figures/map_in.png)

*From `example-report/figures/map_in.png`. (a) fields and dropout; (b) co-firing pairs drawn over the track; (c) layout of the co-firing nerve; (d) population manifold; (e, f) barcodes; (g, h) position read off the manifold against true position, on average and on single laps.*

**Step 3: compare the two relation tests.** The key numbers table shows `poisson: 20% (5%); thinned: 3% (0%)`: the share of relations implied by the measured fields that the method recovers from spikes alone, with the share under shuffled spikes in brackets. The bin-level test recovers more, the calibrated one is much stricter (precision 86% against 89% among the relations each reports). Both beat the shuffles; with 20 shuffles the smallest possible empirical p-value is 1/21 = 0.048, which is what both show, so run `--relation-shuffles 200` before quoting a p-value. Which test should be the default is the open decision Q-1; the tool reports both and changes nothing.

**Step 4: see how sure we are.** Section 4 of the report lists every headline number beside what shuffled spikes give (for example, the confirmed dimension bound never exceeds 1 on 20 shuffles, the unconfirmed one reaches 3). It also says what is *not* covered: no resampling confidence intervals yet.

**Step 5: repeat or vary.** The report folder contains `config.json`. Re-run with another direction and a different number of shuffles by overriding what you want to change:

```bash
neurocodes report --config docs/tool/example-report/config.json --directions out --shuffles 100 --out report-out/
```

or run another session of the same dandiset with `--session Buddy`. `neurocodes report dandi:000044 --session Buddy --dry-run` prints which session it would use, without running anything.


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

If a name is wrong the error lists what the file has. Two-dimensional arenas from NWB files, circular tracks and recordings without laps are not supported yet (see §10); the tool says so rather than guessing. Open-field grid-cell data from Figshare is supported (§7b).

**Datasets known by name.** `neurocodes datasets` lists them. A known dataset carries the table names above, a default session, and its true geometry, which the report grades against. To add one, add a `KnownDataset` to `KNOWN` in `src/neurocodes/report/sources.py`; nothing else changes. Registered: DANDI 000044 (track), 000939 and 000056 (head direction, §7a). DANDI's own manifest supplies the dataset's title, citation and licence, which the report prints; the tool does not copy citations by hand.

**Streaming.** For DANDI the tool reads the public asset manifest from DANDI's S3 bucket and streams only the units, position and interval tables from the NWB file, so a 10 GB session costs a few MB and a few minutes. It sends no project data anywhere.

## 7a. Head-direction recordings (a ring)

*Added 4 December 2026 (DATA/TOOL). Code: `neurocodes.ring`, `neurocodes.report.ring_report`. Results: `docs/results-head-direction.md`.*

When the recording measures **head direction** (an angle, so the stimulus space is a circle), the report asks one question: *can the ring be found from spikes alone?* DANDI 000939 and 000056 are known to the tool, so one word is enough:

```bash
neurocodes report dandi:000939 --out hd/                      # default session A5801-200924
neurocodes report dandi:000056 --session Mouse12-120806 --out hd12/
neurocodes report dandi:000939 --cell-sets sharp,flagged,all   # add every unit as a control (slow)
neurocodes report hd.nwb --variable head_direction --angle-series head-direction --epoch wake
neurocodes report simulated --variable head_direction --sim n_cells=20   # no download
```

From Python: `ReportConfig(dataset="dandi:000939", cell_sets=("sharp",), shuffles=10)` with `run_report`, or the analysis alone with `neurocodes.ring.ring_analysis(recording)`.

**Terms.**

- **Tuning curve, vector length, preferred direction.** A cell's mean rate at each head direction (10° bins); the vector length $R\in[0,1]$ is 1 when every spike comes at one angle; the preferred direction is that angle.
- **Field arc.** The arc around the tuning curve's peak where the rate is at least 30% of the way from its minimum to its maximum.
- **Cell sets** (`--cell-sets`). `sharp`: $R\ge0.6$ and peak ≥ 1 Hz (primary); `flagged`: the authors' head-direction flag; `tuned`: $R\ge0.3$; `all`: every unit. The first set is the primary one and also gets the dimension bound.
- **Betti curve.** Pieces and loops $(\beta_0,\beta_1)$ of the co-firing complex estimated from spikes at thresholds $r=0.1,\dots,0.9$. A circle has $(1,1)$.
- **Ring coordinate.** The angle of the population's activity laid out in two dimensions (Isomap), compared with head direction after the best rotation and reflection.
- **Window.** The range of thresholds for which Theorem T1 (`docs/theory/loop-recovery.md`) guarantees the loop, estimated from the measured arcs. *Closed* means the theorem does not apply to the recording.
- **Verdict.** *Recovered*: one loop at two or more neighbouring thresholds (never in shuffles there) **and** a ring coordinate within 45° (half of chance) including its 95% interval, below every shuffle. *Partly*: one of the two. *Not recovered*: neither.

**Options.** `--variable track|head_direction` (default: the known dataset's), `--cell-sets`, `--epoch` (part of the epoch label; default the awake epoch with most tracking, never sleep or stimulation), `--angle-series`, `--ring-param NAME=VALUE` (any of `neurocodes.ring.RING_DEFAULTS`, e.g. `bin_size=0.05`), `--shuffles`, `--dimension-shuffles`, `--ratios`, `--dimension-max-size`. The relation scan (`relations`) assumes interval fields on a line and is not run for a circle.

**Worked example (DANDI 000939, A5801-200924; run `20261204T211426Z-tool-ring-report-dandi-000939`).** `neurocodes report dandi:000939 --cell-sets sharp,flagged,all` streams the session (12.7 GB file, a few MB read), picks the `wake_square` epoch (2411 s tracked) and finds 15 sharp cells among 46 units. Their arcs are 60° wide (median), none over half the circle, and cover it.

1. *Betti curve.* $(1,1)$ at $r=0.1$ and $0.4$–$0.9$; two and three loops at $0.2$, $0.3$. Shuffles give $(1,0)$ everywhere. Loop: yes.
2. *Ring coordinate.* Median error 17.4° (95% interval 15.7°–19.0°); shuffles 81° or more. Ring coordinate: yes. Verdict: **recovered**.
3. *Theory check.* Window $(2.77, 0.00)$: closed. T1 does not certify the loop here; it is a numerical finding (graded tuning curves are not arcs).
4. *Control.* With all 46 units the loop is filled at every threshold (untuned cells co-fire with everyone, breaking the good-cover condition), while the ring coordinate (14.1°) is unchanged.

Read the result as: *the spikes contain the ring; the algebraic loop count sees it with these 15 cells at most thresholds; no theorem guarantees it for this recording.*

**Cost.** One session with two cell sets takes 1–3 minutes; `all` with 50–60 units adds 7–8 minutes. When running several sessions in parallel set `OMP_NUM_THREADS=1`.

## 7b. Grid cells and the torus (open-field data)

A second kind of recording is supported: cells in an **open field** (a 2-D arena) whose population should describe a known shape. The first such dataset is the grid-cell recording of Gardner et al. 2022, which is on Figshare, not DANDI.

**Terms.**

- **Grid module.** A group of grid cells with the same grid spacing and orientation. In the arena each cell fires on the corners of a triangular lattice; what differs between cells of a module is the lattice's offset, the cell's *phase*.
- **Torus.** The phases of a module live on a doughnut-shaped surface: moving one lattice step in either direction brings you back to the same phase. In the space of phases each cell has a single firing field.
- **Betti numbers** (b0, b1, b2). The number of pieces, independent loops and enclosed hollows of a shape. A torus has (1, 2, 1); a circle (1, 1, 0); a filled-in blob (1, 0, 0).
- **Co-firing complex at threshold r.** One vertex per cell; a set of up to 4 cells is a face when the cells fire together more than r times the rate expected from their parts (`estimate_complex`, `docs/theory/embedding-dimension.md`). Sets of 4 are needed to see a hollow.
- **Window.** The range of thresholds r for which the complex has the true shape. The loop-recovery theorem (T1, `docs/theory/loop-recovery.md`, proof-reviewed) says the window exists when the fields overlap generously and cells rarely fire outside their fields; it is not visible directly in the data, so the report scans several r (a barcode).
- **Cell subset.** Exact homology of complexes of 100 or more cells is too slow, so the report draws random subsets of `--max-cells` cells (default 60) and computes the Betti numbers of each.
- **False-positive proxy.** The share of a cell's active time bins spent outside its own fields in the arena. It uses position, but only to judge the noise, never to build the complex.

**Running it.**

```bash
neurocodes report figshare:16764508 --session R1-day1 --data-dir data/figshare-16764508 --download --out report-R1/
```

`--download` fetches the 320 MB zip into `--data-dir` (which must be new or empty) and checks its MD5 against the Figshare record (article 16764508, version 6, DOI 10.6084/m9.figshare.16764508.v6) before anything is read. If Figshare is not reachable from the machine running the analysis, download the zip by hand into a folder and pass that folder; it is checked the same way. The archives in the zip are read in place, never extracted, and their pickled arrays are opened by an unpickler that builds NumPy arrays only. Sessions: `R1-day1`, `R2-day1`, `R3-day1`, the same with `day2`, `Q1`, `Q2`, `S1` (open field; add `-WW` for the wagon-wheel track). Session times are copied from the authors' code, and only running periods (above 2.5 cm/s, the authors' threshold) are analysed. `--max-cells`, `--subsets`, `--ratios`, `--shuffles` and `--param` (bin size, smoothing, activity threshold) work as for track data.

**Worked example: a simulated module where the answer is known.** `simulated-torus` simulates a grid module with phases spread over the torus (30 minutes in a 1.5 m box, Poisson spikes). Run 20261205T021145Z-tool-example-simulated-torus:

```bash
neurocodes report simulated-torus --sim n_cells=60 --seed 1 --ratios 0.3,0.4,0.5 --shuffles 0 --out results/tool-example-simulated-torus
```

1. *Binary code.* 50 ms bins, rates smoothed over 0.2 s, a cell active at 0.3 of its own peak: 35,999 bins, 8.73 of 60 cells active per bin.
2. *Complex at each threshold.* At r = 0.4 the complex has 60 vertices, 1,015 pairs, 8,171 triples and 46,967 sets of four.
3. *Betti numbers.* r = 0.3 gives (1, 1, 1): one loop is missing because some real overlaps are thin and fall below the threshold. r = 0.4 and r = 0.5 give (1, 2, 1), the torus. The report says **recovered** at r = 0.4, 0.5.
4. *Diagnostics.* Pair ratios spread widely (10th percentile 0.08, 90th 3.42): cells either clearly co-fire or clearly avoid each other. The false-positive proxy is 0.17 (median).

The same run with subsets of 40 cells finds the two loops but not the hollow. In 8 simulated modules of 40 cells the full torus never appeared, while 3 of 4 modules of 60 cells and 2 of 2 of 80 cells gave it at some threshold (run 20261204T210400Z-data-survey-torus-calibration, `docs/data-survey-grid-torus.md`). That is why the default subset is 60 cells.

**Reading the result.** *recovered* means (1, 2, 1) at some threshold in every subset; *partly*, in some subsets; *not recovered*, in none. A miss is not evidence against a torus: too few cells or thin overlaps give extra loops, and cells that fire outside their fields fill loops and hollows in. Compare the pair-ratio spread and the false-positive proxy with the example above. For the real data, see `docs/data-survey-grid-torus.md`.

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

Troubleshooting: `no session ... contains ...` — list the sessions with `neurocodes report dandi:<id> --session xyz` (the error names some). `the units table has no column ...` — name the column with `--cell-column`. `no position series` / `no table of laps` — name them with `--position-series` / `--intervals-table`. `reading NWB files needs ...` — `pip install "neurocodes[data]"` (from a checkout: `pip install -e ".[data]"`). `figures need matplotlib` — `pip install "neurocodes[viz]"`, or `--figures none`. Slow `thinned` runs — each shuffle re-infers every relation; use `--relation-shuffles 5` for a first look.

## 10. Limits and roadmap

What the tool does **not** do yet (also listed in `docs/plan.md`, section TOOL):

- **Geometry.** One-dimensional tracks, head direction (a ring, §7a) and open-field grid modules through the `shape` section (a torus, §7b); then senses without a known geometry (taste, smell); non-sensory tasks last.
- **Uncertainty.** Every number is compared with shuffled spikes. There are no confidence intervals from resampling laps yet, and no loop test that keeps the track's structure.
- **Output.** Markdown, JSON and images. A single-file HTML report is planned.
- **Scale.** One session per run. Pooling sessions (as `examples/embedding_dimension_dandi_000552.py` does with Fisher's method) is not in the tool.

Everything the report states is a restatement of a documented result: the weak points listed in `docs/results-track-topology.md` (small sessions, cells with two fields, the H1 shuffle) apply to the tool's output unchanged.

## 11. For developers

- Add a **section**: write `run_<name>(rec, run, cfg) -> SectionResult` in `report/analyses.py`, add it to `SECTIONS` in `report/config.py`, call it in `report/runner.py`, and render it in `report/render.py`. A section calls an existing method; a new statistic belongs in its own module and workstream first.
- Add a **source**: return a `TrackRecording` from `report/sources.py` (spikes, labels, position along the axis, laps with direction, track length, known geometry).
- Defaults come from `neurocodes.pipeline.DEFAULTS`; the tool never copies them (`tests/test_report.py::test_config_defaults_follow_the_package`).
- Tests run offline on a simulated session: `pytest tests/test_report.py tests/test_report_package.py -q`.
- The public Python API (what a lab imports) is listed in [api.md](api.md). Exporting a new name: add it to `__all__`, run `python docs/tool/api_reference.py` to regenerate the reference, and list it in the [changelog](CHANGELOG.md). The tests fail if a public name is missing from api.md or the reference is stale, and they run every Python example on the documentation pages and compare its output with the page.
- Packaging: the version lives only in `src/neurocodes/__init__.py`; the `package` job in CI builds the sdist and wheel, installs them outside the checkout and runs `check_install.py`.
