# Changelog

What changed in each version of the `neurocodes` package, for people who use it. Research results are recorded elsewhere (`docs/results-*.md`, the claim register); this file lists changes to what the package does and how it is called.

## Versioning policy

- The version is `MAJOR.MINOR.PATCH`, kept in one place (`__version__` in `src/neurocodes/__init__.py`); `neurocodes --version` prints it and every report records it in `provenance.json`.
- While the major version is 0, a **minor** release (0.2, 0.3, ...) may change the public API or a default when the research requires it; a **patch** release (0.1.1, ...) only fixes bugs and adds things without changing results.
- **Public API** means the names documented in [api.md](api.md): the top-level `neurocodes` namespace, `neurocodes.report`, `neurocodes.data`, `neurocodes.viz` and the `neurocodes` command. Other modules belong to active research workstreams and may change in any release.
- A change to a **default** that alters numbers (for example the relation test, `relation_test`) is always a minor release, is listed here with the reason, and is recorded in the project's decision log.
- Each release gets a git tag `vX.Y.Z`. The package goes on PyPI once it is complete; until then, install a release with `pip install "neurocodes[report] @ git+https://github.com/jrusinko/neurocodes@vX.Y.Z"`.

## Unreleased

Open-field data and the torus test; loop counts with confidence. No existing result and no default of a track report changed: `relation_test` stays `poisson`, and the default sections of a track report are still `map`, `relations`, `dimension`.

- **Figshare.** New module `neurocodes.data.figshare`: `article` reads an article's public record (DOI, version, licence, files and MD5s); `download_article` downloads into a new or empty folder, checks size and MD5, and writes `figshare-record.json` with each file's SHA-256; `verify_folder` repeats the checks on a folder filled by hand; `load_npz_safely` opens `.npz` archives with object arrays using an allow-list unpickler (NumPy arrays only), so a data file cannot run code.
- **Gardner et al. 2022 grid cells.** New module `neurocodes.data.gardner2022`: the pinned Figshare record (article 16764508 v6), session windows copied from the authors' code, running periods (2.5 cm/s), and `load_grid_module(folder, "R1-day1")`, which checks the zip's MD5 and reads one module without extracting anything.
- **Report.** Datasets `figshare:16764508` (alias `gardner2022`) and `simulated-torus`; new section `shape` (Betti numbers of the co-firing complex across thresholds on random cell subsets, shifted null, window and false-positive diagnostics; `neurocodes.report.openfield`). New options `--data-dir`, `--download`, `--min-speed`, `--max-cells`, `--subsets`. `--sections all` means the three track sections. `neurocodes datasets` lists the Figshare dataset.
- **Loop counts with confidence (provisional).** New module `neurocodes.report.bands` (`loop_bands`, `LoopBands`): both options of `docs/theory/barcode-band.md` (T4) side by side, the exact KL box (valid if time bins are independent) and the lap/block bootstrap (approximate), giving certified and possible loop counts and matched bars for the co-firing ratio filtration of groups of up to 3 cells. Shown for track maps (unit: lap) and the head-direction ring report (unit: 60 s block): figure `figures/loops_<run>.png`, a table under "Loops with confidence (provisional)", one summary sentence, and `loop_bands` in `results.json`. New options `--band-level` (0.95), `--band-resamples` (400), `--band-max-cells` (60). No existing number changed. User guide §7c.
- **Fixed.** A merge of two branches dropped the open-field options (`data_dir`, `download`, `min_speed`, `max_cells`, `subsets`), the default `sections` of a track report and the route to the open-field report, so every report failed to start; restored, with user guide §7b.
- **Bands for the map figure's own barcode (provisional).** `neurocodes.report.lift_bands`: the same two options for the flag complex of the lap-conditioned lift, down to log-lift 0 (note Section 10): the exact lap box (Theorem B6; valid, but certifies nothing below about 10^4 laps, so the report says *not certified*) and the lap/block bootstrap (Proposition B7), computed for the prior-free lift with the prior's largest effect stated. The report labels the two conditions of Theorem B4-F (overlaps above chance; the flag complex can fill a real loop). Figure `figures/loops_lift_<run>.png`, `lift_bands` in `results.json`, guide §7c. No existing number changed.

## 0.2.0 (4 December 2026)

First tagged release (`v0.2.0`; the tag `v0.2.1` points at the same commit and the same code). Not on PyPI: the package goes there once it is complete. Install with `pip install "neurocodes[report] @ git+https://github.com/jrusinko/neurocodes@v0.2.0"`.

Packaging, so that other labs can install and use the package. No result and no default changed: `relation_test` stays `poisson`.

- **Install.** Extras `report` (= `data` + `viz`, everything the report command uses) and `all`; `dev` now includes `build` and matplotlib. The version is read from `__version__` only (it was written in two places). Package metadata: classifiers, keywords, project links.
- **Source distribution** holds the package, README, license and this changelog only. Before, it also carried the research notes, the manuscript, the agent instructions and the figures.
- **Public API.** The top-level namespace now also exports the end-to-end entry points: `analyze_place_cells`, `PlaceAnalysis`, `shuffle_test`, `simulate_linear_track`, `simulate_open_field`, `SimulatedSession`, `track_topology`, `TrackTopology`, `dimension_lower_bound`, `DimensionReport`. `neurocodes.data` exports `load_session`, `Session`, `list_assets`, `asset_url`, `list_dandisets`, `dandiset_metadata`, `search_dandisets`, `Asset`. Existing import paths still work.
- **Report tool.** A run that needs a missing extra (matplotlib for figures, pynwb/h5py/remfile for NWB and DANDI) now stops before loading or computing anything, with exit status 2 and the `pip install` line that fixes it; `--dry-run` lists what is missing. Before, a bare install computed for a while and then crashed with a traceback while drawing the first figure, writing nothing. `config.json` is read and written as UTF-8, and `provenance.json` lists output files with forward slashes on every platform.
- **Documentation.** [Documentation home](README.md) (install, extras, five-minute start), [Python API](api.md) (terms, three worked examples checked by the tests, reference generated from the docstrings by `api_reference.py`), this changelog, and [`check_install.py`](check_install.py), which checks an installation.
- **Continuous integration.** A `package` job builds the sdist and wheel, checks what the sdist contains, installs the wheel bare and the sdist with `[report]` in fresh environments outside the checkout, and runs `check_install.py`, on Linux (Python 3.10 and 3.13) and Windows (Python 3.12).

## 0.1.0 (1 December 2026)

First version: pure-Python neural codes, canonical form and RF relations; the statistical canonical form for noisy spikes; place-cell pipeline validated on DANDI 000044. Later additions before versioning started (calibrated relation tests, dropout-aware containment, threshold sweeps, convexity certificates, interval codes, embedding dimension, map topology, the `neurocodes report` command) are described in `docs/plan.md` and the results pages.
