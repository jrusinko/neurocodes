# neurocodes documentation

neurocodes is a Python package for asking what the *combinatorics of co-firing* says about the geometry of a population's receptive fields: which fields overlap, nest or are disjoint, what shape the population's map has, and how many dimensions it needs. It works on real, noisy spike recordings (NWB files, the DANDI Archive) and needs only NumPy for the analysis.

It can be used two ways:

- **One command** turns a recording into a report folder (summary in plain language, technical details, uncertainty, figures, provenance): `neurocodes report dandi:000044 --out report/`.
- **A Python library** (`import neurocodes as nc`) for your own analyses: codes, the neural ideal and its canonical form, noise-robust relation tests, simulation, the map's shape and the embedding-dimension bound.

| Page | Read it to |
|---|---|
| This page | install, check the install, and run a first example in five minutes |
| [User guide](user-guide.md) | use the `neurocodes report` command: every option, the report folder, a worked example on a real DANDI session, your own NWB files |
| [Python API](api.md) | call the package from Python: terms, three worked examples, and a reference to every public name |
| [Changelog](CHANGELOG.md) | see what changed between versions, and the versioning policy |
| [Example report](example-report/report.md) | see what a report looks like (DANDI 000044, one session, inbound laps) |

## Install

Python 3.10 or later. The package is not on PyPI yet; install it from GitHub (while the repository is private, this needs a GitHub account with access to it). Pin a release for work you will publish, so the analysis can be repeated with the same code:

```bash
pip install "neurocodes[report] @ git+https://github.com/jrusinko/neurocodes@v0.2.0"   # a release
pip install "neurocodes[report] @ git+https://github.com/jrusinko/neurocodes"          # the latest code
```

Choose the extras you need:

| Install | Adds | Needed for |
|---|---|---|
| `neurocodes` | NumPy only | the Python library, simulations, `neurocodes report simulated --figures none` |
| `neurocodes[data]` | pynwb, h5py, remfile | reading NWB files, streaming sessions from DANDI |
| `neurocodes[viz]` | matplotlib | figures (`neurocodes.viz`, the report's figures) |
| `neurocodes[report]` | both of the above | everything the `neurocodes report` command can do |
| `neurocodes[dev]` | pytest, ruff, build, matplotlib | working on the package itself |

If a run needs an extra that is missing, the command stops before loading or computing anything and prints the `pip install` line that fixes it.

To work on the code instead, clone the repository and install it in editable mode:

```bash
git clone https://github.com/jrusinko/neurocodes && cd neurocodes
pip install -e ".[report,dev]"
pytest -q
```

## Check the install

[`check_install.py`](check_install.py) checks an installation without downloading anything: the version, that every module imports, a small exact computation, the `neurocodes` command, and one simulated report (with figures if matplotlib is installed). It needs no checkout of the repository: download the one file and run it.

```bash
python check_install.py            # about 30 s
python check_install.py --fast     # a few seconds, skips the report
```

Each line says PASS or FAIL; the last line says whether all checks passed. Continuous integration runs the same script on every pull request, on Linux and Windows, from a freshly built package with and without the extras.

## Five-minute start

From the command line, with no download:

```bash
neurocodes report simulated --quick --directions in --out demo/
```

This simulates a rat running laps on a 1.6 m track with known place fields, analyses one running direction, and writes `demo/report.md`. `--quick` uses 5 shuffles instead of 20: a fast look, not a result to quote. Then try a real session from the DANDI Archive (streams a few MB of tables from a 10 GB file, about 5 minutes):

```bash
neurocodes report dandi:000044 --directions in --out report/
```

From Python:

```python
import neurocodes as nc

code = nc.NeuralCode(["001", "010", "110"])        # three neurons; "110" = neurons 0 and 1 fire together
print(sorted(p.describe() for p in nc.canonical_form(code)))
```

```text
['U_0 ∩ U_2 = ∅', 'U_0 ⊆ U_1', 'U_1 ∩ U_2 = ∅', 'X ⊆ U_1 ∪ U_2']
```

`U_0 ⊆ U_1` says neuron 0's receptive field lies inside neuron 1's, because neuron 0 never fires without neuron 1; the [Python API page](api.md#worked-example-1-the-canonical-form-of-a-small-code) explains each relation and continues with simulated place cells end to end.

## Getting help

- `neurocodes --help`, `neurocodes report --help` (every option with an example), `neurocodes sections`, `neurocodes datasets`.
- `help(nc.analyze_place_cells)` and the other docstrings in Python.
- Problems and questions: open an issue on the GitHub repository.

## Citing

If you use neurocodes, cite the repository (with the version from `neurocodes --version`) and the papers behind the method you used; the report's provenance file records the version and options of each run. The neural ring and canonical form are due to Curto, Itskov, Veliz-Cuba and Youngs (*Bulletin of Mathematical Biology*, 2013); the package's design follows the *Neural Ideals in SageMath* package of Petersen, Youngs, Kruse, Miyata, Garcia and García Puente ([arXiv:1609.09602](https://arxiv.org/abs/1609.09602)).
