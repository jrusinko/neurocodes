# neurocodes

Neural codes, neural ideals and receptive-field structure from real spike data.

The question this package is built around: given recordings of neurons responding to a sensation, what can the *combinatorics of co-firing* tell us about the geometry of the receptive fields, and so about how the brain models the stimulus? For hippocampal place cells the receptive fields are regions of space, and algebraic tools (the neural ring and neural ideal of Curto, Itskov, Veliz-Cuba and Youngs) recover their intersection pattern from spikes alone. This package makes that pipeline work on real, noisy recordings. Place cells are the test case where the answer can be checked, before the pipeline is applied to senses such as taste and smell, where it cannot.

It continues the honors work of Colleen Boucher (HWS, 2022; [Neural-Ideal-Experimental-Pipeline](https://github.com/CBoucher99/Neural-Ideal-Experimental-Pipeline)). It builds on the *Neural Ideals in SageMath* package of Petersen, Youngs, Kruse, Miyata, Garcia and García Puente (ICMS 2018, [arXiv:1609.09602](https://arxiv.org/abs/1609.09602)). Everything here is pure Python with NumPy, so no computer-algebra system is needed.

## What it does

```
DANDI / NWB --> spikes + stimulus --> binary code --> canonical form / RF relations --> compare with measured fields --> figures
```

| Module | Contents |
|---|---|
| `neurocodes.code` | `NeuralCode`: codewords as sets of neurons, *with counts*, filtering, restriction, maximal codewords |
| `neurocodes.algebra` | pseudo-monomials, canonical form (iterative algorithm, checked against the definition), RF relations, variety |
| `neurocodes.noise` | **statistical canonical form**: minimal RF relations whose violations are significantly rarer than if neurons fired independently |
| `neurocodes.convexity` | denoised code V(SCF), local obstructions to convexity (mandatory codewords), and margin certificates for each obstruction ([theory](docs/theory/margin-certificates.md)) |
| `neurocodes.binarize` | bins restricted to laps/trials, smoothed rates, activity relative to each neuron's own peak (an isolated stray spike is not activity) |
| `neurocodes.place` | rate maps, Skaggs information, place fields, and the code of the field cover (the ground truth) |
| `neurocodes.compare` | relation recall/precision against ground truth, by relation type and among relations the data could detect; circular-shift null |
| `neurocodes.pipeline` | `analyze_place_cells` and `shuffle_test`, the end-to-end analysis |
| `neurocodes.data` | DANDI search and asset URLs (API-free, via the public S3 manifests), NWB loading with streaming |
| `neurocodes.topology` | the shape of the space a code maps: dropout-robust co-firing nerve, barcodes with a shuffle null, nerve layout, population manifold, stimulus reconstructed from spikes ([results](docs/results-track-topology.md)) |
| `neurocodes.viz` | place-field cover (the 1-D Venn diagram), pairwise relation map, null distribution, 2-D field outlines, the eight-panel track-map figure (`plot_track_topology`) |
| `neurocodes.report`, `neurocodes.cli` | the `neurocodes` command: one run on a recording writes a report folder (plain-language summary, technical details, uncertainty, figures, options and software versions) ([user guide](docs/tool/user-guide.md)) |
| `neurocodes.simulate` | simulated place cells on a track or in a box, with known fields and adjustable noise |

## Install and run

Documentation for users (install, extras, a five-minute start, the Python API, the changelog) starts at [`docs/tool/README.md`](docs/tool/README.md).

```bash
pip install "neurocodes[report] @ git+https://github.com/jrusinko/neurocodes"   # the package, with NWB reading and figures
```

To work on the code, from a checkout:

```bash
pip install -e ".[report,dev]"
pytest -q
python examples/place_cells_dandi_000044.py         # streams a few MB from DANDI; writes results/
python examples/place_cells_dandi_000044.py --all   # all sessions
```

One command takes a recording (a DANDI session, an NWB file, or a simulation) to a report folder:

```bash
neurocodes report dandi:000044 --out report/       # map shape, dimension bound, relations, uncertainty, figures
neurocodes report simulated --quick --out demo/    # no download, about a minute
neurocodes report --help                           # every option; see docs/tool/user-guide.md
```

From Python ([API guide and reference](docs/tool/api.md)):

```python
from neurocodes import NeuralCode, canonical_form
cf = canonical_form(NeuralCode(["001", "010", "110"]))
sorted(p.describe() for p in cf)
# ['U_0 ∩ U_2 = ∅', 'U_0 ⊆ U_1', 'U_1 ∩ U_2 = ∅', 'X ⊆ U_1 ∪ U_2']
```

## How noise is handled

An exact RF relation says a pattern of co-firing *never* happens, and one stray spike breaks it. Three layers deal with this:

1. **Where and when to bin.** Bins are laid only inside laps or trials, not across a whole session. The 2022 pipeline's 1-second grid over the whole recording produced 99% silent bins and every possible codeword.
2. **What counts as active.** Spikes are smoothed (Gaussian, 0.2 s by default). A neuron is active when its rate reaches 30% of its own peak, which is the same rule used to define a place field. One isolated spike does not reach it.
3. **Which relations to believe.** For each candidate relation the observed number of violations is compared with the number expected if neurons fired independently at their observed rates. A relation is accepted only when violations are much rarer than that (≤ 0.3×) and the Poisson tail probability is ≤ 10⁻³. Only minimal relations are kept, as in the canonical form. With clean data and enough of it, this recovers the exact canonical form. With too little data a relation cannot be certified, and the comparison reports how many true relations were even detectable.

## Results so far

See [`docs/results-place-cells.md`](docs/results-place-cells.md) for real CA1 recordings (DANDI 000044, 1.6 m linear track) and simulations. [`docs/next-sense-taste.md`](docs/next-sense-taste.md) covers data availability and a plan for taste.

The theory behind the noise handling (what the statistical canonical form estimates, which relations survive which kind of noise, thresholds, and calibration) is in [`docs/theory/statistical-canonical-form.md`](docs/theory/statistical-canonical-form.md), summarised with a literature review and open problems in [`docs/research-update-2026-12.md`](docs/research-update-2026-12.md). Containment relations under dropout (the dropout-aware Type-2 test in `neurocodes.dropout`) are treated in [`docs/theory/dropout-containment.md`](docs/theory/dropout-containment.md). The current to-do list is [`docs/plan.md`](docs/plan.md). Hypotheses about the shape and dimension of sensory maps, with experiments that would test them (a living list of proposals, not planned work), are in [`docs/experiments/hypotheses.md`](docs/experiments/hypotheses.md).

## Working on the project

Research threads and agents start from [`AGENTS.md`](AGENTS.md) (rules, where things are) and `python scripts/resume.py` (current state). The live dashboard is [`research/STATE.md`](research/STATE.md); evidence tiers and the review log are in [`research/EVIDENCE.md`](research/EVIDENCE.md).

## License

MIT. Part of the algorithmic design follows the MIT-licensed *Neural Ideals in SageMath* (© 2016 Ethan Petersen); no code from it is copied.
