# Python API: what a lab imports

This page is for people who want to call neurocodes from their own Python code instead of (or as well as) the `neurocodes report` command. It explains the terms, shows three worked examples whose output is checked by the test suite, and ends with a reference to every public name, generated from the docstrings.

- Install: see [the documentation home](README.md#install).
- The command-line tool and its report folder: [user guide](user-guide.md).
- What changed between versions: [changelog](CHANGELOG.md).

## Terms

- **Neuron index.** Neurons are numbered 0, 1, ..., n − 1 in the order you pass them. `labels=` attaches your own names (for example NWB unit ids); results then print with those names.
- **Codeword.** The set of neurons active in one time bin. `NeuralCode(["001", "010", "110"])` reads strings left to right as neurons 0, 1, 2, so `"110"` is the codeword {0, 1}. A `NeuralCode` also stores how many times each codeword was seen.
- **Receptive field** `U_i`. The set of stimuli (for place cells, positions) at which neuron *i* fires.
- **Receptive-field (RF) relation.** A statement about the fields implied by which codewords never occur, of three types: `U_i ∩ U_j = ∅` (the fields are disjoint, Type 1), `U_i ⊆ U_j ∪ ...` (containment, Type 2), and `X ⊆ U_i ∪ ...` (these fields cover the whole stimulus space, Type 3).
- **Canonical form.** The minimal set of RF relations that implies all the others (Curto, Itskov, Veliz-Cuba and Youngs, 2013). `canonical_form` computes it exactly from a code.
- **Violation.** A time bin whose codeword contradicts a relation (for `U_0 ⊆ U_2`: neuron 0 active, neuron 2 silent). With real spikes almost every relation is violated a few times, so the package asks whether violations are much *rarer* than if neurons fired independently. The default test (`relation_test="poisson"`) accepts a relation when the observed violations are at most 0.3 times the expected number and the Poisson tail probability is at most 10⁻³. Calibrated tests that allow for bursts (`"thinned"`, `"episodes"`, `"shift"`) are options; which one should be the default is an open project decision.
- **Units.** Times in seconds, positions in metres, rates in Hz.

## What is stable

| Layer | Import | Promise |
|---|---|---|
| Core | `import neurocodes as nc`, the names listed under [Reference](#reference) | Stable within a minor version (for example 0.2.x). Any change to a name, argument or default is listed in the [changelog](CHANGELOG.md). |
| Report tool | `neurocodes.report`, the `neurocodes` command | Same as the core. Options are added, not renamed; a saved `config.json` keeps working within a minor version. |
| Data and figures | `neurocodes.data` (needs `[data]`), `neurocodes.viz` (needs `[viz]`) | Same as the core. |
| Research modules | `neurocodes.dropout`, `neurocodes.interval`, `neurocodes.taste`, `neurocodes.boolean`, `neurocodes.predictions`, `neurocodes.threshold` (beyond the three names re-exported), ... | Importable and documented in their docstrings, but under active research: they may change in any release. |

The package is at version 0.x: the project is young, and a minor version (0.2, 0.3, ...) may change the core when the research requires it. Those changes are always listed, with the reason, in the changelog.

## Worked example 1: the canonical form of a small code

Three neurons. We saw neuron 2 alone, neuron 1 alone, and neurons 0 and 1 together, and never the silent codeword.

```python
import neurocodes as nc

code = nc.NeuralCode(["001", "010", "110"])
for relation in sorted(nc.canonical_form(code), key=lambda p: p.describe()):
    print(relation.describe())
```

```text
U_0 ∩ U_2 = ∅
U_0 ⊆ U_1
U_1 ∩ U_2 = ∅
X ⊆ U_1 ∪ U_2
```

How to read it: neuron 0 never fires without neuron 1, so its field lies inside neuron 1's (`U_0 ⊆ U_1`). Neuron 2 never fires with 0 or with 1, so its field is disjoint from both. Every codeword contains 1 or 2, so those two fields cover the whole space (`X ⊆ U_1 ∪ U_2`); adding the silent codeword `"000"` would remove that last relation. These four relations imply every other relation of the code, which is what "canonical" means.

## Worked example 2: place cells from simulated spikes, end to end

A simulated rat runs 40 laps on a 1.6 m track. Twelve place cells have Gaussian fields whose centres are known, and every cell also fires 0.2 noise spikes per second anywhere. The analysis bins the spikes (50 ms bins inside laps), decides when each cell is active, infers RF relations from the spikes alone, and grades them against the fields measured from position.

```python
import numpy as np
import neurocodes as nc

sim = nc.simulate_linear_track(n_cells=12, length=1.6, n_laps=40, seed=0)
outbound = sim.laps[::2]                 # laps alternate direction; analyse one direction
edges = [np.linspace(0, 1.6, 33)]        # 5 cm spatial bins

result = nc.analyze_place_cells(sim.spike_times, sim.times, sim.positions, outbound, edges)
s = result.summary()
print(f"{s['n_cells']} place cells, {s['n_time_bins']} time bins, {s['n_codewords_observed']} distinct codewords")
print(f"relations inferred from spikes alone: {s['relations_n_inferred']}, "
      f"recall {s['relations_recall']:.2f}, precision {s['relations_precision']:.2f} against the measured fields")
for r in result.relations[:3]:
    print(f"  {r.describe(result.labels)}: {r.observed:.0f} violations, {r.expected:.1f} expected, p = {r.p_value:.1e}")

bounds = nc.dimension_lower_bound(result.code)
print("embedding-dimension lower bound:", {b.max_ratio: b.bound for b in bounds})

tt = nc.track_topology(sim.spike_times, sim.times, sim.positions, outbound, edges[0], n_shuffles=5)
print(f"cell order from spikes vs true order: Spearman |rho| = {abs(tt.stats['layout_rho']):.2f}; "
      f"loops beyond chance: {tt.stats['loops_beyond_chance']}")
```

```text
12 place cells, 1600 time bins, 80 distinct codewords
relations inferred from spikes alone: 84, recall 0.88, precision 0.95 against the measured fields
  U_0 ⊆ U_2: 70 violations, 269.0 expected, p = 2.1e-47
  U_1 ⊆ U_0: 31 violations, 217.7 expected, p = 1.2e-56
  U_1 ⊆ U_2: 62 violations, 224.0 expected, p = 1.2e-37
embedding-dimension lower bound: {0.1: 1, 0.2: 1, 0.3: 1, 0.5: 1}
cell order from spikes vs true order: Spearman |rho| = 0.99; loops beyond chance: 0
```

How to read it:

- **Recall** is the share of the relations implied by the measured fields that the spikes recovered (0.88); **precision** is the share of inferred relations that the fields confirm (0.95). Both are against fields measured from the same simulated session.
- `U_0 ⊆ U_2` is accepted although it is violated 70 times: neurons 0 and 2 have neighbouring fields, the violations are 0.26 times the 269 expected under independence, and that is below the 0.3 ratio. This is the noise tolerance at work; it is also why the threshold matters.
- The **dimension bound** is the smallest dimension in which convex fields could produce the co-firing pattern, for each threshold `r` on the violation ratio. A bound of 1 is what a straight track should give. It is a lower bound: it can show that a map needs at least two dimensions, never that it has exactly one.
- `track_topology` orders the cells from co-firing alone (no position) and compares that order with the true order of the fields (|ρ| = 0.99), then looks for loops in the co-firing pattern that are longer than in shuffled spikes (none, as for a line).

To plot it, install `neurocodes[viz]` and call `nc.viz.plot_track_topology(tt)` or `nc.viz.plot_fields_1d(result)`.

## Worked example 3: the whole report from Python

Everything the `neurocodes report` command does is one call. `run_report` returns the folder and whether every section finished.

```python
from neurocodes.report import ReportConfig, run_report

cfg = ReportConfig(
    dataset="simulated",            # or "dandi:000044", or a path to an .nwb file
    directions=("in",),             # one running direction
    shuffles=5, relation_shuffles=5, dimension_shuffles=5,   # a quick look; the defaults (20) are for results
    figures="none",                 # "all" needs neurocodes[viz]
    out="demo-report",
)
folder, ok = run_report(cfg, progress=lambda *_: None)
print(folder, "all sections ok" if ok else "a section failed (see report.md)")
print(sorted(p.name for p in folder.iterdir()))
```

```text
demo-report all sections ok
['config.json', 'provenance.json', 'report.md', 'results.json']
```

Open `demo-report/report.md`: it starts with a summary in plain language. The [user guide](user-guide.md) explains every option and section, and works through a real DANDI session.

## Your own recording

`analyze_place_cells` needs only arrays, so data from any format works: one array of spike times per neuron, position samples with their times, and the (start, stop) intervals to analyse. For NWB files, `neurocodes.data.load_session` reads them:

```python
# Not run by the tests: needs neurocodes[data] and a download of a few MB.
import numpy as np
import neurocodes as nc
from neurocodes.data import list_assets, load_session

asset = next(a for a in list_assets("000044") if "Achilles-10252013" in a.path)
session = load_session(asset.url)                     # streams only the tables, not the 10 GB file
print(list(session.position), list(session.intervals), list(session.unit_info))
# then pick the position series and the laps table and call nc.analyze_place_cells(...)
```

The report tool does this for you, including the choice of cells, position series and laps table (`--cell-column`, `--position-series`, `--intervals-table`; see the [user guide, section 7](user-guide.md#7-using-your-own-data)).

## Reference

Every public name, with its signature and the first paragraph of its docstring. The full docstring is one `help(...)` away.

<!-- reference:start -->

<!-- Generated by docs/tool/api_reference.py; edit the docstrings, then rerun it. -->

### `neurocodes` (version 0.2.0)

**Codes and the neural ideal**

#### `neurocodes.NeuralCode`

```python
class NeuralCode(codewords: Iterable | Mapping, n: int | None = None, labels: Sequence | None = None)
```

A neural code with optional observation counts.

Defined in `neurocodes.code`.

#### `neurocodes.PseudoMonomial`

```python
class PseudoMonomial(sigma: frozenset, tau: frozenset)
```

The pseudo-monomial ``x_sigma * prod_{j in tau} (1 - x_j)``.

Defined in `neurocodes.algebra`.

#### `neurocodes.RFRelation`

```python
class RFRelation(pm: PseudoMonomial, support: int, violations: int)
```

An RF relation with its support in data.

Defined in `neurocodes.algebra`.

#### `neurocodes.canonical_form`

```python
canonical_form(code: NeuralCode) -> set[PseudoMonomial]
```

Canonical form :math:`CF(J_C)` by the iterative algorithm.

Defined in `neurocodes.algebra`.

#### `neurocodes.rf_relations`

```python
rf_relations(code: NeuralCode, cf=None, data: NeuralCode | None = None) -> list[RFRelation]
```

RF relations of the canonical form, scored against observed data.

Defined in `neurocodes.algebra`.

#### `neurocodes.in_neural_ideal`

```python
in_neural_ideal(pm: PseudoMonomial, code: NeuralCode | set) -> bool
```

True when ``pm`` vanishes on every codeword, i.e. the RF relation holds.

Defined in `neurocodes.algebra`.

#### `neurocodes.variety`

```python
variety(cf, n: int) -> set[frozenset]
```

Points of F_2^n where every generator vanishes (should equal the code). n <= 20.

Defined in `neurocodes.algebra`.

#### `neurocodes.approximate_canonical_form`

```python
approximate_canonical_form(
    code: NeuralCode,
    tolerance: float = 0.01,
    max_degree: int = 3,
    min_support: int = 0,
) -> set[PseudoMonomial]
```

Minimal pseudo-monomials that *almost* vanish on the observed data.

Defined in `neurocodes.algebra`.

**Relations from noisy spikes**

#### `neurocodes.significant_relations`

```python
significant_relations(
    code: NeuralCode,
    max_degree: int = 3,
    max_ratio: float = 0.2,
    alpha: float = 0.001,
    include_type3: bool = False,
) -> list[ScoredRelation]
```

Minimal RF relations whose violations are significantly rarer than chance.

Defined in `neurocodes.noise`.

#### `neurocodes.relation_tests`

```python
relation_tests(
    active: np.ndarray,
    max_degree: int = 2,
    max_ratio: float = 0.3,
    alpha: float = 0.001,
    method: str = 'thinned',
    segments=None,
    spacing: int | None = None,
    rho0: float = 0.1,
    n_cosets: int = 20,
    include_type3: bool = False,
    seed: int = 0,
    baseline: str = 'facets',
    exact: bool = True,
) -> list[CalibratedRelation]
```

Minimal RF relations violated significantly less often than chance, with calibrated p-values.

Defined in `neurocodes.calibrated`.

#### `neurocodes.CalibratedRelation`

```python
class CalibratedRelation(
    pm: PseudoMonomial,
    observed: float,
    expected: float,
    p_value: float,
    method: str,
    episodes: int,
    expected_episodes: float,
    spacing: int,
    n_bins: int,
    fragile: bool,
)
```

A result record; its fields are the arguments above.

Defined in `neurocodes.calibrated`.

**Place cells end to end**

#### `neurocodes.analyze_place_cells`

```python
analyze_place_cells(
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    edges: Sequence[np.ndarray],
    labels: Sequence | None = None,
    cells: Sequence[int] | None = None,
    **params,
) -> PlaceAnalysis
```

Analyse one session, or one running direction of a linear track.

Defined in `neurocodes.pipeline`.

#### `neurocodes.PlaceAnalysis`

```python
class PlaceAnalysis(
    labels: list,
    maps: RateMaps,
    fields: np.ndarray,
    truth_code: NeuralCode,
    cf_truth: set,
    code: NeuralCode,
    relations: list,
    comparison: RelationComparison,
    params: dict = <factory>,
    null: dict = <factory>,
)
```

Result of :func:`analyze_place_cells`: selected cells, their fields, the inferred code and relations, grading.

Defined in `neurocodes.pipeline`.

#### `neurocodes.shuffle_test`

```python
shuffle_test(
    result: PlaceAnalysis,
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    intervals: Sequence[tuple[float, float]],
    n_shuffles: int = 100,
    seed: int = 0,
) -> dict
```

Is the agreement with the place fields better than chance?

Defined in `neurocodes.pipeline`.

**Simulation**

#### `neurocodes.simulate_linear_track`

```python
simulate_linear_track(
    n_cells: int = 12,
    length: float = 1.6,
    n_laps: int = 40,
    speed: float = 0.4,
    dt: float = 0.02,
    peak_rate: float = 15.0,
    width: float = 0.08,
    noise_rate: float = 0.2,
    seed: int = 0,
    lap_dropout: float = 0.0,
    shared_dropout: float = 0.0,
    widths: np.ndarray | None = None,
    centers: np.ndarray | None = None,
) -> SimulatedSession
```

Rat running back and forth on a track; Gaussian place fields; Poisson spikes.

Defined in `neurocodes.simulate`.

#### `neurocodes.simulate_open_field`

```python
simulate_open_field(
    n_cells: int = 8,
    size: float = 1.0,
    duration: float = 1200.0,
    dt: float = 0.02,
    peak_rate: float = 15.0,
    width: float = 0.12,
    noise_rate: float = 0.2,
    seed: int = 0,
    speed_scale: float = 10.0,
) -> SimulatedSession
```

Random walk in a square box with 2-D Gaussian place fields.

Defined in `neurocodes.simulate`.

#### `neurocodes.SimulatedSession`

```python
class SimulatedSession(
    spike_times: list[np.ndarray],
    times: np.ndarray,
    positions: np.ndarray,
    centers: np.ndarray,
    widths: np.ndarray,
    laps: list[tuple[float, float]],
)
```

A simulated recording: spike times per cell, position samples, the true field centres and widths, and laps.

Defined in `neurocodes.simulate`.

**Shape of the map**

#### `neurocodes.track_topology`

```python
track_topology(
    spike_times: Sequence[np.ndarray],
    pos_times: np.ndarray,
    positions: np.ndarray,
    laps: Sequence[tuple[float, float]],
    edges: np.ndarray,
    labels: Sequence | None = None,
    name: str = '',
    n_shuffles: int = 20,
    null_quantile: float = 0.99,
    k_bins: int = 15,
    n_points: int = 2000,
    seed: int = 0,
    floor: float = 0.0,
    **params,
) -> TrackTopology
```

Run the topology analysis on one set of laps of a 1-D track.

Defined in `neurocodes.topology`.

#### `neurocodes.TrackTopology`

```python
class TrackTopology(
    name: str,
    labels: list,
    edges: np.ndarray,
    rates: np.ndarray,
    fields: np.ndarray,
    peaks: np.ndarray,
    active: np.ndarray,
    segments: np.ndarray,
    positions: np.ndarray,
    lift: np.ndarray,
    lift_all_laps: np.ndarray,
    threshold: float,
    spike_bars: list,
    null_bars: list,
    field_bars: list,
    layout: Layout,
    decoded: np.ndarray,
    manifold_index: np.ndarray,
    manifold: Layout,
    manifold_coordinate: np.ndarray,
    manifold_track: np.ndarray,
    profile: OverlapProfile,
    stats: dict = <factory>,
    floor: float = 0.0,
)
```

Everything the topology figures need for one run (session and running direction).

Defined in `neurocodes.topology`.

**Embedding dimension**

#### `neurocodes.dimension_lower_bound`

```python
dimension_lower_bound(
    code: NeuralCode,
    max_ratios=(0.1, 0.2, 0.3, 0.5),
    alpha: float = 0.001,
    max_size: int | None = 4,
    min_rate: float = 0.0,
    baseline: str = 'facets',
    max_cycle: int = 6,
    leray: bool = False,
    cap: int | None = 4,
    max_link_of: int | None = 3,
    holdout: NeuralCode | np.ndarray | None = None,
    max_verify: int = 20,
    holdout_alpha: float | None = None,
    holdout_spacing: int | None = None,
) -> list[DimensionReport]
```

Lower bounds on the embedding dimension of convex receptive fields, for several thresholds ``r``.

Defined in `neurocodes.dimension`.

#### `neurocodes.DimensionReport`

```python
class DimensionReport(
    max_ratio: float,
    bound: int,
    helly: int,
    n_chordless_cycles: int,
    n_octahedra: int,
    leray: int,
    leray_if_undetermined_dropped: int,
    n_faces: int,
    n_undetermined: int,
    examples: list,
)
```

A result record; its fields are the arguments above.

Defined in `neurocodes.dimension`.

**Convexity and its certificates**

#### `neurocodes.convexity_report`

```python
convexity_report(
    raw: NeuralCode,
    relations: Sequence,
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    block=1,
    max_ratio: float | None = None,
    observed_only: bool = False,
    max_words: int = 200000,
    holdout: NeuralCode | None = None,
    familywise: bool = True,
    resolution: float | None = None,
    prune: bool = False,
    prune_rates: tuple | None = None,
    prune_alpha: float = 0.05,
    prune_block=None,
    prune_family: str = 'size',
    prune_max_size: int | None = None,
) -> ConvexityReport
```

Denoise with ``relations``, find local obstructions, and certify each one.

Defined in `neurocodes.convexity`.

#### `neurocodes.certify_convexity`

```python
certify_convexity(
    active,
    positions=None,
    edges=None,
    fraction: float = 0.5,
    gap: int | None = None,
    max_degree: int = 3,
    max_ratio: float = 0.3,
    alpha_relations: float = 0.001,
    method: str = 'thinned',
    alpha: float = 0.05,
    rate_alpha: float = 0.05,
    rate_block: int = 1,
    false_positive=None,
    dropout=None,
    segments=None,
    observed_only: bool = True,
    max_words: int = 200000,
    resolution: float | str | None = 'auto',
    bin_size: float = 0.05,
    smoothing: float = 0.2,
    prune: bool = True,
    prune_block: int = 1,
    prune_family: str = 'size',
    prune_max_size: int | None = None,
) -> ConvexityReport
```

Split, find calibrated relations, denoise, and certify every local obstruction.

Defined in `neurocodes.convexity`.

#### `neurocodes.certify_obstruction`

```python
certify_obstruction(
    raw: NeuralCode,
    denoised: Iterable,
    word: frozenset,
    relations: Sequence = (),
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    block=1,
    max_ratio: float | None = None,
    resolution: float | None = None,
) -> MarginCertificate
```

Margin certificate for one local obstruction of a denoised code.

Defined in `neurocodes.convexity`.

#### `neurocodes.local_obstructions`

```python
local_obstructions(words: Iterable, include_undetermined: bool = True) -> list[LocalObstruction]
```

Mandatory codewords missing from a code (Curto et al. 2017, Theorem 1.3).

Defined in `neurocodes.convexity`.

#### `neurocodes.denoised_code`

```python
denoised_code(
    relations: Iterable,
    n: int,
    observed: NeuralCode | Iterable | None = None,
    max_words: int = 200000,
) -> set[frozenset]
```

The code :math:`V(\mathrm{SCF})` cut out by a set of relations.

Defined in `neurocodes.convexity`.

#### `neurocodes.supported_words`

```python
supported_words(
    code: NeuralCode,
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    block=1,
    family: str = 'size',
    max_size: int | None = None,
    size_weights=None,
    candidates=None,
    depth: int | None = None,
) -> set[frozenset]
```

Observed words whose atom has a positive lower confidence bound (margin note, Propositions J and J′).

Defined in `neurocodes.convexity`.

#### `neurocodes.noise_rate_bounds`

```python
noise_rate_bounds(
    active,
    reference=None,
    outside=None,
    alpha: float = 0.05,
    block: int = 1,
    default_false_positive: float = 0.0,
    default_dropout: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]
```

Upper confidence bounds on each cell's false-positive and dropout rates, from data.

Defined in `neurocodes.convexity`.

#### `neurocodes.split_bins`

```python
split_bins(B: np.ndarray, fraction: float = 0.5, gap: int = 0, labels=None) -> tuple[NeuralCode, NeuralCode]
```

Split a (bins x neurons) 0/1 matrix in time into a selection part and a holdout part.

Defined in `neurocodes.convexity`.

**Threshold sweeps**

#### `neurocodes.threshold_sweep`

```python
threshold_sweep(
    values: np.ndarray,
    max_degree: int = 2,
    theta_min: float = 0.05,
    theta_max: float = 1.0,
    include_type3: bool = False,
    labels: Sequence | None = None,
) -> ThresholdSweep
```

Exact persistent canonical form (degree <= ``max_degree``) over ``[theta_min, theta_max]``.

Defined in `neurocodes.threshold`.

#### `neurocodes.spike_threshold_sweep`

```python
spike_threshold_sweep(
    rates: np.ndarray,
    thetas: Sequence[float],
    max_degree: int = 2,
    max_ratio: float = 0.3,
    alpha: float = 0.001,
    peak_percentile: float = 99.0,
    keep: np.ndarray | None = None,
) -> SpikeSweep
```

Statistical canonical form at each threshold of a grid.

Defined in `neurocodes.threshold`.

#### `neurocodes.type1_persistence`

```python
type1_persistence(values: np.ndarray, max_dim: int = 1, theta_min: float = 0.05) -> list[PersistencePair]
```

Persistence diagram of the Type-1 filtration in homological dimensions ``<= max_dim``.

Defined in `neurocodes.threshold`.

**Overlap pictures (convex realizations in 1-D, 2-D, 3-D)**

#### `neurocodes.realize_code`

```python
realize_code(
    code,
    dim: int = 2,
    *,
    n: int | None = None,
    labels: Sequence | None = None,
    tries: int = 6,
    steps: int = 2500,
    seed: int | None = 0,
    grid: int | None = None,
    sample_axis: int = 48,
    search_if_impossible: bool = True,
    polish: int = 2000,
    prisms: bool = True,
) -> Realization
```

Search for open convex sets in ``R^dim`` (``dim`` = 1, 2 or 3) whose code is ``code``.

Defined in `neurocodes.overlap`.

#### `neurocodes.Realization`

```python
class Realization(
    dim: int,
    n: int,
    labels: list,
    target: frozenset,
    sets: list,
    realized: frozenset,
    status: str,
    check: str,
    reasons: list,
    sizes: dict,
    label_points: dict,
    box: np.ndarray,
    anchors: dict,
    tries: int = 0,
    seed: int | None = None,
    samples: int = 0,
    radii: dict = <factory>,
    lifted_from: int | None = None,
)
```

Convex sets for a code in ``R^dim``, the code they realize, and what that shows.  See the module docstring.

Defined in `neurocodes.overlap`.

### `neurocodes.report`

#### `neurocodes.report.KNOWN`

```python
KNOWN: dict  # ['000044', '000939', '000056']
```

Datasets the report tool knows by name (`dandi:<id>`), with their geometry and default session.

#### `neurocodes.report.RELATION_TESTS`

```python
RELATION_TESTS: tuple  # ('poisson', 'thinned', 'episodes', 'shift')
```

The relation tests `--relation-test` accepts; the package default is `neurocodes.pipeline.DEFAULTS['relation_test']`.

#### `neurocodes.report.SECTIONS`

```python
SECTIONS: dict  # ['map', 'relations', 'dimension', 'shape']
```

The report's sections, each with a one-line description (`neurocodes sections` prints them).

#### `neurocodes.report.ConfigError`

```python
class ConfigError(ValueError)
```

An option has a value the tool cannot use; the message says which and what is allowed.

Defined in `neurocodes.report.config`.

#### `neurocodes.report.LoopBands`

```python
class LoopBands(
    status: str,
    reason: str = '',
    n_cells: int = 0,
    n_bins: int = 0,
    n_units: int = 0,
    unit: str = 'lap',
    level: float = 0.95,
    max_size: int = 3,
    floor: float = 0.2,
    cap: float = 20.0,
    resamples: int = 0,
    kl_eta: float = nan,
    boot_eta: float = nan,
    h1_bars: list = <factory>,
    intervals: list = <factory>,
    score: str = 'ratio',
    bar_floor: float = 0.2,
    prior: float = 0.0,
    prior_gap: float = nan,
    lap_max: int = 0,
    never_cofire_above_floor: int = 0,
)
```

Both loop-count options for one run (JSON-able through ``as_dict``).

Defined in `neurocodes.report.bands`.

#### `neurocodes.report.ReportConfig`

```python
class ReportConfig(
    dataset: str = 'dandi:000044',
    session: str | None = None,
    sections: tuple = ('map', 'relations', 'dimension'),
    variable: str | None = None,
    directions: tuple = ('in', 'out', 'both'),
    cell_column: str | None = None,
    cell_value: str | None = None,
    position_series: str | None = None,
    intervals_table: str | None = None,
    direction_column: str | None = None,
    track_length: float | None = None,
    n_spatial_bins: int = 32,
    min_cells: int = 4,
    data_dir: str | None = None,
    download: bool = False,
    min_speed: float = 0.025,
    max_cells: int = 60,
    subsets: int = 3,
    cell_sets: tuple = ('sharp', 'flagged'),
    epoch: str | None = None,
    angle_series: str | None = None,
    ring_params: dict = <factory>,
    ring_ratios: tuple = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
    params: dict = <factory>,
    relation_tests: tuple = ('poisson',),
    shuffles: int = 20,
    relation_shuffles: int = 20,
    dimension_shuffles: int = 20,
    ratios: tuple = (0.1, 0.2, 0.3, 0.5),
    dimension_max_size: int = 4,
    single_field_only: bool = True,
    band_level: float = 0.95,
    band_resamples: int = 400,
    band_max_cells: int = 60,
    barcode_floor: float = 0.2,
    seed: int = 0,
    out: str = 'report',
    figures: str = 'all',
    figure_format: str = 'png',
    dpi: int = 110,
    cache: str | None = None,
    sim: dict = <factory>,
)
```

All options of one report run (see the user guide for what each one does).

Defined in `neurocodes.report.config`.

#### `neurocodes.report.SourceError`

```python
class SourceError(RuntimeError)
```

The recording cannot be found or does not have what the analysis needs; the message says what to change.

Defined in `neurocodes.report.sources`.

#### `neurocodes.report.lift_bands`

```python
lift_bands(
    active: np.ndarray,
    units: np.ndarray,
    prior: float = 1.0,
    bar_floor: float = 1.0,
    level: float = 0.95,
    resamples: int = 400,
    max_cells: int = 60,
    n_bars: int = 3,
    unit: str = 'lap',
    seed: int = 0,
) -> LoopBands
```

Both options for the barcode the map figure draws: the flag complex of the lap-conditioned lift (note, Section 10).

Defined in `neurocodes.report.bands`.

#### `neurocodes.report.loop_bands`

```python
loop_bands(
    active: np.ndarray,
    units: np.ndarray,
    level: float = 0.95,
    resamples: int = 400,
    max_cells: int = 60,
    n_bars: int = 3,
    unit: str = 'lap',
    seed: int = 0,
) -> LoopBands
```

Both options of the theory note for one binary code ``active`` (bins x cells) with resampling ``units``.

Defined in `neurocodes.report.bands`.

#### `neurocodes.report.plan`

```python
plan(cfg: ReportConfig) -> list[str]
```

What a run would do, without loading the recording (for ``--dry-run``).

Defined in `neurocodes.report.runner`.

#### `neurocodes.report.run_report`

```python
run_report(cfg: ReportConfig, argv: list[str] | None = None, progress=print) -> tuple[Path, bool]
```

Run the analysis and write the report folder.  Returns (folder, all_sections_ok).

Defined in `neurocodes.report.runner`.

### `neurocodes.data` (needs `neurocodes[data]` to read NWB files)

#### `neurocodes.data.Asset`

```python
class Asset(dandiset: str, path: str, size: int, url: str)
```

One file of a dandiset: its path inside the dandiset, size in bytes and a direct, streamable S3 URL.

Defined in `neurocodes.data.dandi`.

#### `neurocodes.data.Session`

```python
class Session(
    spike_times: list[np.ndarray],
    unit_ids: list,
    unit_info: dict = <factory>,
    position: dict = <factory>,
    intervals: dict = <factory>,
    description: str = '',
)
```

Spikes, unit columns, position series and interval tables read from one NWB file by :func:`load_session`.

Defined in `neurocodes.data.nwb`.

#### `neurocodes.data.asset_url`

```python
asset_url(dandiset: str, path: str, version: str = 'draft') -> str
```

The streamable S3 URL of one file of a dandiset (``KeyError`` if the path is not in it).

Defined in `neurocodes.data.dandi`.

#### `neurocodes.data.dandiset_metadata`

```python
dandiset_metadata(dandiset: str, version: str = 'draft') -> dict | None
```

A dandiset's metadata (name, citation, contributors ...) from the public bucket, or None if it has none.

Defined in `neurocodes.data.dandi`.

#### `neurocodes.data.list_assets`

```python
list_assets(dandiset: str, version: str = 'draft') -> list[Asset]
```

All assets of a dandiset with their S3 URLs, read from the public manifest.

Defined in `neurocodes.data.dandi`.

#### `neurocodes.data.list_dandisets`

```python
list_dandisets() -> list[str]
```

Identifiers of all dandisets, from the S3 bucket listing.

Defined in `neurocodes.data.dandi`.

#### `neurocodes.data.load_session`

```python
load_session(source: str, skip_columns=('waveform_mean', 'waveform_sd', 'waveforms')) -> Session
```

Load units, every SpatialSeries under ``processing/behavior``, and all interval tables.

Defined in `neurocodes.data.nwb`.

#### `neurocodes.data.search_dandisets`

```python
search_dandisets(pattern: str, ids: list[str] | None = None, workers: int = 16) -> list[dict]
```

Dandisets whose name, description or keywords match a regular expression.

Defined in `neurocodes.data.dandi`.

### `neurocodes.viz` (needs `neurocodes[viz]`)

#### `neurocodes.viz.plot_fields_1d`

```python
plot_fields_1d(result, ax=None, title='Place fields: the receptive-field cover of the track')
```

Rate maps (blue ramp) with each cell's place field drawn as a bar beneath its row.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_pairwise_relations`

```python
plot_pairwise_relations(result, ax=None, title='Disjoint fields (U_i ∩ U_j = ∅): measured vs inferred')
```

Grid over cell pairs: which Type-1 relations hold for the fields, and which were inferred from spikes.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_null`

```python
plot_null(result, ax=None, title='Recovered relations vs shuffled spikes')
```

Recall of the true relations: observed value against the circular-shift null.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_fields_2d`

```python
plot_fields_2d(result, ax=None, title='Place fields in the arena')
```

Outline of each 2-D place field, one colour per cell in fixed order (first 8), labelled.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_field_overlaps`

```python
plot_field_overlaps(tt, ax=None, ax_profile=None, title='Field overlaps along the track')
```

Each cell's place field as a bar (sorted by peak, shaded by peak position); below, cover and dropout.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_nerve_arcs`

```python
plot_nerve_arcs(tt, ax=None, title='Co-firing beyond chance, drawn over the track')
```

Arc diagram: cells at their field peaks; an arc for each pair whose co-firing beats the shuffle null.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_nerve_layout`

```python
plot_nerve_layout(tt, ax=None, title='The co-firing nerve, laid out from spikes alone')
```

Laplacian-eigenmap layout of the cells; edges beyond chance in grey; cells shaded by their true field peak.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_barcodes`

```python
plot_barcodes(tt, ax_spike=None, ax_field=None, max_bars: int = 25)
```

Barcodes of the co-firing nerve (spikes) and of the field nerve (rate maps), H0 and H1.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_manifold`

```python
plot_manifold(tt, ax=None, color_by=None, title='Population activity: the map as a point cloud')
```

Isomap of the time bins' population vectors (spikes only), each point shaded by the true position.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_reconstruction`

```python
plot_reconstruction(tt, ax=None, title='Reconstructed track vs true track', reference=None)
```

Position read off the population manifold (arc length along it, put on the track's scale) against the truth.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_lap_traces`

```python
plot_lap_traces(tt, ax=None, n_laps: int = 4, title='Reconstructed position on single laps')
```

True position (grey) and the position read off the population manifold (blue dots) on a few laps.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_track_topology`

```python
plot_track_topology(tt, suptitle=None)
```

Eight-panel figure of the map a population builds of a 1-D track.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_time_persistence`

```python
plot_time_persistence(tp, drift=None, theta=0.3, centres=None, window=5, suptitle=None)
```

Figure for a lap-window analysis (:mod:`neurocodes.timepersist`).

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_drift_summary`

```python
plot_drift_summary(rows, title='Map drift across lap windows, every session and direction')
```

Drift curves divided by the permutation-null median (1 = no drift), one line per session-direction.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_variety_barcode`

```python
plot_variety_barcode(
    pv,
    ax=None,
    eps=None,
    reference=None,
    max_bars: int = 30,
    order=None,
    title='Persistent variety: components and their thresholds',
)
```

Barcode of a :class:`~neurocodes.varieties.PersistentVariety`, one row per component.

Defined in `neurocodes.viz`.

#### `neurocodes.viz.plot_variety_dimension`

```python
plot_variety_dimension(pv, ax=None, reference=None, n_grid: int = 400, title='Dimension of V(θ)')
```

``dim V(theta)`` (left axis) and the number of components (right axis) against the threshold.

Defined in `neurocodes.viz`.

<!-- reference:end -->
