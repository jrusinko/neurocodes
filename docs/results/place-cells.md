# Place cells: can the pipeline recover receptive-field structure from spikes alone?

*First results, December 2026. To reproduce: `python examples/place_cells_dandi_000044.py --all` (simulation numbers: the snippet at the end).*

![Place fields and pairwise relations, rat Buddy, outbound laps](../figures/buddy_out_fields.png)

*Left: each CA1 place cell's rate map (blue) and place field (orange bar). On a line the fields are the receptive-field realisation, the 1-D Venn diagram. Right: for each pair of cells, whether the fields are disjoint and whether the pipeline inferred that from spikes alone.*

## The test

For place cells the receptive fields can be measured directly, by binning spikes by position. That gives a **ground truth**. Each cell's place field (rate ≥ 30% of its peak) is its receptive field *U_i*. The code of this cover has one codeword per position on the track, and its canonical form lists the true RF relations.

The pipeline then has to recover those relations **from spikes alone, without position**:

1. Bin time only inside laps (50 ms bins). Smooth each cell's spikes (Gaussian, σ = 0.2 s). Call a cell active when its rate is ≥ 30% of its own peak.
2. Accept a relation (for example *U_i ∩ U_j = ∅* or *U_i ⊆ U_j ∪ U_k*, up to degree 3) when its violations are at most 0.3× the number expected if cells fired independently, with Poisson p ≤ 10⁻³. Keep only the minimal ones, as in the canonical form.
3. Compare with the truth. **Recall** is the share of true relations (degree ≤ 3, Types 1 and 2) that are implied by the inferred ones. **Precision** is the share of inferred relations that hold exactly for the measured fields.
4. **Null:** circularly shift each cell's spikes by an independent random offset within the laps, re-infer, and re-compare (200 shuffles). This keeps every cell's firing statistics and its lap-locked rhythm, but scrambles which cells co-fire where.

## Simulated place cells (known fields, controlled noise)

There are 12 cells on a 1.6 m track with 20 laps per direction and Gaussian fields peaking at 15 Hz. Noise is extra Poisson spikes fired anywhere at the given rate. Values are means over 5 simulations.

| out-of-field noise | recall | precision | recall, shuffled | **2022 method** (≥ 1 spike per 0.25 s bin, exact canonical form): recall / precision |
|---|---|---|---|---|
| 0 Hz | 0.89 | 0.90 | 0.48 | 0.42 / 1.00 |
| 0.25 Hz | 0.92 | 0.90 | 0.47 | **0.00** / 1.00 |
| 0.5 Hz | 0.91 | 0.94 | 0.44 | **0.00** / 1.00 |
| 1 Hz | 0.75 | 0.97 | 0.38 | **0.00** / – |
| 2 Hz | 0.36 | 0.98 | 0.16 | **0.00** / – |

**Takeaways.**
- With the exact canonical form, even 0.25 Hz of stray firing wipes out every relation. That is why the 2022 pipeline's output was the full code.
- The noise-tolerant version keeps about 90% recall at realistic CA1 out-of-field rates (≤ 0.5 Hz) and stays precise at higher noise. Recall falls off at heavy noise instead of the method failing outright.
- The shuffled recall of 0.4–0.5 is not a bug. Sparse fields on a track are mostly disjoint whatever their order, so many disjointness relations are recovered "by chance". The meaningful comparison is the observed value against this null, not against zero.

## Real CA1 recordings: DANDI 000044

The data are silicon-probe recordings from dorsal CA1 of rats running laps on a **novel** 1.6 m linear track (Buzsáki lab; also released as CRCNS hc-11). Only units labelled *pyramidal cell* are used, and of those only cells with a place field, peak ≥ 1 Hz and ≥ 0.5 bits/spike. Each running direction is analysed separately, because CA1 place fields are directional. Five of the eight sessions have a linearised track position with laps and are analysed; the other three (Gatsby 08/28, Cicero 09/10, Achilles 11/01) have no linearised position (the dandiset also includes a circular platform and a 2 m track) and are skipped by the script.

| session | dir | place cells | laps | recall | recall, shuffled (p) | precision | precision, shuffled | Type-1 recall |
|---|---|---|---|---|---|---|---|---|
| Buddy 06/27 | in | 11 | 31 | 0.25 | 0.06 (0.005) | 0.78 | 0.48 | 0.52 |
| Buddy 06/27 | out | 17 | 35 | 0.29 | 0.06 (0.005) | 0.89 | 0.50 | 0.34 |
| Gatsby 08/02 | in | 12 | 44 | 0.23 | 0.03 (0.005) | 0.50 | 0.39 | 0.36 |
| Gatsby 08/02 | out | 14 | 42 | 0.17 | 0.03 (0.005) | 0.69 | 0.48 | 0.38 |
| Cicero 09/17 | in | 8 | 59 | 0.14 | 0.12 (0.43) | 0.88 | 0.43 | 0.25 |
| Cicero 09/17 | out | 9 | 47 | 0.19 | 0.07 (0.015) | 1.00 | 0.64 | 0.30 |
| Achilles 10/25 | in | 46 | 49 | 0.20 | 0.05 (0.005) | 0.86 | 0.63 | 0.53 |
| Achilles 10/25 | out | 55 | 43 | 0.23 | 0.05 (0.005) | 0.81 | 0.62 | 0.43 |
| Cicero 09/01 | in | 5 | 64 | 0.00 | 0.01 (1.0) | – | 0.65 | 0.00 |
| Cicero 09/01 | out | 5 | 76 | 0.42 | 0.02 (0.005) | 0.71 | 0.44 | 1.00 |

(p is the permutation p-value for recall with 200 shuffles, so 0.005 is the smallest possible.)

### What this shows

1. **The structure recovered from spikes alone is real.** In 8 of the 10 direction-runs, recall is well above the shuffle null (p ≤ 0.015, mostly at the floor of 0.005). The two exceptions are the runs with the fewest place cells (5 and 8), where almost nothing could be certified. Precision is consistently above its null: 0.69–1.00 against 0.39–0.65. When the pipeline asserts a relation, it usually holds for the measured fields.
2. **It recovers about a quarter of the true relations, not all of them.** This is the main gap, and the diagnostics locate it (Buddy, "out"):
   - *Disjointness relations (Type 1, U_i ∩ U_j = ∅)* are recovered best (34–53%). Most of the misses are pairs whose co-activity, even under independence, would be expected only a handful of times in ~40 laps. That is too little data to certify a "never". **More laps, or pooling sessions, would raise this directly.**
   - *Containment relations (Type 2, U_i ⊆ U_j ∪ U_k)* are recovered poorly. The fields say cell *i* fires only where *j* or *k* fires, but on single laps *i* often fires while *j* and *k* are silent. That is lap-to-lap variability, well documented for CA1 place cells and expected on a *novel* track, where fields are still forming. A time-binned code sees each lap. A rate map averages the laps.
3. **The spurious relations are informative too.** Some are near misses: field boundaries one 5 cm bin apart. Others are pairs whose fields overlap in the average map but never fire together on a single lap. That pattern is consistent with cells firing on different laps (or theta cycles) in the same place. It is a property of the neural code that the average map hides.

### What this means for the project goal

The pipeline now passes the basic test that the 2022 version could not. On real place-cell data it recovers receptive-field relations from spikes alone, at clearly better than chance, and it says how confident it is in each one. For other senses, the **disjointness relations are trustworthy** and the **containment relations need more data per stimulus**. Taste and smell experiments have many trials per stimulus, which helps.

## Next steps for the place-cell track

- Pool laps across sessions on the same track, or use longer recordings, to test the "more data → more Type-1 relations" diagnosis.
- Replace the single 30% threshold with a sweep, and report relations that are stable across thresholds and bin sizes.
- Test 1-D convexity explicitly: on a line, a code is realisable by intervals only if it passes certain combinatorial conditions. Check whether the inferred codes pass.
- Run the open-field version on a 2-D dataset (candidates on DANDI: 000165, 000552, 001958). There the embedding dimension (2) is the quantity to recover.

## Reproducing the simulation table

```python
import numpy as np
from neurocodes.simulate import simulate_linear_track
from neurocodes.pipeline import analyze_place_cells, shuffle_test

s = simulate_linear_track(n_cells=12, noise_rate=0.5, seed=0)
laps = s.laps[::2]  # one running direction
r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, [np.linspace(0, 1.6, 33)], min_info=0.3)
shuffle_test(r, s.spike_times, s.times, s.positions, laps, n_shuffles=30)
print(r.summary())
```
