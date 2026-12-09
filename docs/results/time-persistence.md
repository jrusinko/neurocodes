# Does the CA1 code of a novel track change from lap to lap? Time-persistent homology on DANDI 000044

*Results page, MATH track, 8 December 2026. Theory: [time-persistence.md](../theory/time-persistence.md) (definitions D1–D7 and the results quoted as Z2, S2, S3, V3, D1 below). Code: `neurocodes.timepersist`, figures `neurocodes.viz.plot_time_persistence` and `plot_drift_summary`. Scripts: [`examples/time_persistence_dandi_000044.py`](../../examples/time_persistence_dandi_000044.py) (run `20261208T222518Z-math-time-persistence-000044`), [`examples/time_persistence_controls_000044.py`](../../examples/time_persistence_controls_000044.py) (run `20261208T222313Z-math-time-persistence-controls-000044`). JSON: [`time_persistence_000044.json`](time_persistence_000044.json), [`time_persistence_controls_000044.json`](time_persistence_controls_000044.json). Every number below is copied from these files.*

## The short answer

- **The map changes over the session, in every recording.** In all 10 session-directions (5 sessions, 4 rats), windows of 5 laps that are further apart in time have more different normalised rate maps than windows close in time. The lap-permutation p-value is 0.005 in 10 of 10, the smallest value possible with 199 permutations (so it would survive a Bonferroni correction over the 10 tests). The drift remains significant with the first 10 laps removed (p ≤ 0.034 in 10/10) and when laps are permuted only among laps of similar duration (p ≤ 0.004 in 10/10). So the change is neither only the first laps on the new track nor explained by running speed alone.
- **The change is in the code's relations, not in a uniform field shift.** The Type-1 edges at θ = 0.3 (which fields overlap) also drift (p ≤ 0.05 in 6 of 10). Only 9–26% of the edges that ever appear are present in every window. Field centres show no consistent shift: median shifts are between −0.42 and +0.09 cm per lap, and the centre-shift test has p ≤ 0.05 in 1 of 10.
- **The map's shape is time-persistent.** At θ = 0.2 and 0.3, every window's complex is one component without loops. The time zigzag has one full-length H0 bar and no H1 bar in 8 of 10 at θ = 0.3 (the other two have one or two short loops), and in 10 of 10 at θ = 0.2. At θ = 0.5, loops flicker: 3–24 short H1 bars per recording, none of full length, with mean lengths of 1.0–1.4 windows. These are the false loops that thin overlaps make at high thresholds (MATH T1's caveat), and their flicker is the instability of Proposition S3, not a change of shape.

**In one sentence:** on a novel track, CA1 keeps the *shape* of its map (one interval, no holes) from lap to lap while its *relations* (which fields overlap, where each cell fires) drift steadily. Time-persistent homology sees the first; the lap-permutation test and the relation runs see the second.

What this does **not** show: that the drift is learning. H0 fails for anything that changes with time: learning, but also recording drift, theta state, fatigue. The two controls remove two explanations (novelty in the first laps, running speed); the others remain (theory note, Remark D3).

## Definitions used on this page

These are the theory note's definitions, restated briefly.

- **Lap window** (D1). The laps of one running direction, in time order, grouped into consecutive non-overlapping windows of $w=5$ laps. Window $t$'s **normalised map** $\lambda^{(t)}_i$ is cell $i$'s spike count over occupancy in 5 cm bins (Gaussian smoothing of one bin), divided by its peak in that window. A cell with fewer than 5 spikes in a window is absent from it.
- **Code and complex at a threshold** (D2). At threshold θ, the word at a bin is the set of cells with $\lambda^{(t)}_i\ge\theta$; the code $C_t(\theta)$ is the set of words; its **complex** $\Delta_t(\theta)$ has a simplex for every set of cells whose fields share a bin (Type-1 complex). Its edges are the pairs of overlapping fields.
- **Time zigzag** (D3). At a fixed θ, the sequence $\Delta_1\hookrightarrow\Delta_1\cup\Delta_2\hookleftarrow\Delta_2\hookrightarrow\cdots$. Its **bars** (time-persistent homology) are the components (H0) and loops (H1) that persist without a break from one window to another. A bar is *full-length* if it spans all windows.
- **Learning filtration** (D4). $K_t=\Delta_1\cup\cdots\cup\Delta_t$, everything seen so far; it only grows and so fills up with noise (Proposition B2).
- **Time-persistent relation, edge or codeword** (D6). The runs of consecutive windows in which a canonical-form relation, an edge or a codeword is present (Proposition Z2: these runs are exactly the zigzag bars of the sets).
- **Exchangeable laps** (the null, §6 of the note). The laps' data have the same joint law in any order. Then any statistic of the windows has the same law when the laps are permuted at random, which makes the permutation p-values below exact (Proposition D1).
- **Statistics.** *Map drift slope:* the slope of the mean absolute difference of two windows' normalised maps against the number of windows between them. *Edge drift slope:* the same with the Jaccard distance between the windows' edge sets at θ = 0.3. *Edge fragmentation:* the mean number of runs per edge (1 = each edge appears once and stays). *Centre shift:* the mean slope of each cell's map centre of mass across windows, positive in the running direction.

## Worked example: one recording read step by step

Take Buddy (session 06272013), outbound laps: 35 laps, 20 cells, 7 windows ([figure](../figures/time-persistence/Buddy-06272013_out.png)).

1. **Maps.** Panels (a) and (b) show the 20 normalised maps in the first and last window, cells in the order of their first-window peaks. Several cells keep their fields; others fire elsewhere in the last window.
2. **Distances.** Panel (c) is the 7 × 7 matrix of mean absolute map differences. The values next to the diagonal are smaller than those far from it.
3. **Drift curve and test.** Panel (d) averages the matrix by lag. In time order the mean distance rises with the lag (from 0.183 at lag 1 to 0.251 at lag 6). With the 35 laps shuffled 199 times and the windows re-formed, the curve is flat (null median 0.202 and 0.201). The least-squares slope in time order exceeds all 199 permuted slopes, so p = (1 + 0)/(1 + 199) = 0.005. The controls give p = 0.017 without the first 10 laps and 0.002 within lap-duration strata.
4. **Time zigzag.** Panel (e). At θ = 0.2 there is one H0 bar from window 0 to window 6 and no H1 bar: the cells' fields form one connected interval in every window. At θ = 0.3 the complex has a loop in two windows (windows 3 and 6, 0-based), which gives two short H1 bars. At θ = 0.5 the complex falls into pieces in some windows (H0 bars shorter than the session) and has many short loops. Proposition S2 says a loop of a fixed map that is wider than the noise would give a full-length bar; none appears, so none of these loops is a stable feature.
5. **Learning filtration.** Panel (f). Because the union of all windows only grows, the loop that appears at θ = 0.5 in the first window is never filled again: a full-length H1 bar of "ever seen" that the per-window zigzag does not have. This is Proposition B2's inflation in practice.
6. **Edges.** Panel (g) marks which of the 173 edges at θ = 0.3 are present in each window. Only 26 are present in all 7 windows. The fragmentation is 1.25 runs per edge, against 1.65 when laps are shuffled (p = 0.005): edges come and go in long stretches rather than flickering, the signature of slow change.

## Results by recording

Main run `20261208T222518Z-math-time-persistence-000044` (199 lap permutations per test, seeds 1 and 2) and control run `20261208T222313Z-math-time-persistence-controls-000044` (999 permutations, seed 3).

| Session | Dir. | Laps | Cells | Windows | Map drift p | without first 10 laps p | within speed strata p | Edge drift p (θ=0.3) | Edge fragmentation, obs / null (p) | Centre shift, cm/lap (p) | Lap duration trend, s/lap |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Buddy-06272013 | in | 31 | 16 | 6 | 0.005 | 0.008 | 0.001 | 0.005 | 1.42 / 1.50 (0.250) | -0.42 (0.055) | -0.025 |
| Buddy-06272013 | out | 35 | 20 | 7 | 0.005 | 0.017 | 0.002 | 0.005 | 1.25 / 1.65 (0.005) | -0.21 (0.790) | -0.007 |
| Gatsby-08022013 | in | 44 | 37 | 8 | 0.005 | 0.001 | 0.001 | 0.100 | 1.69 / 1.78 (0.185) | -0.01 (0.535) | -0.041 |
| Gatsby-08022013 | out | 42 | 36 | 8 | 0.005 | 0.001 | 0.001 | 0.190 | 1.87 / 1.72 (0.930) | +0.09 (0.780) | -0.049 |
| Cicero-09172014 | in | 59 | 35 | 11 | 0.005 | 0.001 | 0.001 | 0.005 | 2.03 / 2.12 (0.240) | -0.06 (0.485) | +0.040 |
| Cicero-09172014 | out | 47 | 41 | 9 | 0.005 | 0.002 | 0.001 | 0.055 | 1.79 / 1.85 (0.300) | -0.02 (0.030) | +0.059 |
| Achilles-10252013 | in | 49 | 81 | 9 | 0.005 | 0.001 | 0.004 | 0.015 | 1.94 / 1.99 (0.245) | -0.06 (0.505) | +0.074 |
| Achilles-10252013 | out | 43 | 68 | 8 | 0.005 | 0.034 | 0.003 | 0.110 | 1.82 / 1.75 (0.845) | -0.11 (0.665) | +0.056 |
| Cicero-09012014 | in | 64 | 28 | 12 | 0.005 | 0.001 | 0.001 | 0.010 | 1.96 / 2.05 (0.190) | -0.00 (0.205) | -0.119 |
| Cicero-09012014 | out | 76 | 30 | 15 | 0.005 | 0.001 | 0.001 | 0.005 | 2.30 / 2.78 (0.005) | +0.03 (0.825) | +0.034 |

Topology and relations (the time zigzag at three thresholds; "edges/relations/codewords in every window" = present in all windows, out of those that ever appear):

| Session | Dir. | θ = 0.2: H0 / H1 bars (full-length) | θ = 0.3 | θ = 0.5 | H1 bar mean length at 0.5 (windows) | Edges in every window, θ = 0.3 | Degree-2 CF relations in every window, θ = 0.3 | Codewords in every window, θ = 0.3 |
|---|---|---|---|---|---|---|---|---|
| Buddy-06272013 | in | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 7 (0) | 1.36 | 23/113 | 0/91 | 0/144 |
| Buddy-06272013 | out | 1 (1) / 0 (0) | 1 (1) / 2 (0) | 3 (1) / 10 (0) | 1.15 | 26/173 | 0/144 | 0/170 |
| Gatsby-08022013 | in | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 13 (0) | 1.35 | 131/653 | 0/682 | 0/250 |
| Gatsby-08022013 | out | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 14 (0) | 1.21 | 84/621 | 0/711 | 0/242 |
| Cicero-09172014 | in | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 3 (0) | 1.33 | 131/587 | 0/755 | 0/330 |
| Cicero-09172014 | out | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 5 (0) | 1.00 | 209/792 | 0/881 | 0/270 |
| Achilles-10252013 | in | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 6 (0) | 1.08 | 467/3039 | 37/3576 | 0/288 |
| Achilles-10252013 | out | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 5 (0) | 1.20 | 540/2155 | 36/2353 | 0/255 |
| Cicero-09012014 | in | 1 (1) / 0 (0) | 1 (1) / 0 (0) | 1 (1) / 9 (0) | 1.11 | 78/378 | 0/476 | 0/348 |
| Cicero-09012014 | out | 1 (1) / 0 (0) | 1 (1) / 1 (0) | 1 (1) / 24 (0) | 1.42 | 40/433 | 0/469 | 0/441 |

![Map drift in all ten recordings](../figures/time-persistence/drift_summary.png)

*Mean map distance between windows k apart, divided by the median of the same curve over 199 lap permutations (1 = what the shuffled laps give). Each line is one session and direction. Values below 1 at lag 1 and above 1 at large lags mean that nearby windows are more alike than random pairs of windows, and distant ones less alike.*

![Achilles 10252013, inbound](../figures/time-persistence/Achilles-10252013_in.png)

*The largest recording (81 cells, 9 windows). (a)–(b) normalised maps in the first and last 5-lap window; (c) distances between windows; (d) drift curve with the permutation band; (e) the time zigzag at θ = 0.2, 0.3, 0.5 (blue H0, orange H1): one full-length component and no loops at 0.2 and 0.3, short flickering loops at 0.5; (f) the learning filtration; (g) which overlapping pairs are present in which window. The figures for every recording are in [`docs/figures/time-persistence/`](../figures/time-persistence/).*

## How dropout and noise were handled

- **Noise.** Each window's maps are noisy (5 laps), so windows always differ. Every conclusion about change is drawn from the comparison with the same statistic on permuted laps, which has the same noise; under exchangeable laps the test is exact (Proposition D1; size 0.055 at α = 0.05 in simulation, check T7).
- **Dropout.** A cell with fewer than 5 spikes in a window is absent from that window's code (its vertex is missing) and is left out of that pair of windows' map distance. Laps on which a cell is silent therefore change the code, which is part of what the edge statistics measure; the map-drift statistic only uses cells present in both windows.
- **Gain.** Maps are normalised per window, so a cell's overall rate change does not count as drift; in simulation, a doubling of all rates over the session gave rejection 0.08 at α = 0.05 (check T8).
- **Speed.** Running speed changes occupancy and so the maps' noise; the duration-stratified permutation (control 2) keeps the speed structure and the drift remains.

## Caveats

1. **Change is not learning.** See above and the note's Remark D3. Recording drift (electrode movement) would also make maps drift and is not tested here.
2. **The window length (5 laps) and θ were fixed before the run and not tuned.** Other choices were not tried.
3. **Ten tests, one direction of evidence.** All ten map-drift p-values are at the floor of 0.005; the edge and fragmentation tests are weaker and are reported uncorrected.
4. **Varieties.** The component bars of the persistent variety (D7) were not computed on data: the varieties module (PR #100) merged while this run was being written up; it is the next step. The codeword runs (the variety over $\mathbb F_2$) are in the table: almost no codeword is present in every window, as expected for 5-lap windows of 16–81 cells.
5. **No review yet.** The propositions used here are informal proofs (project) and have not been independently reviewed.

## Reproduce

```bash
pip install -e ".[data,viz]"
python scripts/run.py start --name math-time-persistence-000044 --data "DANDI 000044 (5 sessions with lap tables)" \
    --seed 1 --outputs "docs/results/time_persistence_000044.json" "docs/figures/time-persistence/*.png" -- \
    python examples/time_persistence_dandi_000044.py --cache cache044/ --out docs/results/time_persistence_000044.json \
    --figures docs/figures/time-persistence --n-perm 199          # about 25 minutes
python scripts/run.py start --name math-time-persistence-controls-000044 --data "DANDI 000044 (5 sessions with lap tables)" \
    --seed 3 --outputs "docs/results/time_persistence_controls_000044.json" -- \
    python examples/time_persistence_controls_000044.py --cache cache044/ --out docs/results/time_persistence_controls_000044.json
python docs/theory/time_persistence_checks.py                     # the propositions' checks, about 15 s
```
