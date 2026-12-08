# The shape of the CA1 map of a linear track

*Visualization workstream, 3 December 2026. Code: `neurocodes.topology`, `neurocodes.viz.plot_track_topology`. To reproduce: `python examples/track_topology_dandi_000044.py --all --pooled --cache cache044/ --figures docs/figures/topology --out docs/results/track_topology_000044.json` (about 5 minutes; streams a few MB per session). Numbers: [`results/track_topology_000044.json`](track_topology_000044.json).*

![The CA1 map of the track, rat Achilles, inbound laps](../figures/topology/Achilles-10252013_in.png)

*Rat Achilles, inbound laps (46 place cells, 49 laps). Everything except panels (a) and (f) is computed from spikes alone; position only shades the points and grades the answer. (a) The measured place fields (rate ≥ 30% of peak) as bars, sorted by peak, and below them how many fields cover each point (grey) and how often a cell is silent inside its own field (blue: per 50 ms bin; orange: whole passes). (b) Pairs of cells whose co-firing beats a circular-shift null, as arcs between their field peaks; blue if their measured fields overlap. (c) The co-firing nerve laid out by a Laplacian eigenmap, each cell shaded by its true field peak. (d) The population manifold: every 50 ms population vector as a point (Isomap). (e) Barcode of the co-firing nerve as the co-firing threshold falls. (f) Barcode of the nerve of the measured fields as the field threshold falls (W3's Type-1 filtration). (g) Position read off the manifold (arc length along it) against the true position. (h) The same on four single laps.*

## The question

A place cell fires in one stretch of the track, and the overlaps of those stretches are what the brain has to work with. The **nerve** of the fields has one vertex per cell and a simplex for every set of cells whose fields share a point. By the nerve lemma it has the topology of the track (here, a line). The same object can be estimated from spikes alone, as the **co-firing complex**: which cells fire together more often than chance. So "what picture of the track does CA1 hold?" can be asked of the spikes directly, and answered with pictures:

* a **layout** of the co-firing nerve (does it look like a line?),
* its **barcode** (one component, and no loops beyond chance?),
* the **population manifold**, the cloud of population vectors (is it a curve?),
* and the **track reconstructed** from that curve, compared with the true track.

None of these uses the time order of the bins or the animal's position. This is the visual counterpart of what the algebra does with relations, and it is the form of the question that carries over to taste: a "taste map" would show up here as a curve, a sheet or a set of separate blobs.

## How dropout is handled

CA1 cells on this novel track are silent in **57–80% of the 50 ms bins inside their own fields** and skip **33–81% of whole passes** (median per run; last column of the table). Raw co-firing counts or the Jaccard index shrink with dropout, so a map built on them would fall apart.

The co-firing score is the **lift**, observed co-firing over the co-firing expected if the two cells were independent, computed only on the laps on which **both** cells fired (`lap_lift`). Two facts make this dropout-robust (module docstring of `neurocodes.topology`; tested in `tests/test_topology.py`):

1. If each cell's dropout is independent of the other cells and of position (per bin or per lap), the lift is **unchanged**: dropout thins the co-firing and the two marginals by the same factors. The Jaccard index is not: in the test, 60% and 20% dropout cut it by about half while the lift stays put.
2. Dropout shared by all cells on a lap (the whole map silent) multiplies every lift by 1/(1 − δ), so unrelated pairs would look co-active. Keeping only the laps on which both cells fired removes skipped laps, shared or not. In the test, 50% shared lap dropout doubles the all-laps lift of a pair at the independence level, and the present-laps lift stays at 1.

What is not corrected is dropout shared *within* a lap. A small prior (one pseudo-count) pulls scores with little support towards independence.

On the data the gain is modest but consistent within one running direction: as a score for "these two fields overlap", the present-laps lift has AUC 0.84–0.88 in Achilles against 0.83–0.86 for the all-laps lift and 0.82–0.83 for Jaccard; in Buddy "in" 0.83 against 0.77 and 0.76. Gatsby "in" is the exception (0.62 against 0.68). When both directions are pooled the present-laps lift is *worse* (0.80 against 0.87 in Achilles): pairs with fields in opposite directions are never present on the same lap, so their score falls back to the prior (0) instead of being strongly negative. For pooled directions, read the all-laps lift.

The barcode null shifts each cell's binary activity by an independent random offset across the joined laps (20 shuffles), which keeps each cell's firing statistics and autocorrelation. "Co-firing beyond chance" means a lift above the 99th percentile of all pairs' lifts under that null (dashed line in panel e).

## Results: DANDI 000044, every run with a linearised track

| session | dir | cells | laps | edges beyond chance (share between overlapping fields) | AUC: lift, present laps / all laps / Jaccard | nerve layout: order vs track \|ρ\| (shuffled) | manifold: \|ρ\| | manifold: median error | longest H1 bar (shuffled, 95%) | dropout: bins / passes |
|---|---|---|---|---|---|---|---|---|---|---|
| Achilles 10/25 | in | 46 | 49 | 89 (0.98) | 0.84 / 0.83 / 0.82 | **0.86** (0.13) | **0.92** | **9 cm** | 0.73 (0.58) | 0.68 / 0.43 |
| Achilles 10/25 | out | 55 | 43 | 146 (0.99) | 0.88 / 0.86 / 0.83 | 0.44 (0.10) | **0.95** | **8 cm** | 0.68 (0.57) | 0.65 / 0.40 |
| Buddy 06/27 | in | 11 | 31 | 4 (1.00) | 0.83 / 0.77 / 0.76 | 0.74 (0.25) | 0.16 | 31 cm | 0.32 (0.52) | 0.80 / 0.73 |
| Buddy 06/27 | out | 17 | 35 | 29 (0.93) | 0.85 / 0.84 / 0.82 | 0.13 (0.21) | 0.16 | 34 cm | 0.24 (0.61) | 0.73 / 0.58 |
| Gatsby 08/02 | in | 12 | 44 | 8 (0.88) | 0.62 / 0.68 / 0.66 | 0.78 (0.23) | 0.14 | 41 cm | 0.24 (0.46) | 0.69 / 0.53 |
| Gatsby 08/02 | out | 14 | 42 | 29 (1.00) | 0.93 / 0.91 / 0.92 | 0.82 (0.25) | 0.77 | 16 cm | 0.20 (0.36) | 0.71 / 0.38 |
| Cicero 09/17 | in | 7 | 59 | 1 (1.00) | 0.80 / 0.79 / 0.79 | 0.36 (0.40) | 0.10 | 34 cm | 0.22 (0.31) | 0.75 / 0.70 |
| Cicero 09/17 | out | 8 | 47 | 1 (1.00) | 0.87 / 0.82 / 0.84 | 0.67 (0.43) | 0.66 | 14 cm | 0.00 (0.32) | 0.76 / 0.81 |
| Cicero 09/01 | in | 5 | 64 | 5 (0.80) | 0.83 / 0.83 / 0.83 | 0.82 (0.43) | 0.18 | 32 cm | 0.00 (0.11) | 0.59 / 0.42 |
| Cicero 09/01 | out | 5 | 76 | 2 (1.00) | 0.96 / 0.96 / 0.90 | 1.00 (0.46) | 0.16 | 35 cm | 0.00 (0.18) | 0.78 / 0.40 |

*\|ρ\| is the Spearman correlation, in absolute value because a line has no preferred direction. "Shuffled" for the layout is the mean over 20 shuffles. The manifold error is the median distance between true and reconstructed position after putting the reconstruction on the track's scale by rank (this uses only the distribution of positions and one orientation bit, not which bin goes with which position). A median error of 40 cm is what a random guess gives on a 1.6 m track.*

Figures for every run are in [`figures/topology/`](../figures/topology/), named `<session>_<direction>.png`.

### What this shows

1. **With enough cells the spikes alone draw the track.** In Achilles (46 and 55 place cells) the population vectors lie on a curve (panel d), and reading position off as arc length along that curve reconstructs the track to a median error of **8–9 cm** (|ρ| 0.92–0.95), on single laps as well as on average (panel h). No position, and no time order of the bins, went into the curve. The co-firing nerve of the inbound cells lays out as a horseshoe whose order matches the field order (|ρ| 0.86 against 0.13 for shuffles).
2. **Co-firing beyond chance is almost always real overlap.** 93–100% of the pairs whose co-firing beats the shuffle null have overlapping measured fields (panel b; 89 and 146 edges in Achilles). The cost is recall: at the 99% null threshold only 8–43% of the overlapping pairs are certified (15–16% in Achilles), so at that threshold the nerve is still in several pieces (H0 bars alive at the dashed line in panel e). This is the same "few co-firing episodes per lap" limit that W1 and W6 hit for relations.
3. **The barcode says "line", but not yet with confidence.** In the measured fields (panel f) one component persists and there is no loop at the usual 30% field threshold in Achilles; the short H1 bars come from cells with two fields. In the spikes, the longest H1 bar in the Achilles runs (0.68–0.73) is above the shuffle's 95th percentile (0.57–0.58), so a flag-complex H1 statistic alone does not distinguish the track from a noisy line, and small sessions have no H1 bars to speak of. The reliable topological readout today is the manifold and the layout, not the H1 bar length. A null that keeps the 1-D structure (shuffle within a known line) is the right comparison for loops; that is listed as a next step.
4. **Cells with two fields are what bends the picture.** The outbound Achilles map has cells that fire at both ends of the track (the bars at both ends in panel a, and the long arcs in panel b). In the nerve layout they pull the two ends together, so the cell order matches the track less well (|ρ| 0.44), as W5 found for the PQ-tree order in Gatsby. The population manifold is not fooled (|ρ| 0.95), because a bin's population vector contains the other cells active at that moment.
5. **Small sessions give a layout but not a manifold.** With 5–17 cells the nerve layout still orders the cells well in 6 of 8 runs (|ρ| 0.67–1.00, above the shuffles), but the population manifold collapses into a few clusters (most bins have one or two active cells), so the reconstruction fails (31–41 cm error, chance level) except in Gatsby "out" (16 cm) and Cicero 09/17 "out" (14 cm). About 40 or more cells seem to be needed for the point-cloud picture on this track.

## Both directions together: is the map a line or a loop?

Place cells are directional, so the space the animal runs through is really (position, direction): an inbound copy and an outbound copy of the track, joined at the ends where the rat turns. If both ends are joined the space is a **circle**; if only one, a **line** twice as long. The `--pooled` runs put both directions on an *unfolded* track (0–1.6 m inbound, 1.6–3.2 m outbound; 0 and 3.2 are the same physical end) and ask which picture the spikes draw.

![Both directions on the unfolded track, rat Achilles](../figures/topology/Achilles-10252013_both.png)

The answer is in between, and it depends on the scale. At the far end (1.6 m, the middle of the unfolded track) the two directions join smoothly: the manifold runs from one copy into the other. At the near end (0 and 3.2 m) they are joined only weakly: in the population manifold of Achilles, 42 nearest-neighbour links join the first and last 20 cm of the unfolded track, against 978 between neighbouring 20 cm stretches inside one direction (Buddy: 160 against 701; Gatsby: 107 against 755). So at a fine scale the map is a folded line (the "V" in panel d), and at a coarse scale it closes into a loop through a thin bridge at the near end. Reading the pooled map as a line gives a poor reconstruction (median error 43–65 cm on 3.2 m), which is the expected failure if the space is partly a loop. The barcode does not settle it: the longest pooled H1 bar (0.44–0.63) is at or barely above its shuffle threshold in Achilles, Gatsby, Buddy and Cicero 09/17, as in single-direction runs (in Cicero 09/01, with 9 cells, it is above: 0.51 against 0.28). Settling "line or loop" needs the 1-D-preserving null above and more laps (DANDI 001958, pooled across a day).

## What this means for other senses

The same functions take any binary population code with trial or lap labels. For taste (W7), trials play the role of laps: a lift restricted to trials on which both neurons responded, a co-firing nerve over neurons, and a population manifold over trial responses. The four basic tastes would show as four separate blobs if the code were four independent channels; overlapping clouds or a curve through them would be a "taste map" in the sense Joe proposed, with a dimension that the manifold's spectrum (and W8's estimator) can measure. That comparison is added to the plan under Visualization.

## Caveats

- Position is used to select place cells (as in all the CA1 results) and to grade; selecting cells by spikes alone would make the picture fully position-free and is easy to add (e.g., cells whose activity is lap-locked).
- The manifold uses smoothed rates normalised per cell (the rates the binary code is thresholded from); 2,000 bins are drawn at random per run.
- The H1 shuffle null destroys all structure, so it is a weak null for loops (see point 3).
- Fields are measured at a single 30% threshold for panels (a), (b) and the overlap grading; panel (f) shows all thresholds.

## Next steps

- A loop test against a null that keeps the line (e.g., shuffle laps of a 1-D surrogate with the same fields and dropout), so H1 bars can be read on their own.
- The same figures on DANDI 001958 (W-track, laps of the same cells pooled across a day): does the map show the maze's junction, a tree rather than a line?
- The taste version (W7): population manifold and co-firing nerve of single-trial taste responses.
