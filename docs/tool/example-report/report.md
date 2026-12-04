# Neural-code report: Diversity in neural firing dynamics supports both rigid and learned hippocampal sequences

*Data: DANDI 000044, `sub-Achilles/sub-Achilles_ses-Achilles-10252013_behavior+ecephys.nwb`. Software: neurocodes 0.1.0. Sections: map, relations, dimension.*

*Dataset citation (from DANDI): Grosmark, Andres D.; Buzsáki, György (2026) Diversity in neural firing dynamics supports both rigid and learned hippocampal sequences (Version draft) [Data set]. DANDI Archive. https://dandiarchive.org/dandiset/000044/draft*

## Summary in plain language

This report analyses one recording (Achilles-10252013): 120 neurons (cell_type == 'pyramidal cell') recorded while an animal ran laps on a track of 1.6 m. It asks what *shape* the population's activity draws, how many dimensions that shape needs, and how sure we can be.
For this dataset the true geometry is known: a straight track (a line, dimension 1); both directions together unfold to a line twice as long. The report checks the answer against it.

**What shape does the population draw?**

- **Inbound laps** (46 place cells, 49 laps).
  The population's activity lies along a curve: reading position off that curve, with no use of position or time order, is off by 9 cm (median), against about 40 cm for a random guess.
  Ordering the cells by co-firing alone matches the order of their fields (|ρ| = 0.86; shuffled spikes: 0.13).
  A loop-like feature in the co-firing nerve is longer than in shuffled data (0.73 against 0.58). Because the shuffle null is weak, this is a prompt to look, not evidence of a loop.

**How many dimensions?**

- **Inbound laps:** the confirmed lower bound on the dimension is **1** (from 35 cells); the same cells without confirmation on held-out data give 2. On shuffled spikes the confirmed bound never exceeds 1 in 20 shuffles. This is consistent with the known geometry (dimension 1).

**Can the receptive-field structure be recovered from spikes alone?**

- **Inbound laps, poisson test:** from spikes alone the method recovers 20% of the receptive-field relations implied by the measured fields, and 86% of the relations it reports are correct; with shuffled spikes the recovered share is 5% on average (empirical p = 0.048: above chance).
- **Inbound laps, thinned test:** from spikes alone the method recovers 3% of the receptive-field relations implied by the measured fields, and 89% of the relations it reports are correct; with shuffled spikes the recovered share is 0% on average (empirical p = 0.048: above chance).

**What this does not show.**

- The dimension is a *lower bound* that assumes convex receptive fields; it does not prove the map is a line or a loop.
- Cells are chosen as place cells using position, and the results are graded against position. The map readouts themselves use spikes only.
- This is one session. Nothing here says the result holds for other animals or sessions.

### Key numbers

| Run | Place cells | Laps | Reconstruction error (random guess) | Layout \|ρ\| (shuffled) | Longest H1 (shuffled 95%) | Dimension bound: confirmed (unconfirmed) | Relations recalled (shuffled) |
|---|---|---|---|---|---|---|---|
| in | 46 | 49 | 9 cm (40 cm) | 0.86 (0.13) | 0.73 (0.58) | 1 (2) | poisson: 20% (5%); thinned: 3% (0%) |

### How to read the summary

- **Enough cells.** A run with at least 40 place cells is read as a map; with fewer, the population picture is usually too sparse to read (results page, point 5), and the summary says so.
- **Better than guessing.** Position is reconstructed from the spikes' shape alone. It counts as clearly better than guessing when the median error is at most 50% of the error of a random guess (a quarter of the axis length).
- **Loops.** A loop-like feature is reported when the longest H1 bar of the co-firing nerve is longer than the 95th percentile of the same bar in shuffled data. The shuffle destroys all structure, so this is a weak test: it is shown, never used to call the map a loop.
- **Relations.** The recovered share counts as above chance when its empirical p-value against shuffled spikes is at most 0.05. Recall is dominated by relations that sparse firing makes easy (for example, far-apart fields never co-fire), so a recall close to the shuffled value means the test cannot tell the real structure from sparsity.
- **Dimension.** The reported number is the *confirmed* lower bound (found on one half of the bins, confirmed on the other with calibrated tests), at the largest value reached at half or more of the thresholds r. It is a lower bound for convex receptive fields, not an estimate of the map's true dimension.

---

# Technical details

## 1. The map

Shape of the population map: co-firing nerve, barcodes, layout, manifold, reconstruction (neurocodes.topology).

### Inbound laps

![Map, inbound laps](figures/map_in.png)

*Panels: (a) measured place fields and how many cover each point; (b) pairs of cells that co-fire beyond chance, drawn over the track; (c) layout of the co-firing nerve; (d) population manifold; (e) barcode of the nerve against the shuffle threshold; (f) barcode of the field nerve across field thresholds; (g) position read off the manifold against true position; (h) the same on single laps. Position is used only to shade, grade and select place cells.*

Known geometry of this run: a straight track (a line).

| Quantity | Value | Meaning |
|---|---|---|
| place cells used | 46 | cells with a measured place field, enough peak rate and spatial information |
| laps | 49 | laps analysed in this run |
| time bins | 3546 | 50 ms bins inside the laps (the pipeline default) |
| co-firing threshold | 0.89 | score above which a pair of cells co-fires beyond chance: the 99th percentile of shuffled pairs |
| pairs beyond chance | 89 | number of cell pairs above that threshold (the edges of the co-firing nerve) |
| share of those that overlap | 0.98 | fraction of those pairs whose measured fields overlap (grading; uses position) |
| share of overlapping pairs found | 0.15 | fraction of overlapping field pairs that are above the threshold |
| AUC of the lift score | 0.84 | how well the co-firing score separates overlapping from non-overlapping pairs (0.5 = chance, 1 = perfect) |
| pieces (H0) at the threshold | 7 | connected pieces of the co-firing nerve at the threshold |
| loops (H1) at the threshold | 3 | loops alive in the co-firing nerve at the threshold |
| longest H1 bar | 0.73 | persistence of the longest loop-like feature of the co-firing nerve |
| same, shuffled data (95th percentile) | 0.58 | what shuffled spikes give; a weak null (see the summary rules) |
| pieces of the field nerve (30%) | 1 | connected pieces of the nerve of the measured fields at the 30% field threshold |
| loops of the field nerve (30%) | 0 | loops of that nerve; short ones come from cells with two fields |
| layout order vs field order, |ρ| | 0.86 | Spearman correlation between the cell order from co-firing alone and the order of the field peaks |
| same, shuffled spikes (mean) | 0.13 | chance level of the previous row |
| cell-order decoding, |ρ| | 0.89 | correlation between position read from the cell layout and true position |
| same, shuffled spikes (mean) | 0.05 | chance level of the previous row |
| cell-order decoding error (m) | 0.12 | median error of that reading, on the track's scale |
| population manifold vs position, |ρ| | 0.92 | correlation between arc length along the population manifold and true position |
| manifold reconstruction error (m) | 0.09 | median error of position read off the manifold, on the track's scale |
| error of a random guess (m) | 0.40 | a quarter of the axis length |
| dropout, per bin | 0.68 | median share of 50 ms bins inside its own field in which a cell is silent |
| dropout, per pass | 0.43 | median share of passes through its field that a cell skips entirely |

Reading by the stated rules: **curve** (the population manifold reconstructs position much better than guessing).

## 2. Relations

Receptive-field relations inferred from spikes alone, compared with the measured fields (neurocodes.pipeline).

Relation test(s): `poisson`, `thinned`. `poisson` treats time bins as independent (valid only then, and anti-conservative under clumping); `thinned`, `episodes` and `shift` are the calibrated tests of `neurocodes.calibrated`. Acceptance: violations at most 0.3 of the number expected under independence and tail probability at most 0.001; relations up to degree 3.

### Inbound laps

| Test | Relations found | Implied by measured fields | Recall | Precision | Recall, shuffled (mean) | p (recall) | Recall of detectable |
|---|---|---|---|---|---|---|---|
| poisson | 1706 | 4739 | 0.20 | 0.86 | 0.05 | 0.048 | 0.19 |
| thinned | 66 | 4739 | 0.03 | 0.89 | 0.00 | 0.048 | 0.03 |

![Relations, inbound laps, poisson](figures/relations_in_poisson.png)

![Relations, inbound laps, poisson](figures/relations_null_in_poisson.png)

![Relations, inbound laps, thinned](figures/relations_in_thinned.png)

![Relations, inbound laps, thinned](figures/relations_null_in_thinned.png)

Strongest relations found with the `poisson` test (smallest p):

| Relation | Violations seen | Expected if independent | p |
|---|---|---|---|
| U_927 ⊆ U_305 ∪ U_532 | 72 | 508 | 3.4e-130 |
| U_413 ⊆ U_305 ∪ U_532 | 74 | 448 | 1.5e-106 |
| U_413 ⊆ U_128 ∪ U_532 | 49 | 388 | 3.1e-105 |
| U_927 ⊆ U_305 ∪ U_418 | 140 | 551 | 2.9e-97 |
| U_532 ⊆ U_413 ∪ U_1115 | 131 | 521 | 7.8e-93 |

Strongest relations found with the `thinned` test (smallest p):

| Relation | Violations seen | Expected if independent | p |
|---|---|---|---|
| U_418 ⊆ U_927 | 75 | 410 | 1.6e-23 |
| U_418 ⊆ U_532 | 101 | 434 | 2.3e-22 |
| U_929 ⊆ U_205 | 78 | 333 | 4e-21 |
| U_305 ⊆ U_927 | 116 | 461 | 1.9e-18 |
| U_1038 ⊆ U_830 | 27 | 208 | 5.3e-12 |

## 3. Dimension

Lower bound on the embedding dimension of convex receptive fields, with held-out confirmation (neurocodes.dimension).

![Dimension lower bound](figures/dimension.png)

Convex receptive fields in d dimensions force the co-firing complex to have no homology above degree d−1, so any witness of higher homology (an empty simplex, a chordless cycle, an octahedron) is a lower bound on d (`docs/theory/embedding-dimension.md`). *Unconfirmed* means witnesses found and tested on the same bins, which overstates; *confirmed* means found on one half of the time blocks and tested on the other.

### Inbound laps

35 cells (46 place cells; cells whose field has several pieces were dropped), 2928 time bins, spacing 12 bins for the calibrated tests, sets of up to 4 cells.

| r | Unconfirmed | Confirmed (Poisson) | Confirmed (calibrated) | Strongest confirmed witness |
|---|---|---|---|---|
| 0.1 | 3 | 1 | 1 | none |
| 0.2 | 2 | 1 | 1 | none |
| 0.3 | 2 | 1 | 1 | none |
| 0.5 | 2 | 1 | 1 | none |

Consensus over r: unconfirmed 2, confirmed (Poisson) 1, confirmed (calibrated) **1**. Pooled evidence that some witness of dimension 2 is real: p = 1 (20 witnesses tested, Bonferroni).

## 4. How sure are we?

Every headline number is set beside what *shuffled spikes* give (each cell's spikes shifted by its own random amount, laps joined end to end, so each cell keeps its firing statistics and all alignment is destroyed). With N shuffles the smallest empirical p-value is 1/(N+1).

| Run | Quantity | Estimate | Shuffled spikes | Shuffles |
|---|---|---|---|---|
| in | layout order vs field order, \|ρ\| | 0.86 | 0.13 (mean) | 20 |
| in | cell-order decoding, \|ρ\| | 0.89 | 0.05 (mean) | 20 |
| in | longest H1 bar | 0.73 | 0.58 (95th pct) | 20 |
| in | relation recall (poisson) | 0.20 | 0.05 (mean); empirical p = 0.048 | 20 |
| in | relation recall (thinned) | 0.03 | 0.00 (mean); empirical p = 0.048 | 20 |
| in | dimension bound, confirmed | 1 | max 1 | 20 |
| in | dimension bound, unconfirmed | 2 | max 3 | 20 |
| in | evidence for dimension ≥ 2 (p) | 1 | Bonferroni over tested witnesses | n/a |

What this does **not** include yet: confidence intervals from resampling laps, and a null for loops that keeps the track's structure (the H1 shuffle null is weak). Single numbers are from one session and one seed (seed 0).

## 5. What was run, and how to repeat it

```
neurocodes report dandi:000044 --directions in --relation-test poisson,thinned --cache cache044 --out docs/tool/example-report
```

Exactly these options (also saved as `config.json`; repeat with `neurocodes report --config config.json`):

| Option | Value |
|---|---|
| dataset | `dandi:000044` |
| session | (default) |
| sections | `map, relations, dimension` |
| directions | `in` |
| cell_column | (default) |
| cell_value | (default) |
| position_series | (default) |
| intervals_table | (default) |
| direction_column | (default) |
| track_length | (default) |
| n_spatial_bins | `32` |
| min_cells | `4` |
| relation_tests | `poisson, thinned` |
| shuffles | `20` |
| relation_shuffles | `20` |
| dimension_shuffles | `20` |
| ratios | `0.1, 0.2, 0.3, 0.5` |
| dimension_max_size | `4` |
| single_field_only | `True` |
| seed | `0` |
| out | `docs/tool/example-report` |
| figures | `all` |
| figure_format | `png` |
| dpi | `110` |
| cache | `cache044` |

Pipeline parameters (`neurocodes.pipeline.DEFAULTS`; changed ones marked; the relation test is the option `relation_tests` above):

| Parameter | Value |  |
|---|---|---|
| bin_size | `0.05` |  |
| smooth_sigma | `0.2` |  |
| active_fraction | `0.3` |  |
| max_degree | `3` |  |
| max_ratio | `0.3` |  |
| alpha | `0.001` |  |
| field_threshold | `0.3` |  |
| min_peak_rate | `1.0` |  |
| min_info | `0.5` |  |
| spatial_smooth_bins | `1.0` |  |

Data:

| Item | Value |
|---|---|
| source | `DANDI` |
| dandiset | `000044` |
| dandiset_name | `Diversity in neural firing dynamics supports both rigid and learned hippocampal sequences` |
| dandiset_version | `draft` |
| dandiset_license | `['spdx:CC-BY-4.0']` |
| asset_path | `sub-Achilles/sub-Achilles_ses-Achilles-10252013_behavior+ecephys.nwb` |
| asset_id | `f7bb0103-a026-41ee-a856-a0d01f3fba71` |
| asset_sha256 | `eefecbc9517d69643124ca8e90ada9bb8042e25ab7d4c0620c82e7e010be25b0` |
| asset_modified | `2026-11-05T10:07:35.199139-05:00` |
| asset_url | `https://dandiarchive.s3.amazonaws.com/blobs/170/bca/170bca2e-c8ef-4a96-bb54-38a6e5dc6d8f` |
| asset_bytes | `9745823699` |
| units_total | `137` |
| units_used | `120` |
| cell_selection | `cell_type == 'pyramidal cell'` |
| position_series | `linearized_position` |
| intervals_table | `trials` |
| direction_column | `direction` |
| n_laps | `92` |

Software:

| Package | Version |
|---|---|
| python | 3.13.18 |
| platform | Linux-6.18.44-fc-v1157-x86_64-with-glibc2.39 |
| numpy | 2.5.3 |
| pynwb | 4.2.0 |
| h5py | 3.16.0 |
| remfile | 0.1.17 |
| matplotlib | 3.11.2 |
| neurocodes | 0.1.0 |

Code: git commit `73978842668305e7163d05437b85c9a9f4fb24b7` (with uncommitted changes).

Wall time: 289 s. Generated 2026-12-04 00:00:28 UTC.

## Glossary

- **Place cell.** a neuron that fires when the animal is in one stretch of the track (its *field*).
- **Co-firing nerve.** a graph with one vertex per cell and an edge between cells that fire together more than chance. If fields are intervals on a line, the nerve has the shape of the line.
- **Lift.** observed co-firing divided by the co-firing expected if two cells were independent, computed on laps where both fired; independent dropout leaves it unchanged.
- **Barcode, H0 and H1.** a record of which pieces (H0) and loops (H1) of the nerve appear and disappear as the co-firing threshold is lowered; long bars are features, short bars are noise.
- **Population manifold.** the cloud of population activity vectors, one point per time bin. If it is a curve, the population is drawing a line.
- **Shuffled spikes (null).** each cell's spikes circularly shifted by its own random amount: every cell keeps its firing statistics, and all alignment between cells is destroyed. It shows what chance looks like.
- **Dimension lower bound.** if the receptive fields are convex sets in d-dimensional space, the structure of the co-firing complex forces d to be at least some number. The tool reports the largest bound it can *confirm*.
- **Confirmed on held-out bins.** witnesses of the bound are searched on one half of the time blocks and tested on the other half, so that picking the best-looking witness cannot create the evidence.
- **Calibrated test.** a significance test that stays valid when activity comes in bursts (neighbouring time bins are not independent).
- **Relation.** a statement about receptive fields read from a code: for example 'cell i is active only if cell j is' (field i inside field j), or 'cells i and j are never active together' (disjoint fields).
