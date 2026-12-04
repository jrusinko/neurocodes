# Data survey: head-direction and grid-cell datasets (3 December 2026)

Workstream DATA. Question: which public recordings can we use to check our method where the true shape of the map is known? Labels: **verified** means a file was opened and read over the network in this survey (run records `20261203T230657Z-data-survey-catalog` and `20261203T231922Z-data-survey-tuning`, numbers in `docs/results/data_survey_hd_grid.json`; script `examples/data_survey_catalog.py`). **Unverified** means it comes from a dataset listing, a paper or a web search and was not opened.

## Summary for a non-specialist

Some brain cells have a built-in geometry. *Head-direction cells* fire when the animal's head points in one compass direction, so a population of them describes a **circle** (a ring: 0° and 360° are the same direction). *Grid cells* in the entorhinal cortex fire on a hexagonal lattice of places; a population of cells from one module is expected to describe a **torus** (the surface of a doughnut). If our tool is run on such recordings and does not find a circle or a torus, the tool is wrong. If it does, we can trust it more when we later point it at taste, smell or memory, where nobody knows the answer.

What we found, in order of how useful it is for the tool today:

1. **Head-direction data is plentiful, public on DANDI, and ready to use.** Dandiset 000939 (mouse postsubiculum, 31 animals, 42–185 neurons recorded at once) is the best single target; 000056 (mouse anterior thalamus plus postsubiculum, up to 278 neurons) is second. We streamed one session from each and found the expected ring: about half the neurons are sharply tuned and their preferred directions cover the circle with no gap larger than 39° (000939) and 31° (000056).
2. **Grid-cell data on DANDI is thin.** The classic Sargolini 2006 data (000582) is public but only 1–19 neurons are recorded at once (median 4), enough to check single grid cells but too few to see a torus. The large Neuropixels set (001701, 148–704 neurons per session) was recorded in a maze, not an open field, so a torus is not guaranteed. A third (000943) holds only raw voltage and no sorted spikes. The dataset that showed the torus in the literature (Gardner et al. 2022) is on Figshare, not DANDI (unverified, see section 4).
3. **One snag in our tool.** Our NWB reader looks for position and head direction in only one place in the file. In 000987 and part of 000056 the data sit somewhere else, so the reader would return nothing. A small fix is proposed in section 3.
4. **Recommended order:** run the full report on 000939 and 000056 first (ring, H1 loop), then the calcium-imaging set 001676 (same circle, noisier signal, many days), then decide whether to add a Figshare adapter for the grid/torus case.

## 1. Ranked candidates

Counts below are for files opened by streaming only the headers and unit tables (no raw voltage is downloaded). "Opened" is the number of files read; where it is less than the total, files were taken at even spacing in size order.

| Rank | Dandiset | What | Files (opened) | Neurons per session | Verified facts | Could validate |
|---|---|---|---|---|---|---|
| H1 | 000939 | Mouse postsubiculum, open field + sleep, CC-BY (Duszkiewicz, Skromne Carrasco, Peyrache) | 31 (31) | 42–185, median 77; up to 117 flagged head-direction | Units, position and head direction under `processing/behavior`; authors' flags `is_head_direction`, `is_fast_spiking`; 731 GB total because raw voltage is included (reading units took 5 s). Ring check on one session: 27 of 46 neurons strongly tuned, largest gap between preferred directions 38.5° | Ring (circle); first choice |
| H2 | 000056 | Mouse anterodorsal thalamus + postsubiculum, wake and sleep (Peyrache et al.) | 42 (42) | 7–278, median 32; up to 26 flagged | Per-cell `hd_preferred_direction`, `hd_kappa`, `is_hd_cell`, brain region; no raw voltage (123 GB). Ring check on one session: 30 of 61 strongly tuned, largest gap 31.4° | Ring; also whether the ring persists in sleep (internally generated) |
| H3 | 001699 | Rat postsubiculum, wild type and Fmr1 knockout, exploration, sleep, cue rotation | 36 nwb (36) | 8–114, median 38 | Units, position, head direction; no HD flags, so tuning must be computed; 825 GB with raw voltage | Ring; ring under a rotated cue; compares two genotypes |
| H4 | 001676 | Mouse postsubiculum, one-photon calcium imaging over weeks, 4 environments (Skromne Carrasco, Viejo, Peyrache) | 406 (60) | calcium: ROI traces; one file read has 291 ROIs with HD tuning curves stored; 2 of 60 are ephys files with 46 and 64 units | Position and head direction under `acquisition`; fluorescence under `processing/ophys`; 51 GB | Ring from noisy calcium data; stability of the ring across days |
| H5 | 000987 | Mouse retrosplenial cortex, open field + sleep | 14 (14) | 31–71, median 41 | Head direction and position are in `acquisition/CompassDirection` and `acquisition/Position` (not read by our loader); no cell labels; 1.2 GB, light | Ring, weaker (retrosplenial cells mix variables) |
| G1 | 000582 | Rat medial entorhinal cortex, 1×1 m open field, 10 min sessions, Sargolini et al. 2006 | 118 (118) | 1–19, median 4; MEC layers III, V and VI among the labels | Position (LED) and spikes; 1.9 GB total; no HD or grid labels in the file | Single grid cells and conjunctive grid×HD cells; **not enough cells at once for a torus** |
| G2 | 001701 | Mouse entorhinal cortex and hippocampus, Neuropixels, X-maze task (Aery Jones, Low, Cho, Giocomo) | 218 (60) | 148–704, median 324 | Units, position, `CompassDirection`; brain region is not in the unit table, only electrode indices; small files (6 GB total) | Large populations; open-field torus not guaranteed because the task is in a maze |
| G3 | 000053 | Mouse medial entorhinal cortex, tetrodes in open field + Neuropixels in a virtual linear track (Mallory, Giocomo) | 359 (40) | median 3 over the 40 files read (37 are open-field tetrode sessions); the 3 Neuropixels files read have 77, 303 and 424 | Neuropixels files are 40–110 GB each; 1.4 TB total | Few cells in the open field; the large recordings are on a linear track |
| G4 | 000943 | Mouse MEC, tetrodes, open field and virtual track (Clark & Nolan 2024) | 734 (40) | **0 in all 40 files read** | Only raw voltage and position in the files read; spikes would have to be sorted by us | Not usable now |

Not ranked because not opened: 000289 (Drosophila EPG ring attractor, two-photon, 221 files, 761 GB, unverified beyond the listing; it is a literal ring, so a possible third species) and 001684 (Drosophila head direction, the S3 manifest returned 0 assets). 001754 (hippocampus, head direction, space flight) is listed only.

## 2. Outside DANDI (all unverified, from titles and web search results)

- Gardner et al. 2022, *Toroidal topology of population activity in grid cells*: the data are on [Figshare](https://figshare.com/articles/dataset/Toroidal_topology_of_population_activity_in_grid_cells/16764508) (also an NTNU handle). This is the one dataset that already shows a torus, so it is the right check for the grid case. Format and size not checked.
- Peyrache et al. head-direction recordings (anterior thalamus, postsubiculum) are described as CRCNS `th-1` and are probably what DANDI 000056 republishes; this match is unverified.
- Chaudhuri et al. 2019 (ring-attractor structure in head-direction cells across wake and sleep) and Waaga et al. 2022 (grid-cell modules stay coordinated off cue) are published; where their data live was not established.

## 3. How our DANDI interface reads these, and what is missing

`neurocodes.data.dandi.list_assets` and `neurocodes.data.nwb.load_session` worked unchanged on every file opened (verified): the S3 manifest route is fine, a session loads in 2–15 s even from 30 GB files, and the authors' cell flags arrive in `Session.unit_info`.

Gaps found (verified on the files named):

1. `load_session` collects only `SpatialSeries` under `processing/behavior`. In 000987 (all 14 files) and in some 000056 files (for example Mouse32-140822, LED positions only under `acquisition`) it returns an empty `position`. Fix: also scan `acquisition`, and combine the three `CompassDirection/{rx,ry,rz}` channels of 000987 only after checking which one is yaw. This changes core file `src/neurocodes/data/nwb.py`, so it belongs in its own PR naming that file.
2. The unit (radians or degrees) of head direction is not stated consistently; `examples/data_survey_catalog.py` converts when values exceed 2π, the package does not.
3. Calcium sets (001676) need a reader for `processing/ophys` ROI traces, like the taste loader.
4. `dandi.search_dandisets` reports size 0 for dandisets whose metadata has no `assetsSummary` (most of these); sizes come from `list_assets` instead.
5. Brain region for 001701 is not in the unit table; it has to come from the electrodes table.

## 4. What it can and cannot validate

- The ring check above shows only that the data contain a circle of tuned neurons. It does not run our persistent-homology or embedding-dimension code. Whether those recover one loop (and no other) from 40–180 neurons with noise is the next test (W8 and W3 methods).
- The 000056 check averaged over the whole recording including sleep, so its numbers are a floor; restricting to the open-field epoch was not done.
- Grid: no gridness score or torus test was run on anything. The only data we can name as able to show a torus are the Gardner et al. recordings (not on DANDI) and possibly 001701 if its sessions include open-field epochs (unchecked).

## 5. Promising non-sensory datasets for later (unverified unless stated)

| Dandiset | What | Note |
|---|---|---|
| 000897, 001275 | Primate entorhinal / parietal cortex during mental navigation among 6 landmarks (Neupane, Fiete, Jazayeri) | Verified: the 30 files of 000897 hold trials and raw voltage in some files but **no sorted units in the files read**; spikes may need sorting |
| 001208 | Macaque dorsomedial frontal cortex playing "Mental Pong" (Rajalingham, Sohn, Jazayeri) | Listing only |
| 000130 | DMFC_RSG: macaque time-interval reproduction | Listing only; a one-dimensional timing variable |
| 000620 | Multi-object working memory, macaque frontal cortex | Listing only |
| 000469, 000575, 000574 | Human medial temporal lobe neurons during working-memory tasks | Listing only |
| 000468 | Human single neurons during the Treasure Hunt spatial task | Listing only; possible human grid-like cells |
| 000207 | Human neurons and episodic event boundaries | Listing only |

## 6. Proposed next steps

1. New thread: full report run on 000939 and 000056 (ring, H1 loop, noise sensitivity), after the loader fix in item 1 of section 3.
2. Calcium reader and report run on 001676 (noisy ring, days to weeks).
3. Decision for Joe: add a non-DANDI adapter (Figshare) to test the torus, or wait for open-field grid data on DANDI.
