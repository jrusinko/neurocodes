# Data survey: other senses, unusual senses, and cross-lab copies of our models (7–8 December 2026)

Workstream DATA. This note extends `docs/surveys/head-direction-grid.md` (head direction and grid cells) to every other sense we could find public single-neuron data for, and lists second and third labs' recordings of the models we already study (place, grid, head direction, taste) so that results can be compared across labs. It does not repeat the head-direction and grid tables of that note.

Sources of every number below: script `examples/data_survey_other_senses.py`; run records `research/runs/20261207T204546Z-data-survey-other-senses-index.json` (DANDI metadata screen), `20261207T204554Z-data-survey-other-senses-crcns.json` (CRCNS archive listing), `20261207T204602Z-data-survey-other-senses-open.json` (one NWB file opened per dandiset) and `20261208T012111Z-data-survey-other-senses-recheck.json` (up to three more files where the first held no neurons). Compact results: `docs/results/data_survey_other_senses.json`. Datasets outside DANDI and CRCNS come from a web search made in this thread (by a helper session using a smaller model; its labels are kept below) and were **not** opened.

## Summary for a non-specialist

Place cells tile a track; head-direction cells tile a circle. The project's idea is that any sense might be organised the same way: each neuron answers to one region of some "stimulus space", and the overlaps between neurons reveal the shape of that space. To test the idea on a new sense we need recordings of **many neurons at once** while the animal receives **many different stimuli** whose values are written down.

What we found:

1. **There is a lot of usable data, and much more than DANDI alone.** The CRCNS archive (147 data sets) is readable from our cloud machine through its Amazon mirror even though the CRCNS website is blocked; so are the Allen Brain Observatory and IBL buckets. Figshare, Zenodo, Dryad, OSF, EBRAINS and most other repositories are blocked from the cloud machine but can be downloaded on Joe's laptop.
2. **Best next senses, ready to load today** (sorted neurons and a stimulus table already in the file): hearing in mouse auditory cortex (DANDI 000986: 107 neurons, 7,448 tone presentations with frequency and loudness), vision in mouse visual cortex (Allen OpenScope sets with 2,500–3,400 neurons per session and grating tables with orientation and spatial frequency), proprioception in monkey area 2 (DANDI 000127: 65 neurons, arm bumped in 8 directions, a natural circle), and touch in the mouse superior colliculus (DANDI 000301: 68 neurons, whisker-guided wall position).
3. **Smell** is available but harder: two-photon data from mouse piriform cortex (531 cells) and olfactory bulb glomeruli, and the large CRCNS `pcx-1` electrophysiology set of olfactory bulb plus piriform cortex (437 GB).
4. **Senses humans do not have**: we found a whole-brain worm data set with chemical stimuli and named neurons (DANDI 000981), a fly compass ring (DANDI 000289, 20 imaging regions), honeybee mushroom-body neurons that respond to smell and sight (DANDI 002133), heat responses in zebrafish brain and trigeminal ganglion (DANDI 000235, 001337, 001339), locust hearing receptors and zebra-finch song neurons (CRCNS), and, outside these archives, weakly electric fish electroreceptor recordings (GIN, Dryad) and bat hippocampus in very large flight environments (Zenodo). None was found for magnetoreception, infrared pit organs or the lateral line; that is a statement about what loaded, not proof that none exist.
5. **Cross-lab copies of our models are plentiful for place cells** (more than ten labs on DANDI and CRCNS, rat, mouse, macaque and bat), present for head direction and grid cells, and **thin for taste** (one possible Katz-lab record on Zenodo, not opened).

## 1. Definitions used in this note

- **Dataset.** One published collection with a persistent identifier: a dandiset number (e.g. 000986), a CRCNS code (e.g. `pcx-1`), or a DOI.
- **Unit.** One neuron isolated by spike sorting from an extracellular recording; in an NWB file, one row of the `units` table.
- **ROI (region of interest).** One cell (or one glomerulus or neuropil region) segmented from an imaging movie; in an NWB file, one row of a `PlaneSegmentation` table. ROIs give fluorescence, not spikes, so they need the calcium handling already used for taste (W7).
- **Simultaneously recorded neurons, n.** Units or ROIs in one file (one session). A map can be read only from neurons recorded together; our torus simulations needed about 60 cells or more (`docs/surveys/grid-torus.md`).
- **Stimulus (or behaviour) variable.** A quantity written in the file for each trial or time point: tone frequency, grating orientation, odour identity, bump direction, position. Without it we can still compute the shape of the co-firing pattern but cannot check it against the world.
- **Interval table.** An NWB table of time intervals (`trials`, `*_presentations`, `epochs`) whose columns hold the stimulus variables of each interval.
- **Candidate map space.** The space we would expect the neurons to tile if the project's idea holds: a line for tone frequency, a circle for orientation or direction, a product such as frequency × loudness, or a set of points with no known geometry (odours). This is a hypothesis to test, not a finding.
- **Verified / opened.** A file of the dataset was opened over the network in this survey and the counts were read from it. **Listed** means only the dataset's metadata or description document was read. **Web** means it was found by web search and labelled as in section 6.
- **Screening tier.** A: sorted neurons and a stimulus table are in the file and our loader can reach them; B: usable after a small reader (calcium traces, non-standard tables, or files outside DANDI); C: needs spike sorting or ROI segmentation from raw data, or the stimulus is not in the file; D: not usable for this project (slices, anatomy, single cells, LFP only).

## 2. Where the data live, and what the cloud machine can reach

Tested on 7 December 2026 by direct requests from the cloud container ("open" = listing or file returned; "blocked" = no connection through the proxy).

| Repository | What it holds | From the cloud | Notes |
|---|---|---|---|
| DANDI (S3 bucket `dandiarchive`) | 1,304 dandisets listed, 1,028 with metadata; NWB files | **open** (the API host is blocked; the bucket is enough) | as in earlier surveys |
| CRCNS mirror on AWS (`crcnsarchive`) | 147 data sets: hippocampus, visual, auditory, somatosensory, songbird, olfactory, fly | **open** | the crcns.org website and NERSC portal are blocked; the mirror needs no account. Most sets are MATLAB or text files in `.tar.gz`, not NWB |
| Allen Brain Observatory (`allen-brain-observatory`, `visual-behavior-neuropixels-data`) | mouse visual coding 2p and Neuropixels | **open** (listing only read) | `visual-coding-neuropixels/ecephys-cache/` present |
| Allen Institute for Neural Dynamics (`aind-open-data`) | NWB sessions | **open** (listing only read) | contents not surveyed |
| IBL (`ibl-brain-wide-map-public`) | Brain-wide Neuropixels, decision task | **open** (listing only read) | the ONE API host `openalyx` is blocked |
| Figshare, Janelia Figshare, Zenodo, Dryad, OSF, Mendeley Data, Harvard Dataverse, GIN G-Node, EBRAINS, OpenNeuro, Brain Image Library, DABI, NeMO, Donders, PhysioNet | per-paper data | **blocked** | download on Joe's laptop, as for the Gardner torus data (PR #79) |
| NTNU Kavli grid-cell pages | Moser-lab grid data by DOI | not tried from the cloud | web listing only |
| Buzsáki lab databank | hippocampal and thalamic data | not tried; its CRCNS copies are on the open mirror | |

## 3. Worked example: screening one dataset (DANDI 000986, mouse auditory cortex)

This shows the screening procedure on one dataset from start to finish; every number is copied from `docs/results/data_survey_other_senses.json` (`open` → `000986`).

1. **Find it.** The DANDI metadata screen (`index` step) matched the dandiset's description to the audition pattern (`auditory|cochlea|…`). Title: "Auditory cortex Neuropixels recordings and pupil diameter traces from mice during passive exposure to pure tones". A pattern match only says the words occur.
2. **List its files.** The S3 manifest lists 15 NWB files, 3.9 GB in total. Small files mean no raw voltage, so streaming is cheap.
3. **Open the median file.** `sub-LA11/sub-LA11_ses-3_behavior.nwb` (263.8 MB). Its `units` table has **107 units** with columns `id` and `spike_times` (no brain-area or quality column). `processing/behavior` holds `PupilTracking` and `running_speed`.
4. **Find the stimulus.** The `trials` interval table has **7,448 rows** with columns `stim_frequency`, `stim_amplitude`, `stim_duration`, `start_time`, `stop_time`; a second table `spontaneous_blocks` has 5 rows (baseline periods).
5. **Name the candidate map space.** Auditory cortex is tonotopic: neurons prefer a frequency, and log-frequency is a line. With two variables (frequency and level) the candidate space is a strip, frequency × level, so the prediction is a code whose overlaps fit an interval or 2-D convex layout (W5, W8), with no loops (H1 = 0). A finding of a loop would be a surprise worth checking.
6. **Check the count against our needs.** 107 neurons is above the ~60 our torus simulations needed and similar to the HD sessions where the ring was recovered (42–185 units). About 7,448 / 15 ≈ 500 presentations per file if sessions are similar (not checked).
7. **Assign a tier.** Sorted spikes and a stimulus table with the variable named: **tier A**. What is not known: which units are in auditory cortex proper (no area column), the number of distinct frequencies and levels, and whether the other 14 files are similar.
8. **What it can and cannot show.** It can test whether the co-firing code of auditory cortex has the shape of a line or strip in stimulus space. It cannot show that the brain "uses" that map; it is passive listening without a task.

## 4. Other senses: ranked candidates

Counts come from one opened file per dandiset (column "Opened": file size; units or ROIs in that file; the main interval table and its stimulus columns). Where the first file held nothing, the recheck step opened up to three more and the better file is named. "Size" is the dandiset total from its S3 manifest. Rows without a count were listed but not opened.

### 4.1 Hearing (audition)

| Tier | Dataset | Species, area | Opened: n per file | Stimulus variables in the file | Candidate map space |
|---|---|---|---|---|---|
| A | DANDI 000986 (15 NWB, 3.9 GB) | mouse auditory cortex, Neuropixels | 107 units | `trials` 7,448: frequency, amplitude, duration | line (log frequency), strip with level |
| A | DANDI 001419 / 001420 / 001421 (94 / 13 / 26 NWB) | mouse auditory cortex / inferior colliculus / MGN, linear probe | 336 / 152 / 77 units | `trials` 201 / 212 / 202 with start and stop only; a `StimulusEvent` series in 001419 | as above, three stations of one pathway; stimulus values must be read from the stimulus series (not checked) |
| B | CRCNS `aa-4` (6.9 GB), `aa-5` (164 GB) | zebra finch auditory neurons, all vocalisation types; `aa-5` freely behaving | listed | vocalisation categories | a set of call types: a "space" with unknown geometry |
| B | CRCNS `ac-3` (0.8 GB) | rat A1, dense single units, dynamic broadband sounds | listed | spectro-temporal stimulus | frequency × time-modulation |
| B | CRCNS `bst-2` (5.3 GB) | rabbit inferior colliculus, natural sounds | listed | natural sounds | sound-texture space |
| B | Zenodo 10.5281/zenodo.8044773; 10.5281/zenodo.17211353 | ferret A1 and PEG, natural sounds (849 + 398; 2,128 + 746 units stated on the pages) | web (read-directly by the helper; blocked from the cloud) | natural sound library | sound-texture space |
| D | DANDI 001197 / 001262 | gerbil auditory nerve fibres | the draft manifest of 001197 lists no NWB | — | single fibres, not a population |

### 4.2 Vision

| Tier | Dataset | Species, area | Opened: n per file | Stimulus variables | Candidate map space |
|---|---|---|---|---|---|
| A | DANDI 001568 (8 NWB, 74.9 GB) | mouse, Allen OpenScope cross-species V2, Neuropixels | 2,512 units | `drifting_gratings_field_block_presentations` 1,500 rows and receptive-field mapping 4,860 rows: orientation, spatial frequency, contrast | circle (orientation) × line (spatial frequency); visual field (2-D) from receptive-field mapping |
| A | DANDI 001637 (60 NWB, 770 GB) | mouse, Allen OpenScope predictive processing | 3,355 units | block tables (stimulus diameter, delay, condition) | as above |
| A | DANDI 000253, 000690 (98 / 156 NWB) | mouse, Allen OpenScope oddball / Vision2Hippocampus | first file per-probe with 0 units; recheck: 3,101 and 3,091 units in session files | receptive-field and grating tables (000253); disk and ring stimulus tables (000690) | visual field, orientation |
| A | DANDI 001677 (6 NWB, 0.3 GB) | rat retinal ganglion cells, MEA | 222 units | `trials` 299 with `stimulus_condition` | light-level and colour conditions; no continuous space |
| B | DANDI 000402 (MICrONS, 1.35 TB) | mouse visual cortex, 2p | 8 planes of 573–1,445 ROIs | `Clip` 384 (natural movies), `Monet2`, `Trippy` with orientation fields | orientation circle; natural-movie space |
| B | DANDI 002028 (33 NWB, 0.3 GB) | anaesthetised LGN, 7-electrode array (the species field is an ontology link, not read) | 12 units | `trials`, `repetitions`: contrast; white-noise stimulus series | few units: single-cell checks only |
| B | Allen Visual Coding Neuropixels (AWS) and Stringer et al. 2018 (Janelia Figshare 6845348, 10,000 neurons, 2,800 natural images) | mouse visual cortex | listing only / web | gratings, natural images | orientation circle; image space |
| B | CRCNS `pvc-8`, `pvc-11`, `v1v2-1`, `v4-2`, `mt-2`, `lgn-1`, `ret-1` | macaque V1/V2/V4/MT, mouse LGN, mouse retina | listed | gratings, natural images, crowded displays, movies | orientation circle; motion direction circle (MT) |
| C | DANDI 000296, 001205 (Drosophila visual), 001453 (zebrafish visuomotor), 000870 (rat retina), 000628 (macaque ventral stream), 001838 (macaque oddball) | | 0 units / 0 ROIs in opened files: raw two-photon movies only (000296, 001205), behaviour only (001453), raw voltage only (000870), non-standard `processing/ecephys/rasters` (000628), multi-unit envelope only in a 28.8 GB file (001838) | | |

### 4.3 Smell (olfaction)

| Tier | Dataset | Species, area | Opened: n per file | Stimulus variables | Candidate map space |
|---|---|---|---|---|---|
| B | DANDI 000167 (5 NWB, 1.2 GB) | mouse piriform cortex, 2p, passive odours | 531 ROIs | `trials` 80 (times only); stimulus series `odor` | odour set; geometry unknown (the "do mice smell in three dimensions" question) |
| B | DANDI 001170 (12 NWB, 353 GB) | mouse olfactory bulb glomeruli, mesoscale 2p | 3 planes of 52–102 ROIs | `trials` 100 and `odor_valve_openings` 500: odorant, concentration | odour × concentration |
| B | DANDI 000785 (61 NWB, 7 GB) | mouse olfactory cortex, projection-specific | 482 ROIs | `trials` 100 with reward and lick columns | task-dependent odour code |
| B | CRCNS `pcx-1` (437 GB) | mouse olfactory bulb + piriform cortex, simultaneous electrophysiology, respiration, odour panels | listed | odours, concentrations, light stimulation | odour space with sniff phase (a circle) as a second coordinate |
| B | Dryad 10.5061/dryad.n2z34tmtj (15.9 GB), Zenodo 5771519 (7.2 GB) | mouse bulb and piriform (Bolding; Nagappan & Franks) | web, read-directly by the helper; blocked from the cloud | odours, brain states | as above |
| A | DANDI 001335 (1 NWB) | mouse hippocampus, Neuropixels, odour presentation | 283 units | interval tables `Odor A ON` … `Odor F ON`, three blocks | odours as places? (sequence task) |
| B | DANDI 001470 (89 NWB, 6.9 TB) | mouse hippocampus, odour sequences | recheck: 56 units in a derivatives `_ecephys` file | `trials`, `epochs` | odour sequence space |
| C | DANDI 000773, 000467 (ants, ~15,000 files each), 000930, 000560, 001252, 000555 | ant antennal lobe; fly mushroom body; olfactory bulb and breathing | ants: raw two-photon volumes only; the others list no NWB in the draft manifest | | |

### 4.4 Touch, whiskers, proprioception and the space around the head

| Tier | Dataset | Species, area | Opened: n per file | Stimulus variables | Candidate map space |
|---|---|---|---|---|---|
| A | DANDI 000127 (2 NWB, 1.8 GB) | macaque area 2 (S1), reaching with bumps | 65 units | `trials` 826: `bump_dir`, `cond_dir`, times | **circle** (bump or reach direction): a known geometry, like head direction |
| A | DANDI 000301 (14 NWB, 29.7 GB) | mouse superior colliculus, whisker-guided VR | 68 units | `trials` 226: `surface_location`, excursion times; stimulus series `surface_location` | line (distance of wall from the face) |
| A | DANDI 001788 (38 NWB, 343 GB) | mouse, Aβ mechanoreceptor drive to S1, Neuropixels | 152 units | `trials` 300: `cond` | discrete conditions |
| A | DANDI 001530 (161 NWB, 2.6 TB) | mouse whisker responses gated by frontal cortex | recheck: 511 units in a processed-behaviour file | `trials` (auditory and whisker stimuli, context) | task variables |
| A | DANDI 001687 (134 NWB, 2.1 TB) | mouse brainstem, peri-head distance | recheck: 26 units in a spike-sorted session | `wall_pass_epochs` 180 in the first file | line (distance of an object from the head): a near-space map |
| B | DANDI 001341 (2 NWB) | mouse barrel cortex, tactile VR | 43 units | `trials` 1,027 with `trial_type` | |
| B | CRCNS `ssc-1`/`ssc-2` (pole localisation, 2p, 165/344 GB), `ssc-10` (9 whiskers deflected one at a time), `ssc-9` (single and 2-whisker stimulation), `ssc-6`, `ssc-11` | mouse vibrissal S1 | listed | pole position; whisker identity | **whisker pad grid** (2-D, a known layout: rows × arcs) |
| B | Dryad 10.5061/dryad.nk98sf7q7 (4 GB) | macaque area 2, whole-arm kinematics, active vs passive | web | arm kinematics | arm-posture space |
| C | DANDI 000013, 000005 | barrel cortex, whole-cell and juxtacellular | 0 and 5 units: one cell per session | | not populations |
| C | DANDI 001091, 000880, 000401 | tactile coding, forepaw vibrotactile, human S1 | no NWB in the draft manifest | | |

### 4.5 Self-motion and balance (vestibular)

| Tier | Dataset | Species, area | n | Variables | Candidate map space |
|---|---|---|---|---|---|
| B | CRCNS `stc-1` | macaque MSTd and VIP, heading discrimination (visual and vestibular cues) | listed (the archive holds small `.mat` files) | heading angle, cue type | circle or line of headings |
| — | DANDI search | | the `vestibular` pattern matched only an organoid dataset; no vestibular-nucleus or otolith recordings found | | |

### 4.6 Temperature and pain

| Tier | Dataset | Species, area | Opened: n per file | Variables | Candidate map space |
|---|---|---|---|---|---|
| B | DANDI 000235 (+ 000236–000238) | zebrafish larva forebrain (midbrain, hindbrain, reticulospinal), 2p | 30 planes of 642–1,128 ROIs | stimulus series `Temperature_Z0…` (a temperature trace per plane) | **line** (temperature): a one-dimensional continuous sense |
| B | DANDI 001337 / 001339 | zebrafish hindbrain / trigeminal ganglion, hot and cold | 2,506 / 65 ROIs (suite2p) | temperature stimulus series | line (cold to hot), possibly two branches |
| C | DANDI 001708 (101 NWB, 0.1 GB) | rat RVM ON/OFF cells, noxious heat | 1 unit per file | stimulus series `heat`; paw withdrawal | single cells |
| C | DANDI 000486 (thermal plaid replay) | zebrafish | the opened file returned HTTP 404 | | |
| — | DRG / spinal calcium imaging panels | | web: papers only, no dataset found | | |

### 4.7 Interoception and oro-facial senses

| Tier | Dataset | Species, area | Opened: n per file | Variables | Candidate map space |
|---|---|---|---|---|---|
| A | DANDI 001619 (335 NWB, 130 GB) | mouse brainstem, orofacial rhythms | 356 units | `trials` 353 (times, durations) | phase of breathing, licking, whisking: **circles** (rhythm phase) |
| C | DANDI 001527 | orosensory-motor cortex 3-D tuning, feeding and drinking | no NWB in the draft manifest | | |
| — | vagal / nodose ganglion imaging | | web: no dataset found | | |

### 4.8 Senses humans lack, or that work differently

| Tier | Dataset | Species, sense | n | Variables | Candidate map space |
|---|---|---|---|---|---|
| B | DANDI 000981 (47 NWB, 82 GB) | *C. elegans* whole brain, chemosensory responses of both sexes, NeuroPAL neuron identities | `processing/CalciumActivity` with `ActivityTraces`, `StimulusInfo`, `TrackedNeurons`; one segmentation of 192 entries | chemical stimuli | chemical space read by **named, identified neurons**: the same neuron in every animal, so codes can be pooled across animals |
| B | DANDI 000776 (38 NWB, 1 TB) | *C. elegans* brain-wide activity with behaviour; a heat stimulus | segmentations of 135 and 93 entries | angular velocity, head curvature, feeding, heat | behaviour space |
| B | DANDI 000289 (221 NWB, 761 GB) | *Drosophila* EPG compass neurons, cue reliability, wind cue | 20 ROIs (glomeruli) | `Position` in `processing/behavior` | **circle** (a literal ring of glomeruli): a third species for the ring check |
| B | DANDI 002133 (45 NWB, 0.2 GB) | honeybee mushroom body output neurons, odour and visual | 4 units per file (tetrode) | `trials` 80: modality, stimulus code, conditioning | multisensory association; too few cells for a map |
| B | CRCNS `fly-1` (1.0 TB) | *Drosophila* whole brain, light-field microscopy, with stimuli and behaviour | listed | stimuli (odour, light, …) and behaviour | |
| B | CRCNS `ia-1` | locust auditory receptor cells | listed | sound stimuli | |
| B | CRCNS `aa-3`, `am-1`…`am-4` | zebra finch song system (mostly motor; `am-4` includes listening to a tutor) | listed | song | song-syllable space |
| B | GIN g-node.5b08du; Dryad 10.5061/dryad.d8p66 (2.38 GB) | weakly electric fish (*Apteronotus*), electroreceptor afferents and midbrain; communication stimuli | web, read-directly by the helper; blocked from the cloud | electric-field amplitude modulations | envelope / beat space |
| B | Zenodo 10.5281/zenodo.4646728 | bats, CA1 in very large flight environments (Eliav et al. 2021) | web; the archive looks like figure-level data, not spike trains (not opened) | position | a very long 1-D track (multi-field place cells) |
| B | Zenodo 19461 (840 MB) | locust antennal lobe, one tetrode, citral | web | one odour | not a population |
| B | Dryad 10.5061/dryad.w9ghx3g4v (320 MB) | *C. elegans* freely moving, copper boundary | web | aversive chemical | |
| — | magnetoreception, infrared pit organs, lateral line, star-nosed mole, barn-owl auditory space map | | no data set found in DANDI, CRCNS titles or the web search; the web search for several of these was not run (see section 6) | | |

## 5. Cross-lab datasets for the models we already study

### 5.1 Place cells (other labs than DANDI 000044)

| Tier | Dataset | Lab / paper (as listed) | Opened: n per file | Behaviour |
|---|---|---|---|---|
| A | DANDI 001880 (42 NWB, 6.5 GB) | mouse CA1 and CA3, spatial memory | 165 units (CA3 90, CA1 75) | position not checked |
| A | DANDI 001775 (85 NWB) | mouse hippocampus, spatial working memory | recheck: 126 units | consummatory and pre/post-prandial intervals |
| A | DANDI 000552 (115 NWB, 1.8 TB) | mouse hippocampus, preconfigured dynamics | 81 units | `epochs` with environment and task |
| A | DANDI 000447 (5 NWB) | rat CA1–PFC, novel/familiar W-track | 67 units | `trials` 239: start and end well, trajectory |
| A | DANDI 001754 (8 NWB) | rat hippocampus, 3-D selectivity in space flight | 48 units | `epochs` 2 | a three-dimensional place map |
| A | DANDI 000165, 000213 | mouse DG/CA3 (Aery Jones 2021); rat hippocampus to lateral septum | 32; 15 units | `trials` with linearised position (000213) |
| B | DANDI 000054 (Plitt & Giocomo 2021, CA1 2p VR), 001361 (Sosa 2025), 001710 (Plitt & Kaganovsky 2026), 002030 (1p, circular open field), 002047 (1p, WT and 5xFAD) | | 1,497; 1,957; 972; 343; 59 + 35 ROIs | VR position in `processing/behavior` (000054) |
| C | DANDI 000115, 001942 (Frank lab rat replay, multi-TB), 000405 (Gonzalez & Giocomo, non-standard tables) | | 0 units in the opened files (raw voltage or tables in `acquisition`) | |
| B | CRCNS `hc-3` (7,736 cells over 11 rats, stated in its description), `hc-11` (CA1 novelty; its session names, e.g. Achilles_10252013, match DANDI 000044, so probably the same recordings rather than a second lab), `hc-6`, `hc-13`, `hc-19`, `hc-28` (rat CA1/CA3/MEC/PFC), `hc-16` (mouse CA1, ring, rotating circular arena), `hc-17` (mouse DG), `hc-18` (rat CA1 on a model train), `hc-22`, `hc-30` (mouse CA1 tetrodes and calcium), `hc-12`, `hc-21` (macaque hippocampus, virtual navigation) | | listed | |

### 5.2 Grid cells (beyond `docs/surveys/head-direction-grid.md` and the Gardner torus)

- CRCNS `hc-27` (rat MEC along the dorsoventral axis) and `hc-20` (rat MEC, stable and rotating arena): listed; `hc-3` also holds entorhinal cells.
- NTNU Kavli grid-cell data (Hafting 2005, Sargolini 2006, Brun 2008, Hafting 2008; DOIs 10.11582/2017.00017, .00019, .00020, 2018.00015): web, read-directly by the helper; MATLAB files; Sargolini 2006 is also DANDI 000582, which has few cells at once.
- Calcium grid data (Obenhaus 2022 and others): web search found no dataset.

### 5.3 Head direction (beyond 000939, 000056, 001699, 001676, 000987)

- CRCNS `th-1` (anterior thalamus and post-subiculum, freely moving mice, 508 GB): listed; probably the same recordings as DANDI 000056 (unverified).
- DANDI 000289: *Drosophila* EPG ring, 20 ROIs per file (opened; section 4.8). A third species, and a ring that is anatomically visible.
- DANDI 000127 (bump direction in area 2) and CRCNS `stc-1` (heading in MSTd/VIP) are circles in other senses, useful as "ring" controls outside the head-direction system.

### 5.4 Taste (beyond DANDI 002009)

- DANDI: the taste pattern matched only 002009 and 001527 (the latter has no NWB in its draft manifest). Five other insula datasets are slice physiology (tier D).
- CRCNS: no gustatory data set among the description pages read (first page only).
- Web: a Katz-lab record (Baas-Thomas et al., gustatory cortex and ingestive EMG, Zenodo 10.5281/zenodo.18554237, listed by Brandeis ScholarWorks); the Zenodo record itself was not opened. No Fontanini, Livneh or taste-ganglion imaging dataset was found.

## 6. What did not load, and what was not searched

- **Blocked from the cloud machine:** crcns.org and its NERSC portal, Figshare and Janelia Figshare, Zenodo, Dryad, OSF, Mendeley Data, Harvard Dataverse, GIN, EBRAINS, OpenNeuro, Brain Image Library, DABI, NeMO, Donders, PhysioNet, the Allen API host, the IBL ONE host and the DANDI API host. Every non-AWS row above is therefore web-only.
- **No NWB in the draft manifest** (may be embargoed, empty or published only as a version): DANDI 000716, 001532, 001197, 000930, 000560, 001252, 000555, 001091, 000880, 000401, 001946, 001542, 001527.
- **Opened but unusable as read:** 000486 (HTTP 404 on the file); 001431 (its `units/id` has 43,885,800 rows, which cannot be a unit count; the file description reads "Spking storage example"; not interpreted).
- **The DANDI screen is a word match** on metadata text. A dataset whose description does not use the words in `CATEGORIES` was missed; 12 categories were screened.
- **CRCNS titles** were read from the first page of each description document; 139 of 147 titles were extracted, the rest have no description file in the bucket.
- **Web search** (helper session, standard mode, 7 December): no dedicated search was run for magnetoreception, snake infrared pit organs, lateral line, mosquito, moth or star-nosed mole; searches for barn-owl space maps, Drosophila compass datasets, DRG panels, Obenhaus/Waaga/Gerlei/Campbell grid data, bat echolocation and Fontanini/Livneh taste data returned papers but no datasets. Some pages it read were stored copies, not live fetches.
- No novelty is claimed for any analysis these data might allow.

## 7. Suggested order

1. **Hearing, DANDI 000986** (tier A, small): first sense where the candidate map is a line we know in advance (tonotopy). Run `neurocodes report` once the loader can take stimulus columns from `trials`.
2. **Proprioception, DANDI 000127** (tier A, 2 files): a circle (bump direction) outside the head-direction system, a second ring control.
3. **Vision, DANDI 001568** (tier A, 2,512 units): orientation is a circle; check the loop on a large population.
4. **Temperature, DANDI 000235/001337** (tier B, calcium): a one-dimensional continuous sense in a non-mammal; needs the calcium reader built for taste.
5. **Smell, DANDI 000167 and CRCNS `pcx-1`**: the open question of odour-space dimension; needs a calcium reader (000167) and a CRCNS reader (`pcx-1`).
6. **Worm chemosensation, DANDI 000981**: identified neurons allow pooling across animals, which no mammalian data set allows.
7. **Cross-lab place cells**: DANDI 001880 and CRCNS `hc-3`/`hc-11` against our 000044 results.

Loader work these need (core file `src/neurocodes/data/nwb.py`, its own PR): read stimulus columns from any interval table; read `PlaneSegmentation` fluorescence for calcium; read `processing/ecephys` raster tables (000628); a CRCNS adapter for the AWS mirror (`.tar.gz` of MATLAB or text files).
