# Grid cells and the torus: first test on Gardner et al. 2022 (DATA track)

Status, 5 December 2026: first runs. Every number below is copied from a run record: simulations from run `20261204T210400Z-data-survey-torus-calibration` ([JSON](../results/data_survey_torus_calibration.json)) and `20261205T021145Z-tool-example-simulated-torus`; real data from run `20261205T024916Z-data-survey-gardner-torus-laptop` ([JSON](../results/data_survey_gardner_torus.json)), made on Joe's laptop because Figshare cannot be reached from the cloud machine.

## Summary in plain language

**Question.** Grid cells in one module should, as a population, describe a doughnut-shaped space (a torus). Gardner et al. 2022 showed this with their own method. Does *our* method, which turns spikes into on/off activity and builds a shape from which cells fire together, find the same torus in their data?

**Answer so far: no.** On all three modules of rat R, day 1 (149–168 cells each, two hours of running), every run gives one piece with no loops and no hollow, Betti numbers (1, 0, 0). That held for every threshold tried (0.2 to 0.6), for random subsets of 40 and of 60 cells, for 100 ms instead of 50 ms bins, and for a stricter on/off rule. The torus has (1, 2, 1).

**Why, as far as we can tell.** Almost every pair of cells "fires together" by our test (78–97% of all possible pairs in each subset with the default on/off rule, 64–92% with the stricter one), so the loops and the hollow are filled in. Two measurements point to the same cause: no pair of cells clearly avoids another (the 10% of pairs that co-fire least still do so at about 0.36–0.53 of the chance rate, against 0.08 in our simulations), and 36–45% of a cell's "on" time (median) falls outside its own firing fields (17% in simulation). In the language of our loop-recovery theorem, condition (i) fails: cells fire outside their fields too often for any threshold to separate real overlaps from chance.

**What this does and does not mean.** It is *not* evidence against the torus, which the original authors found with a method designed for this noise (they average whole population vectors and remove noise before looking at shape). It is evidence that our on/off coding, as now set, does not carry the torus in this recording. On simulated grid modules the same code finds the torus once a subset has 60 or more cells, so the tool works when its conditions hold; the real data break one of those conditions.

**Next (proposed, not done).** (1) Measure each cell's out-of-field firing and keep the cleanest cells, or use the authors' labels to drop conjunctive cells. (2) Try a stricter code (activity at 0.7–0.8 of the peak, shorter smoothing). (3) Speed up the homology so that all cells of a module can be used at once. (4) Run modules of rats Q and S.

## Terms

- **Grid module.** Cells with one grid spacing and orientation; in the arena each fires at the corners of a triangular lattice, and cells differ by the lattice's offset (their *phase*).
- **Torus.** The space of phases: one lattice step in either direction returns to the same phase. Each cell has one field on it.
- **Betti numbers (b0, b1, b2).** Pieces, independent loops, enclosed hollows. Torus (1, 2, 1); a filled blob (1, 0, 0).
- **Binary code.** Spikes in time bins (50 ms), rates smoothed over 0.2 s, a cell *active* in a bin when its rate is at least a fraction (0.3) of its own peak; only running periods (above 2.5 cm/s).
- **Pair ratio ν.** How often two cells are active together, divided by the rate expected if they were independent. Cells whose fields overlap have ν well above 1; cells whose fields are far apart have ν near 0 if they never fire outside their fields.
- **Co-firing complex at threshold r.** Cells are vertices; a set of up to 4 cells is a face when every subset co-fires above r times its baseline (`estimate_complex`, W8). Sets of 4 are needed to see a hollow.
- **Window (T1).** Thresholds r that keep every real overlap and drop every non-overlap. It exists when (i) out-of-field firing is rare and (ii) real overlaps are not thin (`docs/theory/loop-recovery.md`; proof reviewed in the project by a fresh AI session, `research/EVIDENCE.md`).
- **False-positive proxy.** Share of a cell's active bins spent outside its own fields in the arena (fields: at least 0.3 of the cell's peak). Uses position only as a diagnostic.

## 1. Calibration on simulated modules (torus by construction)

Simulated module: phases uniform on the unit cell, hexagonal rate maps, Poisson spikes, 30 min in a 1.5 m box (`simulate_grid_module`). Same code and complex as the report. Number of simulated modules that give (1, 2, 1):

| Cells | Modules | r = 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | at some r |
|---|---|---|---|---|---|---|---|
| 40 | 8 | 0 | 0 | 0 | 0 | 0 | 0 |
| 60 | 4 | 0 | 0 | 2 | 3 | 3 | 3 |
| 80 | 2 | 0 | 0 | 2 | 2 | 1 | 2 |

With 40 cells the two loops usually appear (b1 = 2 in 6 of 8 modules at r = 0.4) but the hollow never does; at r = 0.2 false hollows appear (b2 = 3 to 10 at 40 cells). Status: numerical, for this simulation model only.

**Worked example** (run `20261205T021145Z-tool-example-simulated-torus`, 60 cells, seed 1): 35,999 bins, 8.73 cells active per bin. Betti numbers (1, 1, 1) at r = 0.3, (1, 2, 1) at r = 0.4 and 0.5: **recovered**. Pair-ratio quantiles (10, 25, 50, 75, 90%): 0.08, 0.15, 0.57, 1.97, 3.42. False-positive proxy (median) 0.17. At r = 0.4 the complex has 1,015 of 1,770 possible pairs.

## 2. Gardner et al. 2022, rat R day 1, open field

Data: Figshare article 16764508 version 6 (DOI 10.6084/m9.figshare.16764508.v6), one zip, MD5 `379bfdca61cd54d5f58cab9d3ba477de` (matches the record), SHA-256 `56842a7a…d495372`; no licence is listed in the Figshare record. Paper: Gardner et al., *Nature* 602, 123–128 (2022), doi:10.1038/s41586-021-04268-7. Session window 7457–16045 s minus 14778–14890 s, copied from the authors' code (`times_all` in `utils.py`, github.com/erikher/GridCellTorus); 7190 s of running in 1183 periods; arena 1.48 × 1.48 m, 100% of 5 cm bins visited. All cells of each module as stored (the authors' conjunctive-cell labels were not applied). Seed 0.

| Run | Module (cells) | Code | Subsets × cells | r | Betti, every subset and r | Pairs present (of possible) | Pair ratio 10% / 50% / 90% | Out-of-field share (median / 90%) | Wall time |
|---|---|---|---|---|---|---|---|---|---|
| R1-day1 | 1 (166) | 50 ms, 0.3 | 3 × 40 | 0.2–0.6 | (1, 0, 0) | 608–756 (780) | 0.39–0.53 / 0.94–1.02 / 1.58–1.87 | 0.45 / 0.60 | 3164 s |
| R2-day1-bin100ms | 2 (168) | 100 ms, 0.3 | 3 × 40 | 0.2–0.6 | (1, 0, 0) | 617–771 (780) | 0.41–0.50 / 1.00–1.02 / 1.89–2.07 | 0.39 / 0.66 | 146 s |
| R2-day1-active50 | 2 (168) | 50 ms, 0.5 | 3 × 40 | 0.2–0.6 | (1, 0, 0) | 497–717 (780) | 0.17–0.25 / 0.87–0.93 / 2.40–2.60 | not comparable* | 36 s |
| R1-day1-60cells | 1 (166) | 50 ms, 0.3 | 2 × 60 | 0.3–0.5 | (1, 0, 0) | 1524–1666 (1770) | 0.39–0.42 / 0.99–1.00 / 1.82 | 0.45 / 0.60 | 1087 s |
| R2-day1-60cells | 2 (168) | 50 ms, 0.3 | 2 × 60 | 0.3–0.5 | (1, 0, 0) | 1518–1702 (1770) | 0.41–0.44 / 0.99–1.02 / 1.93–2.01 | 0.39 / 0.61 | 1082 s |
| R3-day1-60cells | 3 (149) | 50 ms, 0.3 | 2 × 60 | 0.3–0.5 | (1, 0, 0) | 1457–1709 (1770) | 0.36–0.48 / 0.94–1.04 / 1.92–2.02 | 0.36 / 0.60 | 1104 s |

\* The out-of-field share there uses fields at 0.3 of the peak while activity is at 0.5, so it is not comparable with the other rows.

R1-day1 also ran 3 circular-shift shuffles per subset: none gave (1, 2, 1) at any r. Full face counts and undecided sets per subset and r are in the JSON. Not run: R2 and R3 with shuffles (time), rats Q and S, day 2.

## 3. What the results support

| Claim | Status |
|---|---|
| With 50 or 100 ms bins and activity at 0.3 or 0.5 of the peak, the co-firing complex of random 40- and 60-cell subsets of rat R day 1 modules 1–3 has Betti numbers (1, 0, 0) at every tested r | numerical (run 20261205T024916Z) |
| The failure comes from out-of-field firing (condition (i) of T1), not from too few cells | conjectured: supported by the pair-ratio spread and the out-of-field share against the simulations, and by 60 cells not helping; not tested by a cleaned-up code |
| Simulated modules: (1, 2, 1) at some r in 0 of 8 runs with 40 cells, 3 of 4 with 60, 2 of 2 with 80 | numerical (run 20261204T210400Z) |
| T1 recovers the torus under (G) and (W) | proof-reviewed (in-project AI review, `research/EVIDENCE.md`, 4 Dec 2026; the review notes it covers the hexagonal torus) |
| These data contain a torus | cited (Gardner et al. 2022, with their method); not reproduced here |

The real-data runs were made by commit 3b0e871, before the default subset size changed from 40 to 60 cells and before the verdict line learnt to mention two loops without a hollow; neither change affects the numbers above.
