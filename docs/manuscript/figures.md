# Figure register

*Which figures exist, which are expected, and where each goes in the [article](article.md) and the [chapters](textbook/). Paths are relative to `docs/`.*

## Existing

| Figure | File | Made by | Goes in |
|---|---|---|---|
| Place fields (the 1-D Venn diagram) and the pairwise relation map, Buddy outbound | `figures/buddy_out_fields.png` | `examples/place_cells_dandi_000044.py` | Article §5.1; chapter 8 |
| Shift null for recall, Buddy outbound | `figures/buddy_out_null.png` | same | Chapter 8 |
| Recall against laps, original Poisson test | `figures/ca1_recall_vs_laps.png` | `examples/ca1_theory_predictions.py --relation-test poisson` | Article §5.1; chapter 8 |
| Recall against laps, calibrated test and dropout-aware containment | `figures/ca1_recall_vs_laps_calibrated.png` | `examples/ca1_theory_predictions.py` | Article §5.1; chapters 3, 4, 8 |
| Predicted against observed violation ratio κ | `figures/ca1_kappa_predicted_vs_observed.png` | same | Article §5.1; chapter 2 |
| **Figure 1.** The map of the track from spikes alone: fields and dropout, co-firing arcs, nerve layout, population manifold, two barcodes, reconstructed track, single laps (Achilles inbound) | `figures/topology/Achilles-10252013_in.png` | `examples/track_topology_dandi_000044.py` (PR #43) | Article §5.4; chapters 7, 8 |
| Both running directions on the unfolded track: line or loop? (Achilles) | `figures/topology/Achilles-10252013_both.png` | same | Chapter 7 |
| The same for every 000044 run (`<session>_in.png`, `_out.png`, `_both.png`) | `figures/topology/` | same | Reference |

## Expected

| Figure | From | Goes in | Status |
|---|---|---|---|
| Open field against track: the estimated complex and its witnesses (chordless cycles) | Visualisation work, or W8 | Article §5.5; chapter 7 | Not started |
| Recall against traversals on DANDI 001958 (16 runs) | W6 | Article §5.2; chapter 8 | Not started (numbers are in `results/ca1-predictions.md`) |
| Taste: the interval order NaCl–sucrose–citric–quinine and the rank-2 split | W7 | Article §5.7; chapter 9 | Not started |
| Noise floor against per-bin dropout for the CA1 certificates | W4 / W6 | Article §5.6; chapter 6 | Not started |

When a figure lands, add the file here, put it in the article where the "Goes in" column says, and drop it from "Expected".
