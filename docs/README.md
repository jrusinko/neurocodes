# Documentation index

Where every finding of the project lives. Rules for working on the project are in [`AGENTS.md`](../AGENTS.md); live status is in [`research/STATE.md`](../research/STATE.md); the evidence tier of each claim is in the claim register [`manuscript/claims.md`](manuscript/claims.md). This page lists documents and does not restate results, so it does not go stale when a result changes. When you add a theory note, results page or survey, add its row here.

## Layout

| Folder | What it holds | Who writes it |
|---|---|---|
| [`plan.md`](plan.md) | Open items, one section per workstream | each workstream, its own section |
| [`theory/`](theory/) | Theory notes with proofs (status labels *Proved here*, *Known*, *Checked numerically*, *Conjecture*) and their check scripts `*check*.py`, run in CI | the note's workstream |
| [`results/`](results/) | Results pages: measurements on public data and simulations, with their small JSON outputs | the page's workstream |
| [`surveys/`](surveys/) | Which datasets exist, how to read them, and first tests of access | DATA, W7 |
| [`experiments/`](experiments/) | Proposed experiments and hypotheses about map geometry (proposals, not run by the project) | EXP |
| [`figures/`](figures/) | Figures shown on results pages and in the manuscript | the result's workstream |
| [`tool/`](tool/) | Documentation of the `neurocodes` package and report tool for users | TOOL |
| [`manuscript/`](manuscript/) | Article, textbook chapters, claim register, bibliography | MS |
| [`../research/`](../research/) | How the project is run: state, evidence and review log, decisions, checkpoints, run records, reviews, archive | ARCH (and each workstream's own rows) |

## Theory notes (`theory/`)

| Note | Workstream | Subject | Checks |
|---|---|---|---|
| [statistical-canonical-form.md](theory/statistical-canonical-form.md) | core | What the noise-tolerant pipeline estimates; T1–T9 | `checks.py` |
| [research-update-2026-12.md](theory/research-update-2026-12.md) | core | Literature review 2022–2026 and the open-problem list OP1–OP13 (append-only) | — |
| [calibration.md](theory/calibration.md) | W1 | Calibrated relation tests for autocorrelated activity | `calibration_checks.py` |
| [dropout-containment.md](theory/dropout-containment.md) | W2 | Containment relations under dropout | `checks_dropout.py` |
| [persistent-canonical-form.md](theory/persistent-canonical-form.md) | W3 | Threshold sweep and the persistent canonical form | `persistent_checks.py` |
| [margin-certificates.md](theory/margin-certificates.md) | W4 | Margins and certified convexity obstructions | `margin_checks.py` |
| [interval-codes.md](theory/interval-codes.md) | W5 | Noisy interval codes | `interval_checks.py` |
| [taste-boolean-structure.md](theory/taste-boolean-structure.md) | W7 | Taste codes as Boolean matrices: interval orders, Boolean rank | `checks_taste.py` |
| [embedding-dimension.md](theory/embedding-dimension.md) | W8 | Embedding dimension from noisy codes: Leray and Helly bounds | `dimension_checks.py`, `dimension_search.py` |
| [polarized-stability.md](theory/polarized-stability.md) | W9 | Stability of reg and pdim of polarized neural ideals; restricted Betti tables | `polarized_stability.py` |
| [perceptual-space.md](theory/perceptual-space.md) | W10 | The "space" of a sense: maps, not only channels | `perceptual_space_checks.py` |
| [embeddability-framing.md](theory/embeddability-framing.md) | MATH | Framing of the embeddability, topology and persistence questions (T1–T9 of the math track) | — |
| [loop-recovery.md](theory/loop-recovery.md) | MATH | Loops and hollows from noisy codes (T1), dropout invariance (P3) | `loop_recovery_checks.py` |
| [intrinsic-dimension.md](theory/intrinsic-dimension.md) | MATH | Intrinsic dimension from a noisy code (T2) | `intrinsic_dimension_checks.py` |
| [dimension-notions.md](theory/dimension-notions.md) | MATH | Every notion of "dimension" (DN1–DN23) with definitions, meaning and what the code computes; relations DR1–DR27 (variety of the neural ideal = union of maximal subcubes); nomenclature review | `dimension_notions_checks.py` |
| [barcode-band.md](theory/barcode-band.md) | MATH | Which loops in a co-firing barcode are real: a confidence band (T4) | `barcode_band_checks.py` |
| [time-persistence.md](theory/time-persistence.md) | MATH | Time-persistent homology, relations and varieties across laps: zigzags, learning filtration, sandwich and instability results, lap-permutation drift test | `time_persistence_checks.py` |
| [persistent-varieties.md](theory/persistent-varieties.md) | MATH | Persistent varieties: the variety of the neural ideal across thresholds, its components, margins and stability | `persistent_varieties_checks.py` |
| [ring-or-arc.md](theory/ring-or-arc.md) | DATA | Ring or horseshoe: when a code closes its circle (Theorem G) | `ring_or_arc_checks.py` |

## Results pages (`results/`)

| Page | Workstream | Data | Question |
|---|---|---|---|
| [place-cells.md](results/place-cells.md) | W6 | DANDI 000044, simulations | Can the pipeline recover receptive-field structure from spikes alone? |
| [ca1-predictions.md](results/ca1-predictions.md) | W6 | DANDI 000044, 001958 | Do the theory's predictions hold on CA1? |
| [interval-codes.md](results/interval-codes.md) | W5 | DANDI 000044 | Are CA1 spike codes interval codes? |
| [embedding-dimension.md](results/embedding-dimension.md) | W8 | DANDI 000552 | Embedding dimension: open field vs linear track |
| [track-topology.md](results/track-topology.md) | VIZ | DANDI 000044 | The shape of the CA1 map of a linear track |
| [head-direction.md](results/head-direction.md) | DATA | DANDI 000939, 000056 | Is the head-direction ring recovered from spikes alone? |
| [ring-or-arc.md](results/ring-or-arc.md) | DATA | DANDI 000939, 000056, simulations | Is the head-direction map a closed ring or a horseshoe? |
| [taste.md](results/taste.md) | W7 | DANDI 002009 | Taste codes in gustatory cortex |
| [perceptual-betweenness.md](results/perceptual-betweenness.md) | W10 | DANDI 002009 | Is sucrose "between" NaCl and citric acid? (analysis B) |
| [perceptual-gain-corrected.md](results/perceptual-gain-corrected.md) | W10 | DANDI 002009 | Betweenness after removing the shared gain (analysis B2) |
| [perceptual-axis.md](results/perceptual-axis.md) | W10 | DANDI 002009 | Do taste fields form intervals along a mixture or concentration series? (analysis A) |
| [perceptual-holdout-holes.md](results/perceptual-holdout-holes.md) | W10 | DANDI 002009 | Are holes along the mixture and concentration axes real or missed detections? (analysis A2) |
| [restricted-betti.md](results/restricted-betti.md) | W9 | CA1, taste | Certified (restricted) Betti tables |
| [time-persistence.md](results/time-persistence.md) | MATH | DANDI 000044 | Does the CA1 code of a novel track change from lap to lap, and does its shape? |

The tool's worked example report is in [`tool/example-report/`](tool/example-report/report.md).

## Data surveys (`surveys/`)

| Survey | Owner | Subject |
|---|---|---|
| [head-direction-grid.md](surveys/head-direction-grid.md) | DATA | Head-direction and grid-cell datasets |
| [grid-torus.md](surveys/grid-torus.md) | DATA | Grid cells and the torus: data access and a first test on Gardner et al. 2022 |
| [other-senses.md](surveys/other-senses.md) | DATA | Other senses, unusual senses, and cross-lab copies of our models |
| [taste.md](surveys/taste.md) | W7 | Taste: data availability and the plan that started W7 |

## Proposals (`experiments/`)

| Document | Subject |
|---|---|
| [hypotheses.md](experiments/hypotheses.md) | Living list of hypotheses about the geometry of sensory maps, with experiments that would test them |
| [brainstorm-model-space.md](experiments/brainstorm-model-space.md) | What "the map" could mean for other senses and for non-sensory activity (checks in `brainstorm_checks.py`) |

## Reviews and project records (`../research/`)

| File | Use |
|---|---|
| [STATE.md](../research/STATE.md) | Live dashboard, one row per workstream |
| [EVIDENCE.md](../research/EVIDENCE.md) | Evidence tiers and the verdict row of every independent review |
| [reviews/](../research/reviews/) | Full proof-review records, `YYYY-MM-DD-<ws>-<slug>.md` |
| [checkpoints/](../research/checkpoints/) | Append-only end-of-session records; the newest per workstream is where a thread resumes |
| [DECISIONS.md](../research/DECISIONS.md) | Methodological and architecture decisions (append-only) |
| [CONVENTIONS.md](../research/CONVENTIONS.md) | Definitions and notation |
| [REPRODUCIBILITY.md](../research/REPRODUCIBILITY.md), [runs/](../research/runs/) | Run rules, reproductions, run records |
| [archive/](../research/archive/) | Superseded documents kept for history |

## Files moved on 8 December 2026

Moved with `git mv` (history follows with `git log --follow`); every link and path in the repository was updated (DECISIONS A-2026-12-08-a).

| Old path | New path |
|---|---|
| docs/results-ca1-predictions.md | [`docs/results/ca1-predictions.md`](results/ca1-predictions.md) |
| docs/results-embedding-dimension.md | [`docs/results/embedding-dimension.md`](results/embedding-dimension.md) |
| docs/results-head-direction.md | [`docs/results/head-direction.md`](results/head-direction.md) |
| docs/results-interval-codes.md | [`docs/results/interval-codes.md`](results/interval-codes.md) |
| docs/results-perceptual-axis.md | [`docs/results/perceptual-axis.md`](results/perceptual-axis.md) |
| docs/results-perceptual-betweenness.md | [`docs/results/perceptual-betweenness.md`](results/perceptual-betweenness.md) |
| docs/results-perceptual-gain-corrected.md | [`docs/results/perceptual-gain-corrected.md`](results/perceptual-gain-corrected.md) |
| docs/results-place-cells.md | [`docs/results/place-cells.md`](results/place-cells.md) |
| docs/results-restricted-betti.md | [`docs/results/restricted-betti.md`](results/restricted-betti.md) |
| docs/results-taste.md | [`docs/results/taste.md`](results/taste.md) |
| docs/results-track-topology.md | [`docs/results/track-topology.md`](results/track-topology.md) |
| docs/data-survey-hd-grid.md | [`docs/surveys/head-direction-grid.md`](surveys/head-direction-grid.md) |
| docs/data-survey-grid-torus.md | [`docs/surveys/grid-torus.md`](surveys/grid-torus.md) |
| docs/data-survey-other-senses.md | [`docs/surveys/other-senses.md`](surveys/other-senses.md) |
| docs/next-sense-taste.md | [`docs/surveys/taste.md`](surveys/taste.md) |
| docs/research-update-2026-12.md | [`docs/theory/research-update-2026-12.md`](theory/research-update-2026-12.md) |
| docs/theory/calibration-review.md | [`research/reviews/2026-12-08-w1-calibration-review.md`](../research/reviews/2026-12-08-w1-calibration-review.md) |
| docs/theory/loop-recovery-review.md | [`research/reviews/2026-12-04-math-loop-recovery-review.md`](../research/reviews/2026-12-04-math-loop-recovery-review.md) |
| docs/theory/intrinsic-dimension-review.md | [`research/reviews/2026-12-05-math-intrinsic-dimension-review.md`](../research/reviews/2026-12-05-math-intrinsic-dimension-review.md) |
| research/ASSIGNMENTS.md | [`research/archive/2026-12-03-assignments.md`](../research/archive/2026-12-03-assignments.md) (superseded: model rule in `CLAUDE.md`, thread rules in `AGENTS.md`, next tasks in `STATE.md`) |

Old paths may still appear in PR descriptions, chat and project memory; read them through this table.
