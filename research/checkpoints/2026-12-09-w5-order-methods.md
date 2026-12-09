# W5: order recovery with two-field cells, four methods on CA1 (2026-12-09)

- **Thread / PR:** Advance W5 open plan items, PR (open), branch `claude/project-thread-kq6uq9`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** recover track order on CA1 in a way that tolerates two-field cells; success = a spikes-only method raises Gatsby |rho| clearly above the random-subset band without lowering other runs.

## Outcome

- Computational, run `20261209T030426Z-w5-order-methods`: four methods (gain-pruning, circular cut, spectral seriation, greedy on k̂=1 cells) on DANDI 000044, with a random-subset null. None meets the criterion; best is Gatsby "in" one-field cells 0.74 vs subsets 0.39 (p = 0.07). Results page `docs/results/interval-codes.md`, figure `docs/figures/interval-codes/order_methods_000044.png`.

## What failed or was ruled out

- Gain-pruning (spikes only) helps Gatsby and Cicero 09-17 but wrecks Buddy (0.89 → 0.17) and Achilles out.
- Circular order: Gatsby 0.01 / 0.16, so "glued ends" does not explain Gatsby.
- Dropping large words (≤ 2–4 cells, replay-like events) changed nothing in Gatsby (scratch test, not on the results page).
- Spectral seriation: unstable (best in Achilles in, worse in 6/10).

## State of files

- Changed: `examples/interval_codes_dandi_000044.py` (`--orders`, `--plot-only`), results page, theory note §5, plan W5, STATE W5 row, ownership W5 entry (figures dir).
- On disk only: run log `results/runs/20261209T030426Z-w5-order-methods/`; scratch cache `results/w5_scratch/codes.pkl`.
- Long runs still going: none.

## Next bounded action

Simulate tracks with a known fraction (0–30%) of two-field cells and 15–60 cells; measure |rho| of greedy vs gain-pruning vs one-field oracle. Success: a method that beats greedy by > 0.1 at ≥ 15 cells; failure: none does.

## Open questions for Joe

None.
