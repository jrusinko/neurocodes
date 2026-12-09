# W9: first certified Betti numbers on real data (pass-level CA1 codes) (2026-12-09)

- **Thread / PR:** Advance W9 open plan items, PR #112 (open), branch `claude/project-thread-49cvqy`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** run the restricted Betti table on better-sampled CA1 codes (plan item), and test the two-sided stability of reg of the polar complex at n = 5.

## Outcome

- Pass-level CA1 codes (computational, run `20261209T030317Z-w9-restricted-betti-ca1-pass`, `docs/results/restricted-betti.md` last section): noise-aware calls certify 14 nonzero Betti numbers at 5 cm windows and m0 = 0.05 (all β_{1,W}, |W| = 3, Achilles runs only, all agree with the field code); 53 over all settings, 49 agreeing. Plain calls certify 973 at 5 cm, 371 of which disagree with the field code (observed-code relations from dropout). Figure `docs/figures/restricted-betti/ca1_pass_certified.png`.
- reg I_Γ two-sided question (computational, not exhaustive): hill-climbing at n = 5 (12,487 codes) found no one-word drop above 2. Note §6.

## What failed or was ruled out

- Coarser windows (20, 40 cm) certify less: dropout only falls from 0.66 to 0.59 while rows fall from ~1,260 to ~170 per run.

## State of files

- Changed: `examples/w9_restricted_betti.py` (`--pass-widths`, `figure`), `docs/results/restricted-betti.md`, `docs/results/w9_restricted_betti_ca1_pass_k3.json`, `docs/figures/restricted-betti/ca1_pass_certified.png`, `docs/theory/polarized-stability.md` (§6 remark, summary row), W9 rows of `docs/plan.md` and `research/STATE.md`, W9 entry of `research/ownership.json`, run record.
- Uncommitted or on disk only: logs under `results/runs/20261209T030317Z-w9-*` (container only).
- Long runs still going: none.

## Next bounded action

Rerun the pass-level analysis with dependence-aware bounds (block = number of windows a cell's field spans, or lap-level blocks). Success: the 14 certified entries (or most) survive. Failure: none survive, which would make the pass-level result depend on the independence assumption.

## Open questions for Joe

None.
