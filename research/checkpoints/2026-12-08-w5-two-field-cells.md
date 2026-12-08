# W5: cells with two fields, theory and CA1 counts (2026-12-08)

- **Thread / PR:** Advance W5 open plan items, PR (open), branch `claude/project-thread-kq6uq9`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** advance the open W5 item "at most two intervals per cell" codes.

## Outcome

- Cited (primary not read): deciding the k-consecutive-ones property is NP-complete for k ≥ 2 (Goldberg, Golumbic, Kaplan, Shamir 1995, via Chauve–Maňuch–Patterson arXiv:0912.0309). No PQ-tree analogue for two-field cells.
- Informal-proof: Proposition 12 (exact O(mk) fit of at most k intervals along a fixed order) and Theorem 13 (consistency along the true order for every k ≥ true field count, same bound as T9). `docs/theory/interval-codes.md` §3c, with a worked example. Checks 9–10 in `interval_checks.py` (pass); tests in `tests/test_interval.py`.
- Computational: run `20261207T204435Z-w5-fields-per-cell` (DANDI 000044, 182 place cells): k̂ = 1 for 128, 2 for 15, 0 for 39; 44 of 54 split map fields not supported by held-out laps. Controls 48/48 and 22/24. `docs/results/interval-codes.md`.

## What failed or was ruled out

- First version of the k̂ rule (move to k only if k beats k−1) put 8 of 24 merged two-field controls at k̂ = 0, because one interval can score worse than a constant rate on a two-field cell. Replaced by "beat the current choice on both halves".

## State of files

- Changed: `src/neurocodes/interval.py`, `tests/test_interval.py`, `docs/theory/interval-codes.md`, `docs/theory/interval_checks.py`, `examples/interval_codes_dandi_000044.py`, `docs/results/interval-codes.md`, `docs/results/interval_fields_000044.json`, plan W5 section, STATE W5 row.
- On disk only: run log `results/runs/20261207T204435Z-w5-fields-per-cell/`.
- Long runs still going: none.

## Next bounded action

Order recovery that tolerates two-field cells: recover the order with the one-field (k̂ = 1) cells only, then fit the others with k = 2; success if |ρ| with true positions improves over the current method in Gatsby, failure if not.

## Open questions for Joe

None.
