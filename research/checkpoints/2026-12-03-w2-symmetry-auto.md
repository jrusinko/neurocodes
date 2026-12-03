# W2: symmetry test and robust="auto" merged; stopping for the project restart (2026-12-03)

- **Thread / PR:** W2 dropout-aware containment, PRs #34 and #48 (merged), branch `claude/project-thread-m883jc`
- **Commit at checkpoint:** `33d8e4b`
- **Goal of this session:** decide where the edge correction (Theorem H5) applies on real data.

## Outcome

- Per-cell symmetry statistic `neurocodes.dropout.profile_asymmetry` (min over mirror axes) and `containment_test(robust="auto")`: edge correction only where j is symmetric (asym ≤ 0.05) and a_i ≤ a_j/2, min correction (H2) otherwise. Computational; note `docs/theory/dropout-containment.md` Section 7.6; test `tests/test_dropout.py::test_profile_asymmetry_and_auto_mode`.
- Simulations: auto identical to min. CA1 (DANDI 000044, 10 runs pooled): auto recall 0.28, precision 0.58 exact / 0.77 near (min 0.26 / 0.57 / 0.77). Computational; note 7.6.
- CA1 dropout profiles show no consistent skew against running direction (share symmetric 0–0.8 per run, skew of mixed sign). Computational; note 7.6. Refutes the guess in note 7.5.
- PR #48: note Section 5 now cites the regenerating command instead of an uncommitted results/ file.

## What failed or was ruled out

- Centring the mirror at the noisy argmin of the profile (asym 0.13 on an exactly symmetric profile); replaced by minimizing over axes.
- Direction skew as the explanation for the edge mode's precision loss on CA1.

## State of files

- Changed: `src/neurocodes/dropout.py`, `src/neurocodes/pipeline.py`, `examples/dropout_containment.py`, `tests/test_dropout.py`, note Sections 5 and 7.6, `docs/plan.md` W2.
- Uncommitted or on disk only: `results/dropout4/` in the old container (regenerate: `python examples/dropout_containment.py --sim --dandi --out results/dropout4`, about 15 min with DANDI streaming).
- Long runs still going: none.

## Next bounded action

Extend H5 past a_i ≤ a_j/2 (H5's proof needs the covering share 2a_i/a_j ≤ 1). Success: a proved bound or a corrected estimator for a_j/2 < a_i ≤ a_j, with a check in `docs/theory/checks_dropout.py`, and a CA1 re-run in which auto gains recall over min without losing precision. Failure: a counterexample in the style of the H4 refutation, recorded in the note. Alternatives of similar size: paired-design p-value with W1 (OP12); conditional correction for |τ| ≥ 2.

## Open questions for Joe

None.
