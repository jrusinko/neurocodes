# W4 round 7: Proposition J′ closes the pruning gap (2026-12-08)

- **Thread / PR:** Advance W4 open plan items, branch `claude/project-thread-sueq3w` (PR linked from the plan once open)
- **Commit at checkpoint:** base `edf161c` plus this branch
- **Goal of this session:** work the open W4 plan items: Proposition J for a data-chosen word list (the 4 Dec review's gap); the human review cannot be done by a thread.

## Outcome

- Proposition J′ (margin note §4.5): every word gets a Lemma B bound at a level fixed in advance by its size, α·ω_s/C(n,s), so the union bound runs over all words and any data-chosen words (the observed ones) can be tested. Every upper bound is already paid for, so neighbours to distance 2 cost nothing; the far term drops from η₂ to η₃.
- Software: `supported_words(family="size", depth=2)` is the default (also in `convexity_report` / `certify_convexity`, options `prune_family`, `prune_max_size`); `family="candidates"` is Proposition J; `family="observed", depth=1` is the round-5 rule, reproduced exactly on 60 random codes, still unproved. New `size_weighted_levels`.
- Check M13: kept words all true in 20/20 runs; understated dropout bound keeps false words in 20/20 (the check can fail); share of true words (atom ≥ 0.5%) kept 0.814 (J′, depth 2) vs 0.394 (J′, depth 1) vs 0.419 (round-5 rule). M1–M12 unchanged (M11's numbers identical).
- Independent review (fresh opus `nc-prover-auditor`): confirmed with wording fixes, applied; EVIDENCE row appended; record `research/reviews/2026-12-08-w4-prop-jprime-review.md`.

## What failed or was ruled out

- Proving the round-5 random-K Bonferroni directly: not attempted beyond noting that the union over k of level α/k does not sum to α; replaced instead.
- Power at high dropout: at δ = 0.3 (ε = 0.01) no true word with atom ≥ 0.5% was kept by any rule (exploratory runs, 40 runs at 20 cells, not in a check), because η₃ times the bulk mass exceeds the atoms. CA1 (δ ≈ 0.7) pruning remains vacuous.

## State of files

- Changed: `src/neurocodes/convexity.py`, `tests/test_convexity.py`, `docs/theory/margin-certificates.md`, `docs/theory/margin_checks.py`, `docs/tool/api.md` (regenerated), `docs/plan.md` (W4), `research/STATE.md` (W4 row), `research/EVIDENCE.md` (one appended row), review record, this checkpoint.
- Not changed (manuscript thread): claim W4.6 in `docs/manuscript/claims.md` still says "gap for the software's data-dependent list"; textbook chapter 06 L106 lists it as open.
- Uncommitted or on disk only: none. Long runs: none.

## Next bounded action

Pruning power at high dropout: bound the far mass t₀ above by 1 − π_w − Σ (noise-corrected lower bounds of near words), or add distance 3, and measure with an M13-style check at δ = 0.3. Success: true words with atom ≥ 1% kept at δ = 0.3 without false words.
