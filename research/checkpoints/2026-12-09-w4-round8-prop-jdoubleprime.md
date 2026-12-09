# W4 round 8: Proposition J″, pruning that keeps true words at dropout 0.3 (2026-12-09)

- **Thread / PR:** Advance W4 open plan items, branch `claude/project-thread-sueq3w`
- **Commit at checkpoint:** base `bb3c10a` plus this branch
- **Goal of this session:** open W4 item "pruning power at high dropout" (J′ kept no true word at δ = 0.3). Success: true words kept at δ = 0.3 without false ones.

## Outcome

- Proposition J″ (margin note §4.5): a word v sends to w at most its own share P(X = W = v) times the odds r/(1−r) of the flips; own shares are disjoint, so all words in a flip class (missing a cells of w, ℓ outside) share one upper bound. Proved; independent AI review found no gap (wording fixes applied).
- Software: `supported_words(sharp=True)` (default for family "size"), `_supported_words_classes`, `size_weighted_levels(classes=True)`. `sharp=False` is J′; `family="observed"` still the round-5 rule (reproduced exactly on 60 random codes).
- Check M14 (δ = 0.3, ε = 0.01, 20 cells): all kept words true; understated dropout keeps false words in 20/20; share of true words (atom ≥ 0.5%) kept 0.567 at 20,000 bins and 0.987 at 100,000 (J′: 0.000). M1–M13 unchanged (M13 now pins `sharp=False`). Exploratory: δ = 0.1 keeps 1.000 (J′ 0.81); δ = 0.5 at 100,000 bins keeps 0.05.

## What failed or was ruled out

- A superset/other split of the far term with per-word caps (first try) did not help at δ = 0.3; per-word Chernoff slacks of many rare neighbours dominate. Odds-only per-word caps reached 0.08 at 100,000 bins. The class aggregation is what works.

## State of files

- Changed: `src/neurocodes/convexity.py`, `tests/test_convexity.py` (4 new tests), `docs/theory/margin-certificates.md`, `docs/theory/margin_checks.py` (M14; runs in about 70 s), `docs/tool/api.md` (regenerated), `docs/plan.md` (W4), `research/STATE.md` (W4 row, restored after a merge dropped the round-7 text), `research/EVIDENCE.md` (one row), review record, this checkpoint.
- Not changed (manuscript thread): claim W4.6 wording; textbook chapter 06.

## Next bounded action

Pruning at δ ≈ 0.7 (CA1): odds of a dropout exceed 1, so classes with many extra cells are charged more than their share; try weighting by the sizes of words actually present, then rerun W6's CA1 certificate with pruning. Success: a non-vacuous denoised code on DANDI 000044 at 50 ms.
