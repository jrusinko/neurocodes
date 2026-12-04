---
name: nc-manuscript-sync
description: Carry a merged neurocodes result into the claim register, the textbook chapter and the article, and check that labels, numbers, links and figures agree with their sources.
---

# Manuscript consistency (neurocodes)

Use after a workstream PR merges, before sharing the article, or when asked whether the manuscript matches the results. Edits to `docs/manuscript/**` belong to the manuscript thread; other threads run the checks and send findings.

## Steps

1. **What changed.** `python scripts/resume.py` lists merges since the last reconcile; read each PR's changed result sections with `scripts/peek.py section`.
2. **Register first** (`docs/manuscript/claims.md`): one row per claim, with status label and source file and result number. Then the chapter, then the article paragraph if the story changes (manuscript README, "how to keep it current").
3. **Deterministic checks:**
   - `python scripts/claims.py check` (IDs unique, labels map to a tier, sources exist, table rows well formed: escape `|` inside text as `\|` or write it inside `$…$`);
   - `python scripts/claims.py numbers` (every number in a claim appears verbatim in its source; a miss is a pointer to check by hand);
   - `python scripts/links.py docs/manuscript` (relative links and anchors);
   - figures: every path in `docs/manuscript/figures.md` exists.
4. **Labels.** A claim's label in the article and chapter equals its register label. "Proved" text in the article keeps the disclosure that proofs are AI-written and unreviewed until `research/EVIDENCE.md` has a review row.
5. **Discrepancies.** Where two sources disagree, give both and list the discrepancy in the manuscript README; do not pick one silently.
6. **Report** what was updated, what checks ran, and the discrepancies left.

Use `mathbox:proofread-math` for a final notation and typography pass and `mathbox:referee` for a whole-paper review; neither replaces the checks above.

## Evals

- Should trigger: "fold PR #45 into the manuscript", "does the article still match the results?".
- Should not trigger: writing new mathematics.
- Behaviour check: on 3 December the checks reported the D11 row of `claims.md`, where an unescaped `|ρ|` split the row into 6 cells (fixed in commit `89be688`); since 4 December `claims.py check --strict` fails CI on such a row.
