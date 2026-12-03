# MS: textbook chapters now have definitions, worked examples and exercises (2026-12-03)

- **Thread / PR:** manuscript thread (textbook expansion), PR to be opened from branch `claude/project-thread-sj3wvo`
- **Commit at checkpoint:** `e3c9dea`
- **Goal of this session:** carry out Joe's request to make the textbook teach the material (definitions, more detail, worked examples), and make it a standing rule for every later chapter.

## Outcome

- Chapters 1–11 of `docs/manuscript/textbook/` each gained a §k.0 definitions section, 3–6 worked examples (quoted blocks "Worked example k.X") and exercises; chapter 11 gained a glossary and small instances of three open problems. No claim, label or results number changed.
- `docs/manuscript/textbook/worked_examples.py` prints and asserts every example number (numpy + neurocodes only, under a second; chapter 10 imports `docs/theory/polarized_stability.py`). Tier: computational, illustrative only; examples have no rows in `claims.md`.
- The standing rule is in `docs/manuscript/README.md` ("Standing rule for textbook chapters") and in project memory (`feedback-textbook-style`).

## What failed or was ruled out

- Example 3.B (episodic independent cells) gives 31.1% false "disjoint" calls against the note's 24.2%: a different, smaller simulation. The chapter says so and keeps the note's number as the result.
- Example 5.C reproduces the order "about 2000" of the W3 summary table from the displayed formula; the note's worked example says 9000 (README discrepancy 2, still unresolved).

## State of files

- Changed: `docs/manuscript/README.md`, `docs/manuscript/textbook/*.md`, `docs/manuscript/textbook/worked_examples.py` (new), `research/STATE.md` (MS row only; the "Next actions" item 1 about #44 is stale but outside this workstream's row).
- Uncommitted or on disk only: none.
- Long runs still going: none.

## Next bounded action

Merge the textbook PR. Then, when W3 PR #47 (robust τ) merges and W6 re-runs, update claims D9′/D9″, chapter 5 §5.8 and chapter 8 §8.6. Success: `scripts/verify.sh fast` passes and the worked-examples script still runs.

## Open questions for Joe

None.
