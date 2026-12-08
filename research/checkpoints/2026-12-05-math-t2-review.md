# MATH: independent review of T2 (intrinsic dimension) — no gap; the visited region must have no boundary (2026-12-05)

- **Thread / PR:** [Math] Review intrinsic dimension proofs, PR (open), branch `claude/project-thread-7a3cmf`
- **Commit at checkpoint:** `85390cb` (reviewed commit, PR #70 head; the note is unchanged on `main`)
- **Goal of this session:** independent adversarial review of `docs/theory/intrinsic-dimension.md` (PR #70) by a session that did not write it, including the Hatcher citations.

## Outcome

- 3.1, T2(a), T2(b), E, T2′: **proof-reviewed** (verdict `confirmed`, rows in `research/EVIDENCE.md`); T2-m `confirmed with fixes` (its "Consequently" sentence must keep T2's hypotheses). Second audit by `nc-prover-auditor` (opus) agreed.
- Scope finding (computational, `docs/theory/intrinsic_dimension_review_adversarial.py` R4): with a closed arena or track as V (allowed by T1's setting), Lemma E's compact case plus T2(b) is false: V = [0,1], fields [0,0.5) and (0.4,1], reads 0. Take V open (the code does not change).
- Citations: M1, M3 cited and checked against MIT 18.905 (Miller 2016) lectures 31–32; M2 re-proved in the review from Thm 32.1; Hatcher's numbers unverified (book not reachable: proxy 403, fetch tool truncates the PDFs before §3.3).
- Check script reproduced (23 checks, 11 s); independent homology agrees (R1); 6 of 6 mutations caught (R5); 90 random box covers of (0,1) and (0,1)² without violation (R3).

## What failed or was ruled out

No counterexample to a stated claim. 3-D random box search too slow (killed after 10 min); not run.

## State of files

- Changed: `research/reviews/2026-12-05-math-intrinsic-dimension-review.md` (new), `docs/theory/intrinsic_dimension_review_adversarial.py` (new, not run by CI), `research/EVIDENCE.md` (4 review rows), `research/STATE.md` (MATH row), `research/ownership.json` (MATH owns the two new files; ARCH file)
- Uncommitted or on disk only: none
- Long runs still going: none

## Next bounded action

Apply review §4 wording fixes to `intrinsic-dimension.md` (no boundary; Lemma E "compact without boundary"; "1, or at least 3" with max_size 4); success = note says it and checks ALL PASS. Then port `dhat` to `neurocodes.dimension` (TOOL/W8).

## Open questions for Joe

None from the review.
