# MATH: independent review of T1 and P3 — all confirmed, P3's summary overstated (2026-12-04)

- **Thread / PR:** [Math] Review loop and dropout proofs, PR #64 (open), branch `claude/project-thread-ubr0oe`
- **Commit at checkpoint:** `a40391e` (reviewed commit; review notes on the branch above)
- **Goal of this session:** independent adversarial review of `docs/theory/loop-recovery.md` (PR #63) by a session that did not write it.

## Outcome

- T1, P3, P3′, L1–L3, N, W: **proof-reviewed** (verdict `confirmed`, rows in `research/EVIDENCE.md`); no gap. Nerve theorem: cited, hypotheses checked against Hatcher Cor. 4G.3 as quoted in Tancer's 2011 survey (Thm 5.1).
- W8.1 (E1, E2), reviewed as T1's dependencies: `confirmed with fixes` (E2(c) needs μ(U_i) > 0 for every i).
- Scope finding (computational, `docs/theory/loop_review_adversarial.py` R1–R3): P3 covers bin-level, stationary dropout only. 70% spike-level dropout lowers ν of edge overlaps by up to 32% when bins hold several spikes and erased the loop of 5 von Mises cells (R2); opposite drift moves the lift 1.944 → 1.458.
- Check script reproduced (ALL PASS, 37 s); mutation test R5: 8 of 9 sabotages print FAIL (the κ baseline does not, and is not a T1 hypothesis).

## What failed or was ruled out

No counterexample to any stated claim. The plain-language sentence "each cell skips some of its spikes … ratios exactly unchanged" is refuted as worded (R2); the statement P3 itself stands.

## State of files

- Changed: `research/reviews/2026-12-04-math-loop-recovery-review.md` (new), `docs/theory/loop_review_adversarial.py` (new, not run by CI), `docs/theory/loop-recovery.md` (header status line only), `docs/theory/loop_recovery_checks.py` (docstring run time), `research/EVIDENCE.md` (4 review rows), `research/STATE.md` (MATH row)
- Uncommitted or on disk only: none
- Long runs still going: none

## Next bounded action

Apply the review's §4 wording fixes to `loop-recovery.md` and make K6 assert $\hat\Delta_T=\Delta^{\le m}$; success = checks ALL PASS and the summary says "bins". Then T2 (intrinsic dimension, ring vs annulus) in its own thread.

## Open questions for Joe

None from the review. For the tool: should the loop report require short bins (or report the fraction of bins with ≥ 2 spikes)?
