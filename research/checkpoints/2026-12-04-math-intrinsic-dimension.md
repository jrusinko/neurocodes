# MATH: T2 (intrinsic dimension from codes) proved with checks; review §4 wording fixes applied (2026-12-04)

- **Thread / PR:** [Math] Prove intrinsic dimension from codes; branch `claude/project-thread-ecaj68` (see the PR)
- **Commit at checkpoint:** based on `198a4a5` (main); see the PR for the commit
- **Goal of this session:** (1) apply the wording fixes of `research/reviews/2026-12-04-math-loop-recovery-review.md` §4 without changing conclusions; (2) T2 of the framing note: read intrinsic dimension (ring vs annulus) from the code, with conditions, proofs, a check script that can fail, status labels, a plain-language summary for Joe.

## Outcome

- Review fixes in `docs/theory/loop-recovery.md`: dropout = active *time bins*, stationary over the session (Answer 2, P3 statement, Remark 2, new Remark 4 on spike-level and drifting dropout); visited region must exist, lower-dimensional occupancy → support (§1); lattice torus row (corollary table); conditional independence given the stimulus ("does not say" (b)). `loop_recovery_checks.py`: K6 now asserts estimate = target complex, K7 asserts ν12 = 0.510, ν123 = 0.083. ALL PASS, 32 s.
- `docs/theory/intrinsic-dimension.md` (new): Lemma 3.1 (links of the code complex are nerves of the restricted cover); **Theorem T2** (a) good cover of a d-manifold ⇒ H̃_k(lk(σ)[W]) = 0 for k ≥ d (local dimension ≤ d), (b) enclosure (E) ⇒ H̃_{d−1}(lk(i)[V_i∖τ]) ≠ 0 (local dimension = d); **Lemma E** ((E2) "a stimulus seen only by interior cells" ⇒ (E); compact R ⇒ (E2)); **Corollary T2-m** (d̂_m(Δ^{≤m}) ≤ min(d, m−2), = d when m ≥ d+2 and |τ| ≤ m); **Corollary T2′** (noisy, via T1's window). All **informal proof (project), unreviewed**. Hatcher Thm 3.26, Lemma 3.27, Props 3.25, 3.29 **cited, not re-read** (download blocked from the container).
- `docs/theory/intrinsic_dimension_checks.py` D1–D5, ALL PASS in ~10 s (picked up by `tests/test_theory_checks_discovery.py`). Exact nerves from exact atoms of product covers; ring 1, annulus/2-torus/square 2, 3-torus 3; 60 random covers 15/15 per family; simulations ring 10/10 and 6/6, annulus 6/6, torus 6/6. Controls fail as predicted: (G) removed reads 2 on a circle; (E) removed reads 1 (thin annulus) and 0 (three sectors); window removed reads 0.
- Finding X1 (computational): truncation can make d̂ far too small: 3-sphere (5 cells) d̂_4 = 0, d̂_5 = 3; annulus d̂_3 = 0 while the ring has d̂_3 = 1. So the report must say "at least", and a value v < m−2 means d = v or d ≥ m−1.
- `docs/theory/embeddability-framing.md`: T2 row and §4.2 point to the new note. `research/ownership.json`: MATH owns the two new files (ARCH-owned file, named in the PR).

## What failed or was ruled out

- First guess that an annulus read with m = 3 gives 1 was wrong (it gives 0: 2-D vertex links are connected). The check asserts the observed 0.
- "Witnesses exist in every degree below d" is false in general (3-sphere, 5 cells); open for fine covers.

## State of files

- Changed: `docs/theory/loop-recovery.md`, `docs/theory/loop_recovery_checks.py`, `docs/theory/intrinsic-dimension.md` (new), `docs/theory/intrinsic_dimension_checks.py` (new), `docs/theory/embeddability-framing.md`, `research/STATE.md` (MATH row), `research/ownership.json`, this checkpoint
- Uncommitted or on disk only: none
- Long runs still going: none

## Next bounded action

Independent review of Lemma 3.1, T2(a), T2(b), Lemma E, T2-m, T2′ in a different thread (`nc-theorem-verify`, `nc-prover-auditor`), including Hatcher M1–M3; success = review rows in `research/EVIDENCE.md`. Then hand `dhat` to TOOL/W8 for `neurocodes.dimension` and a head-direction (expect 1) and grid (expect 2) run.

## Open questions for Joe

- Still open from the framing note: (1) headlines use intrinsic dimension? (3) upper bounds about data as goodness-of-fit statements?
