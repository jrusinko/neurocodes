# MATH: T1 (loop recovery) and P3 (dropout invariance) written out with proofs and checks (2026-12-04)

- **Thread / PR:** [Math] Prove loop recovery and dropout invariance, PR #63 (open), branch `claude/project-thread-myou9e`
- **Commit at checkpoint:** based on `347e39b` (main); see the PR for the commit
- **Goal of this session:** T1 + P3 of `docs/theory/embeddability-framing.md` (Joe's order: loops and dropout first), with conditions, proofs, a check script that can fail, and status labels.

## Outcome

- `docs/theory/loop-recovery.md`: Theorem T1 (estimated complex of W8 recovers $H_k$, $k\le m-2$, of the covered visited region for any good cover; condition = threshold inside a window, Lemma W, implied by E2's (i), (ii)); Proposition P3 (ν and lift exactly invariant to independent dropout, any joint law of the noise-free activity); Corollary P3′ (bit-flip $(\varepsilon,\delta)$ ≡ $(\varepsilon/(1-\delta),0)$ for all ratios); Lemmas L1–L3 (arcs ≤ ½ circle, torus convex sets of diameter < ½, caps < 90° are good covers); Lemma N (full-support occupancy → code complex = nerve). All **informal-proof (project), unreviewed**. Nerve theorem **cited** (secondary: nLab; Hatcher Cor. 4G.3 not re-read).
- `docs/theory/loop_recovery_checks.py` K1–K7, ALL PASS in ~35 s, each with negative controls that fail as predicted (picked up by `tests/test_theory_checks_discovery.py`). **Computational.**
- Finding C1 (computational): the framing note's 9-disc torus (radius 0.24, 3×3 lattice) has diagonal overlap ratio 0.016, so at r = 0.3 the population complex is the grid graph, Betti (1,10,0), for every dropout level; window closes at ε = 0.003. 4×4 lattice, radius 0.22: window (0.075, 0.704), recovered 8/8 in simulation. Framing note §6 got an update paragraph.
- Side note: W8's E2(c) needs μ(U_i) > 0 for every cell (vertex sets); stated in loop-recovery.md §4.

## What failed or was ruled out

- Grid-based connectivity tests of thin torus lenses give false "disconnected" verdicts (discretisation); K1b only tests intersections with ≥ 50 grid points at 300×300.
- No sample-size statement for dropout (only the heuristic 1/∏(1−δ) factor); not measured.

## State of files

- Changed: `docs/theory/loop-recovery.md` (new), `docs/theory/loop_recovery_checks.py` (new), `docs/theory/embeddability-framing.md` (§6 update), `research/STATE.md` (MATH row), `research/ownership.json` (MATH owns the two new files and its checkpoints; ARCH-owned file, named in the PR)
- Uncommitted or on disk only: none
- Long runs still going: none

## Next bounded action

Independent review of T1, P3, P3′, L1–L3, N, W in a different thread (`nc-theorem-verify`, `nc-prover-auditor`); success = review rows in `research/EVIDENCE.md`, failure = first failing step recorded. Then T2 (local Leray numbers / intrinsic dimension), noise-free statement plus a check on ring vs annulus.

## Open questions for Joe

- Still open from the framing note: (1) headlines use intrinsic dimension? (3) upper bounds about data as goodness-of-fit statements?
