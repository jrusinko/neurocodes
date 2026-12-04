# MATH: T4 (confidence band for the co-firing barcode) with proofs and checks (2026-12-04)

- **Thread / PR:** [Math] Build barcode confidence band; branch `claude/project-thread-b92xc8` (see the PR)
- **Commit at checkpoint:** based on `3a9563d` (main); see the PR for the commit
- **Goal of this session:** T4 of the framing note: say which bars of the co-firing barcode are real under noise, with definitions, explicit conditions, proofs or labelled status, a check script that can fail on ring and torus codes with dropout and false positives (including the four-interval false loop), and a plain-language summary for Joe.

## Outcome

- `docs/theory/barcode-band.md` (new). Lemma S (min and clipping do not grow errors); **Theorem B1** (a box covering the entry levels g sandwiches K(r) and gives certified (lower) and possible (upper) persistent Betti numbers, for all thresholds on one event); Corollary B1′ (uniform band ⇒ bottleneck ≤ η, cited stability); **Theorem B2** (KL/Chernoff box with union bound, exact at every T for i.i.d. bins); **Theorem B2′** (empirical Bernstein box for i.i.d. equal-length laps, Maurer–Pontil Thm 4, statement read on ar5iv); **Proposition B3** (lap bootstrap on ν, asymptotic sketch from van der Vaart Ch. 23, not re-read); **Theorem B4** (with T1: critical values avoid the window, exactly β_k(R) bars span it, box pins it); **Proposition P5** (computational: certified false loops); **Corollary B5** (simultaneous W8 witnesses from decided sets). All informal proofs, unreviewed.
- `docs/theory/barcode_band_checks.py` B1–B7, ALL PASS in ~25 s (picked up by `tests/test_theory_checks_discovery.py`); stable across four seeds after two adjustments (P5 at T = 10^6, torus B4 at T = 500k). Key numbers: KL box missed 0/200 (ring, four intervals) with control missing 200/200 and 23/200; lap bootstrap ring coverage 0.910 and 0.877 (300 runs, nominal 0.90), bin bootstrap 0.527; torus uniform bootstrap η = 4.26 of max 4.61 (vacuous); B4 ring certified = possible = 1, torus {2, 1}; four intervals η = 0.064, false loop certified; 16-disc torus 17 certified H1 vs β1 = 2; dropout 0.7 widens KL η 0.190 → 0.551, barcode unchanged.
- `docs/theory/embeddability-framing.md`: T4 row and §5.2 point to the note. `research/ownership.json`: MATH owns the two new files (ARCH-owned file, named in the PR).

## What failed or was ruled out

- A single uniform width η over all groups is dominated by rarely co-firing groups (η ≈ 1 on the ring at T = 50k with floor c = 0.05; ≈ 4.3 on the torus): hence the level-adaptive box as the main object and a floor c = 0.2 for uniform summaries.
- Studentized (per-set) bootstrap box undercovered badly near the floor (0.05–0.54 at nominal 0.9) in exploratory runs; not used.
- Empirical Bernstein lap box: valid but η = 2.46 at 2222 laps.
- A first rank formula in the check script computed dim(Z ∩ B) instead of the image rank; caught because certified H1 exceeded the population rank (15 > 2); fixed before any number was recorded.

## State of files

- Changed: `docs/theory/barcode-band.md` (new), `docs/theory/barcode_band_checks.py` (new), `docs/theory/embeddability-framing.md`, `research/STATE.md` (MATH row), `research/ownership.json`, this checkpoint
- Uncommitted or on disk only: none
- Long runs still going: none

## Next bounded action

Independent review of Lemma S, B1, B2, B2′, B4, B5 (and the B3 sketch) in a different thread (`nc-theorem-verify`, `nc-prover-auditor`); success = review rows in `research/EVIDENCE.md`. Then T5 (conditions under which no false bar appears above a data-visible level), and a TOOL handoff: certified counts on the report's barcode (needs a band for the flag complex of the lap-conditioned lift, not done).

## Open questions for Joe

- Should the tool's barcode figure show certified counts by default (exact, conservative, needs independent bins or many laps) or the lap bootstrap band (approximate, sharper)?
- Still open from the framing note: (1) headlines use intrinsic dimension? (3) upper bounds about data as goodness-of-fit statements?
