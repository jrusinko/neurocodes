# ARCH: proof-review fixes applied to W1, W4, W6 and manuscript text; CA1 noise floors recomputed (2026-12-04)

- **Thread / PR:** [Arch] Apply proof-review fixes to notes, PR (open), branch `claude/project-thread-sgu9xr` (contains the review PR #65's branch)
- **Commit at checkpoint:** branch head of this PR (review text at `a40391e`)
- **Goal of this session:** apply the follow-ups of `research/reviews/2026-12-04-w4-w1-proof-review.md` without changing software output or claim tiers beyond the review.

## Outcome

- W1 (`calibration.md`, ch. 3, article, register W1.1–W1.3): T11 and T12 now say level *at most* α; T10's "every degree" is for the product baseline; $H_0^m$ is block m-dependence; $H_0^{\rm cyc}$ needs whole factor vectors independent. Tiers unchanged (proof-reviewed via the EVIDENCE rows).
- W4 (`margin-certificates.md`, ch. 6, article, register W4.3, W4.6, W4.8): Theorem D (iii) is about the abstract code $\mathcal C(p)$, with the zero-measure counterexample; rate bounds fixed or from the selection part, else F/F′ at α + α_r; F conventions; F′ level α_r/J, lap-respecting split; G scope; I's hypothesis is an assumption on the joint pattern; Proposition J restated for a candidate list fixed in advance, gap named for the software's data-chosen list (informal-proof tier, unchanged).
- Noise floor: §5 derivation corrected to ≈ δμ + ε·μ(∅)/(1−δ) (computational/plug-in); new check M12 (computational, simulation) compares `noise_floor` with the exact value and fails if the old rule is reproduced.
- CA1 recomputation (computational, data): run `20261204T160659Z-w4-ca1-noise-floor-noprune`, `examples/ca1_certify_convexity.py --no-prune --stars-only` (new flags, defaults unchanged). 87 obstructions (as in PR #35): plug-in floor 0 for 56, ≥ m₀ for 27 (17 at 1), positive < m₀ for 4; median m₀ 0.059. The "2.3μ, however many laps" statement is withdrawn everywhere.

## What failed or was ruled out

- `api.dandiarchive.org` is blocked from cloud containers; the S3 manifest route that `neurocodes.data.dandi` already uses works.

## State of files

- Changed: `docs/theory/calibration.md`, `docs/theory/margin-certificates.md`, `docs/theory/margin_checks.py` (M12), `src/neurocodes/calibrated.py` (docstring only), `examples/ca1_certify_convexity.py` (flags, one extra JSON field), `docs/results-ca1-predictions.md`, `docs/manuscript/{claims.md,article.md}`, `docs/manuscript/textbook/{03-calibration.md,06-convexity-certificates.md,worked_examples.py}`, `docs/plan.md` (W1, W4 items), `research/CONVENTIONS.md`, `research/STATE.md` (ARCH row), `research/runs/20261204T160659Z-w4-ca1-noise-floor-noprune.json`.
- Uncommitted or on disk only: `results/ca1_certify_convexity_noprune.json` and its log (run id above; container disk, not kept).
- Long runs still going: none

## Next bounded action

W4: prove Proposition J's union bound with a data-chosen candidate list, or change `supported_words` to a list fixed in advance. Success: a proof reviewed by a fresh reviewer, or a code change with check M11 still passing. Failure: a counterexample to the random-K version (record it).

## Open questions for Joe

None. One judgement call flagged in the PR: the W6 sentence "the certificates are vacuous, and stay so with more laps" rests on the Proposition C(d)/(e) argument, which the review did not cover; it was left as written.
