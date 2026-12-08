# Methodological decisions (append-only)

Decisions that fix how the project works, with who made them and where the reasons are. A later decision that changes an earlier one is a new entry that names the one it replaces. Do not edit old entries (`scripts/ownership.py` flags deleted lines). Results are not decisions: they belong in the claim register.

## Joe's decisions

- **D-2026-11-30-a (Joe).** Pure Python and any free tool; SageMath not required. Private GitHub repository `jrusinko/neurocodes`.
- **D-2026-11-30-b (Joe).** Handle noisy measurements first; the first goal is to reproduce place-cell findings from real stimulus data. The next sense is chosen from data and literature, leaning toward taste.
- **D-2026-12-01-a (Joe).** Mathematics runs as ongoing parallel workstreams (W1–W9 in `docs/plan.md`, PR #4), each in its own thread, feeding the software and taste. Math workstreams stay open until settled or parked by Joe.
- **D-2026-12-03-a (Joe).** Think of each sense as a continuous perceptual space or map, as place cells tile a track, and keep the channel analysis alongside (W10, PR #42). Every result ships with a figure made from data (plan, "Visualization").
- **D-2026-12-03-b (Joe).** Organise results as journal and textbook documents (`docs/manuscript/`, PR #40), Markdown with `$…$` maths; a LaTeX port later.

## Pipeline decisions already in force (recorded from the plan and notes)

- **P-1 Binning.** Bins only inside laps or trials; 50 ms bins; 0.2 s Gaussian smoothing; active at ≥ 30% of the neuron's own peak; field threshold 30% of the rate-map peak (`pipeline.DEFAULTS`, README "How noise is handled").
- **P-2 Acceptance.** A relation is accepted when κ̂ ≤ r = 0.3 and p ≤ α = 10⁻³, and only minimal relations are kept (`statistical-canonical-form.md` §0). Validity needs α ≤ exp(−1/(1 − r)) (`calibrated.relation_tests` docstring).
- **P-3 Calibrated test.** For autocorrelated data the reported test is `relation_tests(method="thinned")` with exact conditional p-values (W1, T11 and T15). The bin-level Poisson test is kept only as a labelled baseline (T9: anti-conservative under clumping). Degree ≥ 3 uses the facet (leave-one-out) baseline and the maximum of the leave-one-out p-values, never their mean (T14, P16).
- **P-4 Containment.** Type-2 relations under dropout use W2's corrected ratio κ̃ with cross-fitted reference bins. `robust="auto"` is available; plain W2 stays the default (plan W2: edge mode lowers precision on CA1).
- **P-5 Certificates.** Convexity certificates are computed on bins not used to select the obstruction (`split_bins`, holdout), with family-wise control across obstructions (W4, Section 4.1, Proposition H).
- **P-6 Homological invariants.** Compute them only on the denoised code after the margin check (W9 pipeline rule).
- **P-7 Numbers in write-ups.** Copied from results pages or notes, never recomputed in prose; where sources disagree, give both (manuscript README).

## Architecture decisions (this PR)

- **A-2026-12-03-a.** One live status file (`research/STATE.md`); history goes in append-only checkpoint records (`research/checkpoints/`); the claim register stays the only list of results. Project memory points here instead of copying content.
- **A-2026-12-03-b.** Evidence tiers in `research/EVIDENCE.md`; *proved* claims count as *informal proof* until an independent review row exists.
- **A-2026-12-03-c.** File ownership per workstream in `research/ownership.json`, checked by `scripts/ownership.py`.
- **A-2026-12-03-d.** Runs that produce numbers for a results page go through `scripts/run.py`, which leaves logs and outputs on disk and commits a small run record.

## Open questions for Joe

- **Q-1.** The package default is still `relation_test="poisson"` (`pipeline.DEFAULTS`), and `scripts/stat_audit.py lint` finds four examples that rely on it (`place_cells_dandi_000044.py`, `interval_codes_dandi_000044.py`, `dropout_containment.py` twice). Some of those calls use only the fields and the activity matrix, not the relation test. Changing the default would change what those scripts report, so it is a decision for Joe and W1, not part of this PR.

## Architecture decisions (4 December 2026)

- **A-2026-12-04-a.** CI enforces the research-record checks in a separate workflow, `.github/workflows/records.yml`. `claims.py check --strict` and `links.py --strict` block now: both pass on `main` (the malformed D11 row was fixed in `89be688`) and no PR was open. The ownership check is staged: `ci_mode` in `research/ownership.json` is `"warn"`, so conflicts show as warnings. Run on the merge commits of PRs #49–#63 with the rules of this entry, all 15 pass (one, #55, changed nothing); none had a `Workstream:` line, so the owner was inferred from the files. Rules added with it: an owner may edit its own entry of `ownership.json` (new tracks must add themselves; PRs #60–#63 were flagged for this before), blank lines in `docs/plan.md` and `STATE.md` are free, a core file must be named in the PR description. **Switch to `"block"`** (ARCH, a one-line change) once the five most recent merged PRs show no ownership warning, or earlier if Joe asks.

## Architecture decisions (8 December 2026)

- **A-2026-12-08-a.** Repository reorganisation (Joe, 8 December: "multiple places where instructions are being stored, and the various finding markdown docs could use some structure"). (1) `AGENTS.md` is the one file of standing rules; the workstream rules formerly in `docs/plan.md` and the thread rules of the 3 December assignment table moved into it, and other instruction files point to it. (2) Findings are grouped by kind: results pages in `docs/results/` (next to their JSON), data surveys in `docs/surveys/`, the research update with the theory notes in `docs/theory/`, full proof-review records in `research/reviews/`, superseded documents in `research/archive/`. Every move used `git mv`; nothing was deleted. The old-to-new table is at the end of `docs/README.md`, the new index of findings. (3) When ARCH moves a file, path references inside append-only files (checkpoints, this file, the research update) are updated to the new path; no other text in them changes. (4) `scripts/ownership.py` now gives a file to the owner with the most specific matching pattern (an exact path beats a glob, a longer glob a shorter one); before, the first workstream in `ownership.json` won, so ARCH's `research/*.md` hid MATH's own files under `research/`. (5) `scripts/resume.py` lists plan items for every workstream section of `docs/plan.md` (for example TOOL), not only W1–W10.
