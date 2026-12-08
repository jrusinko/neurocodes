# Thread assignments for the fresh start (3 December 2026)

> **Archived 8 December 2026 (superseded).** The model rule is in `CLAUDE.md` ("Model choice"), the thread rules are in `AGENTS.md` ("Workstream rules"), and each workstream's next task is its row in `research/STATE.md`. Kept unchanged below for history.

Joe asked to restart with each thread on the model that fits its task. This table is the starting plan; the coordinator assigns threads from it, and each row is one bounded task for one thread. A thread starts with `python scripts/resume.py --ws <WS>` and its latest checkpoint, and stops with a checkpoint (`nc-handoff`). The rule behind the model column is in `CLAUDE.md`: proofs, proof audits and decisions about what a result means go to **Opus**; analysis code, data runs and manuscript edits go to **Sonnet**; running scripts, reproductions and retrieval go to **Haiku**.

The "next task" column is copied from the workstream's row in `research/STATE.md` and its plan section. When those change, they win over this table.

## Workstream tasks

| WS | Next task | Kind | Model | Skill / agent |
|---|---|---|---|---|
| W1 | Validity of the episode test under mixing; exact conditional test for degree ≥ 3 | proof | Opus | `nc-theorist`, then `nc-engineer` (Sonnet) for the code |
| W2 | Edge correction past a_i ≤ a_j/2; paired-design p-value with W1 | proof | Opus | `nc-theorist`, `nc-counterexample` |
| W3 | Parked for the fresh start (PR #53). When restarted: C3′ spike-only check of the Gaussian pass model | simulation | Sonnet | `nc-simulation-run` |
| W3 | Non-parametric (deconvolution) version of the pass model | proof | Opus | `nc-theorist` |
| W4 | Independent review of the margin note's proofs (plan item) | proof audit | Opus, in a thread that did not write the note | `nc-theorem-verify`, `nc-prover-auditor` |
| W5 | Two-step estimator under dropout > ½; "two intervals per cell" codes | proof | Opus | `nc-theorist`, `nc-counterexample` |
| W6 | W3's relative band on CA1; plug-in extrapolation in episodes | data run | Sonnet | `nc-analyst`, `nc-simulation-run`, `nc-stat-audit` |
| W7 | Composite null κ̃ ≥ r | proof | Opus | `nc-theorist` |
| W7 | Mixture and concentration sessions (interval fields on a known axis) | data run | Sonnet | `nc-analyst` |
| W8 | Finite-sample face test tighter than KL bounds | proof | Opus | `nc-theorist` |
| W9 | Prove or refute the one-word bounds on reg and pdim: search n ≤ 4 exhaustively, then a proof attempt | search, then proof | Haiku for the search runs, Opus for the proof | `nc-counterexample`, `nc-theorist` |
| W10 | A: loader check, then the interval test on mixture and sucrose-concentration sessions | data run | Sonnet | `nc-analyst` |
| VIZ | DANDI 001958 W-track junction; taste map for W7/W10 | figures | Sonnet | `nc-analyst` |
| MS | Fold merged PRs into the register, chapters and article | docs | Sonnet | `nc-manuscript-sync`, `nc-manuscript-editor` |
| MS | Whole-paper referee pass before sharing the article | review | Opus | `mathbox:referee` |

## Cross-cutting queues

| Queue | Task | Model | Skill / agent |
|---|---|---|---|
| Proof review | One thread per theory note, oldest first after W4: statistical-canonical-form, calibration, dropout-containment, persistent-canonical-form, interval-codes, embedding-dimension, taste-boolean-structure, polarized-stability, perceptual-space. Each logs verdicts in `research/EVIDENCE.md` | Opus | `nc-theorem-verify` |
| Reproduction | Rerun each theory check script and the example scripts behind results pages from a clean checkout, record runs, log verdicts | Haiku (runner); Sonnet only where numbers differ and the text needs reconciling | `nc-reproduce`, `nc-repro-runner` |
| Citations | Verify the 10 *cited* register rows and the notes' bibliographies | Sonnet | `nc-citation-verify`, `nc-citation-checker` |
| Statistics | Audit each results page before it is cited in the article | Sonnet | `nc-stat-audit` |
| Tokens | Benchmarks B1–B3 before and after the plugin clean-up | Haiku | `research/TOKENS.md` |

## Rules for the fresh threads

- One bounded task per thread, with its success and failure criteria written at the start (`nc-simulation-run`, step 1, or the checkpoint template).
- A proof and its review are never in the same thread.
- Resolve the thread at the task's checkpoint; the next task starts a new thread from the checkpoint, not from the old thread's history.
- Large runs follow the project's saved choice of where long runs go. Outputs stay on disk, and the thread returns summaries.
- Candidates for a stronger model (Fable family) are listed in [FABLE2-opportunities.md](../FABLE2-opportunities.md). The list does not change the model column above; Joe decides any trial.
