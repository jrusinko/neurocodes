# Where a Fable-family model could improve results (running list)

Started 7 December 2026 at Joe's request. Owner: ARCH. This is a list of **candidates**, not a change of assignments: every item below stays in the current pipeline with the model that the model-choice rule in `CLAUDE.md` gives it (the 3 December assignment table is archived at `research/archive/2026-12-03-assignments.md`), and other threads keep working on it. Joe decides whether any item is tried on a Fable-family model.

## What this list can and cannot claim

- "Fable2" is read here as the Claude Fable 5.x family; the current release is Claude Fable 5.2 (`claude-fable-5-2`, or `fable` as a Claude Code agent model). Anthropic describes it as its most capable widely released model, for the hardest reasoning and long agentic work. Its API price is twice Opus 5.5's ($8 / $40 against $4 / $20 per million input / output tokens, Anthropic's price table as of November 2026).
- **No item below has been measured on this project.** The reasons given are why the task is the kind where a stronger reasoner is most likely to matter (long unforced proofs, finding the one false step, judging what a result means), together with this project's evidence that the task is hard for the current setup. They are not evidence that Fable will succeed. Each item names a trial whose outcome would settle it.
- A Fable reviewer of an Opus proof is a different model, but from the same developer and training lineage. It adds some independence, not the independence of a human referee. The W4 plan item "independent (human) review" is not replaced by anything here.
- Using Fable inside Claude Code sends project content to the same provider as today's threads; it is not a new external service under AGENTS.md's confidentiality rule.

## How to use and update the list

1. A thread that tries an item on Fable adds a row to the trial log at the bottom (date, item, model and effort, what was given, outcome, link) and leaves the item in place. A row is kept even when Fable did no better; a null result is a result.
2. A thread that finds a new candidate appends it under the right heading with the same five fields.
3. Remove nothing. Mark an item *settled* (with the PR) when its problem is solved by any model or person.

Ratings: **High** = hard open mathematics or a review where a missed error would reach the article; **Medium** = judgment calls that shape what the project concludes; **Low** = mechanical work, listed so that nobody spends Fable on it.

## A. Open proofs and constructions (High)

| # | Item | Why a stronger model could help | Current state | Evidence it is hard here |
|---|---|---|---|---|
| A1 | **W5 Conjecture C10**: fewest bit flips over all orders is NP-hard | Needs a new reduction (consecutive-ones *editing* with both flip directions); constructing a gadget is the kind of unforced, long creative step where model strength matters most | Conjecture; "we have not found or checked a source for this exact variant" (`docs/theory/interval-codes.md` L64) | Open since 2 Dec; P2's weighted variant only follows from a known reduction |
| A2 | **W9 Conjecture C5**: one-word changes move reg by ≤ n − 1 and pdim by ≤ n − 2 | Commutative-algebra proof over all codes; the sharp examples (S3) exist, the upper bound does not | Conjecture (`docs/theory/polarized-stability.md` §5); planned as Haiku search for n ≤ 4, then Opus proof (`research/archive/2026-12-03-assignments.md`) | Plan item open since 2 Dec |
| A3 | **W8 question E5**: can the thresholded complex Δ_r of planar convex sets have Leray number 3? | Either an explicit geometric construction (tetrahedron or octahedron of fields) or an impossibility proof; random search found nothing (`docs/theory/embedding-dimension.md` L94) | Open | Random search failed; the quantitative-Helly hint points both ways |
| A4 | **W1.8 and W1's next item**: episode counting is conservative; validity of the episode test under mixing | A probability proof under dependence (mixing, not m-dependence); review of W1.1–W1.3 found level and dependence conditions stated too loosely, so the area is error-prone | W1.8 *conjecture (checked numerically)* in the claim register | Review record `research/reviews/2026-12-04-w4-w1-proof-review.md` |
| A5 | **W2**: minimax rate for the paired lap design; edge correction past a_i ≤ a_j/2 | Matching upper and lower bounds (a minimax lower bound needs a good two-point or Fano construction) | Open (`docs/theory/research-update-2026-12.md` problems 11–12; `docs/plan.md` W2) | The unpaired rate D2 is done; the paired case has resisted since 2 Dec |
| A6 | **MATH T5**: when can false bars appear above T1's window? | Open-ended; the T4 checks already found certified false loops outside the window (15 on a 16-disc torus), so a theorem must explain them | Next MATH item (`research/STATE.md` MATH row; `docs/theory/embeddability-framing.md` §7) | Framing note rates it "open-ended" |
| A7 | **W3 non-parametric pass model** (deconvolution) and **W7 composite null κ̃ ≥ r** | Statistical theory without a closed-form model; composite nulls need a least-favourable configuration | Both "proof, Opus" in `research/archive/2026-12-03-assignments.md`; not started | — |
| A8 | **T9**: exact dimension and identifiability from finitely many stimuli | Long-term; the framing note calls it hard | Not started (`docs/theory/perceptual-space.md` §9) | — |

## B. Adversarial proof review (High)

| # | Item | Why a stronger model could help | Current state | Evidence |
|---|---|---|---|---|
| B1 | **Unreviewed *proved* rows**: W1.4–W1.7, W2.1–W2.8, T4 (Lemma S, B1, B2, B2′, B4, B5), and the remaining notes in the review queue | A missed false step reaches the article. Reviews so far have found real errors, so review quality is the limiting factor for the evidence tier | Informal proof, unreviewed (`research/EVIDENCE.md`; `research/STATE.md` ARCH and MATH rows) | Opus reviews on 4–5 Dec found a gap (W4.6), a refuted formula (W4.8), several "confirmed with fixes", and the boundary scope error in T2 (R4) |
| B2 | **Whole-article referee pass** before the article is shared (MS) | Long-context consistency across 12 chapters, the register and the article, plus judging whether headline claims stay inside their evidence | Planned on Opus (`research/archive/2026-12-03-assignments.md`) | Large text (~150 k tokens of `docs/` Markdown, `research/TOKENS.md`) |

## C. Judgment about what results mean (Medium)

| # | Item | Why a stronger model could help | Current state | Evidence |
|---|---|---|---|---|
| C1 | **W10 analysis B**: the predicted negative noise-correlation sign was not seen (cross-camp correlation positive in every variant, power ≈ 1 at the S6 effect size). Is the prediction wrong, or does a shared gain hide it? | Deciding between explanations, and designing B2 (gain-corrected test) so that it can tell them apart | Done 4 Dec, numerical ([results page](../docs/results/perceptual-betweenness.md)); B2 open (`docs/plan.md` W10) | A negative result whose interpretation sets W10's direction |
| C2 | **Model space for other senses and non-sensory data**: what a "map" means for smell, electroreception, magnetoreception, memory | Open-ended modelling where a weak framing leads to analyses that cannot fail | Joe's 7 Dec request; EXP list `docs/experiments/hypotheses.md` | No method yet for senses without a known stimulus geometry |
| C3 | **Null-model choices** (shuffles, episode length, dependence-preserving nulls for pooled taste tests) | "Chance" depends on the null (Amarasingham, Geman and Harrison 2015); a subtle choice can invalidate many results at once | W7 open item; W1 open items | W1.7: an intuitive p-value combination (mean of leave-one-out) turned out invalid |

## D. Probably not worth Fable (Low)

Data runs and reproductions, manuscript sync, retrieval, citation lookups, loaders, report formatting and the deterministic check scripts. These are checked by scripts or by comparison with recorded runs, and their errors are caught there; `research/archive/2026-12-03-assignments.md`'s Haiku/Sonnet choices stand.

## Suggested first trial (cheap, with a known answer)

A blind re-review that has a known answer measures a reviewer before trusting it on open work:

- Give a Fable reviewer, in a fresh thread, `docs/theory/margin-certificates.md` at commit `a40391e` (before the fixes) and the claim list only, with the `nc-prover-auditor` instructions and no hint of earlier findings.
- Success: it finds the W4.6 gap (union bound with K random from the same bins) and the W4.8 formula error without hints. Also record anything it reports that the Opus review missed, then check each such report before believing it.
- Repeat with `docs/theory/intrinsic-dimension.md` before its review (does it find the boundary problem, R4?).

If it does as well as or better than the Opus review, try B1 next, then one of A1–A3 with its success and failure criteria written first. Joe decides whether to run the trial, since it costs about twice an Opus thread.

## Trial log (append only)

| date | item | model, effort | given | outcome | record |
|---|---|---|---|---|---|
| | | | | | |
