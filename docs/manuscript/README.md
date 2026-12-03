# Manuscript: the project's findings as an article and a textbook

*Started 3 December 2026, at commit `53d2ab4` of `main` (PRs #1–#35), updated for PRs #36–#38 merged the same afternoon. This folder organises what the workstreams W1–W9 have found. It does not add new results. Every statement points back to the theory note, results page or pull request it came from, and those files stay the source of truth.*

## What is here

| File | Form | Purpose |
|---|---|---|
| [`article.md`](article.md) | Journal-style article draft | One readable account of the project: setting, main theorems, data results, limits. Written so that it could become a submission after review and a LaTeX port. |
| [`claims.md`](claims.md) | Claim register | Every claim the article and the chapters make, with its status label and source. Edit this first when a result changes. |
| [`textbook/`](textbook/) | Textbook-style chapters | A slower, self-contained treatment, one chapter per topic, with definitions, statements and worked readings of the data. Proofs stay in `docs/theory/`; chapters state results and give the idea. |
| [`figures.md`](figures.md) | Figure register | Existing figures, and the figures expected from the visualisation work (place-cell map topology), with where each one goes. |

### Textbook chapters

1. [Combinatorial neural codes](textbook/01-neural-codes.md): codes, receptive fields, the neural ideal and its canonical form, convexity.
2. [The statistical canonical form](textbook/02-statistical-canonical-form.md): what the noise-tolerant scan estimates, and why disjointness and containment behave differently under noise.
3. [Dependence and calibrated tests](textbook/03-calibration.md) (W1).
4. [Containment under dropout](textbook/04-dropout-containment.md) (W2).
5. [Thresholds, time scales and persistence](textbook/05-thresholds-persistence.md) (W3).
6. [Convexity obstructions and their certificates](textbook/06-convexity-certificates.md) (W4), including the negative result on CA1.
7. [Dimension: interval codes and Leray witnesses](textbook/07-dimension.md) (W5, W8).
8. [Case study: hippocampal place cells](textbook/08-place-cells.md) (W6 and the place-cell pipeline).
9. [Case study: taste](textbook/09-taste.md) (W7).
10. [Algebraic invariants under noise](textbook/10-algebraic-invariants.md) (W9).
11. [Open problems](textbook/11-open-problems.md).

## Status labels

Every claim carries one label. The labels map onto the ones used in `docs/theory/`:

| Label here | In the theory notes | Meaning |
|---|---|---|
| **[proved]** | *Proved here* | A written proof is in the named note. These proofs were written and self-checked by AI sessions in this project. None has had an outside (human) review yet; for the margin note (W4) that review is an open plan item. |
| **[cited]** | *Known* | A published result, used as stated. The source note says how far the source was read. |
| **[numerical, simulation]** | *Checked numerically* | A simulation or exhaustive computation in a committed script. It supports a claim; it is never a proof step. |
| **[numerical, data]** | (results pages) | A measurement on a public dataset, with the test and null named. Numbers are copied from the results pages at commit `53d2ab4`. |
| **[conjectured]** | *Conjecture* | Stated as open. |
| **[open]** | (plan, open problems) | A question, not a claim. |

A claim marked [proved] that also has a numerical check keeps the [proved] label. Where a theory note's result is "proved, from known results", the label is [proved] and the cited ingredient is named.

## Conventions

- **Numbers.** Every number in the article and chapters is copied from a table or sentence of a results page or theory note, named in [`claims.md`](claims.md). None was recomputed for this write-up. Where two places in the sources disagree, both are given (see below).
- **Novelty.** No sentence here claims a result is new. The literature search behind the project (alphaXiv and OpenAlex, 1 December 2026, in [`../research-update-2026-12.md`](../research-update-2026-12.md)) was bounded; the theory notes say the same.
- **Authorship and tools.** The text was drafted by Claude (Anthropic), working in AI sessions of this project, from the repository's notes and results, which were themselves written by AI sessions under Joe Rusinko's direction. That disclosure stays in the article until the text is rewritten or checked by its human authors.
- **Not yet incorporated** (merged after the last update): PR #39 (W6 scale correction), PR #41 (W3 round 7, scale-free spike-only thresholds), PR #42 (W10, taste as a perceptual space).
- **Merged work only.** Open pull requests (at the last update, #39, W6's scale correction) are mentioned only as "in review".

## Source discrepancies found while writing

1. W2 containment recall on DANDI 000044 at 25% of laps: the table in [`../results-ca1-predictions.md`](../results-ca1-predictions.md) gives 0.14, while the prose there and [`../plan.md`](../plan.md) say "0.13 → 0.45". The article uses the table value (0.14) and notes the difference.
2. The rate-map sample size for margin 0.1 in [`../theory/persistent-canonical-form.md`](../theory/persistent-canonical-form.md): the summary table (P6) says about 2000 expected peak spikes per spatial bin; the worked example after Proposition 6 says about 9000 (n = 50, G = 32, β = 0.05). Chapter 5 gives both.
3. [`../plan.md`](../plan.md) still lists W3 round 5, W4 rounds 5–6 and W8's whole-session evidence as "in review"; they were merged on 3 December (PRs #30–#32).

## Format, and how to keep it current

Markdown with `$…$` mathematics, so it renders on GitHub next to the notes it cites. A LaTeX port (article class, `amsthm` environments carrying the same labels) is straightforward once the structure settles.

When a workstream merges a result: update its row in [`claims.md`](claims.md), then the chapter, then the article's paragraph if the result changes the story. When a figure lands, add it to [`figures.md`](figures.md) and replace the placeholder in the article.
