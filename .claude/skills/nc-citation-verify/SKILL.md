---
name: nc-citation-verify
description: Verify references and cited theorems in neurocodes notes or the manuscript: the work exists, the statement and hypotheses match the source, and the bibliography entry is right.
---

# Citation verification (neurocodes)

Use when a note or the manuscript cites a published result (register tier *cited*), when a bibliography is assembled, or when a proof step depends on a named theorem.

## Steps

1. **List what is cited.** `python scripts/claims.py list --tier cited` for register rows; `python scripts/peek.py grep docs/theory "et al\.|arXiv|Lemma [0-9]|Theorem [0-9].*\(" -C 0` for notes.
2. **Existence and metadata.** Resolve each reference with the OpenAlex connector (`resolve_references` for a list of DOIs or free-text references); PubMed or bioRxiv for neuroscience papers. Record DOI or arXiv id, title, authors, year. A reference that does not resolve is reported, not guessed.
3. **Statement and hypotheses.** For a cited theorem, use `mathbox:literature-check`: find the exact statement (number, version), compare every hypothesis with how the note applies it (for example: open versus closed sets, convexity, dimension, measure-zero atoms, independence across bins). Record what was read: abstract only, statement, or full proof.
4. **Local copies.** PDFs or extracted text go in `.research-cache/literature/` (git-ignored). Only metadata goes in the repository.
5. **Report** a table: claim or note location, reference, resolved (yes/no), statement matches (yes/partly/no), hypotheses checked, what was read. Do not change the note; the owning workstream fixes it.

## Rules

- Queries to external services contain the names of published works and standard terms only, never unpublished results or numbers.
- "Known" or "cited" is never inferred from a search that found nothing; novelty is never claimed from a search.

## Evals

- Should trigger: "check the Curto et al. lemma we use in §0", "verify the bibliography of the article".
- Should not trigger: checking our own proofs (use `nc-theorem-verify`).
- Behaviour check: for F3 (Rosen–Zhang 2017, consecutive ones), the report gives the resolved reference, the exact statement used, and notes the extra condition for open intervals that the register mentions.
