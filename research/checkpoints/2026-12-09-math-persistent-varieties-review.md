# MATH: independent review of persistent varieties found no failing step and applied fixes (2026-12-09)

- **Thread / PR:** "Review persistent varieties proofs", review PR (open), branch `claude/project-thread-9ok556`
- **Commit at checkpoint:** see the PR head (reviewed commit `1da9e0c`)
- **Goal of this session:** an independent adversarial review of Propositions 1–3, 7, 8 and Theorem 5 of `docs/theory/persistent-varieties.md` (PR #100), following `nc-theorem-verify`.

## Outcome

Full record: `research/reviews/2026-12-09-math-persistent-varieties-review.md`. Verdict rows: `research/EVIDENCE.md`.

- **Confirmed** (fresh AI sessions, opus): P1, Lemma 4, P3, T5(a)–(c) and P7(a)(b).
- **Confirmed with fixes:** P2, T5(d), Cor 6 and P8(a)–(d). These stay informal-proof under EVIDENCE's rule; the fixes are applied in the note.
- **Citation error fixed.** P2 and P8(a) cited CIVY Lemma 4.2 for "a pseudo-monomial lies in J_C iff it vanishes on C". That lemma states a different fact (about a receptive-field cover), and the paper is over F₂ only. The note now proves the criterion over any field from f_{σ,τ} = Σ_{w∈cube} ρ_w.
- **Other fixes:**
  - X must be non-empty and every curve normalised (max = 1).
  - Lifetimes are read inside the threshold range.
  - Conventions: max ∅ = −∞ and θ*_∅ = +∞.
  - Suwayyid–Wei bars are read in the variable t = −θ.
  - Facet bars of length ≤ 2ε can appear or vanish under perturbation.
- **Computational support:** `docs/theory/persistent_varieties_review_adversarial.py` R1–R7 uses exact rationals and does not depend on the note's checks. It finds no violation, and four mutations each make it fail. The note's own checks V1–V8 pass.
- **Literature (cited):** CIVY Section 5 and Suwayyid–Wei (Defs 3.2, 3.5, 3.8, 3.10, 3.11, Thm 3.19) match the note's §1. Both were read through automated PDF summaries.

## What failed or was ruled out

None. Not loaded:
- arXiv numbering of CIVY;
- Attali–Edelsbrunner, so P7(c) stays cited, not checked;
- Cohen-Steiner–Edelsbrunner–Harer, which was not re-read.

## State of files

- Changed:
  - `docs/theory/persistent-varieties.md` (fixes, §10.6, §11);
  - `research/EVIDENCE.md` (6 rows);
  - `research/reviews/2026-12-09-math-persistent-varieties-review.md`;
  - `docs/theory/persistent_varieties_review_adversarial.py`;
  - `research/ownership.json`;
  - `research/STATE.md` (MATH row);
  - `docs/plan.md` (MATH item ticked).
- Uncommitted or on disk only: none.
- Long runs still going: none.

## Next bounded action

Run the persistent variety on CA1 rate maps (DANDI 000044) with W3's lap band and count the certified components. Success: a results page with the barcode figure and the counts. Failure: the band is too wide to certify any component, recorded together with the band width.

## Open questions for Joe

- The question from the authoring checkpoint still stands: data runs first (CA1, HD rings), or open problem 14a (zigzag/stability) first?
