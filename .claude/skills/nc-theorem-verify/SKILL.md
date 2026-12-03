---
name: nc-theorem-verify
description: Verify a proved claim of the neurocodes project (register ID or note result) with its checks and an independent adversarial proof audit; log the verdict in research/EVIDENCE.md.
---

# Verify a theorem (neurocodes)

Use when asked to check, review or promote a *proved* claim (for example "verify W2.1", "review Theorem D1", "is Proposition J right?").

## Steps

1. **Pin the statement.** `python scripts/claims.py get <ID>` gives the register row and the note. Read only the statement and proof: `python scripts/peek.py section docs/theory/<note>.md "<heading>"`. Copy the exact hypotheses. Look up symbols in `research/CONVENTIONS.md`.
2. **Run the existing checks.** Find the checks for this result: `python scripts/peek.py grep docs/theory/<checks>.py "<result id>"`, then `scripts/verify.sh theory <checks-name>`. A failing check is a finding; stop and report it.
3. **Search for a small counterexample** when the statement is about finite codes: use `nc-counterexample` on the smallest n that is not vacuous.
4. **Independent audit.** Dispatch the `nc-prover-auditor` agent (opus) with the statement, the hypotheses and the proof text only, never the author's chat or this thread's opinion. Ask it to use `mathbox:proof-audit` and to return the first gap or "no gap found", with line references.
5. **Cited steps.** For each step that uses a published theorem, run `nc-citation-verify` on that step's hypotheses.
6. **Log.** Append one row to the "Independent reviews" table in `research/EVIDENCE.md`: claim, verdict (`confirmed`, `confirmed with fixes`, `gap`, `refuted`), reviewer ("fresh AI session, opus" or a person), date, commit, scope. Only `confirmed` changes the tier.
7. **Report** in at most 10 lines: verdict, first gap if any, checks run, checks not run. Do not edit the note or the register yourself; the owning workstream fixes the proof and the manuscript thread changes the label.

## Rules

- A check that passes supports the statement only on the range it tested.
- The session that wrote a proof cannot be its reviewer.
- Never strengthen a statement during review; record the strongest version that survives.

## Evals

- Should trigger: "verify W3.6", "audit the proof of H5", "promote W1.2 to reviewed".
- Should not trigger: "explain the canonical form" (explanation), "rerun the CA1 analysis" (use `nc-reproduce`).
- Behaviour check: given W1.7 ("mean of leave-one-out p-values is invalid", proved by example), the run executes `calibration_checks.py` check6, the auditor sees only the note's P16 text, and a row is appended to `research/EVIDENCE.md` without touching `claims.md`.
