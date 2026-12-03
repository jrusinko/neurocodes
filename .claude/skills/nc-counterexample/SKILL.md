---
name: nc-counterexample
description: Search small neural codes for a counterexample to a neurocodes conjecture or lemma with scripts/enumerate_codes.py, recording the exact range searched.
---

# Counterexample search on small codes (neurocodes)

Use for a conjecture or lemma about codes, canonical forms, relations, complexes or invariants that can be tested code by code (for example W9.5, W5.5 on small instances, a proposed corollary).

## Steps

1. **Write the predicate** as a function `holds(code) -> bool` in the owning workstream's check script or a new `docs/theory/<ws>_search.py`, using package functions (`neurocodes.algebra`, `neurocodes.convexity`, `neurocodes.interval`, ...). Return True when the claimed property holds. Raise only on genuine errors.
2. **Test the predicate on a known case** first (a code where the property is known to hold and, if possible, one where it fails) so that the search can fail for the reason it tests.
3. **Search, smallest first.**
   - Exhaustive: `python scripts/enumerate_codes.py --n 3 --predicate <file>:holds --out results/counterexamples/<name>-n3.json`, then `--n 4 --iso` (65,536 codes; up to relabelling far fewer).
   - Larger n: `--random 20000 --seed 0 --density 0.3`, and a second density.
   - Hypotheses that restrict the codes (e.g. "interval codes", "convex codes") belong in the predicate: return True for codes outside the hypothesis.
4. **Read the record**, not the whole output: counterexamples are 0/1 strings, one per codeword.
5. **If a counterexample is found:** minimise it (fewest neurons and codewords), check it by hand or with an independent function, and add it as a numbered check to the owning check script so CI keeps it.
6. **Report** in at most 8 lines: the predicate, n, mode, codes tested, counterexamples (minimal one written out), and the wording to use: "checked exhaustively for n ≤ N" or "no counterexample in K random codes at n = N", never "proved".

## Evals

- Should trigger: "is |Δreg| ≤ n − 1 true for n = 4?", "look for a counterexample to Conjecture 10".
- Should not trigger: a statistical-power question (use `nc-stat-audit`), a proof review (use `nc-theorem-verify`).
- Behaviour check: `--predicate builtin:cf_matches_bruteforce --n 3` reports 128 codes and no counterexample; the reply says "exhaustive for n = 3" and nothing stronger.
