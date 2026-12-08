# Independent review: W4 Proposition J′ (8 December 2026)

*Reviewer: fresh AI session, opus (`nc-prover-auditor`), via `nc-theorem-verify`. Input: margin note L31 (model M1), L52–57 (Lemma B), L159–167 (Proposition J and its definitions), L171–177 (Proposition J′), and `src/neurocodes/convexity.py` (`size_weighted_levels`, `supported_words`). The reviewer did not see the author's checks, self-review or chat. Base commit `edf161c`, branch `claude/project-thread-sueq3w`.*

**Verdict: confirmed with fixes.** No mathematical gap; wording and edge-case conventions only.

| Question | Finding |
|---|---|
| (1) Union bound with data-chosen words | Valid: the event E covers all 2^n − 1 lower and 2^n upper statements with levels fixed by size in advance; level sum α(Σω^L + Σω^U) ≤ α; a level-0 statement holds surely. The guarantee is a statement on E, so which words are examined does not matter. |
| (2) Flip probabilities | P(W = w ∣ X = v) ≤ ∏_{i∈v△w} r_i is right (false positive for i ∈ w∖v, dropout for i ∈ v∖w); the far bound η_{D+1} needs r_i ≤ 1. |
| (3) Feasibility | (t_v = π_v, t_0 = far mass) is feasible (total 1 − π_w); π_v ≤ U_v/κ_v on E; π_w ≥ L_w − c^{(D)}_w follows. Crude bound valid for η < 1; n ≤ D gives η_{D+1} = 0 correctly. |
| (4) Hidden assumptions | Bins: only Lemma B per indicator is used. Estimated rates cost α_r by one more union bound (assumes F′ bounds all 2n rates at once; F′ not re-read). |

**Wording fixes (applied in the note the same day):** (a) ∅ is kept unconditionally though π_∅ may be 0, so the guarantee is for nonempty words; (b) rate bounds in [0, 1]; (c) π̄_v = 1 when κ_v = 0; (d) bounds trivial when ⌊T/b⌋ = 0; (e) α_r read as all rates simultaneously.

**Code against statement:** matches (keep factor, distance-1 and distance-2 neighbour sizes and the upper-triangle index, cached count-0 upper bounds at the size's level, ln(b/β) levels, far term with cap 1, greedy knapsack, mirrored lower bound, conservative bisection). Restriction: code implements D ∈ {1, 2} only (now stated in the note). Docstring nit on renormalisation fixed.

**Reviewer's own checks (scratch only):** an independent reimplementation enumerating every word and solving the program directly agreed with `supported_words(family="size")` for D = 1, 2 on 300 random codes (n = 1–5, random rates, T = 20–400), 0 mismatches; Monte Carlo of M1 with known rates (4 settings × 400 runs, α = 0.05) kept a false word in 0 runs.

**Not reviewed:** Proposition F′ and its α_r; the `family="observed"` and `"candidates"` paths; the dependence of the default weights on n.
