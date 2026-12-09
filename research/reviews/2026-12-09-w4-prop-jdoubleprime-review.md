# Independent review: W4 Proposition J″ (9 December 2026)

*Reviewer: fresh AI session, opus (`nc-prover-auditor`), via `nc-theorem-verify`. Input: margin note L31 (M1), L52–57 (Lemma B), L159–162 (definitions of Proposition J), L182–195 (Proposition J″), `statistical-canonical-form.md` L35–39 (M1), and `src/neurocodes/convexity.py` (`size_weighted_levels(classes=True)`, `_supported_words_classes`, dispatch in `supported_words`). The reviewer did not see the author's checks, self-review or chat. Base commit `bb3c10a`, branch `claude/project-thread-sueq3w`.*

**Verdict: no gap found; wording fixes recommended (logged as "confirmed with fixes").**

| Question | Finding |
|---|---|
| (1) Own-share identity | Holds under bit-flip M1: cells outside v△w contribute the same factor to P(W=w∣X=v) and P(W=v∣X=v); cells in w∖v give ε/(1−ε), cells in v∖w give δ/(1−δ). Needs true rates < 1, implied by bounds < 1; trivially true when π_v = 0. |
| (2) Class rate O_aℓ | Holds: every v in the class uses exactly a cells of w and ℓ outside; a product of any a nonnegative odds is at most the product of the a largest. Zero odds fine; infinite odds outside the stated setting. |
| (3) Class masses | The classes partition the words other than w; the events {X = W = v} are disjoint, so M_aℓ ≤ P(W ∈ class) ≤ Ū on E and Σ M ≤ 1; the true point is feasible. |
| (4) Union bound | Family fixed before the data; m_s = (s+1)(n−s+1)−1 is the right count; level sum ≤ α; data-chosen words are harmless on E. |
| (5) Conclusion | Holds; with F′ the level is 1 − α − α_r. The proof gives the stronger s_w ≥ L_w − c''_w. |

**Wording fixes (applied in the note the same day):** "b" was both the block length and a class index (class index renamed ℓ); state the bin hypothesis as per-bin M1 law plus stationary (b−1)-dependent indicator sequences (M1 itself says i.i.d.); the remark on rate bounds equal to 1 was outside the stated setting and is now stated with its reason (class (1,0) or (0,1) has infinite rate, so w is not kept); the stronger conclusion noted.

**Code against statement:** no mismatch. Levels ln(1/α) − ln ω_s + ln C(n,s) [+ ln m_s]; miss/extra counts give (a, ℓ) correctly, including v = ∅; class caps are Lemma B upper bounds with ln b; L_w is the mirrored bound; top-a/top-ℓ products by cumprod of sorted odds; greedy fractional knapsack; caching by (count, level) sound. Skipping NaN rates is safe (NaN only from ∞·0, and then an infinite class is present). Hardening suggestion: `_per_cell` does not reject NaN rate inputs (they map to infinite odds and reject w, which is safe).

**Reviewer's checks (scratch only):** exact arithmetic on 3,000 random cases (n ≤ 4, zero atoms, rates up to 0.95, bounds ≥ true rates): identity, class bound and Σ M ≤ 1 held in all. Monte Carlo of `supported_words` (sharp, true rates as bounds), n = 2, 3, 4: no false keeps in 100–200 replicates each; a tight case where true contamination equals p_w (n = 2, ε₁ = 0.45, α = 0.9): familywise error 0.01 ≤ α.

**Not reviewed:** Lemma B itself, Proposition F′, whether real bins are (b−1)-dependent, the repository's check scripts.
