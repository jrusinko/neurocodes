# Independent proof review: calibration.md P13, T14, T15, P16 (8 December 2026)

*Workstream W1. Procedure: `nc-theorem-verify`. Text reviewed: [`calibration.md`](calibration.md) at commit `edf161c`. The first round (T10–T12, 4 December 2026) is in [`research/reviews/2026-12-04-w4-w1-proof-review.md`](../../research/reviews/2026-12-04-w4-w1-proof-review.md).*

Each reviewer was a fresh `nc-prover-auditor` session (opus) that read only §0 of the note, the proofs the result depends on, and the result itself. Reviewers did not see the note's Summary, §3–§5, the claim register, the manuscript, PRs or thread text. The calling thread (W1, 8 December 2026) wrote none of these proofs. The fixes listed below were then applied to the note by the W1 thread; reviewers' scripts ran in `/tmp` and are not part of the repository, so their numbers below are review evidence, not results of the project.

Checks run before review: `scripts/verify.sh theory calibration_checks` (all pass, short run). These support the statements only on the ranges they test.

| Claim | Result | Reviewer read | Verdict | Finding (first imprecise step) | Strongest statement that survives |
|---|---|---|---|---|---|
| W1.4 | P13 | L26–37, L79–95 | confirmed with fixes | The residues −g,…,g mod T are distinct only when 2g+1 ≤ T; otherwise p = 1 < (2g+1)/T. The gap g must be temporal (no active bin of cell 2 within g bins of any active bin of cell 1, on every pass and across the wrap-around). Arithmetic: 33,000 bins × 50 ms = 27.5 min. T ≥ (2g+1)/α is necessary, not sufficient. | p ≥ min(2g+1, T)/T. |
| W1.5 | T14 | L26–61, L69–73, L81–86, L106–119 | confirmed with fixes | (1) λ_c = p̂_c O_{−c} must use the factor's frequency N_c/T (1 − p̂_j for a Type-2 factor); the code already did. (2) The Poisson p_c is valid only with the cap O ≤ λ_c − 1 of Theorem 10(a) (built into `_poisson_p`); without it the level fails at large α (T = 4, N_c = 2, \|R_c\| = 2: P(O ≤ 1) = 5/6 > F_Pois(1; 1) = 0.736). (3) The shift version has level ≤ ⌊αT⌋/T, not "exactly" α. | T14 as written with these three fixes. |
| W1.6 | T15 (proof only) | L26–61, L69–73, L106–117, L123–131, `intersection_cdf`, `hyper_cdf` | confirmed with fixes | (1) x* = max{x : G(x) ≤ α} is undefined when no x qualifies; the event is then empty. (2) The recursion follows from independence of S_{j+1} from S_1,…,S_j, not from Step 2 of T10. The code computes the stated recursion (sorted sizes, harmless). | T15 as written with the two wording fixes. |
| W1.7 | P16 | L26–37, L79–95, L106–117, L133, check 6 | confirmed with fixes | The example (p_a close to uniform) holds for the exact hypergeometric p_c, which check 6 simulates, but not for the Poisson-bound p_c named at L110: there p_a is strongly conservative and the mean rejects at about α. "About 3α" should be "at most about 3α". | The mean of leave-one-out p-values can reject well above α under H₀^∪: shown for the exact p_c, and for the Poisson p_c when factor a is sparse. |

## Reviewers' computations (in `/tmp`, not committed)

- **T15.** `intersection_cdf` and `hyper_cdf` against full subset enumeration for T = 1..6, d = 2, 3, all sizes: largest difference 2.0e-15. Exact level by enumeration of all binary matrices (d = 2, T = 3..6; d = 3, T = 3..5; marginal probabilities including 0 and 1): Pr(p^ex ≤ α) ≤ α at all 500 grid values of α. Part (b) with two identical factors and one independent (T = 4..7): no exceedance.
- **T14.** Hypergeometric cdf ≤ Poisson cdf for every T ≤ 120, all sizes, all k ≤ λ − 1. Exact enumeration d = 3, T = 6–7 with two dependent factors and one independent: no exceedance for the capped Poisson or the shift leave-one-out test, α from 0.01 to 0.9.
- **P16.** 40,000 runs, T = 2000, α = 1/60: hypergeometric p_c, mean rejects 0.0390 ± 0.0010 (2.34α), max 0.0123 ± 0.0006, matching check 6's 3.9% / 1.1%. Poisson p_c: mean 0.0167 ± 0.0006, max 0.0035. With a sparse factor (T = 20,000, a ~ Bernoulli(0.03)), Poisson p_c: mean 0.0360 ± 0.0013 (2.16α), max 0.0109 ± 0.0007.

## Citation (K3) of Theorem 10

Hoeffding (1956), *On the distribution of the number of successes in independent trials*, Ann. Math. Statist. 27, 713–721. The publisher page could not be loaded (bot protection), so the original statement was not read. Pitman (1997, J. Combin. Theory Ser. A 77, §2), read through an automated text extraction, states the comparison for any sum of independent Bernoulli(p_i) with 0 ≤ p_i ≤ 1 and integer 0 ≤ b ≤ μ − 1, which is the form Step 3 uses. Status: matches (secondary source only). (K1) Grace–Walsh–Szegő and (K2) Wagner 2011 Lemma 2.4 were not checked against sources.

## Not reviewed

T12's stationary non-cyclic case (numerical), the episode test (conjecture W1.8), the power numbers of W1.6 and §3, the code paths `thinned_p` and `relation_tests` beyond the two cdf functions, floating-point behaviour of the cdfs at very large T, multiplicity across relations.

## Proposal for the manuscript thread

W1.4–W1.7 can move to *proof-reviewed* on the same terms as W1.1–W1.3 (confirmed with fixes, fixes applied). W1.7's register text should say the example uses the exact conditional p-values.
