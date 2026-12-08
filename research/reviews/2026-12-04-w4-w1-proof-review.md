# Independent proof review: W4 margin note and W1 calibration T10–T12 (2026-12-04)

Procedure: `nc-theorem-verify`. Each reviewer was a fresh `nc-prover-auditor` session (opus) that saw only the named line ranges of the note and `research/CONVENTIONS.md`. Reviewers did not see the note's Summary, its audit record (§8 / §5), the claim register, the manuscript, PRs or thread text. The calling thread (ARCH) wrote no part of these proofs. Text reviewed at commit `a40391e`. This file records the reviewers' findings; the owning workstreams decide the fixes, and the manuscript thread changes register labels.

Checks run before review: `scripts/verify.sh theory margin_checks` (M1–M11, all pass) and `scripts/verify.sh theory calibration_checks` (all pass). These support the statements only on the ranges they test.

## W4: `docs/theory/margin-certificates.md`

Reviewer A read lines 26–109 (§1–§4.1). Reviewer B read lines 26–95 as background and audited lines 110–181 (§4.2–§5).

| Claim | Result | Verdict | Finding (first failing or imprecise step) | Strongest statement that survives |
|---|---|---|---|---|
| W4.1 | Prop. A | confirmed | None. TV distance ≤ Tη, continuity from above, L ≥ 0 give Pr(L > 0) ≤ α. | As written. |
| W4.2 | Lemma B, Prop. C | confirmed | None in the argument. Residue classes mod b plus a union bound spend α once. Wording: stationarity is used only for equal bin means; Prop. C needs each bin's marginal law to be the M1 law Kp, which the note should say. Edge cases q ∈ {0,1} are empty events (not stated). Exact check of C(a),(c),(d),(e) on 3000 random p, n = 4: 0 violations. | As written. |
| W4.3 | Thm D, §4.1 | confirmed with fixes | (1) L86/L90 "C is not convex" holds only for the abstract code C(p), not for the fields: a zero-measure atom gives a local obstruction with all fields open convex (U₁ = (0,2)×(0,1), U₂ = (0,1)×(0,1), U₃ = (1,2)×(0,1), Lebesgue μ). (2) §4.1 needs the rate bounds fixed or computed from the selection part only; if estimated on holdout bins the guarantee is not proved. (3) "γ(C)" should be "γ(p)". | With a holdout and rate bounds fixed or from the selection part: Pr[γ_L > 0, γ(p) > m̄, and (i), (ii) or (iii) fails] ≤ α, where (iii) is "the abstract code has a local obstruction and is not convex". |
| W4.4 | Prop. E, C(e) | confirmed | None. Needs the same holdout condition as Thm D; shows "not the same obstruction" only, as stated. | As written. |
| W4.5 | Props. F, F′ | confirmed with fixes | F: state the convention when Lemma B returns δ̄ = 1 or R_j is empty (bound vacuous, m̄ = ∞); F needs true fields, so in practice only F′ applies. F′: state level α_r/J and the union bound; needs selection-part noise independent of holdout noise (exact under M1, needs no lap straddling the split under lap-shared dropout); can fail if ε_j + δ_j > 1. The end-to-end level is α + α_r. | F and F′ with the level α_r/J stated, ε_j + δ_j ≤ 1, and the split respecting laps. |
| W4.6 | Prop. G | confirmed with fixes | Treats κ_i as constants; in the pipeline they come from estimated rate bounds, so (a) holds conditionally on fixed bounds, and in (b) the floor uses the limits of the bounds, not the true rates. L174 "finest resolution at which it can ever be certified" omits γ_L > 0, the boundary q_i = m₀κ_i, and assumes the selected star is fixed as T grows. | (a) and (b) for fixed rate bounds and a fixed star. |
| W4.6 | Prop. H | confirmed | None; Bonferroni over a list fixed by the selection part. Add α_r when rates are estimated. | As written (+ α_r). |
| W4.6 | Prop. I | confirmed with fixes | Correct but its hypothesis assumes the joint pattern indicator is (b_S − 1)-dependent; per-cell autocorrelation times do not imply this (X₁ i.i.d., X₂,t = X₁,t−L: each cell 0-dependent, the pattern L-dependent). ρ₀ = 0.1 bounds a correlation, not a dependence range. L136 calls the parts "nearly independent", while H and §4.1 need exact independence. | As stated, read as "under an assumed joint-pattern dependence range". |
| W4.6 | Prop. J | **gap** | L156: the union bound is taken at level α/K with K (observed words and their neighbours) random and computed from the same bins as L_w and U_v; Bonferroni is justified only for a family and K fixed before the data. No violation was constructed (by reasoning, not exhaustive search). Also L150 defines r_i, η, η₂ with true rates; they must use ε̄, δ̄ (valid by monotonicity); η̄ = 1 makes (L − η)/(1 − η) undefined; add α_r. The Corollary (L160) is correct since Thm D holds for any C′. | Same rule with K fixed in advance (for example K = 2ⁿ, or a candidate list from an earlier split) keeps only true words with probability ≥ 1 − α. |
| W4.8 | §5 noise floor ≈ δμ/(1−δ) | **refuted** (derivation) | L180 (and §5 after Prop. G): the word's contamination q contains the survival factor (1−δ) of the cells in σ, which κ divides out, so with ε = 0 the floor is δμ, not δμ/(1−δ). With ε > 0 there is an omitted term ε·μ(∅)/(1−δ) from the empty word, and further ε terms from the σ∪τ and outside-cell patterns. Reproduced by this thread (σ = {0}, facets {0,1},{0,2}, μ = 0.1, ε = 0): q/κ = 0.030 at δ = 0.3 and 0.070 at δ = 0.7, against δμ/(1−δ) = 0.043 and 0.233. At ε = 0.05, δ = 0.7, μ(∅) = 0.9: q/κ = 0.224. So "at δ = 0.7 the floor is about 2.3μ" is wrong for the dropout term. The plug-in label is honest, and the code's `noise_floor` computes max q̂/κ directly, so code outputs are not affected by the prose formula; reporting `certifiable == False` as "not certifiable" overstates a point estimate at small T. | Floor = max over patterns of q_i/κ_i (G(b)). For a non-convex star the dropout term is ≈ δμ; ε terms ≈ ε·μ(∅)/(1−δ) can dominate. Whether the CA1 conclusion "no certification finer than neighbouring atoms" survives needs recomputing from the reported q̂/κ values. |

Not reviewed: W4.7 (computational; check M10 reproduced the stated m₀ = 0.047, m̄ = 0.035 in this run), the code in `convexity.py`, the sample-size arithmetic beyond one spot check (≈17,700 bins vs the stated 18,000), the CA1 numbers, cited Curto et al. 2017 link argument (used as stated).

Downstream: `docs/results/ca1-predictions.md` (W6, line 61) repeats "q ≈ δμ … about δμ/(1−δ) … about 2.3μ". Its main CA1 conclusion there rests on the earlier obstacle (bounds vacuous at δ ≈ 0.7 before the floor), which this review does not touch.

## W1: `docs/theory/calibration.md`

Reviewer C read lines 26–95 only (§0, §1 T10, §2 Thinning T11, Circular shifts T12).

| Claim | Result | Verdict | Finding | Strongest statement that survives |
|---|---|---|---|---|
| W1.1 | T10 | confirmed with fixes | Proof steps hold (conditional on margins E[O\|N] = Ê exactly; GWS induction gives real-rooted pgf; Hoeffding's binomial comparison for k ≤ np̄ − 1, padded to the Poisson limit). Exact laws for d = 2..5, 37,524 cases with k ≤ Ê − 1: largest ratio P(O ≤ k \| N)/F_Pois(k; Ê) = 0.811. The restriction k ≤ Ê − 1 is essential (ratio up to 1.82 for Ê − 1 < k ≤ Ê). Fix: "every degree" holds for the product baseline Ê = T∏N_c/T, not the code's default `baseline="facets"` for degree ≥ 3. Cited theorems (Hoeffding 1956; Grace–Walsh–Szegő via Borcea–Brändén / Wagner 2011) were applied as the reviewer recalled them, not checked against the sources. | As written, for the product baseline. |
| W1.2 | T11 | confirmed with fixes | Correct under block (standard) m-dependence; stationarity makes kept rows identically distributed. "Exactly level α" should be "level ≤ α" (the Poisson test is strictly conservative). Needs block m-dependence, not pairwise independence at lags > m. | Spacing s ≥ m + 1 and offset fixed before the data: P(accept) ≤ α (also with the κ̂ ≤ r gate). Data-chosen spacing (code default) not covered, as the note says. |
| W1.3 | T12 (proof part) | confirmed with fixes | Exchangeability, coset construction, rank lemma and ties all correct; exact enumeration (d = 2, T = 5, 6; d = 3, T = 4) found no violation. Size is ⌊αM⌋/M ≤ α, not exactly α. H0^cyc needs whole factor vectors independent (no cross-lag dependence), stronger than the "independent within each bin" framing at L32. | As written at L84, with "≤ α". |

Not reviewed: T12's stationary non-cyclic case (numerical), T14 (facet baseline), T15 (exact conditional test, the code default `exact=True`), §3–§5, multiplicity across relations.

## Follow-ups (proposals; owners decide)

- W4: fix Prop. J (fix K in advance, or prove the random-K union bound); correct the §5 floor derivation and recompute the CA1 floor statement from q̂/κ; wording fixes to Thm D, F/F′, G, I as listed.
- W6: line 61 of `results/ca1-predictions.md` copies the refuted formula.
- W1: "exactly level α" → "level ≤ α" for T11/T12; "every degree" → "every degree, product baseline" for T10.
- MS: W4.1, W4.2, W4.4 can move to proof-reviewed. W4.8's formula should not be quoted. No other label changes.
- Citation check (`nc-citation-verify`) of Hoeffding's binomial comparison and the Grace–Walsh–Szegő step in T10.
