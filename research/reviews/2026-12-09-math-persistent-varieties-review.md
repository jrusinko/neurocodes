# Independent review: persistent varieties (MATH), 9 December 2026

*Reviewers: fresh AI sessions, opus. The adversarial audit was done by `nc-prover-auditor`, run through `nc-theorem-verify`. Its input was the note's text only: Definitions 1–5, Propositions 1–3, Lemma 4, Definition 6, Theorem 5, Corollary 6, the worked example, Proposition 7 and Proposition 8, plus W3 Section 0–2 for notation. The auditor did not see the check script, the package, the checkpoint or the author's chat. The reviewing thread then did its own independent recomputation and the citation checks. Neither session wrote the proofs. Base commit `1da9e0c` (PR #100 merged). Note: [`docs/theory/persistent-varieties.md`](../../docs/theory/persistent-varieties.md).*

**Overall verdict: confirmed with fixes.** Nothing is refuted and no proof step fails. One cited step rested on the wrong reference; the claim it supports is true and now has a two-line proof. The other fixes are conventions and wording. All fixes are applied in the note in the same PR.

## 1. Verdict per result

| Result | Verdict | Finding |
|---|---|---|
| P1(a)–(d) | confirmed | (a) and (b) hold over every field, including C = ∅ (V = ∅) and C = {0,1}^n (J = 0). C ≠ ∅ is needed only in (c), where irreducibility uses k infinite. The Claim also shows L_Q determines Q. (d): CIVY states V(J_C) = C in the proof of Lemma 3.2 (Section 6.1.2), not in Section 3 as such; the citation location is corrected. |
| P2 (duality) | confirmed with fixes | The proof cited "CIVY Lemma 4.2" for *a pseudo-monomial lies in J_C iff it vanishes on C*. In the published paper Lemma 4.2 is about a different ideal (built from a receptive-field cover), and CIVY work over F₂ only; the paper has no numbered statement of this criterion (Section 3). The criterion is true over every field: f_{σ,τ} = Σ_{w∈cube(Q)} ρ_w (expand ∏_{s∈S}(x_s + (1 − x_s)) = 1), so a pseudo-monomial that vanishes on D is a sum of generators of J_D. The reverse direction holds because every element of J_D vanishes on D. This argument replaces the citation. The qualifier "(when C^c ≠ ∅)" is unnecessary (Σ_v ρ_v = 1) and was removed. Edge cases C = ∅ and C^c = ∅ match the package's `canonical_form`. |
| Lemma 4 | confirmed | (a, b] matches the ≥ θ convention, ties included. Wording: lifetimes are intersected with the threshold range (Step 1 of the example prints (0.05, 0.6], the raw union is (0, 0.6]); for w = ∅ the interval is (a, +∞). |
| P3(a)(b) | confirmed | Both recomputed: both nesting directions fail as stated, and the bars of `1*` are exactly (0.2, 0.4] ∪ (0.7, 0.9]. |
| T5(a)–(c) | confirmed | The step "maximality is local" is correct. When σ ∪ τ = ∅, k_Q = h_Q. Nothing is claimed at k_Q = 0. 1-Lipschitz holds when a_w or b_w is infinite, because both are never infinite when n ≥ 1. The 2m length bound is for intervals inside the range. Stability does not need λ′ ∈ [0, 1]. |
| T5(d) | confirmed with fixes | The upper bound rightly uses h (any cube in the code), not maximality. Fix: the convention max ∅ = −∞ on the left, used when no Q has h_Q > ε. The right-hand set is never empty. |
| Cor 6 | confirmed with fixes | Apply the persistence-diagram stability theorem (Cohen-Steiner–Edelsbrunner–Harer, Known) to k_Q extended continuously to the closed interval [θ_min, θ_max]; k_Q is continuous and piecewise linear with finitely many pieces, so it is tame. The validity of W3 Theorem 9's band was not reviewed. |
| P7(a)(b) | confirmed | Path: the free part has at most 2d + 1 values, so 2^d ≤ 2d + 1 gives d ≤ 2. Cycle: at most max(2d, 1) values, so d ≤ 2. The cycle count is right for empty and full arcs. Both counts were checked exhaustively (R5). (b): points on a circle are in strictly convex position. |
| P7(c) | not reviewed | Stays *Cited, not checked* (Attali–Edelsbrunner; original not loaded). |
| P8(a) | confirmed with fixes | Same citation fix as P2 (x_σ = f_{σ,∅}). |
| P8(b) | cited, checked | Suwayyid–Wei Def. 3.5 defines P_A = (x_i : x_i ∉ A). Section 3.3 (unnumbered, no proof) states I(Δ) = ⋂ P_σ over facets, each a minimal prime. This is standard Stanley–Reisner theory. Their filtration is a nested complex from a monotone function: f(σ) = −θ*_σ is monotone, so the hypothesis holds. |
| P8(c) | confirmed with fixes | Conventions θ*_∅ = +∞ and max ∅ = −∞. With them F = [n] has left end −∞, clipped to the range, and F = ∅ gives an empty bar for normalised curves. Suwayyid–Wei bars are [b, d) in a filtration parameter t that grows; ours are their bars in t = −θ, stated now. The "duality with W3's minimal-non-face bars" is an interpretation, not a theorem, and was not reviewed. |
| P8(d) | confirmed with fixes | The ends move by at most ε, but an empty bar can become non-empty and conversely, so bars of length ≤ 2ε can appear or vanish. Example: R6. |

Global fix: line 44 now requires X non-empty and max_X λ_i = 1 (W3 Section 0). Without a non-empty X every g = −∞ and T5 degenerates. P8(c)'s empty bar for F = ∅ uses the normalisation.

## 2. Computations

* **Note's checks:** `python docs/theory/persistent_varieties_checks.py` gives V1–V8 PASS, ALL PASS, in 26 s. V8 reproduces the Section 6 numbers: band 0.088, sup error 0.070, 21 true components, 13 certified, 0 wrong; against bin-centre curves, sup error 0.139 and 1 wrong (`000**`).
* **Auditor (scratch, /tmp):** every number of Section 5 recomputed. 300 random families (n ≤ 3, tied tenths, 4 thresholds each) showed no violation of Lemma 4, T5(a)(c)(d) or P8(c). P7(a) was checked exhaustively for n = 3 on paths and cycles with G ≤ 7.
* **Reviewing thread:** [`docs/theory/persistent_varieties_review_adversarial.py`](../../docs/theory/persistent_varieties_review_adversarial.py) uses exact rational arithmetic and is independent of the note's check script; it calls the package only for comparison. Run time is about 2 minutes, all PASS:
  * R1: the identities f = Σ ρ_w and Σ ρ_v = 1, n ≤ 5. Both sides are multilinear, so agreement on {0,1}^n is equality.
  * R2: P1(a)(b), 33,960 exact point tests on all 256 + 16 + 4 codes with n ≤ 3 (∅ and full included) and 300 random codes with n = 4.
  * R3: P1(c) and P2 on 573 codes. Brute-force maximal cubes agree with `maximal_patterns`, `components_via_complement` and `canonical_form(C^c)`.
  * R4: Lemma 4 and T5(a)(c)(d), plus the Lipschitz part of (b). 60 families with n = 4 and |X| ≤ 6 (ties), 40 thresholds, all 81 patterns, ε = 1/10 perturbations allowed outside [0, 1].
  * R5: P7(a), every family of 1–3 intervals or arcs with G ≤ 9. At most 6 free parts occur for d = 3, and 4 are attained on a cycle with d = 2.
  * R6: P8(c), 21,520 (face, threshold) pairs, F = ∅ and F = [n] included; plus the appearing-bar example for P8(d).
  * R7: `persistent_variety` against brute force at 1,520 thresholds off the breakpoints.
* **Can the checks fail?** Four mutations were run in /tmp and each made its check FAIL:
  * ε halved in R4 (83,049 stability failures);
  * `<` replaced by `≤` at the bar's left end in R6 (444 mismatches);
  * a wrong maximality rule in R3 (34 mismatches);
  * open intervals at ties in Lemma 4 (474 failures).

## 3. Literature (what loaded and what did not)

Only names of published works were sent. Both PDFs were read through automated summaries; direct downloads were blocked by the network proxy.

* **Curto, Itskov, Veliz-Cuba, Youngs, *The neural ring*, Bull. Math. Biol. 75 (2013), published PDF (author's site).** Confirmed: the field is F₂ (Section 3.1); V_a, p_a and A_C (Section 5.1); Lemma 5.1; Lemma 5.3; Theorem 5.4; Corollary 5.5; Lemma 5.6, worded as in the note's §1 table. Also confirmed: Lemma 3.2 (I_C = J_C + B) and canonical form (Section 4.3, unnumbered definition). **Not as cited:** Lemma 4.2, and V(J_C) = C, which is in the proof of Lemma 3.2 (Section 6.1.2). Both are corrected in the note.
* **Suwayyid, Wei, *Persistent Stanley–Reisner theory*, arXiv:2503.23482.** Confirmed:
  * Def. 3.5 (P_A);
  * Section 3.3, the facet-ideal decomposition (stated without proof);
  * Def. 3.8 (birth and death, lifespan [b, d));
  * Def. 3.10 (barcode);
  * Def. 3.11 (facet persistence module, decomposed by Thm. 3.13);
  * Def. 3.2 (persistent graded Betti numbers);
  * Thm. 3.19 (stability; the proof is a sketch, as the note says).

  The filtration is nested and built from a monotone function. The paper defines no variety or zero set. All of this agrees with the note's §1.
* **Not loaded:** the arXiv version of *The neural ring* (1212.4201), whose numbering may differ; Attali–Edelsbrunner and the classical independent-balls source (P7(c)); Cohen-Steiner–Edelsbrunner–Harer (used as Known, not re-read); the three titles-only papers listed in the note's §1. No novelty search was repeated; the note claims none.

## 4. Not reviewed

* P7(c).
* Section 6's figure and the validity of the lap-bootstrap band (W3 Theorem 9).
* The package beyond the R3/R7 comparisons.
* The "duality" remark in P8(c).
* Open problem 14.
