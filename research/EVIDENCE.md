# Evidence tiers and review log

Every research statement in this repository sits in exactly one tier. The claim register (`docs/manuscript/claims.md`) keeps its existing labels (*proved*, *cited*, *numerical, simulation*, *numerical, data*, *conjectured*, *open*). This file says how those labels map onto tiers, what moves a claim up a tier, and logs independent reviews. `python scripts/claims.py summary` prints the count per tier, and `python scripts/claims.py list --tier informal-proof` lists the claims in one tier.

## Tiers

| Tier | Meaning | Register label | How a claim gets here |
|---|---|---|---|
| **formal** | Machine-checked proof (Lean or another proof assistant), with the statement matched to the note | *proved* + a review row with verdict `formal` | The checked file is committed and the statement is compared line by line with the note |
| **proof-reviewed** | Written proof checked by an independent reviewer: a human, or a fresh AI session with no access to the author's reasoning, following `nc-theorem-verify` | *proved* + a review row with verdict `confirmed` | A review row below, with the reviewer, date, commit and scope |
| **informal-proof** | Written proof in `docs/theory/`, checked only by the session that wrote it | *proved* with no review row | Default for every *proved* row today (52 rows on 3 December 2026) |
| **cited** | A published result used as stated, hypotheses checked against the source | *cited* | `nc-citation-verify`; the note records what was read (abstract, statement, full proof) |
| **computational** | Simulation, exhaustive finite check, or measurement on data, by a committed script | *numerical, …*, *plug-in estimate* | Script in the repo; from now on also a run record (`research/runs/`) for numbers on results pages |
| **conjecture** | Stated as open, possibly with numerical support | *conjectured* | The supporting checks state their range |
| **open** | A question, not a claim | *open* | |
| **unverified** | Said in a PR description, chat, memory or a thread reply, but not in the register with a source | (not in the register) | Must not be repeated as a result until it is registered |

Rules:

1. An exhaustive check is *computational* for exactly the finite range searched ("checked for n ≤ 4"), never a proof of the general statement. `scripts/enumerate_codes.py` writes that range into its record.
2. A numerical check that agrees with a proved statement does not raise the proof's tier; a numerical check that disagrees refutes it until explained.
3. Promotion to *proof-reviewed* needs a review row. The reviewer must not be the session that wrote the proof, and must work from the note alone, not from the author's chat.
4. A refuted claim is not deleted. Its register row gets status *refuted* (by the manuscript owner) and the review row links the counterexample.
5. Numbers in the article and chapters are copied from results pages or notes, never recomputed in prose (manuscript README). `scripts/claims.py numbers` checks that every number in a claim appears verbatim in its source; on 3 December all 89 claims with readable sources passed.

## Independent reviews

One row per review. `claim` is a register ID; `verdict` is `confirmed`, `confirmed with fixes`, `gap`, `refuted` or `formal`. Only `confirmed` and `formal` change the tier. Append rows; do not edit old ones.

| claim | verdict | reviewer | date | commit | scope and record |
|---|---|---|---|---|---|
| MATH T1 (`loop-recovery.md`) | confirmed | fresh AI session, opus | 2026-12-04 | a40391e | Full proof, steps 1–5, with E1, E2 and the nerve theorem's hypotheses; scope remarks (visited region, conditional independence, hexagonal torus) in `docs/theory/loop-recovery-review.md` §2 |
| MATH P3, P3′ (`loop-recovery.md`) | confirmed | fresh AI session, opus | 2026-12-04 | a40391e | Proofs exact for bin-level, stationary, independent dropout; spike-level dropout is not covered and can lose a loop (review §3, `loop_review_adversarial.py` R1–R3); summary wording fix requested |
| MATH L1–L3, N, W (`loop-recovery.md`) | confirmed | fresh AI session, opus | 2026-12-04 | a40391e | Good-cover lemmas, nerve lemma, window lemma (both directions); L2 holds for any lattice with diameter < half the shortest vector (review §2) |
| W8.1 (E1, E2) | confirmed with fixes | fresh AI session, opus | 2026-12-04 | a40391e | Reviewed as dependencies of MATH T1: E1 confirmed; E2(c) also needs μ(U_i) > 0 for every i (already noted in `loop-recovery.md` §4) |
| W4.1 | confirmed | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | Prop. A, margin note L36–46; note text only. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W4.2 | confirmed | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | Lemma B and Prop. C, L47–73; wording: state that each bin's marginal law is M1. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W4.3 | confirmed with fixes | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | Thm D and §4.1, L74–109; "C not convex" means the abstract code, not the fields; rate bounds must be fixed or from the selection part. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W4.4 | confirmed | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | Prop. E and C(e); same holdout condition as Thm D. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W4.5 | confirmed with fixes | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | Props. F, F′, L110–119, L137–140; state α_r/J, δ̄ = 1 convention, ε + δ ≤ 1, lap-respecting split; end-to-end level α + α_r. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W4.6 | gap | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | Prop. J L156: union bound at α/K with K random from the same bins (survives with K fixed in advance). G, I confirmed with fixes; H confirmed. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W4.8 | refuted | fresh AI session, opus (nc-prover-auditor); reproduced by ARCH thread | 2026-12-04 | a40391e | §5 L180: floor formula δμ/(1−δ) wrong; dropout term is ≈ δμ, plus omitted ε·μ(∅)/(1−δ) terms. Code's plug-in noise_floor unaffected. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W1.1 | confirmed with fixes | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | T10, calibration.md L38–66; "every degree" holds for the product baseline only; cited Hoeffding / Grace–Walsh–Szegő steps not checked against sources. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W1.2 | confirmed with fixes | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | T11, L69–78; level ≤ α, not exactly α; needs block m-dependence. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W1.3 | confirmed with fixes | fresh AI session, opus (nc-prover-auditor) | 2026-12-04 | a40391e | T12 proof part, L79–95; level ⌊αM⌋/M ≤ α, not exactly α. Non-cyclic part not reviewed. [record](reviews/2026-12-04-w4-w1-proof-review.md) |
| W1.9 | confirmed | ARCH thread (fresh session; reran the scripts) | 2026-12-04 | a40391e | Reproduced run 20261204T154704Z-repro-w1-calibration-full: check 3 prints 0.2422 / 0.0000 (×3) with `--full`, as quoted; the default run prints 0.1844, as the note says (run 20261204T155251Z-repro-w1-calibration-ci). [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| D3 | confirmed | ARCH thread | 2026-12-04 | a40391e | Reproduced run 20261204T154818Z-repro-w6-ca1-predictions-poisson: 477 single containments, 5.2% below the barrier, strict recall 0.36 / 0.051. [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| D4 | confirmed | ARCH thread | 2026-12-04 | a40391e | Same run: Type-1 recall 0.307 → 0.461, Type-2 0.17 at every fraction, plug-in ceilings 0.633 / 0.220. [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| D5 | confirmed | ARCH thread | 2026-12-04 | 414626c | Same run plus run 20261204T161640Z-repro-w6-ca1-unsaved-numbers-poisson (`scripts/repro_ca1_unsaved_numbers.py`): 5% vs 63%, tuning 0.34 / 0.34 and 0.74 / 0.71; P(active) 0.361 (1 − mean in-field dropout over cells; bin-pooled 0.349) / 0.135 / 0.057 / ≈ 0.02. [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| D6 | gap | ARCH thread | 2026-12-04 | 414626c | 5,761 / 0.82 / strict 0.25 and 227 / 0.88 / strict 0.04 reproduced (runs 20261204T161640Z-…-poisson, 20261204T161643Z-…-thinned, 20261204T155659Z-…-thinned); "115, precision 0.89, strict 0.03" (thinned test with the Poisson bound, superseded) not rerun. [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| D7 | confirmed | ARCH thread | 2026-12-04 | a40391e | Runs 20261204T155659Z-…-thinned (10 subsets: 0.138 → 0.449, precision 0.465; robust 0.052 → 0.266, 0.575) and 20261204T161615Z-…-draws3 (3 subsets: 0.132, robust 0.041). The prose "0.13" is the 3-subset value; the table's 0.14 is the 10-subset value; 25% certified 0.0346 is shown as 0.04 (double rounding). [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| W2.8 | confirmed | ARCH thread | 2026-12-04 | a40391e | Reproduced run 20261204T154737Z-repro-w2-dropout-dandi-000044: plain 0.065 → corrected 0.437, precision 0.466, 492 containments in 5,904 pairs; robust precision 0.572, recall 0.258; every row of dropout-containment.md §5 and §7 matches. [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| D11 | confirmed | ARCH thread | 2026-12-04 | a40391e | Reproduced run 20261204T154735Z-repro-w5-interval-codes-000044: output byte-identical to `docs/results/interval_codes_000044.json` (sha256 01b54d8a…); Helly rejects 62 / 60 in Achilles at block 1. [record](REPRODUCIBILITY.md#reproductions-4-december-2026-arch-thread) |
| MATH 3.1, T2(a) (`intrinsic-dimension.md`) | confirmed | fresh AI session, opus; second audit nc-prover-auditor (opus) | 2026-12-05 | 85390cb | Lemma 3.1 and the upper bound, every step; cosmetic: path components (review §1). M2 re-proved from MIT 18.905 Thm 32.1; M1, M3 checked there; Hatcher numbering unverified (review §2). [record](../docs/theory/intrinsic-dimension-review.md) |
| MATH T2(b), E (`intrinsic-dimension.md`) | confirmed | fresh AI session, opus; second audit nc-prover-auditor (opus) | 2026-12-05 | 85390cb | Proofs correct as stated (V a manifold without boundary). Scope: with a closed arena or track as V, Lemma E's compact case plus T2(b) is false (V = [0,1], two fields, reads 0; `intrinsic_dimension_review_adversarial.py` R4); take V open. Wording fixes in review §4. [record](../docs/theory/intrinsic-dimension-review.md) |
| MATH T2-m (`intrinsic-dimension.md`) | confirmed with fixes | fresh AI session, opus; second audit nc-prover-auditor (opus) | 2026-12-05 | 85390cb | Bounds and truncation argument correct; the "Consequently" sentence must keep T2's hypotheses (no boundary), and v < m−2 is not needed. [record](../docs/theory/intrinsic-dimension-review.md) |
| MATH T2′ (`intrinsic-dimension.md`) | confirmed | fresh AI session, opus; second audit nc-prover-auditor (opus) | 2026-12-05 | 85390cb | Follows from T1 (reviewed) and T2-m by event inclusion. Check script reproduced (23 checks), independent homology agrees (R1), 6 of 6 mutations caught (R5), 90 random box covers without violation (R3). [record](../docs/theory/intrinsic-dimension-review.md) |
