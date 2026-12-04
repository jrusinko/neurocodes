# Independent review of T1 (loop recovery) and P3 (dropout invariance)

*Math track, 4 December 2026. Reviewer: a fresh AI session (Claude Opus), not the session that wrote the proofs, working from the note alone (`docs/theory/loop-recovery.md` at commit `a40391e`, PR #63). Method: `nc-theorem-verify` (re-run of the checks, line-by-line audit of every proof and of the W8 results it uses, hypotheses of the cited nerve theorem checked against a source, counterexample search, mutation test of the check script). Adversarial computations: `docs/theory/loop_review_adversarial.py` (R1–R5; not run by CI). The review changes no conclusion of the note; the fixes it asks for are listed in §4 for the note's owner.*

---

## What we learned and what it means (plain language)

**The proofs hold.** Every step of the loop theorem T1 and of the dropout result P3 checks out, and so do the three good-cover lemmas, the "code complex is the nerve" lemma and the threshold-window lemma. The published theorem they rest on (the nerve theorem) is applied with all of its conditions met. The W8 consistency results that T1 uses (E1, E2) also check out, with one small condition that the loop note had already spotted. The check script reproduces every number in the note, and it is not a rubber stamp: when we deliberately broke a hypothesis or a step, it failed in 8 of the 9 cases we tried.

**One sentence in the summary says more than P3 proves.** P3 is about deleting a cell's *active time bins* at random. The summary says "if each cell independently skips some of its *spikes* (even 70% of them) the ratios are exactly unchanged". Those are different when a time bin can hold more than one spike: a bin with five spikes almost never disappears, a bin with one spike disappears 70% of the time, and bins with few spikes sit at the edges of fields, which is exactly where overlaps are. So losing spikes makes overlaps look thinner, the failure mode the note warns about. With realistic head-direction tuning and bins that hold several spikes at the field centre, losing 70% of spikes lowered the overlap ratio of neighbouring cells by up to a third, and in one example of five cells it erased the loop that losing 70% of bins kept. With short bins (rarely more than one spike) the effect is about 1% or less.

**Two more conditions should be said out loud.** (1) Dropout must be steady over the session: if one cell fades in the first half and another in the second (drift, bleaching), the ratios move by about 25% in our example. (2) T1 assumes the animal visits a full-dimensional patch of the space; grid cells recorded on a linear track see only a line through their torus, and then the theorem is about that line, not the torus.

**What it means for the project.** T1 and P3 can now be cited as proof-reviewed, with the wording fixes in §4. For the tool: when the report recovers loops from head-direction or grid data, it should (a) use short bins or say how often a bin holds two or more spikes, (b) check that firing rates are steady over the session, and (c) keep reporting results across thresholds, because the threshold range that works depends on tuning width (R4).

---

## 1. Verdict per claim

| Claim | Verdict | Notes |
|---|---|---|
| P3 (independent dropout leaves every ν and lift unchanged) | **confirmed** | Proof exact. Scope: dropout of *bins* ($X_i=Y_iZ_i$). Spike-level dropout is not of this form (§3, R1–R2). |
| P3′ ($(\varepsilon,\delta)\equiv(\varepsilon/(1-\delta),0)$) | **confirmed** | Needs $\varepsilon_i\le1-\delta_i$, stated. |
| P3 Remark 3 (E2's conditions are dropout-invariant) | **confirmed** | Both sides of (ii) scale by $\prod(1-\delta_i)^{-1}$ under the substitution; $\varepsilon_i/p_i$ unchanged. |
| L1 (arcs ≤ ½ circle) | **confirmed** | |
| L2 (torus, convex sets of diameter < ½) | **confirmed** | Stated for the square torus $\mathbb R^2/\mathbb Z^2$; see §2 (hexagonal lattices). |
| L3 (caps < 90°) | **confirmed** | |
| N (code complex = nerve of visited fields) | **confirmed** | Uses the existence of a visited region $V$ (§2). |
| W (window lemma, iff) | **confirmed** | Both directions checked, including that the failing set in (⇒) must be ρ itself. |
| T1 | **confirmed** | Every step checked; depends on E1, E2 (W8.1, reviewed here as used) and the nerve theorem (cited, hypotheses checked). Scope remarks in §2. |
| Corollary table (circle $m\ge3$, torus and sphere $m\ge4$) | **confirmed** | Follows from step 5 ($k\le m-2$). |
| W8.1 = E1, E2 (dependencies of T1) | **confirmed with fixes** | E1 confirmed. E2(c) also needs $\mu(U_i)>0$ for every $i$ (the loop note's §4 already says so); E2 holds under M1's inequality form, not only bit-flip noise. |
| C1 (9-disc torus, Betti (1,10,0) at $r=0.3$) | computational, **reproduced** | All numbers in §6 reproduced exactly (run of 4 Dec 2026, 37 s). |
| Nerve theorem | cited, **hypotheses checked** | Hatcher, *Algebraic Topology*, Cor. 4G.3, as quoted in Tancer (2011), *Intersection patterns of convex sets via simplicial complexes, a survey*, Thm 5.1: a cover of a paracompact space $X$ by open sets, union $=X$, every nonempty finite intersection contractible ⇒ nerve ≃ $X$. In T1: $X=R$ (open in a metrizable space, so paracompact), sets $U_i^V$ open in $R$, union $R$, (G). Hatcher itself not re-read. |

No gap was found in any proof. The skill's separate `nc-prover-auditor` subagent was not dispatched: this session is itself the independent reviewer assigned for this review and saw only the note.

## 2. Hidden assumptions and scope (not gaps)

1. **Existence of the visited region.** §1 needs an open $V$ with $\mu(X\setminus V)=0$ and $\mu(G)>0$ for every nonempty open $G\subseteq V$. No such $V$ exists when occupancy lives on a lower-dimensional set (grid-cell phases visited along a linear track, a 2-D arena inside a 3-D stimulus space). T1 then applies with $X$ replaced by the support $S$ of $\mu$ (for separable metrizable $X$, $\mu(X\setminus S)=0$ and every relatively open subset of $S$ has positive measure, so $V=S$ works), but (G) must then hold for the traces $U_i\cap S$, which for grid fields on a line are several intervals: (G) fails, as the note's item (d) says for multi-field cells. $V$ is also not unique (uniform occupancy on the circle admits $V=S^1\setminus\{p\}$, for which (G) fails); the conclusion does not depend on the choice whenever (G) holds, since both sides equal $H_*(\Delta)$.
2. **Square versus hexagonal torus.** Grid-cell phase tori are $\mathbb R^2/\Lambda$ with $\Lambda$ hexagonal. L2's proof uses only that nonzero lattice vectors have length ≥ 1, so it holds for any lattice with shortest vector $\lambda$ when the convex sets have diameter $<\lambda/2$. The corollary table's "grid phases" row should say so.
3. **Conditional independence given the stimulus (M1).** T1 inherits M1: given $x$, cells fire independently. A shared gain (running speed, theta phase, brain state) acts like the shared dropout of Remark 1 and raises every ν. "What T1 does not say" (b) names i.i.d. bins but not this.
4. **Graded tuning.** With smooth tuning curves no sharp field has $s_i\ge1-\delta_i$ inside and $s_i\le\varepsilon_i$ outside except with $1-\delta_i\approx\varepsilon_i$, so conditions (i)–(ii) are nearly vacuous. T1 itself still applies: take $U_i=\{s_i>c\}$ for any level $c$ (open for continuous $s_i$), $1-\delta_i=\varepsilon_i=c$, and the conclusion holds whenever (G) and the window (W) hold for that nerve. In R4 (8 von Mises cells) the ring is recovered for $r\ge0.5$ at $\kappa=2$ and for $r\ge0.3$ at $\kappa=4,8$; at $r\le0.2$ far pairs fill the loop. The working threshold range depends on tuning width, which supports reporting across $r$.
5. **Implementation parameters.** `estimate_complex` matches E1's description (vertices = cells ever active; Apriori candidates; tests as stated). T1 assumes `min_rate=0` (the default); `undetermined_as_face` does not matter in the limit.

## 3. P3 and spike-level dropout (R1–R3)

P3's model deletes cell $i$'s active bin with probability $\delta_i$, independently of everything. If instead each *spike* is deleted independently and a bin counts as active when at least one spike is kept, then given $x$ the bin's survival probability is $1-\mathbb E[\delta^{N}\mid x]$, which depends on the count $N$ and so on $x$: this is the stimulus-dependent dropout that P3 excludes (Remark 1). The binarized code is still an M1 code, so T1 still applies, but with new $s_i$ and a possibly different window.

- **R1** (8 cells, von Mises $\kappa=4$, Poisson counts, 70% of spikes dropped): the next-nearest pair's ν changes by −1.1% at a peak of 0.05 spikes per bin, −9.3% at 0.5, −25.0% at 2 and −32.1% at 5 (0.819 → 0.557); bin-level dropout leaves it at 0.819. Step fields with a constant in-field rate and no out-of-field spikes are unchanged (the keep ratio is constant on the support).
- **R2** (counterexample to the summary's wording: 5 cells, $\kappa=8$, peak 4 spikes per bin, $r=0.5$, $m=3$): ν₀₁ falls from 0.671 to 0.385 and $\Delta_r$ goes from Betti (1, 1) to (5, 0); 70% bin-level dropout keeps (1, 1).
- **R3** (nonstationary dropout, 8 arcs of length 0.3): if cell 0 keeps (0.9, 0.3) of its bins in the two halves of a session and cell 1 keeps (0.3, 0.9), the lift drops from 1.944 to 1.458; if both keep (0.9, 0.3) it rises to 2.431. The factor is $\mathbb E[Z_iZ_j]/(\mathbb E Z_i\,\mathbb E Z_j)$ over the pooled session.

So the strongest statement that survives is P3 as stated (bin-level, stationary, independent deletion), plus the approximate version for spike-level deletion when bins rarely hold more than one spike or fields have flat in-field rates.

## 4. Fixes requested from the note's owner (wording only)

1. Plain-language Answer 2 and Remark 2: "skips some of its spikes" / "keeps 30% of its in-field spikes" → active *bins*; add one sentence that spike-level dropout with several spikes per bin is stimulus-dependent and can thin overlaps (R1–R2), and that dropout must be stationary over the session (R3).
2. T1 setting: say that a visited region must exist, and what to do when occupancy is lower-dimensional (§2.1).
3. Corollary table, torus row: lattice version of L2 (§2.2).
4. "What T1 does not say": add conditional independence given the stimulus (§2.3).
5. Check script: K6 asserts only Betti numbers although T1 claims $\hat\Delta_T=\Delta^{\le m}$; the equality count is printed (all runs equal) but not asserted. K7 prints but does not assert worked example 2's $\nu_{12}=0.510$, $\nu_{123}=0.083$. The docstring says "about two minutes"; the run took 37 s.

## 5. The check script can fail (R5)

`loop_recovery_checks.py` re-run at `a40391e`: ALL PASS, every number in the note reproduced. Mutation test (`--mutations`), each removing a hypothesis or breaking a step:

| Mutation | FAIL lines |
|---|---|
| K3: one keep variable shared by all cells | 1 (max relative change 1.0) |
| K4: reduction with $\varepsilon'=\varepsilon$ | 1 |
| K1a: arcs up to 0.9 of the circle | 1 (757 of 6335 intersections disconnected) |
| K1b: torus discs up to radius 0.45 | 1 (104 of 420) |
| K1c: caps up to 140° | 1 (224 of 917) |
| K2a: ring arcs of length 0.7 (not a good cover) | 6 |
| K6: `max_size=2` | 5 |
| K6: $T=300$ bins | 4 |
| K6: independence baseline κ instead of ν | 0 |

The last row is not a hypothesis of T1: on these examples (small ε, sets of at most 4 cells) the two baselines give the same complexes, so K6 does not separate them (Remark E3 needs larger sets or more false positives). K1a–b test connectedness, not contractibility; that suffices on the circle and is a weaker proxy on the torus, where L2's proof is complete anyway.

## 6. Not done

- Hatcher's Cor. 4G.3 was checked through a survey that quotes it, not from the book.
- No finite-sample statement was reviewed (the note makes none beyond exponential decay).
- The sample-size heuristic of Remark 2 is labelled heuristic in the note and was not reviewed.
