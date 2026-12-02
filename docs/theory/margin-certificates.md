# Margins and certified convexity obstructions (OP4)

*Research notes, 1 December 2026, workstream W4. Notation and the observation model M1 are those of [`statistical-canonical-form.md`](statistical-canonical-form.md) (Section 0); "Theorem 4", "Proposition 7" etc. refer to that note. Code: `neurocodes.convexity`. Numerical checks: [`margin_checks.py`](margin_checks.py) (run `python docs/theory/margin_checks.py`, about 20 seconds; run in CI by `tests/test_theory_checks.py`).*

Status labels as in the theory notes: *Proved here*, *Known*, *Checked numerically*, *Conjecture*.

## Summary

| # | Result | Status | What it means for the software |
|---|---|---|---|
| A | The margin γ (smallest atom probability) has **no** nontrivial confidence lower bound: any valid lower bound is 0 with probability ≥ 1 − α whenever the code is not the full code | Proved here | OP4 as stated cannot be solved. A certificate must carry an explicit proviso "unless the true code has an atom ≤ m̄", and the data can only make m̄ small. |
| B | Chernoff (KL) confidence bounds for a probability are valid for independent bins and, after splitting into b interleaved subsequences, for (b − 1)-dependent bins | Proved here | `binomial_upper`/`binomial_lower`, with `block=b` for activity in episodes of about b bins. |
| C | Under bit-flip noise with known upper bounds on the noise rates, the probability of each region that matters for an obstruction is bounded above and below by observable frequencies; (e) is a sharper lower bound that charges each neighbouring region only its own flip rate | Proved here | The noise-corrected bounds in `certify_obstruction`. (e) added in round 2: it refutes Proposition 7's obstruction under 5% dropout, which (d) could not. |
| D | Certificate (for an obstruction chosen on independent bins, Section 4.1): with probability ≥ 1 − α, if the true code's margin exceeds m̄ and the star's facets have positive lower bounds, then the true code has the same link at σ and lacks σ, so it has a local obstruction and is not convex | Proved here | Verdict `"certified"` (with the proviso), `"refuted"`, or `"inconclusive"`. |
| E | Refutation: a positive lower bound for the word's local region shows that either the word is a true codeword or the true complex has a larger star | Proved here | Verdict `"refuted"`: Proposition 7's spurious obstruction is caught. |
| F | Noise-rate bounds estimated from bins known to lie inside (outside) each field can replace assumed ones; the certificate then holds at level α + α_rates | Proved here | `noise_rate_bounds` (round 3; uses W2's reference bins). |
| G | Power: P(m̄ ≥ m₀) is bounded explicitly in T; certification at resolution m₀ is eventually possible iff every pattern behind m̄ has probability below m₀ times its noise factor (a **noise floor**) | Proved here | `certification_failure_bound`, `required_bins`; `resolution_mass`, `resolution_length` choose m₀ (round 3). |
| H | Family-wise control over all obstructions of one report by splitting α | Proved here | `convexity_report(familywise=True)`, the default (round 3). |
| — | Coverage of the bounds, the role of `block`, the behaviour on Proposition 7's example and on a genuinely non-convex code, the holdout split, estimated rates, power and many obstructions | Checked numerically | Checks M1–M8. |

**The answer to OP4 in one paragraph.** A lower confidence bound for γ is impossible (Proposition A): a code with one extra atom of probability η is statistically indistinguishable from the original when η ≪ 1/T, and its margin is at most η. What *is* possible, and what the software reports, is a relative certificate. For each local obstruction σ of the denoised code it computes m̄_σ, a number such that, with probability ≥ 1 − α, the obstruction is a real obstruction of the true code unless the true code has an atom of probability at most m̄_σ (Theorem D). It also computes γ_L, a lower confidence bound on the regions that the data positively show around σ, so m̄_σ can be compared with the atoms that are actually there; and it reports the κ̂ of every relation that removed σ, flagging those near the acceptance threshold. Whether "no atom smaller than m̄" is a reasonable assumption is a question about the stimulus, not the data. On a linear track of length ℓ with roughly uniform occupancy, an atom of probability m covers about m·ℓ of track, so m̄ = 0.005 on a 2 m track means "real unless there is a gap smaller than 1 cm", which is below any meaningful spatial resolution.

## 1. Setting

The **atom vector** of fields $(U_i)$ under occupancy $\mu$ is $p=(\mu(A_w))_{w\subseteq[n]}$, a probability vector on $2^{[n]}$; the code is $\mathcal C(p)=\{w:p_w>0\}$ and the **margin** is
$$\gamma(p)=\min_{w\in\mathcal C(p)}p_w .$$
(Theorem 4's $\gamma_D$ is a ratio version; Theorem 4 notes $\gamma_D\ge\gamma$.) Under M1 with bit-flip noise, $s_i(x)$ depends on $x$ only through whether $x\in U_i$, so the law of an observed word is $Kp=\sum_w p_w K(\cdot\mid w)$, where $K(\cdot\mid w)$ flips each bit independently ($i\in w$ drops out with probability $\delta_i$, $j\notin w$ fires with probability $\varepsilon_j$). Every probability vector $p$ arises from some fields: take $X=2^{[n]}$, $\mu=p$, $U_i=\{w:i\in w\}$.

For a set of neurons $V$ and $w\subseteq V$, the **local region** and its probability are
$$R_V(w)=U_w\setminus\bigcup_{j\in V\setminus w}U_j,\qquad \mu_V(w)=\mu(R_V(w))=\sum_{v:\,v\cap V=w}p_v .$$
In particular $\mu(A_w)\le\mu_V(w)$ for $w\subseteq V$.

## 2. No lower confidence bound for the margin

**Proposition A (Proved here).** Assume M1 with bit-flip noise at any fixed rates (zero included) and $T$ i.i.d. bins. Let $L=L(W_1,\dots,W_T)\ge0$ be a lower confidence bound for the margin at level $1-\alpha$, i.e. $\Pr_p(L\le\gamma(p))\ge1-\alpha$ for every probability vector $p$ on $2^{[n]}$. Then for every $p$ with $\mathcal C(p)\ne2^{[n]}$,
$$\Pr_p(L>0)\le\alpha .$$

*Proof.* Pick $v\notin\mathcal C(p)$ and, for $0<\eta<1$, let $p^\eta=(1-\eta)p+\eta e_v$. Then $\mathcal C(p^\eta)=\mathcal C(p)\cup\{v\}$ and $\gamma(p^\eta)\le p^\eta_v=\eta$. The one-bin laws satisfy $Kp^\eta-Kp=\eta(Ke_v-Kp)$, so their total-variation distance is at most $\eta$, and for $T$ i.i.d. bins it is at most $T\eta$. Hence
$$\Pr_p(L\le\eta)\ \ge\ \Pr_{p^\eta}(L\le\eta)-T\eta\ \ge\ \Pr_{p^\eta}(L\le\gamma(p^\eta))-T\eta\ \ge\ 1-\alpha-T\eta .$$
The events $\{L\le\eta\}$ decrease to $\{L\le0\}$ as $\eta\downarrow0$, so by continuity of probability $\Pr_p(L\le0)\ge1-\alpha$. $\square$

*Remarks.* (1) The hypothesis $\mathcal C(p)\neq2^{[n]}$ is exactly "the code has at least one relation", the only case of interest. (2) The construction keeps the old atoms and adds a new one; if fields are required to be convex the added atom must be realisable, which is not addressed here, but the model M1 used by the software does not assume convexity. (3) The same argument shows that Theorem 4's $\gamma_D$ with $D=n$ has no lower confidence bound either (the full pseudo-monomial of $v$ becomes a non-relation with $\kappa^0=\eta/\pi\to0$); this remark is not checked further. (4) The impossibility is the statistical shadow of Proposition 6: adding words can only remove obstructions, and a word of tiny probability is invisible.

## 3. Confidence bounds

Write $\mathrm{kl}(a,b)=a\ln\frac ab+(1-a)\ln\frac{1-a}{1-b}$.

**Lemma B (Proved here).** Let $Y_1,\dots,Y_T\in\{0,1\}$ be stationary with mean $q$ and $(b-1)$-dependent ($b\ge1$; $b=1$ is independence), $\hat q=\frac1T\sum Y_t$, $T'=\lfloor T/b\rfloor\ge1$, $c=\ln(b/\alpha)/T'$. Let $U$ be the supremum of $\{u\in[\hat q,1]:\mathrm{kl}(\hat q,u)\le c\}$. Then $\Pr(q>U)\le\alpha$. The mirror bound $1-U$ computed from $1-\hat q$ is a lower bound with the same guarantee.

*Proof.* If $q>U$ then $\hat q<q$ and $\mathrm{kl}(\hat q,q)>c$. On $[0,q]$ the map $a\mapsto\mathrm{kl}(a,q)$ decreases from $-\ln(1-q)$ to 0; if $c\ge-\ln(1-q)$ the event is empty. Otherwise let $u^*<q$ solve $\mathrm{kl}(u^*,q)=c$; the event implies $\hat q<u^*$. Split the indices into the $b$ residue classes mod $b$; within a class indices differ by at least $b$, so its variables are independent Bernoulli($q$), and each class has $T_c\ge T'$ elements. As $\hat q$ is a weighted average of the class means, $\hat q<u^*$ forces some class mean below $u^*$. The Chernoff bound for a binomial lower tail gives probability at most $e^{-T_c\,\mathrm{kl}(u^*,q)}\le e^{-T'c}=\alpha/b$ for each class; a union bound over $b$ classes gives $\alpha$. $\square$

The code computes $U$ by bisection and returns the upper end of the final bracket, which can only enlarge $U$. Because $\mathrm{kl}(0,u)=-\ln(1-u)\ge u$, a count of zero gives $U\le c=\ln(b/\alpha)/\lfloor T/b\rfloor$.

**Proposition C (Proved here).** Assume M1 with bit-flip noise, $\varepsilon_i\le\bar\varepsilon_i<1$ and $\delta_i\le\bar\delta_i<1$. Let $V\subseteq[n]$, $w\subseteq V$, $\rho\subseteq[n]$, and $O$ a set disjoint from $w$. With $P_V(w)=\Pr(W\cap V=w)$, $Q(\rho)=\Pr(\rho\subseteq W)$ and $Q(w;O)=\Pr(w\subseteq W,\ W\cap O\neq\emptyset)$:

- (a) $\mu_V(w)\le P_V(w)\big/\big(\prod_{i\in w}(1-\bar\delta_i)\prod_{j\in V\setminus w}(1-\bar\varepsilon_j)\big)$;
- (b) $\mu(U_\rho)\le Q(\rho)\big/\prod_{i\in\rho}(1-\bar\delta_i)$;
- (c) $\mu\big(U_w\cap\bigcup_{k\in O}U_k\big)\le Q(w;O)\big/\big(\prod_{i\in w}(1-\bar\delta_i)\cdot\min_{k\in O}(1-\bar\delta_k)\big)$;
- (d) $\mu_V(w)\ge\big(P_V(w)-\eta_w\big)/(1-\eta_w)$, where $\eta_w=\max\big(\{\bar\varepsilon_i:i\in w\}\cup\{\bar\delta_j:j\in V\setminus w\}\big)$ (and $\eta_w=0$ if both sets are empty).

*Proof.* $P_V(w)=\int g\,d\mu$ with $g(x)=\prod_{i\in w}s_i(x)\prod_{j\in V\setminus w}(1-s_j(x))$. (a) On $R_V(w)$, $s_i=1-\delta_i$ for $i\in w$ and $1-s_j=1-\varepsilon_j$ for $j\in V\setminus w$, so $g\ge\prod(1-\bar\delta_i)\prod(1-\bar\varepsilon_j)$ there; integrate over $R_V(w)$ only. (b) The same with $Q(\rho)=\int\prod_{i\in\rho}s_i\,d\mu\ge\int_{U_\rho}$. (c) Given $x$, the probability is $\prod_{i\in w}s_i(x)\big(1-\prod_{k\in O}(1-s_k(x))\big)$. If $x\in U_w\cap U_k$ for some $k\in O$, the second factor is at least $s_k(x)=1-\delta_k$. (d) On $R_V(w)$, $g\le1$. Off $R_V(w)$, either some $i\in w$ has $x\notin U_i$, so $s_i(x)=\varepsilon_i\le\eta_w$, or some $j\in V\setminus w$ has $x\in U_j$, so $1-s_j(x)=\delta_j\le\eta_w$; all other factors are at most 1, so $g\le\eta_w$. Hence $P_V(w)\le\mu_V(w)+\eta_w(1-\mu_V(w))$; rearrange. $\square$

Bound (d) is crude: it charges the worst flip rate to all the mass outside $R_V(w)$. The following refinement charges each region its own rate. For $i\in V$ let $r_i(w)=\bar\varepsilon_i$ if $i\in w$ and $r_i(w)=\bar\delta_i$ if $i\notin w$ (the rate of the one flip that turns the local word $w\triangle\{i\}$ into $w$), and let $\eta^{(2)}_w$ be the product of the two largest $r_i(w)$ (0 if $|V|<2$).

- (e) If $u_i\ge\mu_V(w\triangle\{i\})$ for each $i\in V$, then $\mu_V(w)\ge P_V(w)-c^*$, where $c^*$ is the value of the fractional knapsack $\max\{\sum_iy_ir_i(w)+y_0\eta^{(2)}_w:\ 0\le y_i\le u_i,\ y_0\ge0,\ y_0+\sum_iy_i\le1\}$ (fill greedily in decreasing order of rate).

*Proof of (e).* Given $x\in R_V(v)$ the bits of $W\cap V$ are independent flips of $v$, so $P_V(w)=\sum_{v\subseteq V}\mu_V(v)K_V(w\mid v)$ with $K_V(w\mid v)=\prod_{i\in v\cap w}(1-\delta_i)\prod_{i\in v\setminus w}\delta_i\prod_{j\in w\setminus v}\varepsilon_j\prod_{j\in V\setminus(v\cup w)}(1-\varepsilon_j)$. Each factor is at most 1 and each flipped coordinate $i\in v\triangle w$ contributes a factor at most $r_i(w)$. So $K_V(w\mid w)\le1$, $K_V(w\mid w\triangle\{i\})\le r_i(w)$, and $K_V(w\mid v)\le\eta^{(2)}_w$ when $|v\triangle w|\ge2$. Hence $P_V(w)\le\mu_V(w)+\sum_iy_ir_i(w)+y_0\eta^{(2)}_w$ with $y_i=\mu_V(w\triangle\{i\})\le u_i$ and $y_0$ the remaining mass, and $y_0+\sum_iy_i\le1$. The right side is at most $\mu_V(w)+c^*$. $\square$

Each of $P_V(w)$, $Q(\rho)$ and $Q(w;O)$ is the mean of an indicator of the observed word, so Lemma B gives confidence bounds for it, and Proposition C turns them into bounds on regions. The software uses, for each lower bound, the larger of (d) and (e), with $u_i$ the upper bounds of (a) for the $|V|$ neighbouring local words; both are valid on the same event, so the maximum is too.

## 4. The certificate

Let $\mathcal C'$ be the denoised code (any code; in practice $V(\mathrm{SCF}_T)$), always taken to contain $\emptyset$, and $\Delta'=\Delta(\mathcal C')$. Let $\sigma\in\Delta'\setminus\mathcal C'$, $\sigma\ne\emptyset$. Let $F_1,\dots,F_m$ be the facets of $\Delta'$ containing $\sigma$, $V=\bigcup_kF_k$ (the vertices of the star), $\mathrm{Lk}'=\mathrm{Lk}_{\Delta'}(\sigma)$ (facets $F_k\setminus\sigma$, vertex set $V\setminus\sigma$), $N$ the set of minimal non-faces of $\mathrm{Lk}'$ on $V\setminus\sigma$ (each of size $\ge2$), and $O=[n]\setminus V$. With $k=2+|N|+m+[O\ne\emptyset]+|\mathcal N|$ confidence statements at level $\alpha/k$ each (Lemma B, then Proposition C), where $\mathcal N$ is the set of local words $w\triangle\{i\}$ ($w\in\{\sigma,F_1,\dots,F_m\}$, $i\in V$) whose upper bounds feed Proposition C(e), define

- $\bar\mu_\sigma$: upper bound on $\mu_V(\sigma)$ (C(a)); $\underline\mu_\sigma$: lower bound on $\mu_V(\sigma)$ (the larger of C(d) and C(e));
- $\bar\mu_\tau$ for $\tau\in N$: upper bound on $\mu(U_{\sigma\cup\tau})$ (C(b));
- $\bar\mu_O$: upper bound on $\mu(U_\sigma\cap\bigcup_{k\in O}U_k)$ (C(c)), if $O\ne\emptyset$;
- $\ell_k$: lower bound on $\mu_V(F_k)$ (the larger of C(d) and C(e)), and $\gamma_L=\min_k\ell_k$;
- $\bar m=\max\{\bar\mu_\sigma,\ \bar\mu_\tau\ (\tau\in N),\ \bar\mu_O\}$.

Let $G$ be the event that all $k$ statements hold; by the union bound $\Pr(G)\ge1-\alpha$ (for i.i.d. bins, or $(b-1)$-dependent stationary bins with `block=b`), **provided $\mathcal C'$ and $\sigma$ are fixed before the bins used for the bounds are seen** (Section 4.1).

**Theorem D (Proved here).** On $G$: if $\gamma_L>0$ and the true code $\mathcal C$ has margin $\gamma(\mathcal C)>\bar m$, then (i) $\sigma\notin\mathcal C$; (ii) $\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)=\mathrm{Lk}'$; (iii) if $\mathrm{Lk}'$ is not contractible, $\mathcal C\cup\{\emptyset\}$ has a local obstruction at $\sigma$ and $\mathcal C$ is not convex.

*Proof.* (i) $\mu(A_\sigma)\le\mu_V(\sigma)\le\bar\mu_\sigma\le\bar m<\gamma$, so $\mu(A_\sigma)$ is not the mass of a codeword: $\sigma\notin\mathcal C$.
(ii) "$\supseteq$": $\ell_k>0$ gives $\mu_V(F_k)>0$, and $R_V(F_k)$ is the union of the atoms $A_v$ with $v\cap V=F_k$, so some $v\in\mathcal C$ has $F_k\subseteq v$; thus $F_k\in\Delta(\mathcal C)$ and $F_k\setminus\sigma\in\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$, and links are closed under subsets. "$\subseteq$": let $\rho\in\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$, so $\rho\cap\sigma=\emptyset$ and $\sigma\cup\rho\subseteq v$ for some $v\in\mathcal C$, with $\mu(A_v)\ge\gamma$. If $\rho$ had a vertex $k\in O$, then $A_v\subseteq U_\sigma\cap U_k$, so $\mu(U_\sigma\cap\bigcup_OU_k)\ge\gamma>\bar m\ge\bar\mu_O$, a contradiction. So $\rho\subseteq V\setminus\sigma$. If $\rho\notin\mathrm{Lk}'$, it contains a minimal non-face $\tau\in N$, and $A_v\subseteq U_{\sigma\cup\tau}$ gives $\mu(U_{\sigma\cup\tau})\ge\gamma>\bar\mu_\tau$, a contradiction. So $\rho\in\mathrm{Lk}'$.
(iii) By (i) and (ii), $\sigma\in\Delta(\mathcal C)\setminus\mathcal C$ with non-contractible link. By Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu and Youngs (SIAGA 2017, arXiv:1508.00150v4, Theorem 1.3 with Lemma 1.2; *Known*, as used in the theory notes, Section 4), such a code has a local obstruction and is not convex. $\square$

**Proposition E (Proved here: refutation).** On $G$, if $\underline\mu_\sigma>0$, then either $\sigma\in\mathcal C$, or $\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$ has a vertex outside $V$. Either way the obstruction found at $\sigma$ in $\mathcal C'$ is not an obstruction of $\mathcal C$ with the same link.

*Proof.* $\mu_V(\sigma)>0$, so some $v\in\mathcal C$ has $v\cap V=\sigma$. If $v=\sigma$, then $\sigma\in\mathcal C$. Otherwise $v$ has a vertex $k\notin V$ and $\sigma\cup\{k\}\subseteq v$, so $k$ is a vertex of $\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$. $\square$

### 4.1 Selection: certify on held-out bins

*Found in the round-2 re-check.* The union bound gives $\Pr(G)\ge1-\alpha$ for a **fixed** list of events. In the pipeline the list is not fixed: $\mathcal C'$, $\sigma$, $V$ and the $F_k$ are all chosen from the same bins, by a procedure that deletes $\sigma$ precisely because it was rare in those bins. Conditioning on that choice biases $\hat P_V(\sigma)$ downwards, so the bound $\bar\mu_\sigma$ computed on the same bins can be too small, and Theorem D's "probability ≥ 1 − α" is not justified. (Check M1 fixes the events in advance, so it does not test this.)

The fix is sample splitting. If $\mathcal C'$ and $\sigma$ are functions of bins $W_1,\dots,W_{T_1}$ and the bounds are computed from bins $W_{T_1+g+1},\dots,W_T$ that are independent of them, then conditionally on the first part the event list is fixed and Lemma B applies to the second part, so Theorem D holds as stated. Under M1 any split is independent; for $(b-1)$-dependent bins a gap $g\ge b-1$ makes the two parts independent. The software provides `split_bins(B, fraction, gap)` and `convexity_report(..., holdout=...)`; without a holdout the certificate's numbers are descriptive rather than guaranteed. Check M5 runs the split on 400,000 bins and recovers the verdicts of M3 and M4. Splitting costs data: with half the bins, $\bar m$ roughly doubles when the obstruction word is never seen.

*Remark.* Several obstructions certified on the same holdout each hold with probability ≥ 1 − α; Section 4.3 controls them together.

**Verdicts in the software.** `"refuted"` when $\underline\mu_\sigma>0$ (Proposition E). Otherwise `"certified"` when $\gamma_L>0$ and $\bar m<\gamma_L$, and `"inconclusive"` otherwise. For an obstruction whose link is `"undetermined"` (not shown contractible or non-contractible), Theorem D gives only (i) and (ii); conclusion (iii) needs the link to be non-contractible, so the report shows the link status beside the verdict. Theorem D needs only $\gamma_L>0$ and the proviso $\gamma(\mathcal C)>\bar m$; the extra requirement $\bar m<\gamma_L$ is a heuristic, not a theorem. It asks that the hypothetical missing atom be smaller than every region the data actually show in the star, so that the proviso is not obviously false. By Proposition A no data can do better than state the proviso; the user should compare $\bar m$ with the smallest region they consider physically meaningful.

**Relations and κ̂.** Each certificate lists the SCF relations $f$ with $f(\sigma)=1$ (the ones that deleted $\sigma$), with $\hat\kappa_f=O_f/\hat E_f$, and flags a relation as *fragile* when $\hat\kappa_f>r/2$ ($r$ = `max_ratio`, the same factor-of-2 rule planned for W1). Proposition 7 is the reason: a small atom at $\sigma$ makes $\kappa^0_f$ small but positive ($\kappa^0_f\ge\mu(A_\sigma)/\pi^0_f$), so a spurious obstruction comes from a relation accepted with a κ̂ that is not near zero. In checks M3–M5 the relation behind each spurious obstruction is flagged fragile, while the one behind the real obstruction has $\hat\kappa=0$.

**Sample size.** If every count behind $\bar m$ is zero (the clean case), Lemma B gives $\bar m\le\ln(bk/\alpha)\big/\big(\lfloor T/b\rfloor\,\kappa_{\min}\big)$ with $\kappa_{\min}$ the smallest noise factor in Proposition C(a)–(c). So certifying at resolution $m_0$ needs about $T\gtrsim b\ln(bk/\alpha)/(m_0\kappa_{\min})$ bins: for $b=10$, $k=6$, $\alpha=0.05$, $\kappa_{\min}\approx0.8$ and $m_0=0.005$, about 18,000 bins (15 minutes of 50 ms bins).

### 4.2 Estimated noise rates (round 3)

Proposition C needs upper bounds $\bar\varepsilon_i,\bar\delta_i$ on the noise rates. W2 estimates dropout from *reference bins*, bins known to lie in a cell's field; the same idea gives false-positive rates from bins known to lie outside it.

**Proposition F (Proved here).** Assume M1 with bit-flip noise. For each cell $j$ let $\mathcal R_j$ and $\mathcal O_j$ be sets of bins chosen as functions of the stimuli $(x_t)$ only, with $x_t\in U_j$ for $t\in\mathcal R_j$ and $x_t\notin U_j$ for $t\in\mathcal O_j$. Let $\bar\delta_j$ be the Lemma B upper bound (level $\alpha_r/J$) for the share of $\mathcal R_j$ in which $j$ is off, and $\bar\varepsilon_j$ the same for the share of $\mathcal O_j$ in which $j$ is on, where $J$ is the number of such bounds computed. Then $\Pr(\delta_j\le\bar\delta_j\text{ and }\varepsilon_j\le\bar\varepsilon_j\text{ for all }j)\ge1-\alpha_r$, and the conclusions of Theorem D and Proposition E, computed with these bounds, hold with probability at least $1-\alpha-\alpha_r$.

*Proof.* Conditionally on the stimuli, the bits $\mathbf 1[j\notin W_t]$, $t\in\mathcal R_j$, are independent Bernoulli($\delta_j$) under M1 (the noise is independent across bins and depends on $x_t$ only through $\mathbf 1[x_t\in U_j]$). Lemma B, applied conditionally and then averaged, gives $\Pr(\delta_j>\bar\delta_j)\le\alpha_r/J$; the same for $\varepsilon_j$; a union bound over the $J$ bounds gives the first claim. Proposition C needs only $\varepsilon_i\le\bar\varepsilon_i$ and $\delta_i\le\bar\delta_i$, which hold on that event, and Theorem D and Proposition E are deterministic consequences of Proposition C's conclusions and the event $G$. A union bound over the two events finishes the proof. The rate bins may overlap the certificate bins; the union bound does not need independence. $\square$

*Caveats.* (1) The bins must be selected from the stimulus, not from the activity being tested. W2's `activity_reference` marks fields from the same activity, so it makes the bounds approximate; marking fields on the selection half of a split and using the holdout's bins inside those fields keeps the selection independent of the holdout's activity, but then the fields are themselves estimates and $x_t\in U_j$ holds only approximately. (2) Proposition F covers M1. Under W2's lap-level (shared) dropout, the off-bits of one lap are dependent; then `block` must be at least the number of reference bins in one lap. (3) Bounds on rates enter Proposition C(a)–(c) through factors $1-\bar\delta$, so a 10% overestimate of a small rate costs little; they enter C(d)–(e) linearly, so refutation is more sensitive to them.

### 4.3 Many obstructions

**Proposition H (Proved here).** Suppose the obstructions $\sigma_1,\dots,\sigma_J$ are chosen on a selection part of the data and each certificate is computed on an independent holdout (Section 4.1) at level $\alpha/J$. Then with probability at least $1-\alpha$ the conclusions of Theorem D and Proposition E hold for all $J$ certificates at once.

*Proof.* Conditionally on the selection part, $J$ and the event lists are fixed, each $G_j$ fails with probability at most $\alpha/J$, and a union bound gives the claim; average over the selection part. $\square$

**Family-wise, not false-discovery, control.** The question an obstruction answers is "is this code non-convex?", and one wrongly certified obstruction already gives the wrong answer, so the relevant error is family-wise. Obstructions also come in nested families from one cause (check M8: two independent copies of a non-convex code give five obstructions, $\{0,3\}$ and four faces above it), so they are strongly dependent and few, and Bonferroni loses little. `convexity_report` does this by default (`familywise=True`).

## 5. Resolution and power (round 3)

Theorem D's proviso is "no atom of probability $\le\bar m$". To use it, the user fixes a **resolution** $m_0$ (the smallest atom probability they consider meaningful) and asks whether $\bar m<m_0$. Two questions follow: how to choose $m_0$, and how much data makes $\bar m<m_0$ likely.

**Choosing $m_0$ (a modelling choice, not a theorem).** For a one-dimensional stimulus, `resolution_mass(positions, ℓ)` is the smallest occupancy probability of an interval of length $\ell$, and `resolution_length(positions, bin, smoothing)` proposes $\ell=\text{median speed}\times\max(\text{bin},2\times\text{smoothing width})$: activity is binned and smoothed, so a region crossed faster than that cannot produce its own codeword reliably, and an atom that small is below what the pipeline can see. For example, 0.25 m/s with 0.2 s smoothing gives $\ell\approx10$ cm, and on a 2 m track with uniform occupancy $m_0\approx0.05$.

**Proposition G (Proved here: power and the noise floor).** Let the patterns behind $\bar m$ (the word among its star, each $\sigma\cup\tau$ all on, the word with an outside cell on) have true probabilities $q_i$ and noise factors $\kappa_i$ (the denominators in Proposition C(a)–(c)), with bins stationary and $(b-1)$-dependent and each bound at level $\alpha/k$. Let $T'=\lfloor T/b\rfloor$, $c=\ln(bk/\alpha)/T'$ and $u_i=m_0\kappa_i$.

- (a) If for every $i$, $u_i<1$, $\mathrm{kl}(0,u_i)>c$, and the root $v_i<u_i$ of $\mathrm{kl}(v_i,u_i)=c$ satisfies $v_i>q_i$, then
$$\Pr(\bar m\ge m_0)\le\sum_{i:\,q_i>0}b\,e^{-T'\,\mathrm{kl}(v_i,q_i)} .$$
- (b) As $T\to\infty$: if $q_i<m_0\kappa_i$ for all $i$, then $\Pr(\bar m\ge m_0)\to0$; if $q_i>m_0\kappa_i$ for some $i$, then $\Pr(\bar m\ge m_0)\to1$. So the **noise floor** $\bar m_\infty=\max_iq_i/\kappa_i$ is the finest resolution at which the obstruction can ever be certified.

*Proof.* (a) $\bar m\ge m_0$ implies $U(\hat q_i)\ge u_i$ for some $i$, where $U$ is the Lemma B upper bound. If $\hat q_i\ge u_i$ then $\hat q_i\ge v_i$. Otherwise $\hat q_i<u_i\le U(\hat q_i)$ forces $\mathrm{kl}(\hat q_i,u_i)\le c=\mathrm{kl}(v_i,u_i)$, and since $\mathrm{kl}(\cdot,u_i)$ decreases on $[0,u_i]$, $\hat q_i\ge v_i$. If $q_i=0$ the pattern never occurs and $\hat q_i=0<v_i$. If $q_i>0$, split into residue classes as in Lemma B: $\hat q_i\ge v_i$ forces some class mean $\ge v_i>q_i$, each with probability at most $e^{-T'\mathrm{kl}(v_i,q_i)}$ by the Chernoff upper tail; sum over $b$ classes and over $i$. (b) As $T\to\infty$, $c\to0$ and $v_i\to u_i$, so the hypotheses of (a) hold eventually when $q_i<u_i$ and the bound tends to 0. If $q_i>u_i$, then $\bar m\ge U(\hat q_i)/\kappa_i\ge\hat q_i/\kappa_i$ and $\hat q_i\to q_i$ in probability (the class means converge by the weak law), so $\bar m>m_0$ with probability tending to 1. $\square$

In a genuinely non-convex code, $q_{\text{word}}$ is pure contamination (dropout from the neighbouring words, false positives from the empty word), so the noise floor is roughly $\delta\cdot\mu(\text{neighbours})$: noise, not data, limits how fine a certificate can be. `certification_failure_bound` evaluates (a) and `required_bins` searches for the smallest $T$ with failure probability $\le\beta$; check M7 compares them with simulation. In the clean case ($q_i=0$) (a) reduces to the sample-size remark above.

## 6. Implementation notes

- `denoised_code(relations, n)` enumerates $V(\mathrm{SCF})$ by depth-first search over the complex cut out by the Type-1 relations, then removes words violating the others. When few relations were certified the variety is huge (every pair without a certified relation is allowed to co-fire); pass `observed=raw` to keep only observed words, or restrict to fewer neurons. The observed-only code is a subset of the variety, so by Proposition 6 it can have extra obstructions, which the certificate then tests like any other.
- `local_obstructions(words)` checks only intersections of facets (every other face has a cone as link; Curto et al. 2017). A link is declared contractible if it is a cone or collapses greedily to a point, and non-contractible if a reduced GF(2) Betti number is nonzero. Links that are GF(2)-acyclic but not shown collapsible are reported as `"undetermined"` (none seen in testing). Tested on textbook examples, on 20 random interval codes and 20 random 2-D box codes (all convex, all obstruction-free), and on spheres.
- `certify_obstruction` and `convexity_report` implement Section 4 (`holdout=` for Section 4.1), with noise-rate bounds `false_positive`, `dropout` (scalars or per-cell) and `block`. The defaults (zero noise, `block=1`) are the noise-free, independent-bin reading. With real data use the episode length for `block` (W1's `autocorrelation_times` gives it per cell) and rate bounds from `noise_rate_bounds` (Section 4.2). With the noise bounds set to zero, dropout-generated occurrences of the word look like a real atom, so obstructions of genuinely non-convex codes get refuted (test `test_noise_bounds_make_certificate_conservative`).

## 7. Numerical checks (`margin_checks.py`)

Numbers from the round-2 run for M1–M5 (the extra bounds of C(e) make each bound use a smaller share of α, so they are slightly wider than in round 1), and from round 3 for M6–M8.

- **M1, coverage.** Proposition 7's code with $h=0.1$, $T=5000$, $\alpha=0.1$, 300 runs, events fixed in advance: all bounds of one certificate hold simultaneously in 300/300 runs, both without noise and with $\varepsilon=0.01,\delta=0.1$ (bounds supplied equal to the true rates).
- **M2, dependent bins.** Each stimulus held for 10 bins: the simultaneous failure rate is 0.57 with `block=1` and 0 with `block=10` (α = 0.1). This is the same calibration problem as Theorem 9, and `block` fixes it for the certificate.
- **M3, Proposition 7 and a real obstruction.** 200,000 noise-free bins. Proposition 7's code: the denoised code drops $\{0\}$, and the certificate refutes the obstruction (the word was seen in 3.3% of bins, lower bound 0.032); the removing relation $U_0\subseteq U_1\cup U_2$ has κ̂ = 0.21 and is flagged fragile. A genuinely non-convex code ($U_0=(0,1)\cup(2,3)$ covered by disjoint $U_1=(-\frac12,1)$, $U_2=(2,\frac72)$): certified with $\bar m=2.7\times10^{-5}$ and $\gamma_L=0.20$; the removing relation has κ̂ = 0.
- **M4, refutation under dropout.** Proposition 7's code with $h=0.05$ (gap atom 0.0167) and noise $\varepsilon=0.005,\delta=0.05$. Bound C(d) alone cannot refute (it charges 5% dropout against a word seen in 3.2% of bins; this was the round-1 outcome, "certified" with $\bar m=0.035$, correct only through the proviso). With C(e) the lower bound is 0.011, below the true 0.0167, and the obstruction is refuted. The removing relation is flagged fragile (κ̂ = 0.21).
- **M5, holdout.** 400,000 bins split in half with a 100-bin gap; relations and obstructions from the first half, certificates from the second. The noisy $h=0.05$ code is refuted (lower bound 0.012) and the non-convex code is certified ($\bar m=2.7\times10^{-5}$ on 199,900 held-out bins).
- **M6, estimated rates.** Proposition 7's code with $h=0.05$, $\varepsilon=0.005$, $\delta=0.05$. Rate bounds from bins inside and outside the true fields (20,000 bins, α = 0.1) cover all six true rates in 99/100 runs. With 400,000 bins, a holdout split and rate bounds estimated on the holdout (dropout bounds 0.053–0.054, total level 0.05), the spurious obstruction is still refuted (lower bound 0.011 ≤ 0.0167).
- **M7, power.** The non-convex code with $\varepsilon=0.01$, $\delta=0.02$ and $m_0=0.03$: from the true pattern probabilities (0.0116 for the word, 0.0038 for the non-face), `required_bins` asks for $T\approx2{,}000$ bins at $\beta=0.1$. In 200 simulations at that $T$, $\bar m\ge m_0$ in 1.5%; at $T/4$, in 83%. The bound is conservative, by up to a factor of about 4 in $T$, as Chernoff bounds with Bonferroni usually are.
- **M8, many obstructions.** Two independent copies of the non-convex code on six cells: five obstructions ($\{0,3\}$ and the faces $\{0,1,3\},\{0,2,3\},\{0,3,4\},\{0,3,5\}$, whose links are joins of two-point links), each certified at α/5 = 0.01 on a holdout.

(Other noisy runs, not in the checks: with $\delta=0.1$ the pipeline no longer accepts the spurious relation for $h\ge0.05$, and with $\delta=0.2$ it no longer accepts the true relation of the non-convex code either. That is Theorem 3's Type-2 barrier: removing a word needs a containment-type relation.)

## 8. Audit record

Self-review on 1 December 2026 (the same model wrote and reviewed the proofs; not an independent audit). Checked: Proposition A, the direction of the inequalities and the limit $\eta\downarrow0$ (continuity from above of $\Pr(L\le\eta)$); Lemma B, that $\mathrm{kl}(\cdot,q)$ is decreasing on $[0,q]$, the empty-event case, unequal class sizes ($T_c\ge\lfloor T/b\rfloor$), and that stationarity is used to give every class mean $q$; Proposition C(d), the case where both index sets are empty; Theorem D, that every non-face of $\mathrm{Lk}'$ on $V\setminus\sigma$ contains a minimal non-face of size at least 2 (every vertex of $V\setminus\sigma$ is in some facet), and that the software enumerates all minimal non-faces (no size cap; it refuses links on more than 20 vertices). External result: Curto et al. 2017 Theorem 1.3, as checked for the theory notes. Verdict: A–E are **proved as written** under their hypotheses.

**Round 2 (2 December 2026).** A second pass over every proof and over the code that implements it, again by the same model (so still not independent; a human or external referee pass is the remaining step). Findings and fixes:

1. **Selection (substantive).** Theorem D's probability statement assumed a fixed list of events, but the pipeline picks the obstruction from the same bins. Fixed by stating the hypothesis, adding Section 4.1 and the `holdout` option, and check M5.
2. **Undetermined links.** Conclusion (iii) of Theorem D needs a non-contractible link; for `"undetermined"` links only (i)–(ii) hold. Now stated in Section 4.
3. **Crude refutation bound.** Not an error, but C(d) wasted most of the information; C(e) added with proof, and M4 now refutes the spurious obstruction instead of certifying it with a proviso.
4. Re-checked without change: Proposition A (including $L\ge0$ and the TV bound for products), Lemma B (the bisection returns the upper end of its bracket, so it never undershoots; the lower bound is the mirror image), Proposition C(a)–(d), Theorem D (i)–(ii) and Proposition E, the Bonferroni count in the code (now including the neighbour bounds of C(e)), the collapse routine (a face with exactly one codimension-1 coface is free, since a coface of codimension 2 would give two codimension-1 cofaces), and the sample-size remark.

**Round 3 (2 December 2026)** added Propositions F, G, H; same self-review standard. Checked: in F, that conditioning on the stimuli makes the reference-bin off-bits i.i.d. under M1 (and that this fails for activity-selected reference bins, stated as a caveat); in G(a), both cases $\hat q_i\ge u_i$ and $\hat q_i<u_i$, the case $q_i=0$ (handled separately in the code, where the clamped logarithm would otherwise give a small spurious term), and the monotonicity used; in G(b), the converse direction uses only $\bar m\ge\hat q_i/\kappa_i$; in H, that $J$ is fixed given the selection half.

## 9. Next questions (W4 stays open)

1. ~~Sharper noise-aware lower bounds~~ done (Proposition C(e)), and ~~estimated rates~~ done (Proposition F) when reference bins are chosen from the stimulus. Remaining: rate bounds from activity-selected reference bins (as in W2's default) with a valid correction.
2. ~~Power and the resolution scale~~ done (Section 5). Remaining: a tighter power bound than Chernoff with Bonferroni (M7 shows up to a factor of 4 in $T$).
3. ~~Many obstructions~~ done (Proposition H, family-wise).
4. **Dependent bins.** Replace `block` by W1's calibrated counts (episode counts or circular shifts) inside Lemma B.
5. **Undetermined links.** A cheap certificate of contractibility beyond cones and greedy collapse (for example discrete Morse matchings), if such links ever appear in data.
6. **Real data.** Run `convexity_report` with a holdout split, `noise_rate_bounds` and `resolution_mass` on the DANDI 000044 sessions (W6) and, for 2-D, on the open-field data of W8. Report each session's noise floor (Proposition G(b)).
7. **Independent review** of Sections 2–5 by a person (all audit rounds were by the model that wrote the proofs).
