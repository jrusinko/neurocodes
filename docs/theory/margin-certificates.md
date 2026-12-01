# Margins and certified convexity obstructions (OP4)

*Research notes, 1 December 2026, workstream W4. Notation and the observation model M1 are those of [`statistical-canonical-form.md`](statistical-canonical-form.md) (Section 0); "Theorem 4", "Proposition 7" etc. refer to that note. Code: `neurocodes.convexity`. Numerical checks: [`margin_checks.py`](margin_checks.py) (run `python docs/theory/margin_checks.py`, about 10 seconds; run in CI by `tests/test_theory_checks.py`).*

Status labels as in the theory notes: *Proved here*, *Known*, *Checked numerically*, *Conjecture*.

## Summary

| # | Result | Status | What it means for the software |
|---|---|---|---|
| A | The margin γ (smallest atom probability) has **no** nontrivial confidence lower bound: any valid lower bound is 0 with probability ≥ 1 − α whenever the code is not the full code | Proved here | OP4 as stated cannot be solved. A certificate must carry an explicit proviso "unless the true code has an atom ≤ m̄", and the data can only make m̄ small. |
| B | Chernoff (KL) confidence bounds for a probability are valid for independent bins and, after splitting into b interleaved subsequences, for (b − 1)-dependent bins | Proved here | `binomial_upper`/`binomial_lower`, with `block=b` for activity in episodes of about b bins. |
| C | Under bit-flip noise with known upper bounds on the noise rates, the probability of each region that matters for an obstruction is bounded above and below by observable frequencies | Proved here | The noise-corrected bounds in `certify_obstruction`. |
| D | Certificate: with probability ≥ 1 − α, if the true code's margin exceeds m̄ and the star's facets have positive lower bounds, then the true code has the same link at σ and lacks σ, so it has a local obstruction and is not convex | Proved here | Verdict `"certified"` (with the proviso), `"refuted"`, or `"inconclusive"`. |
| E | Refutation: a positive lower bound for the word's local region shows that either the word is a true codeword or the true complex has a larger star | Proved here | Verdict `"refuted"`: Proposition 7's spurious obstruction is caught. |
| — | Coverage of the bounds, the role of `block`, and the behaviour on Proposition 7's example and on a genuinely non-convex code | Checked numerically | Checks M1–M4. |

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

Each of $P_V(w)$, $Q(\rho)$ and $Q(w;O)$ is the mean of an indicator of the observed word, so Lemma B gives confidence bounds for it, and Proposition C turns them into bounds on regions. Bound (d) is crude: it charges the full worst-case flip rate to every other region. It is what makes a refutation fail under dropout in check M4 (Section 6).

## 4. The certificate

Let $\mathcal C'$ be the denoised code (any code; in practice $V(\mathrm{SCF}_T)$), always taken to contain $\emptyset$, and $\Delta'=\Delta(\mathcal C')$. Let $\sigma\in\Delta'\setminus\mathcal C'$, $\sigma\ne\emptyset$. Let $F_1,\dots,F_m$ be the facets of $\Delta'$ containing $\sigma$, $V=\bigcup_kF_k$ (the vertices of the star), $\mathrm{Lk}'=\mathrm{Lk}_{\Delta'}(\sigma)$ (facets $F_k\setminus\sigma$, vertex set $V\setminus\sigma$), $N$ the set of minimal non-faces of $\mathrm{Lk}'$ on $V\setminus\sigma$ (each of size $\ge2$), and $O=[n]\setminus V$. With $k=2+|N|+m+[O\ne\emptyset]$ confidence statements at level $\alpha/k$ each (Lemma B, then Proposition C), define

- $\bar\mu_\sigma$: upper bound on $\mu_V(\sigma)$ (C(a)); $\underline\mu_\sigma$: lower bound on $\mu_V(\sigma)$ (C(d));
- $\bar\mu_\tau$ for $\tau\in N$: upper bound on $\mu(U_{\sigma\cup\tau})$ (C(b));
- $\bar\mu_O$: upper bound on $\mu(U_\sigma\cap\bigcup_{k\in O}U_k)$ (C(c)), if $O\ne\emptyset$;
- $\ell_k$: lower bound on $\mu_V(F_k)$ (C(d)), and $\gamma_L=\min_k\ell_k$;
- $\bar m=\max\{\bar\mu_\sigma,\ \bar\mu_\tau\ (\tau\in N),\ \bar\mu_O\}$.

Let $G$ be the event that all $k$ statements hold; by the union bound $\Pr(G)\ge1-\alpha$ (for i.i.d. bins, or $(b-1)$-dependent stationary bins with `block=b`).

**Theorem D (Proved here).** On $G$: if $\gamma_L>0$ and the true code $\mathcal C$ has margin $\gamma(\mathcal C)>\bar m$, then (i) $\sigma\notin\mathcal C$; (ii) $\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)=\mathrm{Lk}'$; (iii) if $\mathrm{Lk}'$ is not contractible, $\mathcal C\cup\{\emptyset\}$ has a local obstruction at $\sigma$ and $\mathcal C$ is not convex.

*Proof.* (i) $\mu(A_\sigma)\le\mu_V(\sigma)\le\bar\mu_\sigma\le\bar m<\gamma$, so $\mu(A_\sigma)$ is not the mass of a codeword: $\sigma\notin\mathcal C$.
(ii) "$\supseteq$": $\ell_k>0$ gives $\mu_V(F_k)>0$, and $R_V(F_k)$ is the union of the atoms $A_v$ with $v\cap V=F_k$, so some $v\in\mathcal C$ has $F_k\subseteq v$; thus $F_k\in\Delta(\mathcal C)$ and $F_k\setminus\sigma\in\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$, and links are closed under subsets. "$\subseteq$": let $\rho\in\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$, so $\rho\cap\sigma=\emptyset$ and $\sigma\cup\rho\subseteq v$ for some $v\in\mathcal C$, with $\mu(A_v)\ge\gamma$. If $\rho$ had a vertex $k\in O$, then $A_v\subseteq U_\sigma\cap U_k$, so $\mu(U_\sigma\cap\bigcup_OU_k)\ge\gamma>\bar m\ge\bar\mu_O$, a contradiction. So $\rho\subseteq V\setminus\sigma$. If $\rho\notin\mathrm{Lk}'$, it contains a minimal non-face $\tau\in N$, and $A_v\subseteq U_{\sigma\cup\tau}$ gives $\mu(U_{\sigma\cup\tau})\ge\gamma>\bar\mu_\tau$, a contradiction. So $\rho\in\mathrm{Lk}'$.
(iii) By (i) and (ii), $\sigma\in\Delta(\mathcal C)\setminus\mathcal C$ with non-contractible link. By Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu and Youngs (SIAGA 2017, arXiv:1508.00150v4, Theorem 1.3 with Lemma 1.2; *Known*, as used in the theory notes, Section 4), such a code has a local obstruction and is not convex. $\square$

**Proposition E (Proved here: refutation).** On $G$, if $\underline\mu_\sigma>0$, then either $\sigma\in\mathcal C$, or $\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$ has a vertex outside $V$. Either way the obstruction found at $\sigma$ in $\mathcal C'$ is not an obstruction of $\mathcal C$ with the same link.

*Proof.* $\mu_V(\sigma)>0$, so some $v\in\mathcal C$ has $v\cap V=\sigma$. If $v=\sigma$, then $\sigma\in\mathcal C$. Otherwise $v$ has a vertex $k\notin V$ and $\sigma\cup\{k\}\subseteq v$, so $k$ is a vertex of $\mathrm{Lk}_{\Delta(\mathcal C)}(\sigma)$. $\square$

**Verdicts in the software.** `"refuted"` when $\underline\mu_\sigma>0$ (Proposition E). Otherwise `"certified"` when $\gamma_L>0$ and $\bar m<\gamma_L$, and `"inconclusive"` otherwise. Theorem D needs only $\gamma_L>0$ and the proviso $\gamma(\mathcal C)>\bar m$; the extra requirement $\bar m<\gamma_L$ is a heuristic, not a theorem. It asks that the hypothetical missing atom be smaller than every region the data actually show in the star, so that the proviso is not obviously false. By Proposition A no data can do better than state the proviso; the user should compare $\bar m$ with the smallest region they consider physically meaningful.

**Relations and κ̂.** Each certificate lists the SCF relations $f$ with $f(\sigma)=1$ (the ones that deleted $\sigma$), with $\hat\kappa_f=O_f/\hat E_f$, and flags a relation as *fragile* when $\hat\kappa_f>r/2$ ($r$ = `max_ratio`, the same factor-of-2 rule planned for W1). Proposition 7 is the reason: a small atom at $\sigma$ makes $\kappa^0_f$ small but positive ($\kappa^0_f\ge\mu(A_\sigma)/\pi^0_f$), so a spurious obstruction comes from a relation accepted with a κ̂ that is not near zero. In checks M3 and M4 the relation behind each spurious obstruction is flagged fragile, while the one behind the real obstruction has $\hat\kappa=0$.

**Sample size.** If every count behind $\bar m$ is zero (the clean case), Lemma B gives $\bar m\le\ln(bk/\alpha)\big/\big(\lfloor T/b\rfloor\,\kappa_{\min}\big)$ with $\kappa_{\min}$ the smallest noise factor in Proposition C(a)–(c). So certifying at resolution $m_0$ needs about $T\gtrsim b\ln(bk/\alpha)/(m_0\kappa_{\min})$ bins: for $b=10$, $k=6$, $\alpha=0.05$, $\kappa_{\min}\approx0.8$ and $m_0=0.005$, about 18,000 bins (15 minutes of 50 ms bins).

## 5. Implementation notes

- `denoised_code(relations, n)` enumerates $V(\mathrm{SCF})$ by depth-first search over the complex cut out by the Type-1 relations, then removes words violating the others. When few relations were certified the variety is huge (every pair without a certified relation is allowed to co-fire); pass `observed=raw` to keep only observed words, or restrict to fewer neurons. The observed-only code is a subset of the variety, so by Proposition 6 it can have extra obstructions, which the certificate then tests like any other.
- `local_obstructions(words)` checks only intersections of facets (every other face has a cone as link; Curto et al. 2017). A link is declared contractible if it is a cone or collapses greedily to a point, and non-contractible if a reduced GF(2) Betti number is nonzero. Links that are GF(2)-acyclic but not shown collapsible are reported as `"undetermined"` (none seen in testing). Tested on textbook examples, on 20 random interval codes and 20 random 2-D box codes (all convex, all obstruction-free), and on spheres.
- `certify_obstruction` and `convexity_report` implement Section 4, with noise-rate bounds `false_positive`, `dropout` (scalars or per-cell) and `block`. The defaults (zero noise, `block=1`) are the noise-free, independent-bin reading. With real data use the episode length for `block` until W1's calibrated counts land, and dropout bounds from W2 when available. Check M4 shows why the noise bounds matter: with them set to zero, dropout-generated occurrences of the word look like a real atom and every obstruction is refuted.

## 6. Numerical checks (`margin_checks.py`)

- **M1, coverage.** Proposition 7's code with $h=0.1$, $T=5000$, $\alpha=0.1$, 300 runs: all bounds of one certificate hold simultaneously in 298/300 runs without noise and 300/300 with $\varepsilon=0.01,\delta=0.1$ (bounds supplied equal to the true rates).
- **M2, dependent bins.** Each stimulus held for 10 bins: the simultaneous failure rate is 0.62 with `block=1` and 0 with `block=10` (α = 0.1). This is the same calibration problem as Theorem 9, and `block` fixes it for the certificate.
- **M3, Proposition 7 and a real obstruction.** 200,000 noise-free bins. Proposition 7's code: the denoised code drops $\{0\}$, and the certificate refutes the obstruction (the word was seen in 3.3% of bins, lower bound 0.032); the removing relation $U_0\subseteq U_1\cup U_2$ has κ̂ = 0.21 and is flagged fragile. A genuinely non-convex code ($U_0=(0,1)\cup(2,3)$ covered by disjoint $U_1=(-\frac12,1)$, $U_2=(2,\frac72)$): certified with $\bar m=2.3\times10^{-5}$ and $\gamma_L=0.20$; the removing relation has κ̂ = 0.
- **M4, the proviso in action.** Proposition 7's code with $h=0.05$ (gap atom 0.0167) and noise $\varepsilon=0.005,\delta=0.05$: the obstruction is *certified* with $\bar m=0.035$, and this is correct, because the true gap atom is below $\bar m$, which is exactly what the proviso allows. The refutation fails because bound C(d) charges 5% dropout against a word seen in 3.2% of bins. The removing relation is flagged fragile (κ̂ = 0.21).

(Other noisy runs, not in the checks: with $\delta=0.1$ the pipeline no longer accepts the spurious relation for $h\ge0.05$, and with $\delta=0.2$ it no longer accepts the true relation of the non-convex code either. That is Theorem 3's Type-2 barrier: removing a word needs a containment-type relation.)

## 7. Audit record

Self-review on 1 December 2026 (the same model wrote and reviewed the proofs; not an independent audit). Checked: Proposition A, the direction of the inequalities and the limit $\eta\downarrow0$ (continuity from above of $\Pr(L\le\eta)$); Lemma B, that $\mathrm{kl}(\cdot,q)$ is decreasing on $[0,q]$, the empty-event case, unequal class sizes ($T_c\ge\lfloor T/b\rfloor$), and that stationarity is used to give every class mean $q$; Proposition C(d), the case where both index sets are empty; Theorem D, that every non-face of $\mathrm{Lk}'$ on $V\setminus\sigma$ contains a minimal non-face of size at least 2 (every vertex of $V\setminus\sigma$ is in some facet), and that the software enumerates all minimal non-faces (no size cap; it refuses links on more than 20 vertices). External result: Curto et al. 2017 Theorem 1.3, as checked for the theory notes. Verdict: A–E are **proved as written** under their hypotheses.

## 8. Next questions (W4 stays open)

1. **Sharper noise-aware lower bounds.** Replace C(d) by inverting the noise channel on the star (the channel is a product of 2×2 matrices) with estimated rates from W2. This should refute check M4's spurious obstruction. Needs confidence bounds that account for estimated rates.
2. **Power and the resolution scale.** Make the sample-size remark into a statement about which obstructions are certifiable at a given spatial or stimulus resolution, and give a calibrated choice of $m_0$ for place cells (bin width × running speed / track length).
3. **Many obstructions.** Bonferroni within one certificate is used; across obstructions, decide between family-wise control and false-discovery control.
4. **Dependent bins.** Switch from `block` to W1's episode counts or circular-shift calibration when W1 lands.
5. **Undetermined links.** A cheap certificate of contractibility beyond cones and greedy collapse (for example discrete Morse matchings), if such links ever appear in data.
6. **Real data.** Run `convexity_report` on the DANDI 000044 sessions (W6) and, for 2-D, on the open-field data of W8.
