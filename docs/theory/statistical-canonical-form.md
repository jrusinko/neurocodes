# Theory of the statistical canonical form

*Research notes, 1 December 2026. These notes state and prove results about the noise-tolerant pipeline in `neurocodes` (lap-restricted binning, a threshold at a fraction of each cell's peak rate, and `neurocodes.noise.significant_relations`). Numerical checks of the main formulas are in [`checks.py`](checks.py) (run `python docs/theory/checks.py`, about 2 seconds).*

**Status labels.** *Proved here* means a complete proof is given below and has been checked line by line; these are elementary results and should be read as such, not as claims of depth. *Known* means a cited result, used as stated in the source. *Checked numerically* means a computation in `checks.py` agrees, which supports but does not prove a claim. *Conjecture* means no proof is claimed.

## Summary

| # | Result | Status | What it says for the project |
|---|---|---|---|
| L1 | The relation scan returns exactly the minimal accepted relations | Proved here | The minimality claim in `scan_relations` holds without the "inherited by multiples" proviso in its docstring (which is false in general). |
| T1 | Consistency: with i.i.d. bins, a relation is accepted with probability → 1 if its *violation ratio* κ_f < r and → 0 if κ_f > r, exponentially fast | Proved here | The method estimates a definite population object, the set of minimal f with κ_f < r. That object is **not** the canonical form in general. |
| P2 | Noise-free, a true relation is accepted iff T·π̂_f ≥ ln(1/α); no test based on the violation count can do better | Proved here | The `detectable` criterion is both the acceptance rule and a lower bound on data needed. |
| T3 | Under bit-flip noise: disjointness (Type 1) is driven by **false positives** and is insensitive to dropout; containment (Type 2) is driven by **dropout of the containing cell**, with an asymptotic barrier δ_j < r(1 − p_j) | Proved here, checked numerically | Explains the real-data pattern (Type 1 recovered, Type 2 not). More laps cannot fix Type 2 when cells skip ≥ r of their field passes. |
| T4 | With small enough noise and r below a *margin* γ (bounded below by the smallest atom mass), the output equals the canonical form (degree ≤ D) and the denoised code equals the true code | Proved here | Gives conditions under which convexity verdicts on the denoised code are meaningful. |
| P5 | With any false-positive and dropout noise, the raw observed code becomes the full Boolean cube | Proved here | The formal reason the 2022 pipeline returned no relations. |
| P6, P7 | Denoising (removing words) can only create local obstructions when the complex is unchanged, and for every r there is a convex 1-D code whose denoised code has a spurious local obstruction | Proved here | Convexity obstructions in denoised data need a margin certificate. |
| T8 | Thresholding: quasi-concave tuning gives convex codes at every threshold; Type-1 relations form a filtration with critical threshold max_x min_i λ̃_i(x), stable under perturbation; a pairwise containment holds at every threshold iff the normalised tuning curves are pointwise ordered | Proved here, checked numerically | Type-1 structure has a threshold-free, stable summary (persistence). Type-2 relations are intrinsically threshold-dependent. |
| T9 | Dependent bins: an m-dependent Chernoff bound; and the Poisson p-value is badly anti-conservative for clumped activity | Proved here, checked numerically | **Action item.** In a simulation of independent neurons with 1-second activity episodes, 21% of pairs were certified "disjoint" at nominal α = 10⁻³. |

The literature search (see the research update) found no prior consistency or noise-threshold results for estimating canonical forms from data. That is a bounded search (alphaXiv and OpenAlex, December 2026), not a novelty claim.

## 0. Setting and notation

**Neurons and fields.** Neurons are $[n]=\{1,\dots,n\}$. The stimulus space is a probability space $(X,\mathcal F,\mu)$, where $\mu$ is the occupancy distribution of the stimulus (for place cells: where the animal is during analysed bins). Receptive fields are measurable sets $U_1,\dots,U_n\subseteq X$, with $a_i=\mu(U_i)$. For $w\subseteq[n]$ the **atom** is $A_w=\bigcap_{i\in w}U_i\cap\bigcap_{j\notin w}U_j^c$, and the code is
$$\mathcal C=\mathcal C(\mathcal U,\mu)=\{w\subseteq[n]:\ \mu(A_w)>0\}.$$
(This is the measure-theoretic version of $\mathrm{code}(\mathcal U,X)$; it ignores atoms of measure zero, which no finite sample can see.) Write $U_\sigma=\bigcap_{i\in\sigma}U_i$ (with $U_\emptyset=X$) and $U_\tau^{\cup}=\bigcup_{j\in\tau}U_j$ (with $U^{\cup}_\emptyset=\emptyset$).

**Relations.** For disjoint $\sigma,\tau\subseteq[n]$, not both empty, the pseudo-monomial $f=f_{\sigma,\tau}=x_\sigma\prod_{j\in\tau}(1-x_j)$ takes the value $f(w)=1$ iff $\sigma\subseteq w$ and $\tau\cap w=\emptyset$. Its degree is $|\sigma|+|\tau|$. Since $U_\sigma\setminus U^{\cup}_\tau$ is the disjoint union of the atoms $A_w$ with $f(w)=1$,
$$\mu(U_\sigma\setminus U^{\cup}_\tau)=\sum_{w:\,f(w)=1}\mu(A_w),\qquad\text{so}\qquad f\in J_{\mathcal C}\iff \mu(U_\sigma\setminus U^\cup_\tau)=0. \tag{0.1}$$
(Here we use that a pseudo-monomial lies in the neural ideal $J_{\mathcal C}$ iff it vanishes on $\mathcal C$; Curto, Itskov, Veliz-Cuba, Youngs 2013, Lemma 4.2 — *Known*.) Type 1 is $\tau=\emptyset$, Type 2 is $\sigma,\tau\neq\emptyset$, Type 3 is $\sigma=\emptyset$. The canonical form $CF(J_{\mathcal C})$ is the set of pseudo-monomials in $J_{\mathcal C}$ with no proper pseudo-monomial divisor in $J_{\mathcal C}$, and $J_{\mathcal C}=\langle CF(J_{\mathcal C})\rangle$, $V(J_{\mathcal C})=\mathcal C$ (*Known*, same paper).

**Remark 0.2 (Type 3 is vacuous when silence occurs).** If $\emptyset\in\mathcal C$ (some stimuli activate no cell, e.g. the ends of a track), then every Type-3 pseudo-monomial $\prod_{j\in\tau}(1-x_j)$ takes the value 1 at $\emptyset$, so none lies in $J_{\mathcal C}$. This justifies the default `include_type3=False` whenever the all-silent word occurs with positive probability.

**Observation model (M1).** Bins $t=1,\dots,T$. The stimuli $x_t$ are i.i.d. with law $\mu$. Given $x_t$, the events $\{i\in W_t\}$ are independent across $i$ with
$$\Pr(i\in W_t\mid x_t=x)=s_i(x),$$
for measurable $s_i:X\to[0,1]$, and the pairs $(x_t,W_t)$ are i.i.d. across $t$. The main case is **bit-flip noise**
$$s_i(x)=(1-\delta_i)\,\mathbf 1_{U_i}(x)+\varepsilon_i\,\mathbf 1_{U_i^c}(x),$$
with false-positive rate $\varepsilon_i$ and dropout (false-negative) rate $\delta_i$. Section 5 relaxes independence across bins. M1 assumes noise is conditionally independent across cells given the stimulus; shared noise such as a lap-wide gain change is not covered (see open problems).

**Population quantities.** $p_i=\int s_i\,d\mu$ (probability $i$ is observed active),
$$q_f=\Pr(f(W)=1)=\int_X\prod_{i\in\sigma}s_i\prod_{j\in\tau}(1-s_j)\,d\mu,\qquad \pi_f=\prod_{i\in\sigma}p_i\prod_{j\in\tau}(1-p_j),\qquad \kappa_f=\frac{q_f}{\pi_f}.$$
$q_f$ is the violation probability, $\pi_f$ is what it would be if cells fired independently with the same marginals, and $\kappa_f$ is the **violation ratio**. Under independent firing $\kappa_f=1$; for an exact relation with no noise $\kappa_f=0$.

**The estimator.** $O_f=\#\{t:f(W_t)=1\}$, $\hat p_i=\#\{t:i\in W_t\}/T$, $\hat E_f=T\prod_{\sigma}\hat p_i\prod_\tau(1-\hat p_j)$. As in `significant_relations`, with parameters $r=$`max_ratio`$\in(0,1)$ and $\alpha\in(0,1)$, $f$ is **accepted** iff
$$\hat E_f>0,\qquad O_f\le r\hat E_f,\qquad F_{\mathrm{Pois}}(O_f;\hat E_f)\le\alpha,$$
where $F_{\mathrm{Pois}}(k;\lambda)=\Pr(\mathrm{Poisson}(\lambda)\le k)$. Let $S$ be the scanned candidates ($\sigma\ne\emptyset$, degree $\le D$), $A_T\subseteq S$ the accepted ones, and $\mathrm{SCF}_T$ the output.

## 1. What the scan computes

**Lemma 1 (Proved here).** `scan_relations` returns $\min(A_T)$, the elements of $A_T$ with no proper divisor in $A_T$, whatever the acceptance rule.

*Proof.* Candidates are visited by increasing degree, and a candidate is output iff it is accepted and none of its proper divisors is among the relations already output (`_has_accepted_divisor` enumerates all proper non-empty divisors). By induction on degree $d$, assume the output of degree $<d$ is $\min(A_T)$ restricted to degree $<d$. Let $g\in A_T$ have degree $d$. If $g$ has a proper divisor in $A_T$, a divisibility-minimal one $h$ lies in $\min(A_T)$ and has degree $<d$, so it was output and $g$ is skipped. If $g$ has no proper divisor in $A_T$, it has none among the outputs (which lie in $A_T$), so $g$ is output. Proper divisors have strictly smaller degree, so candidates of the same degree do not interact. $\square$

**Remark 1.1.** The docstring says minimality holds "provided `accept` is inherited by multiples". The proviso is unnecessary, and it is also false for this test: $\kappa_{f x_k}$ can exceed $\kappa_f$ when the violations of $f$ concentrate where $k$ is active. So the ideal generated by the output can contain relations that fail the test individually. They are still logical consequences ($U_\sigma\subseteq U^\cup_\tau$ implies $U_\sigma\cap U_k\subseteq U^\cup_\tau$), so the output is consistent, but "implied by the output" and "passes the test" are different properties, and comparisons with ground truth should say which one they use.

## 2. Consistency

**Theorem 1 (Proved here).** Assume M1 (any $s_i$). Fix $f\in S$ with $\pi_f>0$.

1. If $\kappa_f<r$, there are $C,c>0$ (depending on $f,\mu,s,r,\alpha$) with $\Pr(f\in A_T)\ge 1-Ce^{-cT}$ for all $T$.
2. If $\kappa_f>r$, then $\Pr(f\in A_T)\le Ce^{-cT}$.

If $\pi_f=0$, $f$ is almost surely never accepted. Consequently, if no $f\in S$ has $\kappa_f=r$,
$$\Pr\big(\mathrm{SCF}_T=\mathrm{SCF}^\infty_r\big)\ge 1-C'e^{-c'T},\qquad \mathrm{SCF}^\infty_r:=\min\{f\in S:\pi_f>0,\ \kappa_f<r\}.$$

*Proof.* Two standard facts. (i) Hoeffding: for i.i.d. $[0,1]$-valued variables with mean $m$, $\Pr(|\bar Z_T-m|>\eta)\le 2e^{-2T\eta^2}$. (ii) Poisson lower tail: for $0\le k\le\lambda$, $F_{\mathrm{Pois}}(k;\lambda)\le e^{-\lambda h(k/\lambda)}$ with $h(u)=u\ln u-u+1$ ($h(0)=1$), from $\Pr(N\le k)\le e^{sk}\,\mathbb E e^{-sN}=\exp(sk+\lambda(e^{-s}-1))$ at $s=\ln(\lambda/k)$. The function $h$ is decreasing on $[0,1]$.

Let $k=\deg f$ and let $G_\eta$ be the event that $|O_f/T-q_f|\le\eta$ and $|\hat p_i-p_i|\le\eta$ for all $i\in\sigma\cup\tau$. By (i) and a union bound, $\Pr(G_\eta^c)\le 2(k+1)e^{-2T\eta^2}$. For numbers in $[0,1]$, $|\prod a_i-\prod b_i|\le\sum|a_i-b_i|$, so on $G_\eta$, $|\hat E_f/T-\pi_f|\le k\eta$.

(1) Since $q_f<r\pi_f$, pick $\eta>0$ with $\pi_f-k\eta>0$ and $u_\eta:=(q_f+\eta)/(\pi_f-k\eta)<r$. On $G_\eta$: $\hat E_f\ge T(\pi_f-k\eta)>0$, and $O_f\le T(q_f+\eta)=u_\eta T(\pi_f-k\eta)\le u_\eta\hat E_f\le r\hat E_f$. Also $O_f/\hat E_f\le u_\eta< r<1$, so by (ii) and monotonicity of $h$, $F_{\mathrm{Pois}}(O_f;\hat E_f)\le\exp(-T(\pi_f-k\eta)h(r))$, which is $\le\alpha$ once $T\ge T_0:=\ln(1/\alpha)/((\pi_f-k\eta)h(r))$. So for $T\ge T_0$, $\Pr(f\notin A_T)\le 2(k+1)e^{-2T\eta^2}$; enlarging $C$ covers $T<T_0$.

(2) Since $q_f>r\pi_f$, pick $\eta>0$ with $q_f-\eta>r(\pi_f+k\eta)$. On $G_\eta$, $O_f\ge T(q_f-\eta)>rT(\pi_f+k\eta)\ge r\hat E_f$, so $f$ is rejected.

If $\pi_f=0$, then some $p_i=0$ ($i\in\sigma$) or $p_j=1$ ($j\in\tau$); then a.s. $\hat p_i=0$ or $\hat p_j=1$, so $\hat E_f=0$ and $f$ is rejected. The final statement follows from a union bound over the finite set $S$ and Lemma 1. $\square$

**Remark 2.1.** Theorem 1 holds verbatim for stimulus-dependent noise $s_i(x)$ (Section 4 uses this), and, without the exponential rate, for stationary ergodic bins (replace Hoeffding by the ergodic theorem). Section 5 gives rates for $m$-dependent bins.

**Proposition 2 (Proved here).** (a) With no noise ($s_i=\mathbf 1_{U_i}$) and $f\in J_{\mathcal C}$, $O_f=0$ almost surely, and $f$ is accepted iff $\hat E_f\ge\ln(1/\alpha)$. (b) Conversely, consider bins that are i.i.d. with cells independent and with the marginals $p_i$ (the independence null, under which $\Pr(O_f=0)=(1-\pi_f)^T$). Any test that is a function of $O_f$ alone, has level $\alpha$ under this null, and accepts with positive probability when $f$ holds exactly without noise, must have $(1-\pi_f)^T\le\alpha$, i.e. $T\ge \ln(1/\alpha)/(-\ln(1-\pi_f))\approx\ln(1/\alpha)/\pi_f$.

*Proof.* (a) $f(W_t)=1$ requires $x_t\in U_\sigma\setminus U^\cup_\tau$, a null set by (0.1). With $O_f=0$ the ratio condition holds and $F_{\mathrm{Pois}}(0;\hat E_f)=e^{-\hat E_f}$. (b) Under the exact alternative $O_f=0$ a.s., so positive power forces $0$ into the acceptance region, whose null probability is then at least $\Pr(O_f=0)=(1-\pi_f)^T$. $\square$

So the `detectable` function in `noise.py` is the exact noise-free acceptance rule, and its threshold cannot be beaten by count-based tests (up to the $\pi_f$ vs $-\ln(1-\pi_f)$ difference). For two place fields covering fractions $a_i,a_j$ of the in-lap bins, the number of bins needed is about $\ln(1/\alpha)/(a_ia_j)$: with $\alpha=10^{-3}$ and $a_i=a_j=0.1$ that is about 690 *independent* bins. Section 5 shows why "independent" matters.

## 3. Noise: which relation types survive

**Theorem 3 (Proved here; formulas checked numerically).** Assume M1 with bit-flip noise, and that the cells involved have $a_i>0$ and $\delta_i<1$ (so $p_i>0$).

**(a) Disjointness of a pair.** If $\mu(U_i\cap U_j)=0$, then
$$q_{x_ix_j}=a_i(1-\delta_i)\varepsilon_j+a_j(1-\delta_j)\varepsilon_i+(1-a_i-a_j)\varepsilon_i\varepsilon_j,\qquad \kappa_{x_ix_j}\le\frac{\varepsilon_i}{p_i}+\frac{\varepsilon_j}{p_j},$$
and as $\varepsilon\to0$ with $\delta$ fixed, $\kappa_{x_ix_j}=\dfrac{\varepsilon_i}{a_i(1-\delta_i)}+\dfrac{\varepsilon_j}{a_j(1-\delta_j)}+O(\varepsilon^2)$.

**(b) Disjointness of a larger set.** If $\mu(U_\sigma)=0$, then
$$\kappa_{x_\sigma}\le\sum_{k\in\sigma}\frac{\varepsilon_k}{p_k}\,\kappa_{x_{\sigma\setminus k}},$$
where $\kappa_{x_{\sigma\setminus k}}=q_{x_{\sigma\setminus k}}/\prod_{i\in\sigma\setminus k}p_i$ is the co-activity *lift* of the sub-assembly ($=1$ when $|\sigma\setminus k|=1$).

**(c) Containment, dropout only.** If $\varepsilon\equiv0$ and $f=x_\sigma\prod_{j\in\tau}(1-x_j)\in J_{\mathcal C}$ with $\sigma,\tau\neq\emptyset$ and $\pi_f>0$, then
$$\kappa_f=\frac{\displaystyle\int_{U_\sigma}\prod_{j\in\tau:\,x\in U_j}\delta_j\,d\mu(x)}{\displaystyle\prod_{i\in\sigma}a_i\prod_{j\in\tau}\big(1-a_j(1-\delta_j)\big)}.$$
In particular for a single containment $U_i\subseteq U_j$: $\ \kappa_{x_i(1-x_j)}=\dfrac{\delta_j}{1-p_j}$, independent of $\delta_i$ and $a_i$.

**(d) Containment with both kinds of noise.** If $\mu(U_i\setminus U_j)=0$, then $q_{x_i(1-x_j)}=a_i(1-\delta_i)\delta_j+(a_j-a_i)\varepsilon_i\delta_j+(1-a_j)\varepsilon_i(1-\varepsilon_j)$.

*Proof.* (a) Split $X$ (up to a null set) into $U_i$, $U_j$ and $(U_i\cup U_j)^c$, on which $s_is_j$ equals $(1-\delta_i)\varepsilon_j$, $\varepsilon_i(1-\delta_j)$ and $\varepsilon_i\varepsilon_j$, with masses $a_i,a_j,1-a_i-a_j$. For the bound, $\varepsilon_jp_i+\varepsilon_ip_j=a_i(1-\delta_i)\varepsilon_j+a_j(1-\delta_j)\varepsilon_i+\varepsilon_i\varepsilon_j(2-a_i-a_j)\ge q$; divide by $p_ip_j$. For the expansion, $p_ip_j=a_ia_j(1-\delta_i)(1-\delta_j)+O(\varepsilon)$ and the numerator is $a_i(1-\delta_i)\varepsilon_j+a_j(1-\delta_j)\varepsilon_i+O(\varepsilon^2)$.

(b) For a.e. $x$ some $k\in\sigma$ has $x\notin U_k$. Let $B_k$ be the set of $x$ for which $k$ is the least such index; the $B_k$ partition $X$ up to a null set, and $s_k=\varepsilon_k$ on $B_k$. Hence $q_{x_\sigma}=\sum_k\int_{B_k}\varepsilon_k\prod_{i\ne k}s_i\,d\mu\le\sum_k\varepsilon_k\,q_{x_{\sigma\setminus k}}$. Divide by $\pi_{x_\sigma}=p_k\prod_{i\in\sigma\setminus k}p_i$.

(c) With $\varepsilon=0$: $\prod_\sigma s_i=\prod_\sigma(1-\delta_i)\mathbf 1_{U_\sigma}$, and $1-s_j(x)$ equals $\delta_j$ if $x\in U_j$ and $1$ otherwise. So $q_f=\prod_\sigma(1-\delta_i)\int_{U_\sigma}\prod_{j\in\tau:x\in U_j}\delta_j\,d\mu$, and $\pi_f=\prod_\sigma a_i(1-\delta_i)\prod_\tau(1-a_j(1-\delta_j))$; the factors $(1-\delta_i)$ cancel. For $\sigma=\{i\},\tau=\{j\}$ and $U_i\subseteq U_j$ a.e., the integrand is $\delta_j$ on $U_i$, giving $\kappa=\delta_j/(1-a_j(1-\delta_j))=\delta_j/(1-p_j)$.

(d) Split into $U_i$, $U_j\setminus U_i$, $U_j^c$, where $s_i(1-s_j)$ equals $(1-\delta_i)\delta_j$, $\varepsilon_i\delta_j$, $\varepsilon_i(1-\varepsilon_j)$. $\square$

**Corollary 3.1 (the Type-2 barrier).** With dropout only, the containment $U_i\subseteq U_j$ is accepted for large $T$ iff $\delta_j<r(1-p_j)$, i.e. $\delta_j<r(1-a_j)/(1-ra_j)$. With $r=0.3$ and $a_j=0.1$ this is $\delta_j<0.28$: **if cell $j$ skips more than about 28% of its passes through its field, the containment is never certified, however many laps are recorded.** Disjointness, by contrast, does not depend on dropout except through $p_i$ in the denominators.

**Reading for the CA1 results.** Writing $\varphi_i=(1-a_i)\varepsilon_i/p_i$ for the share of cell $i$'s observed activity that is spurious, (a) gives $\kappa_{x_ix_j}\le\varphi_i/(1-a_i)+\varphi_j/(1-a_j)$: disjointness is certified when each cell's spurious share is below roughly $r/2$. The 30%-of-peak threshold keeps $\varphi$ small. Lap-to-lap variability on a novel track is dropout, and (c) says it destroys containment relations at a rate set by the *containing* cell. This matches the observed pattern (Type-1 recall 0.25–0.53, Type-2 poor) and predicts that pooling more laps raises Type-1 recall but not Type-2 recall. (b) adds that triple-disjointness is harder when the pairs overlap more than chance, as consecutive place fields do.

## 4. When the output is the canonical form, and when convexity verdicts can be trusted

**Theorem 4 (Proved here).** Assume M1 with bit-flip noise, $0<a_i<1$ for all $i$, and $\emptyset\in\mathcal C$. Define the noise-free ratio of a non-relation and the margin
$$\kappa^0_f=\frac{\mu(U_\sigma\setminus U^\cup_\tau)}{\prod_\sigma a_i\prod_\tau(1-a_j)},\qquad \gamma_D=\min\{\kappa^0_f:\ f\in S,\ f\notin J_{\mathcal C}\}>0.$$
If $r<\gamma_D$, there is $\varepsilon_0>0$ such that whenever $\max_i\max(\varepsilon_i,\delta_i)<\varepsilon_0$,
$$\mathrm{SCF}^\infty_r=\{f\in CF(J_{\mathcal C}):\deg f\le D\},$$
so $\Pr(\mathrm{SCF}_T=CF_{\le D}(J_{\mathcal C}))\to1$ exponentially fast. If moreover every element of $CF(J_{\mathcal C})$ has degree $\le D$, the denoised code $V(\mathrm{SCF}_T)=\{w:f(w)=0\ \forall f\in\mathrm{SCF}_T\}$ equals $\mathcal C$ with the same probability, so every invariant of $\mathcal C$ (its simplicial complex, local obstructions, max-intersection completeness, ...) is recovered. Also $\gamma_D\ge\min_{w\in\mathcal C}\mu(A_w)$.

*Proof.* Every $q_f$ and $p_i$ is a polynomial in the noise parameters, and at zero noise $\pi_f=\prod a_i\prod(1-a_j)>0$, so each $\kappa_f$ is continuous near zero noise. At zero noise, (0.1) gives $\kappa_f=0<r$ for $f\in J_{\mathcal C}$ and $\kappa_f=\kappa^0_f\ge\gamma_D>r$ for $f\notin J_{\mathcal C}$. $S$ is finite, so there is $\varepsilon_0$ keeping all these strict inequalities, and then $\{f\in S:\kappa_f<r\}=J_{\mathcal C}\cap S$ and no $\kappa_f$ equals $r$. Its minimal elements are the pseudo-monomials of $J_{\mathcal C}$ of degree $\le D$ with no proper divisor in $J_{\mathcal C}\cap S$. Every proper pseudo-monomial divisor of such an $f$ that lies in $J_{\mathcal C}$ is in $S$: its degree is smaller, and it is not of Type 3 (Remark 0.2) nor the constant 1 (since $\mathcal C\neq\emptyset$). So the minimal elements are exactly $CF(J_{\mathcal C})$ in degree $\le D$. Theorem 1 gives the probability statement. If all of $CF$ has degree $\le D$, then $V(\mathrm{SCF}^\infty_r)=V(J_{\mathcal C})=\mathcal C$. Finally, for $f\notin J_{\mathcal C}$, (0.1) gives $\mu(U_\sigma\setminus U^\cup_\tau)\ge\min_{w\in\mathcal C}\mu(A_w)$ and the denominator of $\kappa^0_f$ is at most 1. $\square$

**Proposition 5 (Proved here: raw codes are trivial).** Under M1 with bit-flip noise and all $\varepsilon_i,\delta_i\in(0,1)$, let $\beta_i=\min(\varepsilon_i,1-\varepsilon_i,\delta_i,1-\delta_i)$ and $\beta=\prod_i\beta_i$. Then every $w\subseteq[n]$ has $\Pr(W_t=w)\ge\beta$, and the raw code $\{W_1,\dots,W_T\}$ equals $2^{[n]}$ with probability at least $1-2^n(1-\beta)^T$. Its neural ideal is $0$, its canonical form is empty and it is trivially convex.

*Proof.* $\Pr(W=w\mid x)=\prod_{i\in w}s_i(x)\prod_{i\notin w}(1-s_i(x))$ and each factor is one of $1-\delta_i,\varepsilon_i,\delta_i,1-\varepsilon_i$, hence $\ge\beta_i$. A fixed $w$ is missed in all $T$ bins with probability $\le(1-\beta)^T$; take a union bound over $2^n$ words. $\square$

This is finding F1 of the original review, made precise: any analysis of the raw code, or of a code filtered by a fixed count, eventually sees every word.

**Local obstructions.** For a simplicial complex $\Delta$ let $M(\Delta)=\{\sigma\in\Delta:\ \mathrm{Lk}_\Delta(\sigma)\text{ is not contractible}\}$ (the mandatory codewords). *Known, source checked* (Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu, Youngs, *What makes a neural code convex?*, SIAGA 2017, arXiv:1508.00150v4, Theorem 1.3, Proposition 4.8 and Lemma 1.2; building on Giusti–Itskov 2014): a code $\mathcal C$ (containing $\emptyset$, their convention) has no local obstructions iff $M(\Delta(\mathcal C))\subseteq\mathcal C$, and convex codes have no local obstructions.

**Proposition 6 (Proved here).** If $\mathcal C\subseteq\mathcal C'$ and $\Delta(\mathcal C)=\Delta(\mathcal C')$, then every local obstruction of $\mathcal C'$ (a word of $M(\Delta)\setminus\mathcal C'$) is one of $\mathcal C$. So with the complex fixed, spurious words (false positives) can only hide obstructions, and deleting words (denoising) can only create them.

*Proof.* $M(\Delta)$ depends only on $\Delta$, and $M(\Delta)\setminus\mathcal C'\subseteq M(\Delta)\setminus\mathcal C$. $\square$

**Proposition 7 (Proved here: a spurious obstruction from a convex code).** Let $X=[-1,2]$ with uniform $\mu$, $0<h<1$, $U_1=(0,1)$, $U_2=(-\tfrac12,\tfrac12-\tfrac h2)$, $U_3=(\tfrac12+\tfrac h2,\tfrac32)$. The code is $\mathcal C=\{\emptyset,2,12,1,13,3\}$, realised by intervals, hence convex. The relation $f=x_1(1-x_2)(1-x_3)$ is false, but
$$\kappa^0_f=\frac{9h}{(2+h/2)^2}\approx 2.25h .$$
For $r=0.3$ and $h<0.14$, with no noise and unlimited data, the pipeline accepts $f$ as a minimal relation (its divisors $x_1(1-x_2)$, $x_1(1-x_3)$ have $\kappa^0\approx0.75$), the denoised code loses the word $\{1\}$, and since $\mathrm{Lk}_\Delta(\{1\})$ is two points, $\{1\}\in M(\Delta)$: the denoised code has a local obstruction and would be declared non-convex.

*Proof.* The atoms are $(-1,-\tfrac12]\cup[\tfrac32,2]\to\emptyset$, $(-\tfrac12,0]\to\{2\}$, $(0,\tfrac12-\tfrac h2)\to\{1,2\}$, $[\tfrac12-\tfrac h2,\tfrac12+\tfrac h2]\to\{1\}$, $(\tfrac12+\tfrac h2,1)\to\{1,3\}$, $[1,\tfrac32)\to\{3\}$. Then $\mu(U_1\setminus(U_2\cup U_3))=h/3$, $a_1=\tfrac13$, $a_2=a_3=(1-h/2)/3$, so $\kappa^0_f=(h/3)/(\tfrac13(1-a_2)^2)=9h/(2+h/2)^2$, which is $<0.3$ for $h\le0.14$ (at $h=0.14$ it is $0.294$). For the divisor $x_1(1-x_2)$, $\kappa^0=\mu(U_1\setminus U_2)/(a_1(1-a_2))=(\tfrac12+\tfrac h2)/(1-a_2)\ge 0.75$, and symmetrically for $x_1(1-x_3)$. The remaining proper divisors are $x_1$, with $\kappa^0=\mu(U_1)/a_1=1$, and $1-x_2$, $1-x_3$, $(1-x_2)(1-x_3)$, which have $\sigma=\emptyset$ and are not scanned. By Theorem 1 with zero noise, $f\in\mathrm{SCF}^\infty_r$. The faces $12$ and $13$ remain codewords: the scanned relations that would remove the word $12$ (those with $f(12)=1$) are $x_1,x_2,x_1x_2,x_1(1-x_3),x_2(1-x_3),x_1x_2(1-x_3)$, whose noise-free ratios are $1$, $1$, $3(\tfrac12-\tfrac h2)/(1-\tfrac h2)\ge1.38$, $\ge0.75$, $1/(1-a_3)>1$ and $\mu(A_{12})/(a_1a_2(1-a_3))\ge 2$, all above $0.3$ for $h\le0.14$ (symmetrically for $13$). So $\Delta$ is unchanged and $\{1\}$ is mandatory. Check 5 in `checks.py` runs the actual pipeline on 200,000 noise-free samples with $h=0.1$ and finds exactly this. $\square$

**Moral.** An obstruction found in a denoised code should be reported together with the estimated ratio $\hat\kappa_f$ of the relation that removed the mandatory word. If that ratio is not well below what a small atom could produce, the obstruction is not evidence of non-convexity.

## 5. Thresholding

Let $X$ be compact, $\lambda_i:X\to[0,\infty)$ continuous rate maps with $\max\lambda_i>0$, and $\tilde\lambda_i=\lambda_i/\max\lambda_i$. The field at threshold $\theta\in(0,1]$ is $U_i(\theta)=\{x:\tilde\lambda_i(x)\ge\theta\}$, which is the rule in `binarize_rates` and in `place.py` (with $\theta=0.3$). Write $\mathcal C(\theta)=\mathrm{code}(\mathcal U(\theta),X)$ for the set-theoretic code.

**Theorem 8 (Proved here; (b) and (c) checked numerically).**

**(a) Convexity at every threshold.** If $X\subseteq\mathbb R^d$ is convex and every $\lambda_i$ is quasi-concave (superlevel sets convex; e.g. Gaussian or any log-concave tuning curve), then every $U_i(\theta)$ is closed and convex, so $\mathcal C(\theta)$ is closed-convex for every $\theta$. On an interval, unimodal tuning gives interval fields, so $\mathcal C(\theta)$ is 1-D convex for every $\theta$. (With strict superlevel sets $\{\tilde\lambda_i>\theta\}$ the fields are open and convex.)

**(b) Type-1 relations form a filtration.** For $\sigma\ne\emptyset$ let $\theta^*_\sigma=\max_{x\in X}\min_{i\in\sigma}\tilde\lambda_i(x)$. Then $U_\sigma(\theta)\neq\emptyset\iff\theta\le\theta^*_\sigma$, so $\Delta(\mathcal C(\theta))=\{\sigma:\theta^*_\sigma\ge\theta\}$, decreasing in $\theta$, and the Type-1 relation $x_\sigma$ holds exactly for $\theta>\theta^*_\sigma$. Moreover the critical values are stable: $|\theta^*_\sigma(\tilde\lambda)-\theta^*_\sigma(\tilde\lambda')|\le\max_{i\in\sigma}\|\tilde\lambda_i-\tilde\lambda'_i\|_\infty$.

**(c) Containment at all thresholds means domination.** $U_i(\theta)\subseteq U_j(\theta)$ for all $\theta\in(0,1]$ iff $\tilde\lambda_i\le\tilde\lambda_j$ pointwise. For 1-D Gaussian tuning $\lambda_k\propto\exp(-(x-c_k)^2/2w_k^2)$ on a long enough track, $U_i(\theta)\subseteq U_j(\theta)$ iff $w_j>w_i$ and $\theta\le\exp\!\big(-(c_i-c_j)^2/2(w_j-w_i)^2\big)$ (or $c_i=c_j$, $w_i\le w_j$). So with distinct peaks, every containment holds only *below* a critical threshold, the opposite direction from Type 1.

**(d) A threshold margin certifies disjointness.** Suppose (stimulus-dependent noise, M1) that for some $u>0$ and $\nu>0$, $s_i(x)\le e^{-\nu u^2}$ whenever $\tilde\lambda_i(x)\le\theta-u$. If $\theta^*_\sigma\le\theta-u$, then $q_{x_\sigma}\le e^{-\nu u^2}$ and $\kappa_{x_\sigma}\le e^{-\nu u^2}/\prod_\sigma p_i$.

*Proof.* (a) Superlevel sets of a quasi-concave function are convex, and of a continuous function closed; on a line, a unimodal function has interval superlevel sets. (b) $U_\sigma(\theta)=\{x:\min_{i\in\sigma}\tilde\lambda_i(x)\ge\theta\}$; $\min_i\tilde\lambda_i$ is continuous on compact $X$ and attains its maximum $\theta^*_\sigma$. A face $\sigma$ is in $\Delta(\mathrm{code}(\mathcal U,X))$ iff $U_\sigma\neq\emptyset$ (a point of $U_\sigma$ has a codeword containing $\sigma$). Stability: $\min$ and $\max$ are 1-Lipschitz for the sup norm. (c) If $\tilde\lambda_i\le\tilde\lambda_j$, then $\tilde\lambda_i(x)\ge\theta$ implies $\tilde\lambda_j(x)\ge\theta$. Conversely, if $\tilde\lambda_i(x)>\tilde\lambda_j(x)$ at some $x$, any $\theta\in(\tilde\lambda_j(x),\tilde\lambda_i(x)]$ puts $x$ in $U_i(\theta)\setminus U_j(\theta)$. For Gaussians, $U_k(\theta)=[c_k-w_ks,c_k+w_ks]$ with $s=\sqrt{2\ln(1/\theta)}$, and one interval contains the other iff $|c_i-c_j|\le(w_j-w_i)s$. (d) For every $x$, some $i\in\sigma$ has $\tilde\lambda_i(x)\le\theta^*_\sigma\le\theta-u$, so $\prod_\sigma s_i(x)\le s_i(x)\le e^{-\nu u^2}$. $\square$

**Remark 8.1 (where $\nu$ comes from).** If activity is decided from a Poisson spike count in a boxcar window of length $w$ at rate $\lambda(x)\le(\theta-u)\max\lambda$, Bernstein's inequality for the Poisson count gives a false-positive probability $\le\exp(-u^2w\max\lambda/(2(1+u/3)))$, so $\nu\ge 3w\max\lambda/8$ for $u\le1$. Gaussian smoothing behaves similarly with an effective window; this is not proved here. The point is qualitative: errors are concentrated in a boundary layer of width $\sim1/\sqrt{w\max\lambda}$ around each field edge.

**Consequences.** (b) says the Type-1 part of the code across *all* thresholds is one filtered simplicial complex, with each simplex born at $\theta^*_\sigma$. Its persistence diagram is a threshold-free summary, and by (b)'s Lipschitz bound and the standard stability theorem for filtered complexes it moves by at most $\max_i\|\tilde\lambda_i-\tilde\lambda'_i\|_\infty$ in bottleneck distance. (c) says Type-2 relations have no such stability: for cells with distinct peaks, no containment survives every threshold. So "relations stable across thresholds" (a to-do in the place-cell results) is a meaningful criterion for Type 1 and an impossible one for Type 2, which instead should be reported with the threshold interval on which they hold.

## 6. Dependent bins and calibration

M1 assumes independent bins. Real bins are not: with 50 ms bins, Gaussian smoothing at σ = 0.2 s, and place-field traversals of about a second, each "event" spans tens of bins.

**Theorem 9 (Proved here).** (a) Let $Y_1,\dots,Y_T\in\{0,1\}$ be $m$-dependent ($\{Y_s\}_{s\le k}$ independent of $\{Y_t\}_{t\ge k+m+1}$ for all $k$), $O=\sum_tY_t$, $\mu_c=\mathbb E\sum_{t\equiv c\ (m+1)}Y_t$. Then for $0<a<1$,
$$\Pr(O\le a\,\mathbb EO)\le\sum_{c=0}^{m}e^{-\mu_c h(a)}\le(m+1)\exp\!\Big(-h(a)\min_c\mu_c\Big).$$
(b) If violations arrive in clumps — $O=L\cdot N$ with $N\sim\mathrm{Poisson}(E/L)$, so $\mathbb EO=E$ — then $\Pr(O=0)=e^{-E/L}$, while the Poisson p-value used by the pipeline at $O=0$ is $e^{-E}$.

*Proof.* (a) Within a residue class mod $m+1$, indices differ by at least $m+1$, so the variables are mutually independent. If $O\le a\sum_c\mu_c$, then $O_c\le a\mu_c$ for some class $c$. For a sum of independent Bernoullis with mean $\mu_c$, $\mathbb Ee^{-sO_c}=\prod(1-p_t+p_te^{-s})\le\exp(\mu_c(e^{-s}-1))$, so the Poisson Chernoff bound of Theorem 1(ii) applies: $\Pr(O_c\le a\mu_c)\le e^{-\mu_ch(a)}$. Take a union bound. (b) $O=0$ iff $N=0$. $\square$

(a) restores exponential consistency rates (Theorem 1) for $m$-dependent bins, with the effective sample size divided by $m+1$. (b) shows the calibration problem: with clumps of $L=10$ bins and $E=10$ expected violations, the pipeline reports $p=4.5\times10^{-5}$ for zero violations, but zero violations happen by chance with probability $e^{-1}=0.37$.

**Checked numerically** (`checks.py`, check 2). Ten *independent* neurons, each a two-state Markov chain with $\Pr(\text{on})=0.05$, 4000 bins, `max_ratio=0.3`, `alpha=1e-3`, 20 repetitions. Share of the 45 pairs falsely accepted as disjoint: **0.000** with independent bins, **0.036** with mean on-episodes of 5 bins, **0.214** with 20-bin (1 s) episodes.

This does not undo the place-cell results: the recall comparisons used a circular-shift null that keeps each cell's autocorrelation, and recall was well above that null. It does mean the per-relation p-values are not valid as stated, and that "detectable" relations (Proposition 2) need roughly $L$ times more data than the formula says, where $L$ is the typical episode length in bins. Remedies, in order of simplicity: count *episodes* (runs of the violating pattern) instead of bins; subsample bins at a spacing beyond the autocorrelation time (valid by (a)); or compute per-relation p-values from circular shifts.

## 7. Audit record

Self-review on 1 December 2026 (not an independent audit: the same model wrote and reviewed the proofs), following the `mathbox:proof-audit` checklist. Each proof was re-derived from the definitions in Section 0; edge cases checked: $q_f=0$ and $\pi_f=0$ in Theorem 1, $|\sigma|=2$ in Theorem 3(b), Type-3 and constant divisors in Theorem 4, all divisors and all relations vanishing on the kept faces in Proposition 7. Corrections made during the audit: added the hypotheses $a_i>0$, $\delta_i<1$, $\pi_f>0$ to Theorem 3; completed the list of divisors and kept faces in Proposition 7; checked the local-obstruction characterisation against the source (Theorem 1.3 of arXiv:1508.00150v4). External leaves: Curto et al. 2013 (Lemma 4.2, Theorem 4.3; used as stated in later papers, not re-read), Curto et al. 2017 (checked), the persistence stability theorem (cited, used only in a remark). Verdict: all numbered results are **proved as written** under their stated hypotheses; the items in Section 8 below are not claimed.

## 8. What is not proved

- **Validity of the Poisson p-value with independent bins.** The Poisson CDF with a plug-in mean is used for binomial counts. Check 2 shows good calibration in one setting, but no inequality is proved here; an Anderson–Samuels-type comparison of binomial and Poisson lower tails, plus control of the plug-in $\hat E_f$, would settle it.
- **Shared noise.** All results assume noise independent across cells given the stimulus. Lap-wide gain changes and theta-phase effects violate this. *Conjecture:* Theorem 3(a) survives with $\varepsilon_i$ replaced by its lap-averaged value, while for Type 2 shared dropout *helps* (if $i$ and $j$ drop out together, violations of $U_i\subseteq U_j$ are rarer).
- **Gaussian smoothing as noise.** Remark 8.1 is proved for boxcar windows only.
- **Persistence stability for Type 1** uses the standard stability theorem for filtrations, cited not re-proved, and the claim that the filtration of Theorem 8(b) is what the data estimate is not proved (the data see $\mu$-weighted, noisy versions).
