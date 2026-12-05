# Which loops in a co-firing barcode are real? A confidence band (T4)

*Math track, 4 December 2026. Written by the thread that proved these results; **not yet independently reviewed** (the review goes to a separate thread). Status labels follow `research/EVIDENCE.md`. Checks: `docs/theory/barcode_band_checks.py` (B1–B7, about 25 s, prints ALL PASS). Builds on [loop-recovery.md](loop-recovery.md) (T1, the window, P3), [intrinsic-dimension.md](intrinsic-dimension.md) (T2) and W8's estimator ([embedding-dimension.md](embedding-dimension.md) §2); answers T4 of [embeddability-framing.md](embeddability-framing.md) §5.2.*

---

## What we learned and what it means (plain language)

**The question.** The project draws a *barcode* of the co-firing complex: as the co-firing threshold is lowered, groups of cells join the complex, and loops appear and later fill in. Each loop is a bar. On real data the barcode is computed from a finite, noisy recording. Which bars would still be there with unlimited data, and which are accidents of this recording?

**Answer 1: a guaranteed count, not just a picture.** From the data we compute, for every group of up to $m$ cells, a range that contains that group's true co-firing ratio, *for all groups at once* with probability at least 95%. From these ranges two numbers follow for any two thresholds $s>t$: a **certified count** ("with unlimited data there would be *at least* this many loops alive all the way from $s$ down to $t$") and a **possible count** ("at most this many"). The guarantee is exact for any recording length when time bins are independent (Theorem B2); it uses no approximation. The thresholds may be chosen after looking at the data, because one probability statement covers all of them. When bins come in laps or runs (dependent bins), a lap bootstrap gives an approximate band; in simulation on a ring its coverage was 0.86 to 0.91 at a nominal 0.90 (four seeds), while a bootstrap that ignores the laps covered only 0.51 to 0.53.

**Answer 2: "real in the data" is not "real in the world".** The band certifies bars of the *population* filtration: what the barcode would look like with unlimited data from the same cells. That barcode can itself contain loops that are not in the stimulus space. Four firing fields that are intervals on a line produce a loop that lives from co-firing ratio 1.073 down to 0.479; with a million bins the band certifies it (certified count 1, possible count 1), yet a line has no loop (Proposition P5). On a torus tiled by 16 discs, 15 such false loops (from thin diagonal overlaps) are certified next to the 2 true ones. The theorem that separates the two cases is Theorem B4: when the fields form a good cover and the thresholds lie inside T1's *window*, the population count is exactly the number of loops of the space, and the certified and possible counts pin it (simulated ring: 1 loop; torus: 2 loops and 1 hollow, with 50% dropout and false positives). Outside the window, long certified bars can be false. The window is not visible in the barcode, so a "loop of the stimulus space" claim needs the band *and* evidence that the thresholds sit in the window (T1's conditions, or T5, still open).

**Answer 3: dropout costs data, not correctness; rare groups cost the most.** Independent dropout does not move the population barcode at all (P3), but it shrinks the counts, so the band widens: with 70% dropout the band half-width at 50,000 bins was 0.55 instead of 0.19 (log scale). The band is widest for groups of cells that rarely fire together, which is why we use a band whose width depends on the level (a box) rather than a single width: on the torus, a single width was nearly useless at 40,000 bins (half-width 4.26 out of a maximum 4.61), while the box pinned the torus at 500,000 bins.

**What this means for the project.**

1. The tool's barcode figure can carry, next to each long bar, a certified count with a stated probability, valid at any recording length for independent bins.
2. A certified bar is a statement about the recorded population, not about the shape of the stimulus space. Headlines about loops ("head direction is a circle", "the taste map has a hole") need the window evidence of T1 as well. This makes T5 (when do false loops appear?) the next priority on the math track.
3. Recordings in laps need the lap bootstrap (approximate) or many laps (the exact lap version, Theorem B2′, is valid but very conservative at realistic sizes).
4. False positives change the population barcode itself (they narrow the window); dropout does not.

**Status.** Lemma S, Theorems B1, B2, B2′, B4 and Corollary B5: informal proofs (project), unreviewed. Corollary B1′ (bottleneck): cited stability theorem. Proposition B3 (bootstrap): asymptotic validity argued from cited bootstrap theory, finite-sample coverage computational. Proposition P5 and all numbers: computational, from the check script.

---

## Claims in this note

| ID | Claim | Status |
|---|---|---|
| S | Ranges for every ratio give ranges for every entry level; errors do not grow through the minimum or the clipping | informal proof (project); checked (B1a) |
| B1 | A box that covers the entry levels sandwiches the complexes, and bounds every persistent Betti number from below and above | informal proof (project); checked on random filtrations (B1b) |
| B1′ | A uniform band of half-width $\eta$ moves the barcode by at most $\eta$ in bottleneck distance | cited (stability theorem, applied); checked (B1c) |
| B2 | Chernoff (KL) intervals with a union bound give a finite-sample box at level $1-\alpha$ for i.i.d. bins | informal proof (project) from Hoeffding's inequality (cited); checked (B2) |
| B2′ | Empirical Bernstein intervals give a finite-sample box for i.i.d. laps of equal length | informal proof (project) from Maurer and Pontil 2009, Theorem 4 (cited, statement read); checked (B2′), very conservative |
| B3 | The lap bootstrap band is asymptotically valid as the number of laps grows | informal proof sketch from cited bootstrap theory (van der Vaart 1998, Ch. 23, not re-read); coverage computational (B3) |
| B4 | Under T1's conditions, inside the window the population persistent Betti number equals $\beta_k$ of the covered region; the box pins it | informal proof (project), from T1 (reviewed) and Lemma W; checked (B4) |
| B5 | On the box event, W8's witnesses built from decided sets are valid for $\Delta_r$ simultaneously | informal proof (project); not checked numerically |
| P5 | Four intervals on a line: a false loop $[0.479,1.073)$ above the window is certified; 16-disc torus: 15 false loops certified | computational (exact population on a grid, simulation) |
| — | Dropout leaves the population barcode unchanged and widens the band | P3 (proof-reviewed) plus computation (B6) |

---

## 1. Definitions

The setting is that of [loop-recovery.md](loop-recovery.md) §1. We repeat what is used.

**Definition 1.1 (data, population quantities).** A recording is a sequence of time bins $t=1,\dots,T$; in each bin a binary vector $X_t\in\{0,1\}^n$ says which of the $n$ cells fired. The bins are identically distributed (stationary) with
$$q_\rho=\Pr(X_{t,i}=1\ \forall i\in\rho),\qquad p_i=q_{\{i\}},$$
for sets $\rho\subseteq[n]$; we assume $p_i>0$ for every cell. For $|\rho|\ge2$ the **expected co-firing** is $e_\rho=\frac1{|\rho|}\sum_{i\in\rho}p_i\,q_{\rho\setminus i}$ and the **ratio** is $\nu_\rho=q_\rho/e_\rho$, with the convention $\nu_\rho=0$ when $e_\rho=0$. (These are W8's facet ratios; for a pair, $\nu_{ij}=q_{ij}/(p_ip_j)$ is the lift.) The plug-in estimates $\hat q_\rho=O_\rho/T$, $\hat e_\rho$, $\hat\nu_\rho$ use the counts $O_\rho=\#\{t:X_{t,i}=1\ \forall i\in\rho\}$.

**Definition 1.2 (the family, entry levels, the filtration).** Fix a largest group size $m\ge2$. The **family** $\mathcal F_m$ is the set of all $\rho\subseteq[n]$ with $1\le|\rho|\le m$; it has $N_m=\sum_{k=1}^m\binom nk$ members. The **entry level** of $\sigma\in\mathcal F_m$ is
$$g(\sigma)=\min\{\nu_\rho:\ \rho\subseteq\sigma,\ |\rho|\ge2\}\quad(|\sigma|\ge2),\qquad g(\{i\})=+\infty .$$
It is monotone: $\tau\subseteq\sigma\Rightarrow g(\tau)\ge g(\sigma)$. For a threshold $r$ the **population complex** is $K(r)=\{\sigma\in\mathcal F_m:\ g(\sigma)>r\}$, a simplicial complex; it is exactly T1's $\Delta_r^{\le m}$. As $r$ decreases the complexes grow: this is the **co-firing filtration**. The plug-in entry level $\hat g$ and complexes $\hat K(r)$ use $\hat\nu$.

**Definition 1.3 (bars, persistent Betti numbers).** For $s\ge t$ and $k\ge0$ the **persistent Betti number** is
$$\beta_k^{s\to t}=\operatorname{rank}\big(H_k(K(s);\mathbb F)\to H_k(K(t);\mathbb F)\big),$$
the map induced by the inclusion $K(s)\subseteq K(t)$, over a field $\mathbb F$ (the code uses GF(2)). By the structure theorem for persistence of a finite filtration (cited: Zomorodian and Carlsson 2005, not re-read here), the filtration has a **barcode**, a finite multiset of bars; a $k$-bar written $[d,b)$ is born at threshold $b$ (as $r$ falls past $b$) and dies at $d<b$, and, because $K(r)$ uses a strict inequality, the class is present in $K(r)$ exactly for $d\le r<b$. So $\beta_k^{s\to t}$ counts the $k$-bars $[d,b)$ with $d\le t\le s<b$: those alive at both levels. In words: $\beta_k^{s\to t}$ is the number of $k$-dimensional holes that exist at threshold $s$ and are still unfilled at $t$.

**Definition 1.4 (log scale, floor and cap).** Errors in ratios are relative, so we measure levels on a log scale. Fix a **floor** $0<c<1$ and a **cap** $C>1$ and put $\varphi(x)=\log\min(\max(x,c),C)$. On this scale everything with entry level $\le c$ enters together at $\log c$ (so the last complex is all of $\mathcal F_m$), and vertices enter at $\log C$. The **log-length** of a bar $[d,b)$ is $\varphi(b)-\varphi(d)$. The checks use $c=0.2$, $C=20$.

**Definition 1.5 (box, confidence box, uniform band).** A **box** is a pair of functions $g_{\rm lo}\le g_{\rm hi}$ on $\mathcal F_m$; it **covers** $g$ if $g_{\rm lo}\le g\le g_{\rm hi}$ everywhere. A **confidence box at level $1-\alpha$** is a box computed from the data with $\Pr(\text{it covers }g)\ge1-\alpha$. A **uniform band of half-width $\eta$** is the event $|\varphi(\hat g(\sigma))-\varphi(g(\sigma))|\le\eta$ for all $\sigma\in\mathcal F_m$.

**Definition 1.6 (certified and possible counts).** For a box and $s\ge t$, write $K_{\rm lo}(r)=\{\sigma:g_{\rm lo}(\sigma)>r\}$ and $K_{\rm hi}(r)=\{\sigma:g_{\rm hi}(\sigma)>r\}$ (complexes, since $g_{\rm lo},g_{\rm hi}$ will be monotone). The **certified count** is
$$\underline\beta_k^{s\to t}=\operatorname{rank}\big(H_k(K_{\rm lo}(s))\to H_k(K_{\rm hi}(t))\big),$$
defined because $K_{\rm lo}(s)\subseteq K_{\rm hi}(s)\subseteq K_{\rm hi}(t)$. When $K_{\rm hi}(s)\subseteq K_{\rm lo}(t)$ the **possible count** is $\overline\beta_k^{s\to t}=\operatorname{rank}\big(H_k(K_{\rm hi}(s))\to H_k(K_{\rm lo}(t))\big)$; otherwise it is undefined (no upper bound).

**Definition 1.7 (window; from T1).** For the nerve $\Delta$ of the visited fields, $\nu^{\rm out}_m=\max\{\nu_\sigma:\sigma$ a minimal non-face of $\Delta$, $|\sigma|\le m\}$ ($0$ if none) and $\nu^{\rm in}_m=\min\{\nu_\sigma:\sigma\in\Delta,\ 2\le|\sigma|\le m\}$. The **window** is $(\nu^{\rm out}_m,\nu^{\rm in}_m)$ ([loop-recovery.md](loop-recovery.md) §1, Lemma W).

---

## 2. Boxes give sandwiches (deterministic)

**Lemma S (informal proof, project).** Suppose $\ell_\rho\le\nu_\rho\le h_\rho$ for every $\rho\in\mathcal F_m$ with $|\rho|\ge2$, and define $g_{\rm lo},g_{\rm hi}$ from $\ell,h$ exactly as $g$ is defined from $\nu$. Then $g_{\rm lo}$ and $g_{\rm hi}$ are monotone and $g_{\rm lo}\le g\le g_{\rm hi}$. Moreover, for any $\nu,\nu'$: $\max_\sigma|\varphi(g(\sigma))-\varphi(g'(\sigma))|\le\max_\rho|\varphi(\nu_\rho)-\varphi(\nu'_\rho)|$.

*Proof.* A minimum of a fixed family of numbers is non-decreasing in each of them, so $\ell\le\nu\le h$ termwise gives $\min_{\rho\subseteq\sigma}\ell_\rho\le\min_{\rho\subseteq\sigma}\nu_\rho\le\min_{\rho\subseteq\sigma}h_\rho$. Monotonicity: for $\tau\subseteq\sigma$ the minimum defining $g(\sigma)$ runs over a superset of the family defining $g(\tau)$. For the second claim, $\varphi$ is non-decreasing, so $\varphi(\min_\rho a_\rho)=\min_\rho\varphi(a_\rho)$, and $|\min_\rho x_\rho-\min_\rho y_\rho|\le\max_\rho|x_\rho-y_\rho|$ (if the left minimum is attained at $\rho_0$ then $\min y-\min x\le y_{\rho_0}-x_{\rho_0}$, and symmetrically). $\square$

**Theorem B1 (sandwich; informal proof, project).** Let $(g_{\rm lo},g_{\rm hi})$ be monotone and cover $g$. Then for all thresholds $r$, all $s\ge t$ and all $k$:

- (a) $K_{\rm lo}(r)\subseteq K(r)\subseteq K_{\rm hi}(r)$;
- (b) $\underline\beta_k^{s\to t}\le\beta_k^{s\to t}$;
- (c) if $K_{\rm hi}(s)\subseteq K_{\rm lo}(t)$, then $\beta_k^{s\to t}\le\overline\beta_k^{s\to t}$.

*Proof.* (a) $g_{\rm lo}(\sigma)>r\Rightarrow g(\sigma)>r\Rightarrow g_{\rm hi}(\sigma)>r$. (b) By (a) and $K(s)\subseteq K(t)$ we have inclusions $K_{\rm lo}(s)\subseteq K(s)\subseteq K(t)\subseteq K_{\rm hi}(t)$. Homology is a functor, so the map $H_k(K_{\rm lo}(s))\to H_k(K_{\rm hi}(t))$ is the composite $H_k(K_{\rm lo}(s))\to H_k(K(s))\to H_k(K(t))\to H_k(K_{\rm hi}(t))$, and the rank of a composite of linear maps is at most the rank of each factor, in particular of the middle one. (c) Now $K(s)\subseteq K_{\rm hi}(s)\subseteq K_{\rm lo}(t)\subseteq K(t)$, so $H_k(K(s))\to H_k(K(t))$ factors through $H_k(K_{\rm hi}(s))\to H_k(K_{\rm lo}(t))$ and its rank is at most $\overline\beta_k^{s\to t}$. $\square$

*Remark (why this is the right form).* All of (a)–(c) hold at once, for every $r,s,t,k$, on the single event "the box covers $g$". So a user may look at the data, pick the thresholds where the barcode is interesting, and still quote the probability of the box. The box is **level-adaptive**: a group of cells that rarely fires has a wide range, but it only matters near its own level.

**Corollary B1′ (uniform band; bottleneck distance).** If $|\varphi\circ\hat g-\varphi\circ g|\le\eta$ on $\mathcal F_m$, then (i) on the log scale, $\hat K(u+\eta)\subseteq K(u)\subseteq\hat K(u-\eta)$ for every level $u$ (informal proof, project: as in (a)); (ii) the barcodes of $\varphi\circ g$ and $\varphi\circ\hat g$ are within bottleneck distance $\eta$ (**cited**: stability theorem of Cohen-Steiner, Edelsbrunner and Harer 2007 in its form for two filtrations of one finite complex, as applied in [persistent-canonical-form.md](persistent-canonical-form.md) Theorem 2(b); both filtrations are of the same complex $\mathcal F_m$ by monotone functions). Consequently every estimated bar of log-length $>2\eta$ is matched to a population bar of positive length, and every population bar of log-length $>2\eta$ appears in the estimate. A uniform band is the box $g_{\rm lo}=\varphi^{-1}(\varphi(\hat g)-\eta)$, $g_{\rm hi}=\varphi^{-1}(\varphi(\hat g)+\eta)$ (on the clipped scale), so Theorem B1 applies to it too.

*Checked (B1, 60 random filtrations on 5–7 cells, $m=3$):* Lemma S never failed; the rank sandwich held in every case (and was tight in 178 cases); the largest bottleneck distance was 0.996 $\eta$, and the bound $\eta/2$ failed in 86 of 120 diagrams, so the check can fail.

---

## 3. Finite-sample boxes

**Theorem B2 (KL box for independent bins; informal proof, project).** Assume the bins $X_1,\dots,X_T$ are i.i.d. (any joint law of the $n$ cells within a bin: M1 is not needed). For $\alpha\in(0,1)$ and every $\rho\in\mathcal F_m$ let
$$I_\rho=\Big\{q\in[0,1]:\ T\,\mathrm{KL}(\hat q_\rho\,\|\,q)\le\log\frac{2N_m}{\alpha}\Big\}=[L_\rho,U_\rho],\qquad \mathrm{KL}(a\|q)=a\log\frac aq+(1-a)\log\frac{1-a}{1-q}.$$
Put, for $|\rho|\ge2$,
$$\ell_\rho=\frac{L_\rho}{\frac1{|\rho|}\sum_{i\in\rho}U_iU_{\rho\setminus i}},\qquad h_\rho=\frac{U_\rho}{\frac1{|\rho|}\sum_{i\in\rho}L_iL_{\rho\setminus i}}\quad(h_\rho=+\infty\text{ if the denominator is }0),$$
with $U_i=U_{\{i\}}$, $L_i=L_{\{i\}}$, and let $(g_{\rm lo},g_{\rm hi})$ be built from $(\ell,h)$ as in Lemma S. Then $\Pr\big(g_{\rm lo}\le g\le g_{\rm hi}\text{ on }\mathcal F_m\big)\ge1-\alpha$, for every $T\ge1$. The plug-in $\hat g$ always lies in the box.

*Proof.* (1) *One set.* $O_\rho\sim\mathrm{Binomial}(T,q_\rho)$. By Hoeffding's inequality in its relative-entropy form (**cited**: Hoeffding 1963, Theorem 1; classical, not re-read here), $\Pr(\hat q_\rho\ge a)\le e^{-T\,\mathrm{KL}(a\|q_\rho)}$ for $a\ge q_\rho$ and $\Pr(\hat q_\rho\le a)\le e^{-T\,\mathrm{KL}(a\|q_\rho)}$ for $a\le q_\rho$. Let $\lambda=\log(2N_m/\alpha)/T$. If $q_\rho>U_\rho$ then $\hat q_\rho<q_\rho$ and $\mathrm{KL}(\hat q_\rho\|q_\rho)>\lambda$; since $a\mapsto\mathrm{KL}(a\|q_\rho)$ is continuous and decreasing on $[0,q_\rho]$, this event is $\{\hat q_\rho\le a^*\}$ for the $a^*<q_\rho$ with $\mathrm{KL}(a^*\|q_\rho)=\lambda$ (or empty if there is none), of probability at most $e^{-T\lambda}=\alpha/(2N_m)$. The case $q_\rho<L_\rho$ is symmetric. So $\Pr(q_\rho\notin I_\rho)\le\alpha/N_m$. (2) *All sets.* By the union bound, all $N_m$ intervals hold at once with probability $\ge1-\alpha$. (3) *Ratios.* On that event, $e_\rho$ is a sum of products of nonnegative numbers each lying in its interval, so $\frac1{|\rho|}\sum L_iL_{\rho\setminus i}\le e_\rho\le\frac1{|\rho|}\sum U_iU_{\rho\setminus i}$ (the sets $\{i\}$ and $\rho\setminus i$ are in $\mathcal F_m$). Hence $\ell_\rho\le\nu_\rho\le h_\rho$ when $e_\rho>0$; when $e_\rho=0$, every $q_{\rho\setminus i}=0$ (all $p_i>0$), so $q_\rho=0$ and $\nu_\rho=0$; then $O_\rho=0$ almost surely, so $\hat q_\rho=0$, $L_\rho=0$ and $\ell_\rho=0=\nu_\rho\le h_\rho$. (4) Lemma S. *Plug-in:* $\hat q_\rho\in I_\rho$ ($\mathrm{KL}(\hat q\|\hat q)=0$), and the same interval arithmetic gives $\ell_\rho\le\hat\nu_\rho\le h_\rho$. $\square$

*Remarks.* (i) The box is conservative: the union bound ignores the strong positive dependence among the counts. (ii) It needs independent bins. Binned spike trains from an animal running laps are not independent; the check's control (B2) shows the coverage check can fail: computing the box as if there were 20 times more bins misses the population in 200 of 200 runs on the ring. (iii) The width of $I_\rho$ is roughly $\sqrt{2\lambda\,q_\rho}$ for small $q_\rho$, so a relative error in $q_\rho$ of about $\sqrt{2\log(2N_m/\alpha)/(Tq_\rho)}$: *heuristic, not proved as a sample-size statement*. Certifying a bar of log-length $\ell$ therefore needs, roughly, $Tq\gtrsim8\log(2N_m/\alpha)/\ell^2$ co-firing bins for the rarest group whose ratio sits near the bar's ends.

*Checked (B2):* on the ring of 8 arcs ($\varepsilon=0.01$, dropout $0.5$, $T=20{,}000$) and on the four intervals (dropout $0.3$, $T=20{,}000$), the box missed the population in 0 of 200 runs each (allowed 10), and the plug-in was always inside.

**Theorem B2′ (empirical Bernstein box for laps; informal proof, project).** Suppose the recording consists of $\Lambda\ge2$ laps of equal length $L$, the laps are i.i.d. (bins within a lap may depend on each other arbitrarily), and $q_\rho$ is the expected per-bin co-firing frequency, i.e. $q_\rho=\mathbb E[Y_\rho]$ for the per-lap fraction $Y_\rho=O^{\rm lap}_\rho/L\in[0,1]$. Let $\bar Y_\rho$ and $V_\rho$ be the mean and the unbiased sample variance of $Y_\rho$ over laps, $\lambda'=\log(4N_m/\alpha)$, and
$$I'_\rho=\Big[\bar Y_\rho-w_\rho,\ \bar Y_\rho+w_\rho\Big]\cap[0,1],\qquad w_\rho=\sqrt{\frac{2V_\rho\lambda'}{\Lambda}}+\frac{7\lambda'}{3(\Lambda-1)} .$$
Then all $I'_\rho$ hold at once with probability $\ge1-\alpha$, and the box built from them as in Theorem B2 covers $g$.

*Proof.* Maurer and Pontil (2009), Theorem 4 (**cited**; statement read on ar5iv on 4 December 2026): for i.i.d. $Z_1,\dots,Z_\Lambda$ in $[0,1]$ and $\delta>0$, with probability $\ge1-\delta$, $\mathbb EZ-\bar Z\le\sqrt{2V_\Lambda\log(2/\delta)/\Lambda}+7\log(2/\delta)/(3(\Lambda-1))$, where $V_\Lambda=\frac1{\Lambda(\Lambda-1)}\sum_{i<j}(Z_i-Z_j)^2$ is the unbiased sample variance. Apply it to $Z=Y_\rho$ and to $Z=1-Y_\rho$ (same $V$) with $\delta=\alpha/(2N_m)$ each, then the union bound over $2N_m$ events and steps (3)–(4) of Theorem B2. $\square$

*Remark.* The second term of $w_\rho$ does not shrink with $q_\rho$, so for groups that rarely fire together the interval is wide. *Checked (B2′):* ring, 2222 laps of 90 bins ($T=199{,}980$): the box never missed (0/30) but the uniform half-width was 2.456, against a maximum of 4.605. Valid, but useful only with many thousands of laps.

---

## 4. The lap bootstrap (approximate)

**Definition 4.1 (lap bootstrap band).** Draw $\Lambda$ laps with replacement from the $\Lambda$ recorded laps, recompute every $\hat\nu^*_\rho$ (counts and bin totals summed over the drawn laps), and let $M^*=\max_{\rho\in\mathcal F_m,|\rho|\ge2}|\varphi(\hat\nu^*_\rho)-\varphi(\hat\nu_\rho)|$. The band half-width $\hat\eta$ is the $(1-\alpha)$ quantile of $M^*$ over $B$ resamples. By Lemma S, $\max_\rho|\varphi(\hat\nu_\rho)-\varphi(\nu_\rho)|\le\hat\eta$ implies the uniform band for $g$.

**Proposition B3 (asymptotic validity; informal proof sketch from cited theory, not reviewed).** Assume the laps are i.i.d. with bounded length, $n,m,c,C$ are fixed, every $p_i>0$, and no $\nu_\rho$ equals $c$ or $C$. Then $\Pr\big(\max_\rho|\varphi(\hat\nu_\rho)-\varphi(\nu_\rho)|\le\hat\eta\big)\to1-\alpha$ as $\Lambda\to\infty$ (and $B\to\infty$), provided some $\nu_\rho\in(c,C)$ has positive asymptotic variance; otherwise the coverage tends to 1.

*Sketch.* $\hat q_\rho$ is the ratio of two lap means (counts, bin totals), so $\hat\nu$ is a fixed function of a vector of lap means. For $\rho$ with $e_\rho>0$, $\varphi\circ\nu_\rho$ is continuously differentiable near the true mean vector (its derivative is 0 where $\nu_\rho<c$ or $\nu_\rho>C$, because $\varphi$ is constant there). For $\rho$ with $e_\rho=0$, every $q_{\rho\setminus i}$ is 0 (all $p_i>0$), so $O_{\rho\setminus i}=0$ in the data and in every resample, and that coordinate is identically 0. The multivariate CLT for i.i.d. lap means, the bootstrap CLT for the mean and the delta method for the bootstrap (**cited**: van der Vaart, *Asymptotic Statistics*, 1998, Chapter 23, Theorems 23.4 and 23.5; theorem numbers from memory, not re-read) give $\sqrt\Lambda(\varphi(\hat\nu)-\varphi(\nu))\rightsquigarrow G$ and the same limit for $\sqrt\Lambda(\varphi(\hat\nu^*)-\varphi(\hat\nu))$ conditionally, with $G$ centred Gaussian. The map $x\mapsto\max_\rho|x_\rho|$ is continuous, and $\max_\rho|G_\rho|$ has a continuous distribution function on $(0,\infty)$ when some coordinate has positive variance, so bootstrap quantiles converge (van der Vaart, Lemma 21.2/23.3, same caveat). We bootstrap $\nu$ and not $g$ because $g$ is a minimum, which is not differentiable at ties (symmetric rings and lattices have many ties), and bootstrapping a non-differentiable functional can fail. $\square$

*Measured (B3, computational).* Ring of 8 arcs, laps of 90 bins sweeping the circle, whole-lap silence 0.3 per cell, bin dropout 0.5, $\varepsilon=0.01$, 444 laps: coverage 0.910 over 300 runs at nominal 0.90 (median $\hat\eta=1.044$). Slow runs over one sixth of the ring (60 bins), whole-lap silence 0.5, 666 laps: lap bootstrap 0.877, **bin bootstrap 0.527** (it treats dependent bins as independent). Torus, 1000 straight runs of 40 bins: coverage 1.00 over 40 runs, but median $\hat\eta=4.262$ against a maximum 4.605: the uniform band is nearly vacuous because rare 4-cell groups dominate the maximum. Across three other seeds the ring coverages were 0.857 to 0.910. So the lap bootstrap is approximately calibrated on the ring, may undercover by a few points, and needs a level-adaptive version on the torus (open, §9).

---

## 5. What a certified bar means: the window and false loops

**Theorem B4 (window reading; informal proof, project).** Assume the setting of T1 ([loop-recovery.md](loop-recovery.md) §5): condition (G) (the visited fields are a good cover of their union $R$) and a nonempty window $\nu^{\rm out}_m<\nu^{\rm in}_m$ for the nerve $\Delta$. Then:

- (a) every critical value of $g$ lies outside the open window: $g(\sigma)\ge\nu^{\rm in}_m$ for $\sigma\in\Delta^{\le m}$ and $g(\sigma)\le\nu^{\rm out}_m$ for $\sigma\in\mathcal F_m\setminus\Delta$;
- (b) for $\nu^{\rm out}_m\le t\le s<\nu^{\rm in}_m$ and $0\le k\le m-2$: $\beta_k^{s\to t}=\beta_k(R)$; hence exactly $\beta_k(R)$ population $k$-bars span the window, and every other bar lies entirely at levels $\ge\nu^{\rm in}_m$ or entirely at levels $\le\nu^{\rm out}_m$;
- (c) on the event that a box covers $g$: $\underline\beta_k^{s\to t}\le\beta_k(R)$, and $\beta_k(R)\le\overline\beta_k^{s\to t}$ whenever the latter is defined.

*Proof.* (a) If $\sigma\in\Delta^{\le m}$, every $\rho\subseteq\sigma$ with $|\rho|\ge2$ is a face, so $\nu_\rho\ge\nu^{\rm in}_m$. If $\sigma\notin\Delta$ it contains a minimal non-face $\rho$ of $\Delta$ (vertices are faces since $p_i>0$ and, under T1's setting, $\mu(U_i)>0$), with $|\rho|\le|\sigma|\le m$, so $g(\sigma)\le\nu_\rho\le\nu^{\rm out}_m$. (b) By (a), $K(r)=\Delta^{\le m}$ for every $r\in[\nu^{\rm out}_m,\nu^{\rm in}_m)$ (Lemma W of T1 is the same statement), so $K(s)=K(t)$ and the map is the identity: $\beta_k^{s\to t}=\beta_k(\Delta^{\le m})=\beta_k(R)$ for $k\le m-2$ by steps 4–5 of T1's proof (nerve theorem, cited; skeleton). A bar alive at one level inside the window is alive at all of them, since no simplex enters strictly inside it. (c) Theorem B1(b),(c). $\square$

**Proposition P5 (certified is not true; computational).** (i) *Four intervals on a line* (framing note P4): $U_0=(0.582,0.608)$, $U_1=(0.022,0.654)$, $U_2=(0.614,0.673)$, $U_3=(0.555,0.882)$, uniform occupancy, dropout $0.3$, no false positives. The population barcode has one $H_1$ bar, $[0.479,1.073)$; the window is $(0,0.479)$; the nerve is contractible, and the population rank from $0.45$ to $0.25$ (inside the window) is 0. With $T=10^6$ i.i.d. bins the KL box gives a uniform half-width $\eta=0.064$ and certified count $\underline\beta_1^{0.95\to0.55}=1$, possible count $1$. (ii) *Torus, 16 discs of radius 0.22 on a $4\times4$ lattice*, dropout 0.5: 15 $H_1$ bars die at the diagonal level ($\approx0.66$); the population rank from 1.6 to 1.0 is 17 and the certified count with $T=200{,}000$ is 17, while $\beta_1$ of the torus is 2.

So a long, certified bar can be false topology. By Theorem B4(b) such bars live outside the window. The data do not show where the window is (it depends on which overlaps are real, i.e. on $\mu(U_\sigma)>0$, which the code sees only through $\nu$).

*Checked (B4):* ring of 8 equal arcs of length 0.3 ($\varepsilon=0.01$, dropout 0.5): window $(0.123,0.610)$, one population bar spans it, and the KL box with $T=100{,}000$ gives certified = possible = 1 on $[0.210,0.358]$ (the inner third of the window, log scale). Torus ($\varepsilon=0.005$, dropout 0.5): window $(0.120,0.700)$, population spanning bars $\{H_1:2,H_2:1\}$, certified = possible = $\{2,1\}$ on $[0.216,0.388]$ at $T=500{,}000$ (at $T=200{,}000$ the certified $H_1$ count was 1 in one seed: valid, not yet tight).

---

## 6. Dropout and false positives

- **Independent dropout** (P3, proof-reviewed): the population ratios, hence $g$ and the population barcode, do not depend on dropout rates; with false positives, $(\varepsilon,\delta)$ gives the same barcode as $(\varepsilon/(1-\delta),0)$ (P3′). The check confirms this exactly on the ring and torus (B6). The band widens because every count shrinks by $\prod_{i\in\rho}(1-\delta_i)$: mean KL half-width at $T=50{,}000$ on the ring was 0.190 without dropout and 0.551 with dropout 0.7 (same ratios). The caveats of [loop-recovery.md](loop-recovery.md) Remark 4 carry over: spike-level dropout and dropout that drifts over the session change the population barcode.
- **Whole-lap silence** of a cell (independent of the other cells and of the stimulus) also leaves the per-bin ratios unchanged (P3 with a lap-constant keep variable), but it makes bins dependent, which is why the lap bootstrap, not the bin bootstrap, is needed (B3).
- **False positives** move the population ratios and narrow the window: for the 8 equal arcs of B4 the lower end of the window rises from $0$ (no false positives) to $0.123$ at $\varepsilon=0.01$. The band certifies the barcode of the noisy population; how far that is from the noise-free one is a bias question (W8's E2 bounds, T5), not a sampling question.

---

## 7. Link to dimension (W8, T2)

**Corollary B5 (informal proof, project; not checked numerically).** On the event that a box covers $g$, for a fixed threshold $r$: every set with $g_{\rm lo}>r$ is a face of $\Delta_r^{\le m}$ and every set with $g_{\rm hi}\le r$ is not, simultaneously for all sets. Hence any of W8's witnesses (empty simplex, chordless cycle, octahedron; [embedding-dimension.md](embedding-dimension.md) §2) all of whose sets are decided in this sense is a witness for $\Delta_r$ with probability $\ge1-\alpha$, at finite $T$ (Theorem B2 for i.i.d. bins). The same holds for T2's link holes when every set on the vertex set involved is decided, because then $K_{\rm lo}(r)$ and $K_{\rm hi}(r)$ agree with $K(r)$ there.

*Proof.* Theorem B1(a) at the single level $r$; a witness is a statement about the induced subcomplex on its vertex set, which is determined by the decided sets. $\square$

This is a simultaneous alternative to W8's per-witness tests. It inherits the cost of the union bound, and it says nothing about whether $\Delta_r$ is the nerve (the four intervals give a chordless 4-cycle in $\Delta_r$ for $r\in(0.479,1.073)$, W8's E4 phenomenon).

---

## 8. Worked examples

**Worked example 1 (three head-direction cells, by hand).** Uniform occupancy on the circle; arcs $U_1=(0°,150°)$, $U_2=(120°,270°)$, $U_3=(240°,30°)$ (framing note worked example 1). Each arc has measure $5/12$, each pairwise overlap $1/12$, and no direction is in all three.

1. *Ratios.* $\nu_{12}=\nu_{13}=\nu_{23}=\dfrac{1/12}{(5/12)^2}=0.48$; $q_{123}=0$, so $\nu_{123}=0$.
2. *Entry levels.* $g(\{i\})=+\infty$; $g(\{i,j\})=0.48$; $g(\{1,2,3\})=\min(0.48,0.48,0.48,0)=0$.
3. *Filtration and barcode.* Above $0.48$: three separate vertices. At $0.48$ all three edges enter: a hollow triangle, one loop is born. The triangle has entry level $0$, so on the clipped scale ($c=0.2$) it enters only at the floor. The $H_1$ barcode is one bar $[0.2,0.48)$ (with the floor), log-length $\log(0.48/0.2)=0.875$. The $H_0$ barcode has two bars $[0.48,20)$ and one essential bar.
4. *A box.* Suppose the data gave the ranges $\nu_{ij}\in[0.356,0.648]$ (a factor $e^{\pm0.3}$) and $\nu_{123}\in[0,0.1]$. Then $g_{\rm lo}(\{i,j\})=0.356$, $g_{\rm hi}(\{1,2,3\})=\min(0.648,0.1)=0.1$. Take $s=0.3$, $t=0.2$. $K_{\rm lo}(0.3)$ contains the three edges (since $0.356>0.3$), a hollow triangle. $K_{\rm hi}(0.2)$ contains the three edges but not the triangle ($0.1\le0.2$), also a hollow triangle. The inclusion is the identity on a circle, so $\underline\beta_1^{0.3\to0.2}=1$: at least one population loop persists from 0.3 down to 0.2. Here $K_{\rm hi}(0.3)=K_{\rm lo}(0.2)$ = hollow triangle, so the possible count is also 1. As a uniform band: the bar's log-length 0.875 exceeds $2\eta$ for any $\eta<0.4375$.
5. *Is it the true loop?* The window of this cover is $(0,0.48)$ (the only minimal non-face, $\{1,2,3\}$, has $\nu=0$; the faces have $0.48$), the arcs are at most half the circle (L1, good cover), and $[0.2,0.3]$ lies inside the window, so by Theorem B4 the certified loop is the circle's loop.

(The ratios and the bar are checked in B7a; the ranges in step 4 are illustrative, not computed from data.)

**Worked example 2 (a certified false loop, end to end).** The four intervals of Proposition P5, with each cell dropping 30% of its active bins.

1. *Ratios* (exact, framing note P4): $\nu_{01}=1.582$, $\nu_{03}=\nu_{23}=3.058$, $\nu_{12}=1.073$, $\nu_{13}=0.479$, $\nu_{013}=2.836$, $\nu_{123}=2.135$; the sets $\{0,2\}$, $\{0,1,2\}$, $\{0,2,3\}$ never co-occur ($\nu=0$). Dropout does not change them (P3).
2. *Entry levels.* Edges at their ratios; $g(\{0,1,3\})=\min(1.582,3.058,0.479,2.836)=0.479$; $g(\{1,2,3\})=\min(1.073,0.479,3.058,2.135)=0.479$.
3. *Barcode.* Edges $03$, $23$ enter at $3.058$, $01$ at $1.582$, $12$ at $1.073$: the cycle $0\!-\!1\!-\!2\!-\!3\!-\!0$ closes at $1.073$ and a loop is born. At $0.479$ edge $13$ and both triangles enter together and fill it. $H_1$ bar $[0.479,1.073)$, log-length $\log(1.073/0.479)=0.807$.
4. *Band.* With $T=10^6$ bins the KL box (level 0.95) has uniform half-width $\eta=0.064<0.807/2$; in box terms the certified and possible counts from $0.95$ to $0.55$ are both 1 (B5a).
5. *Window.* The nerve (sets that share a point) has faces $01,03,12,13,23,013,123$ and minimal non-face $02$ ($\nu=0$), so the window is $(0,0.479)$. The bar lies entirely above it. Inside the window the complex is the nerve, which is contractible: no loop. The certified loop is a property of the ratio filtration, not of the line.

---

## 9. Check map, not done, and open

| Check | What it tests | Can fail because |
|---|---|---|
| B1a–c | Lemma S, Theorem B1(b)(c), Corollary B1′ on random filtrations | a wrong inequality direction or rank formula; control: $\eta/2$ is violated |
| B2 | Theorem B2 coverage (ring, four intervals) | a wrong interval or interval arithmetic; control: box as if 20× the bins misses |
| B2′ | Theorem B2′ coverage and width | a wrong constant |
| B3a–c | Proposition B3 coverage on ring and torus laps | undercoverage beyond tolerance 0.80; control: bin bootstrap must undercover |
| B4 | Theorem B4: spanning bars = $\beta_k(R)$; box pins it | wrong window, wrong rank, too-wide box |
| B5a–b | Proposition P5: certified false loops | if the false loop were not certified or were inside the window |
| B6 | P3 for the barcode; band widens with dropout | any dependence of $g$ on dropout |
| B7a | worked example 1 numbers | arithmetic |

**Not done, and open.**

1. *Level-adaptive band for lap data.* The uniform lap bootstrap is nearly vacuous on the torus; the exact lap box (B2′) is very conservative. A bootstrap box (per-set ranges) needs care: a studentized version undercovered badly near the floor $c$ in exploratory runs (not in the check script).
2. *The tool's filtration.* The report draws the barcode of the *flag* complex of the lap-conditioned lift (`neurocodes.topology.nerve_persistence`). Theorem B1 applies verbatim with $\mathcal F_m$ replaced by pairs (and the flag closure); B2 needs only $n+\binom n2$ intervals; but the lap-conditioned estimator is a different estimator and its band is not done.
3. *Window from data.* B4 needs the window, which is a property of unknown fields. Finding conditions under which no false bar can appear above a data-visible level is T5.
4. *Sample size.* Remark (iii) after B2 is a heuristic.
5. *Review.* All informal proofs here await an independent review in another thread; the van der Vaart theorem numbers and Hoeffding's Theorem 1 were not re-read.

## References

- Cohen-Steiner, D., Edelsbrunner, H., Harer, J. (2007). Stability of persistence diagrams. *Discrete Comput. Geom.* 37, 103–120. (Applied as in persistent-canonical-form.md Theorem 2.)
- Hoeffding, W. (1963). Probability inequalities for sums of bounded random variables. *J. Amer. Statist. Assoc.* 58, 13–30. (Theorem 1, relative-entropy form; not re-read.)
- Maurer, A., Pontil, M. (2009). Empirical Bernstein bounds and sample variance penalization. COLT 2009; arXiv:0907.3740. (Theorem 4; statement read on ar5iv, 4 December 2026.)
- van der Vaart, A. W. (1998). *Asymptotic Statistics*. Cambridge University Press. (Chapter 23; theorem numbers not re-read.)
- Zomorodian, A., Carlsson, G. (2005). Computing persistent homology. *Discrete Comput. Geom.* 33, 249–274. (Structure theorem; not re-read.)
- Project: [loop-recovery.md](loop-recovery.md), [intrinsic-dimension.md](intrinsic-dimension.md), [embedding-dimension.md](embedding-dimension.md), [embeddability-framing.md](embeddability-framing.md), [persistent-canonical-form.md](persistent-canonical-form.md).
