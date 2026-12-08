# Loops and hollows from noisy codes (T1) and dropout invariance (P3)

*Math track, 4 December 2026. Written by the thread that proved these results. **Independently reviewed 4 December 2026** ([review notes](../../research/reviews/2026-12-04-math-loop-recovery-review.md)): P3, P3′, L1–L3, N, W and T1 confirmed, no gap; the review's wording fixes (§4: P3 is about dropped *bins*, not spikes, and dropout must be stationary; the visited region must exist; lattice tori; conditional independence; K6 and K7 now assert what they print) were applied on 4 December 2026 without changing any conclusion. Status labels follow `research/EVIDENCE.md`; the review rows are in its "Independent reviews" table. Checks: `docs/theory/loop_recovery_checks.py` (K1–K7, about 35 s, prints ALL PASS). Builds on [embedding-dimension.md](embedding-dimension.md) (W8: estimator, Theorems E1, E2) and [embeddability-framing.md](embeddability-framing.md) (T1, P3, Section 6).*

---

## What we learned and what it means (plain language)

**The question.** If a set of neurons tiles some space with "blob-shaped" firing fields (a ring of head directions, the torus of grid-cell phases, a sphere), can we recover the *shape* of that space (how many loops, how many hollows) from noisy spike data alone, without knowing positions?

**Answer 1: yes, with two explicit conditions, on any space.** The project's co-firing estimator (W8) produces a simplicial complex. We proved that, as the recording gets longer, this complex has exactly the same loops and hollows as the region the fields cover, for a ring, a torus, a sphere, or any other space, provided

- the fields form a *good cover* (every overlap of fields is a single blob without holes), and the animal visits every part of the covered region; and
- the co-firing ratio threshold $r$ sits in a **window**: every real overlap must co-fire at more than $r$ times its baseline, and every combination of cells that never truly overlap must co-fire at no more than $r$ times its baseline.

We give simple geometric rules for the good-cover part: arcs on a circle at most half the circle; discs on the torus narrower than half the torus; caps on a sphere smaller than a hemisphere.

**Answer 2: independent dropout costs data, not correctness.** If each cell independently misses some of the *time bins* in which it should be active (even 70% of them), the co-firing ratios the method uses are *exactly* unchanged. So the window, the estimated complex it converges to, and the loops it finds are all unchanged; dropout only means a longer recording is needed. Two conditions matter. The unit that is dropped is a whole active time bin, not a single spike: if single spikes are lost and a bin can hold several spikes, a bin near the field centre (many spikes) survives more often than a bin at the field edge (one spike), so the loss depends on the stimulus, overlaps thin out, and a loop can be lost (review R1–R2). And the dropout rate must be steady over the session: a cell that drops more bins in the first half than in the second changes the ratios (review R3). Dropout shared by all cells (a silent lap), dropout that depends on where the animal is, and activity outside the field (false positives) also change the ratios. Even more precisely, a cell that misses a fraction $\delta$ of its active bins and fires falsely at rate $\varepsilon$ behaves, for these ratios, exactly like a cell with no dropout and false-positive rate $\varepsilon/(1-\delta)$: dropout matters only by making false positives relatively more common.

**Answer 3: the torus example in the framing note is a warning.** Nine discs on a $3\times3$ grid of the torus (Section 6 of the framing note) do form a good cover with the shape of a torus. But their diagonal overlaps are tiny slivers, so at the threshold the project normally uses ($r=0.3$) the estimator sees a grid of ten false loops instead of a torus, and it does so with or without dropout. Thresholds that work exist only below about 0.016, and with a false-positive rate of 0.3% per time bin there is no working threshold at all. With sixteen discs on a $4\times4$ grid the window is wide and the torus is recovered in every simulated run.

**What this means for the project.**

1. The head-direction and grid-cell step of the tool can report Betti numbers (pieces, loops, hollows) with a theorem behind them, *provided* the report also says that the result is conditional on the window conditions, which depend on the fields' overlaps and on the false-positive rate.
2. Thin overlaps are the main failure mode, not dropout. A data set with few cells whose fields barely overlap can show *false loops* in a perfectly correct analysis. More cells with generous overlaps fix this; so does looking across thresholds (a barcode), which is the next step (T4, T5).
3. To see a hollow (the torus's $\beta_2$, a sphere) the estimator must look at groups of 4 cells (`max_size=4`); to see loops, groups of 3 are enough. Betti numbers in degree $m-1$ or higher from a run with `max_size=m` mean nothing.
4. False positives (cells firing outside their fields) are the noise to worry about and to measure.

**Status.** Theorem T1, Proposition P3 and the lemmas: informal proofs (project), confirmed by an independent in-project review on 4 December 2026 ([review notes](../../research/reviews/2026-12-04-math-loop-recovery-review.md)). The nerve theorem: cited. The numbers (window widths, Betti numbers of examples, simulation success rates): computational, from the check script.

---

## Claims in this note

| ID | Claim | Status |
|---|---|---|
| P3 | Independent dropout leaves every ratio $\nu_\sigma$ and every pairwise lift unchanged | informal proof (project); checked exactly on 300 random laws (K3) |
| P3′ | Bit-flip noise $(\varepsilon,\delta)$ has the same ratios as $(\varepsilon/(1-\delta),0)$ | informal proof (project); checked (K4) |
| L1–L3 | Arcs $\le$ half circle; torus discs of radius $<1/4$ (convex sets of diameter $<1/2$); caps of angular radius $<\pi/2$: good covers | informal proof (project); checked with controls (K1) |
| N | Full-support occupancy: the code's complex equals the nerve of the visited fields | informal proof (project) |
| W | $\Delta_r^{\le m}=\Delta^{\le m}$ iff the threshold lies in the window | informal proof (project); checked (K5) |
| T1 | Estimated complex recovers $H_k$ of the covered visited region, $k\le m-2$ | informal proof (project), from E1, E2 (W8, informal proofs) and the nerve theorem (cited); checked in simulation (K6) |
| C1 | 9-disc torus ($r_{\rm disc}=0.24$): at $r=0.3$, $\Delta_r$ is the $3\times3$ torus grid graph, Betti $(1,10,0)$, for every dropout level | computational (exact nerve, grid integration) plus P3 |
| — | Nerve theorem for good open covers of paracompact spaces | cited (secondary: nLab "nerve theorem", which attributes it to Borsuk 1948, Weil 1952, McCord 1967 and reviews it as Hatcher, *Algebraic Topology*, Cor. 4G.3; Hatcher not re-read here) |

---

## 1. Definitions

Everything is in the setting of W8 ([embedding-dimension.md](embedding-dimension.md) §§1–3) and the observation model M1 ([statistical-canonical-form.md](statistical-canonical-form.md) §0).

- **Stimulus space and occupancy.** $X$ is a metrizable topological space (a circle, a torus, a sphere, an arena). The **occupancy** $\mu$ is a Borel probability measure on $X$: the long-run fraction of time bins spent in each region.
- **Visited region.** An open set $V\subseteq X$ with $\mu(X\setminus V)=0$ such that $\mu(G)>0$ for every nonempty open $G\subseteq V$. In words: the animal spends no time outside $V$, and spends some time near every point of $V$. (Example: uniform occupancy on the circle, $V=$ the whole circle.) *Such a $V$ must exist; it does not when occupancy lives on a lower-dimensional set* (grid-cell phases visited only along a linear track; a 2-D arena inside a 3-D stimulus space). In that case replace $X$ by the support $S$ of $\mu$ and take $V=S$ (for separable metrizable $X$, $\mu(X\setminus S)=0$ and every relatively open subset of $S$ has positive measure); everything below then applies to the traces $U_i\cap S$, and condition (G) of T1 must hold for those traces, which it often does not (a grid field met by a line is several intervals). $V$ need not be unique, but whenever (G) holds the conclusion of T1 does not depend on the choice (review §2.1).
- **Fields.** Open sets $U_1,\dots,U_n\subseteq X$, one per neuron, each with $\mu(U_i)>0$. For $\sigma\subseteq[n]$, $U_\sigma=\bigcap_{i\in\sigma}U_i$ ($U_\emptyset=X$). The **visited fields** are $U_i^V=U_i\cap V$, and the **covered visited region** is $R=\bigcup_iU_i^V$.
- **Nerve.** The nerve of a family of sets $\{A_i\}$ is the simplicial complex $N(\{A_i\})=\{\sigma:\bigcap_{i\in\sigma}A_i\ne\emptyset\}$.
- **Good cover.** A family of open sets is a good cover of its union if every nonempty finite intersection is contractible (can be shrunk to a point inside itself). Convex sets are contractible.
- **Code complex.** $\Delta=\{\sigma:\mu(U_\sigma)>0\}$ (W8's measure version).
- **Observation model M1, bit-flip form.** Bins $t=1,\dots,T$ are i.i.d.: $x_t\sim\mu$, and given $x_t$ neuron $i$ fires independently of the others with probability $s_i(x_t)$. Here we only need $s_i\ge1-\delta_i$ on $U_i$ and $s_i\le\varepsilon_i$ off $U_i$, with $\delta_i<1$; **bit-flip noise** is equality in both. $\delta_i$ is the **dropout** rate, $\varepsilon_i$ the **false-positive** rate.
- **Population rates and ratios.** $p_i=\Pr(i\text{ fires})$, $q_\sigma=\Pr(\text{all of }\sigma\text{ fire})$, $e_\sigma=\frac1{|\sigma|}\sum_{i\in\sigma}p_iq_{\sigma\setminus i}$, **ratio** $\nu_\sigma=q_\sigma/e_\sigma$ for $|\sigma|\ge2$, **lift** $\ell_{ij}=q_{ij}/(p_ip_j)$ (equal to $\nu_{ij}$).
- **Population complex at threshold $r\in(0,1)$.** $\Delta_r=\{\sigma:p_i>0\ \forall i\in\sigma,\ \nu_\rho>r\text{ for all }\rho\subseteq\sigma,\ |\rho|\ge2\}$. $K^{\le m}$ is the set of faces of a complex $K$ of size $\le m$.
- **Estimated complex.** $\hat\Delta_T$ is the output of `estimate_complex(code, max_ratio=r, alpha=α, max_size=m)` on $T$ bins (W8 §2), for a fixed $\alpha\in(0,1)$.
- **Betti numbers.** $\beta_k(K;\mathbb F)=\dim H_k(K;\mathbb F)$ for a field $\mathbb F$ (the code uses GF(2)). Circle $(1,1)$, torus $(1,2,1)$, sphere $(1,0,1)$.
- **Minimal non-face** of a complex $K$: a set not in $K$ all of whose proper subsets are in $K$.
- **Window.** For a complex $K$ and $m\ge2$: $\nu^{\rm out}_m=\max\{\nu_\sigma:\sigma\text{ a minimal non-face of }K,\ |\sigma|\le m\}$ ($0$ if none) and $\nu^{\rm in}_m=\min\{\nu_\sigma:\sigma\in K,\ 2\le|\sigma|\le m\}$.

---

## 2. Dropout invariance (P3)

**Proposition P3 (informal proof, project).** Let $Y=(Y_1,\dots,Y_n)$ be any random binary vector (any joint law, any dependence) and $Z_1,\dots,Z_n$ independent Bernoulli variables, independent of $Y$, with $\Pr(Z_i=1)=1-\delta_i>0$. Let $X_i=Y_iZ_i$ (neuron $i$'s active time bin is kept with probability $1-\delta_i$; the unit dropped is the binarized bin, not a spike, and the same $\delta_i$ applies to every bin of the session). Then for every $\sigma$ with $|\sigma|\ge2$ and $e_\sigma(Y)>0$, $\nu_\sigma(X)=\nu_\sigma(Y)$; and $\ell_{ij}(X)=\ell_{ij}(Y)$ whenever $p_i(Y)p_j(Y)>0$.

*Proof.* For any $\tau$, $\{X_i=1\ \forall i\in\tau\}=\{Y_i=1\ \forall i\in\tau\}\cap\{Z_i=1\ \forall i\in\tau\}$, and the second event is independent of the first with probability $\prod_{i\in\tau}(1-\delta_i)$. So $q_\tau(X)=c_\tau\,q_\tau(Y)$ with $c_\tau=\prod_{i\in\tau}(1-\delta_i)$, in particular $p_i(X)=(1-\delta_i)p_i(Y)$. For $i\in\sigma$, $p_i(X)\,q_{\sigma\setminus i}(X)=(1-\delta_i)c_{\sigma\setminus i}\,p_i(Y)q_{\sigma\setminus i}(Y)=c_\sigma\,p_i(Y)q_{\sigma\setminus i}(Y)$: the same factor $c_\sigma$ for every $i$. Hence $e_\sigma(X)=c_\sigma e_\sigma(Y)$ and $\nu_\sigma(X)=c_\sigma q_\sigma(Y)/(c_\sigma e_\sigma(Y))=\nu_\sigma(Y)$. The lift is the case $\sigma=\{i,j\}$, where $e_\sigma=p_ip_j$. $\square$

**Corollary P3′ (bit-flip noise; informal proof, project).** Under M1 with bit-flip noise and $\varepsilon_i\le1-\delta_i$, all ratios $\nu_\sigma$ and lifts equal those of bit-flip noise with false-positive rates $\varepsilon_i'=\varepsilon_i/(1-\delta_i)$ and no dropout. In particular, with $\varepsilon=0$ the ratios, and hence $\Delta_r$, do not depend on $\delta$ at all.

*Proof.* Let $Y_i$, given $x$, be Bernoulli with probability $1$ on $U_i$ and $\varepsilon_i'$ off $U_i$, independent across $i$ given $x$, and let $Z_i$ be independent Bernoulli$(1-\delta_i)$, independent of everything else. Given $x$, $X_i=Y_iZ_i$ fires with probability $1-\delta_i$ on $U_i$ and $\varepsilon_i'(1-\delta_i)=\varepsilon_i$ off it, independently across $i$: exactly bit-flip M1 with $(\varepsilon,\delta)$. Apply P3 (the $Y$ here are dependent through $x$, which P3 allows). $\square$

**Remarks.**

1. *What P3 does not cover* (K3 controls, ring of 8 arcs, $\nu_{02}=0.556$ without noise): one keep variable shared by all cells (half the bins silent) doubles it to $1.111$; dropout that depends on the stimulus (cell 0 loses 90% of spikes only where it overlaps cell 2) lowers it to $0.065$; false positives $\varepsilon=0.05$ raise it to $0.678$. Real data can have each of these; the VIZ module's lap-conditioned lift removes the shared case.
2. *The estimate is not invariant, its limit is.* $\hat\nu_\sigma$ uses counts, which shrink by $c_\sigma$. In E1's proof the Chernoff exponents are proportional to the expected count $r\hat E_\sigma\approx rTe_\sigma$, and $e_\sigma$ shrinks by $c_\sigma$. So, heuristically, dropout multiplies the number of bins needed for a face $\sigma$ by about $1/\prod_{i\in\sigma}(1-\delta_i)$ (not proved as a sample-size statement, and not measured here). K6: with $\delta=0.7$ for every cell (each cell keeps 30% of its active in-field *bins*) and $T=60{,}000$ bins, the ring was recovered in 10 of 10 runs.
4. *Spike-level and drifting dropout are not covered.* If each *spike* is deleted independently and a bin counts as active when at least one spike survives, the bin's survival probability given $x$ is $1-\mathbb E[\delta^{N}\mid x]$ for spike count $N$, which depends on $x$ whenever the count does: this is stimulus-dependent dropout (Remark 1), and it thins edge overlaps. The review's R2 is a ring of 5 cells whose loop is lost this way (Betti $(1,1)\to(5,0)$) while 70% bin-level dropout keeps it. P3 still holds approximately when bins rarely contain more than one spike, or when in-field rates are flat. Dropout must also be stationary: if cell $i$ keeps a different fraction of bins in different parts of the session, the pooled factor $\mathbb E[Z_iZ_j]/(\mathbb E Z_i\,\mathbb E Z_j)$ is not 1 and the lift moves (review R3). The binarized code is still an M1 code in the spike-level case, so T1 itself still applies, with new $s_i$ and possibly a different window.
3. *E2's conditions are themselves dropout-invariant*, as they must be: replacing $(\varepsilon,\delta)$ by $(\varepsilon/(1-\delta),0)$ leaves both sides of E2(c)(i) and (ii) unchanged (both sides of (ii) scale by $\prod_{i\in\sigma}(1-\delta_i)$, and $\varepsilon_i/p_i$ is unchanged).

**Worked example 1 (P3 on three head-direction cells).** Uniform occupancy on the circle of directions, arcs $U_1=(0°,150°)$, $U_2=(120°,270°)$, $U_3=(240°,30°)$ (the framing note's worked example 1). Each arc has measure $150/360=5/12$; each pairwise overlap is $30°$, measure $1/12$; no direction is in all three.

- Without noise: $p_1=p_2=5/12$, $q_{12}=1/12$, so $\nu_{12}=\ell_{12}=\dfrac{1/12}{25/144}=\dfrac{12}{25}=0.48$. The triple has $q_{123}=0$, so $\nu_{123}=0$.
- Add dropout $\delta_1=0.5$, $\delta_2=0.2$: $p_1=5/24$, $p_2=1/3$, $q_{12}=\frac1{12}\cdot0.5\cdot0.8=1/30$, and $\nu_{12}=\dfrac{1/30}{(5/24)(1/3)}=\dfrac{1/30}{5/72}=\dfrac{72}{150}=0.48$. Unchanged, as P3 says, although each cell now fires much less.
- By P3′, adding false positives $\varepsilon=0.01$ on top of dropout $\delta=0.2$ is, for the ratios, the same as $\varepsilon'=0.0125$ and no dropout.

(K7 checks these numbers.)

---

## 3. Good covers on the circle, the torus and the sphere

**Lemma L1 (arcs; informal proof, project).** Open arcs on the circle $\mathbb R/\mathbb Z$, each of length at most $1/2$, form a good cover of their union: every nonempty intersection is a single arc.

*Proof.* Let $A,B$ be open arcs with lengths $a,b\le1/2$, so $a+b\le1$. The complement $C$ of $A$ is a closed arc of length $1-a$. If $A\cap B$ had two components, the connected arc $B$ would leave $A$ and come back, so it would contain all of $C$, giving $b>1-a$ (it contains $C$ and points of $A$ on both sides), i.e. $a+b>1$: impossible. So $A\cap B$ is empty or one arc, of length $\le\min(a,b)\le1/2$. By induction every finite intersection is empty or one open arc, which is contractible. $\square$

*Control (K1a):* two arcs of length $0.7$ centred half a turn apart meet in two pieces; together they cover the circle ($\beta_1=1$) but their nerve is one edge ($\beta_1=0$). The hypothesis is needed.

**Lemma L2 (flat torus; informal proof, project).** Let $\pi:\mathbb R^2\to\mathbb T=\mathbb R^2/\mathbb Z^2$ and let each $U_i=\pi(K_i)$ with $K_i\subseteq\mathbb R^2$ open, convex and of diameter $<1/2$ (for example a disc of radius $<1/4$). Then $\{U_i\}$ is a good cover of its union: every nonempty intersection is homeomorphic to an open convex subset of the plane.

*Proof.* Since $\operatorname{diam}K_i<1$ and distinct lifts of a point differ by a nonzero integer vector (length $\ge1$), $\pi$ is injective on $K_i$, and it is an open map and a local homeomorphism, so $\pi|_{K_i}$ is a homeomorphism onto $U_i$. Let $x\in U_\sigma$ and fix a lift $\tilde x$. For each $i\in\sigma$ choose the translate $\tilde K_i=K_i+v_i$ ($v_i\in\mathbb Z^2$) containing $\tilde x$. Let $y\in U_\sigma$ and let $\tilde y_i$ be its lift in $\tilde K_i$. Then $|\tilde y_i-\tilde y_j|\le|\tilde y_i-\tilde x|+|\tilde x-\tilde y_j|<1/2+1/2=1$, and $\tilde y_i-\tilde y_j\in\mathbb Z^2$, so all $\tilde y_i$ coincide: $\tilde y\in\bigcap_{i\in\sigma}\tilde K_i$. Hence $U_\sigma=\pi\big(\bigcap_i\tilde K_i\big)$, and $\pi$ restricted to the convex open set $\bigcap_i\tilde K_i\subseteq\tilde K_{i_0}$ is a homeomorphism onto its image. $\square$

For equal discs of radius $\rho<1/4$ this gives an exact nerve test: $\sigma$ is a face iff, after lifting every centre to the copy nearest one fixed centre, the smallest circle enclosing the lifted centres has radius $<\rho$ (used in K2). *Control (K1b):* discs of radius $0.3$ half a turn apart meet in two pieces.

**Lemma L3 (sphere; informal proof, project).** Open caps $C_j=\{x\in S^2:\langle x,c_j\rangle>\cos\theta_j\}$ with $\theta_j<\pi/2$ form a good cover of their union.

*Proof.* $C_j=S^2\cap K_j$ with $K_j=\{y\ne0:\langle y,c_j\rangle>\cos\theta_j\,|y|\}$, the strict superlevel set of the concave function $y\mapsto\langle y,c_j\rangle-\cos\theta_j|y|$, hence an open convex cone. Fix $j_0\in\sigma$. Every point of $C_\sigma$ has $\langle x,c_{j_0}\rangle>0$, so the map $x\mapsto x/\langle x,c_{j_0}\rangle$ sends $C_\sigma$ homeomorphically (inverse $y\mapsto y/|y|$) onto $\big(\bigcap_{j\in\sigma}K_j\big)\cap\{y:\langle y,c_{j_0}\rangle=1\}$, the intersection of a convex cone with an affine plane, which is convex. $\square$

*Control (K1c):* two caps of $120°$ at the poles meet in the band $|z|<1/2$, an annulus; the midpoint test in the chart fails, as it must.

---

## 4. The code complex is the nerve; the window

**Lemma N (informal proof, project).** In the setting of §1, for every nonempty $\sigma$: $\mu(U_\sigma)>0$ iff $U_\sigma\cap V\ne\emptyset$. Hence $\Delta=N(\{U_i^V\})$, and every $i$ is a vertex.

*Proof.* If $U_\sigma\cap V\neq\emptyset$ it is a nonempty open subset of $V$, so it has positive measure. If $U_\sigma\cap V=\emptyset$ then $\mu(U_\sigma)\le\mu(X\setminus V)=0$. Vertices: $\mu(U_i)>0$ by assumption. $\square$

Without full support the lemma fails in an instructive way: a region of an overlap that is never visited is invisible, and the code describes the visited region, not $X$ (K2b: discs of radius 0.20 leave gaps in the torus and the nerve has Betti $(1,10,0)$).

**Lemma W (the window; informal proof, project).** Let $K$ be a simplicial complex on vertex set $[n]$ with all $p_i>0$, and $m\ge2$. Then $\Delta_r^{\le m}=K^{\le m}$ iff $\nu^{\rm out}_m\le r<\nu^{\rm in}_m$ (with $\nu^{\rm out},\nu^{\rm in}$ computed for $K$).

*Proof.* ($\Leftarrow$) Faces: by induction on size, a face $\sigma\in K$ of size $2..m$ has all subsets of size $\ge2$ in $K$, each with $\nu>r$, so $\sigma\in\Delta_r$. Non-faces: a set $\sigma\notin K$ of size $\le m$ contains a minimal non-face $\rho$ of $K$ (with $|\rho|\ge2$ since all vertices are in $K$); $\nu_\rho\le r$ so $\rho\notin\Delta_r$, hence $\sigma\notin\Delta_r$. ($\Rightarrow$) Each face of size $2..m$ is in $\Delta_r$, so $\nu>r$. A minimal non-face $\rho$ of size $\le m$ has all facets in $K^{\le m}=\Delta_r^{\le m}$ and is not in $\Delta_r$, so some subset of size $\ge2$ has $\nu\le r$; all proper ones have $\nu>r$, so $\nu_\rho\le r$. $\square$

**Sufficient conditions (W8's Theorem E2, informal proof, project).** For $K=\Delta$ under M1: E2(a) gives $\nu_\sigma\le|\sigma|\max_{i\in\sigma}\varepsilon_i/p_i$ when $\mu(U_\sigma)=0$, and E2(b) gives $\nu_\sigma\ge\mu(U_\sigma)\prod_{i\in\sigma}(1-\delta_i)/\max_{i\in\sigma}p_iq_{\sigma\setminus i}$ when $\mu(U_\sigma)>0$. So the strict window $\nu^{\rm out}_m<r<\nu^{\rm in}_m$ holds when

- **(i) rare false positives:** $|\sigma|\max_{i\in\sigma}\varepsilon_i/p_i<r$ for every minimal non-face $\sigma$ of $\Delta$ with $|\sigma|\le m$;
- **(ii) overlaps not thin:** $\mu(U_\sigma)\prod_{i\in\sigma}(1-\delta_i)>r\max_{i\in\sigma}p_iq_{\sigma\setminus i}$ for every face of size $2..m$.

*A note on E2 as written.* E2(c) concludes $\Delta_r^{\le m}=\Delta^{\le m}$ including vertices; this needs $\mu(U_i)>0$ for every $i$ (a cell whose field is never visited but which fires falsely is a vertex of $\Delta_r$ and not of $\Delta$). Our setting assumes it.

---

## 5. Theorem T1

**Theorem T1 (informal proof, project).** Assume the setting of §1: $X$ metrizable; occupancy $\mu$ with visited region $V$; open fields $U_i$ with $\mu(U_i)>0$; M1 with $s_i\ge1-\delta_i>0$ on $U_i$ and $s_i\le\varepsilon_i$ off $U_i$. Assume

- **(G)** the visited fields $\{U_i^V\}$ are a good cover of $R=\bigcup_iU_i^V$;
- **(W)** for a fixed $m\ge2$, the threshold $r\in(0,1)$ satisfies $\nu^{\rm out}_m<r<\nu^{\rm in}_m$ for $K=\Delta$ (implied by (i) and (ii) of §4).

Fix $\alpha\in(0,1)$. Then almost surely, for all large $T$, $\hat\Delta_T=\Delta^{\le m}$, and therefore
$$H_k(\hat\Delta_T;\mathbb F)\cong H_k(R;\mathbb F)\qquad\text{for all }0\le k\le m-2\text{ and every field }\mathbb F .$$
Moreover $\Pr(\hat\Delta_T\ne\Delta^{\le m})\le Ce^{-cT}$ for constants $C,c>0$ depending on $\mu$, the $s_i$, $r$, $\alpha$ and $m$.

*Proof.*

1. *Population complex.* By (W) and Lemma W, $\Delta_r^{\le m}=\Delta^{\le m}$.
2. *Genericity.* E1 needs $\nu_\sigma\ne r$ on the family $\mathcal B$ of faces and minimal non-faces of $\Delta_r$ of size $2..m$. By step 1 these are the faces and minimal non-faces of $\Delta$ of those sizes, whose ratios are $>r$ and, by the strict window, $<r$. Also $p_i\ge(1-\delta_i)\mu(U_i)>0$.
3. *Consistency (W8's Theorem E1).* Under M1 with all $p_i>0$, fixed $m$, $r\in(0,1)$ and genericity on $\mathcal B$: almost surely for all large $T$ the estimated complex equals $\Delta_r^{\le m}$, with error probability decaying exponentially in $T$. With step 1, $\hat\Delta_T=\Delta^{\le m}$.
4. *Nerve.* By Lemma N, $\Delta=N(\{U_i^V\})$. $R$ is an open subset of a metrizable space, hence metrizable, hence paracompact (Stone's theorem), and $\{U_i^V\}$ is an open cover of $R$ that is good by (G). The nerve theorem for good open covers of paracompact spaces (cited) gives a homotopy equivalence $|\Delta|\simeq R$, so $H_k(\Delta;\mathbb F)\cong H_k(R;\mathbb F)$ for all $k$.
5. *Skeleton.* $H_k(K)=\ker\partial_k/\operatorname{im}\partial_{k+1}$ involves only simplices of dimension $\le k+1$, i.e. faces of size $\le k+2$. For $k\le m-2$ these are all in $K^{\le m}$, so $H_k(\Delta^{\le m})=H_k(\Delta)$. Combine with steps 3 and 4. $\square$

**Corollaries (informal proof, project).** Assume full-support occupancy on the whole space ($V=X$) and fields that cover it, with (W).

| Space | Fields (good cover by) | Need | Recovered Betti numbers |
|---|---|---|---|
| Circle (head direction) | open arcs of length $\le1/2$ circle (L1) | $m\ge3$ | $(1,1)$ |
| Flat torus (grid phases) | images of open convex sets of diameter $<1/2$, e.g. discs of radius $<1/4$ (L2). For a general lattice $\Lambda$ (grid-cell phase tori are hexagonal), $\mathbb R^2/\Lambda$ with shortest nonzero vector of length $\lambda$: convex sets of diameter $<\lambda/2$ (L2's proof uses only that nonzero lattice vectors have length $\ge\lambda$) | $m\ge4$ | $(1,2,1)$ |
| Sphere | open caps of angular radius $<90°$ (L3) | $m\ge4$ | $(1,0,1)$ |

If the fields do not cover the space, T1 still holds with $R$ their (visited) union: for example arcs that leave a gap give $\beta_1=0$, the correct answer for a union of intervals. The theorem never uses the space $X$ beyond (G) and Lemma N, so it applies to unknown stimulus spaces (taste, smell) *if* their fields form a good cover; that is an assumption about the brain, not something the theorem checks.

**What T1 does not say.** (a) Nothing about finite $T$ beyond exponential decay with unspecified constants (finite-sample error control is W8's open item and T4). (b) Bins are i.i.d. (E1); for stationary ergodic bins the a.s. statement survives (E1's corollary) but not the rate. Within a bin, cells are assumed to fire independently *given the stimulus* (M1): a shared gain (running speed, theta phase, brain state) acts like the shared dropout of Remark 1 and raises every $\nu$, so it can fill loops. (c) (G) and (W) are conditions on the unknown fields and noise; the data can estimate the ratios, but certifying the window from data is open. (d) Multi-field cells (place cells with two fields) are not single fields and can break (G). (e) Fields that are only approximately good covers: the approximate nerve theorem (Govc and Skraba 2018, framing note §5.2) is the tool, not done here.

---

## 6. Where it fails: thin overlaps and false positives

**Example C1 (computational; framing note §6 revisited).** Nine discs of radius $0.24$ centred on the $3\times3$ lattice of the unit flat torus. By L2 they are a good cover; the exact nerve (smallest enclosing circles, K2b) has $9,36,36,9$ faces of sizes $1..4$ and Betti numbers $(1,2,1)$, and the $200\times200$ grid of codewords gives the same complex. Every pair of cells overlaps (on a $3\times3$ torus every two lattice points are orthogonal or diagonal neighbours), but the 18 diagonal overlaps are slivers. Noise-free ratios (grid integration, K5): orthogonal pair $1.068$, diagonal pair $0.016$, triple $0.070$, quadruple $1.239$.

- At $r=0.3$ condition (ii) fails for 54 faces (the 18 diagonal pairs and the 36 triples) and $\Delta_r$ is the $3\times3$ torus grid graph, 18 edges, Betti $(1,10,0)$: ten false loops, no hollow. By P3′ this holds for every dropout level with $\varepsilon=0$ (K5 checks $\delta=0$ and $0.5$). In simulation ($\delta=0.3$, $T=30{,}000$) the estimator returned exactly this complex in 8 of 8 runs (K6). The estimator is right; the threshold is outside the window.
- The window (Lemma W, K5): $(0.0000,\,0.0161)$ at $\varepsilon=0$; $(0.0082,\,0.0215)$ at $\varepsilon=0.0005$; $(0.0164,\,0.0269)$ at $\varepsilon=0.001$; at $\varepsilon=0.003$ it has closed, $(0.0483,\,0.0480)$: no threshold recovers the torus from these nine cells.

**Contrast (K5, K6).** Sixteen discs of radius $0.22$ on the $4\times4$ lattice: all overlaps are generous; with $\varepsilon=0.003$ and $\delta=0.5$ the window is $(0.0750,\,0.7038)$, conditions (i) and (ii) hold at $r=0.3$, and the estimator recovered $(1,2,1)$ and the exact nerve in 8 of 8 runs at $T=40{,}000$ with $\delta$ drawn in $[0,0.5]$.

**False positives (K6 control).** Ring of 8 arcs of length $0.3$ with $\varepsilon=0.08$: condition (i) fails, $\Delta_r$ has Betti $(1,0)$ (spurious edges fill the loop), and the estimator returned that complex in 10 of 10 runs. With $\varepsilon=0.01$ the window holds and the loop was recovered in 20 of 20 runs.

*Reading.* Thin overlaps push faces *below* the window; false positives push non-faces *above* it. Both errors are errors of $\Delta_r$, not of the estimator, so more data does not fix them. A barcode across $r$ (T4, T5) can show whether a narrow window exists, but the framing note's P4 shows that the $\nu$-filtration can also produce long false bars, so reading the barcode needs T5.

---

## 7. Worked example 2 (T1 end to end on three head-direction cells)

Take worked example 1's arcs, with bit-flip noise $\delta=0.2$, $\varepsilon=0.01$ for all three cells, uniform occupancy, $r=0.3$, $m=3$.

1. *Good cover.* Each arc is $150°<180°$: L1 applies. The arcs cover the circle, so $R=S^1$, $\beta=(1,1)$.
2. *Nerve.* All pairs overlap, the triple does not: $\Delta$ is the hollow triangle (Lemma N with full support).
3. *Rates.* $p_i=\frac5{12}(0.8)+\frac7{12}(0.01)=0.339167$.
4. *Condition (i)* for the only minimal non-face $\{1,2,3\}$: $3\varepsilon/p=0.0885<0.3$ (worst ratio $0.2948<1$).
5. *Condition (ii)* for a pair: $\mu(U_{12})(1-\delta)^2=\frac1{12}(0.64)=0.0533>0.3\,p^2=0.0345$ (worst ratio $0.6471<1$). Triples are not faces, so nothing else to check.
6. *Conclusion (T1).* With enough bins, `estimate_complex(..., max_ratio=0.3, max_size=3)` returns the hollow triangle, $\beta_0=1$, $\beta_1=1$: one loop, the circle of head directions. The actual ratios (K7) are $\nu_{12}=0.510$ (above $0.3$) and $\nu_{123}=0.083$ (below), inside the window.
7. *Dropout.* By P3′ the ratios are those of $\varepsilon'=0.0125$, $\delta=0$; doubling the dropout changes $\varepsilon'$, not the geometry.

---

## 8. Check map

| Check | What it compares | Control (must fail when the hypothesis is removed) |
|---|---|---|
| K1a–c | L1–L3 on random arcs (3,097 intersections), torus discs (168), caps (798) | arcs of length 0.7; torus discs of radius 0.3; two 120° caps |
| K2 | exact nerves: ring $(1,1)$; 9-disc torus $(1,2,1)$, sizes $9,36,36,9$; grid codewords agree; 4×4 torus $(1,2,1)$; octahedral caps $(1,0,1)$ | radius 0.20: gaps give $(1,10,0)$ |
| K3 | P3 exactly on 300 random dependent laws (max relative change $8.9\times10^{-16}$) | shared dropout, stimulus-dependent dropout, false positives move $\nu$ |
| K4 | P3′ on the 4×4 torus (max relative difference $1.1\times10^{-15}$) | — |
| K5 | (i), (ii), $\Delta_r=$ nerve for ring, 4×4 torus, sphere; 9-disc torus windows | 9-disc torus at $r=0.3$ (ii fails); $r=0.01$, $\varepsilon=0.001$ |
| K6 | `estimate_complex` on simulated M1 codes recovers the Betti numbers and the exact complex $\Delta_r^{\le m}$ (both asserted; ring 20/20, heavy dropout 10/10, torus 8/8, sphere 10/10) | ring with $\varepsilon=0.08$; 9-disc torus at $r=0.3$ |
| K7 | worked examples' arithmetic, including $\nu_{12}=0.510$ and $\nu_{123}=0.083$ of worked example 2 | — |

Population quantities are integrals over fine grids (uniform weights); simulations sample stimuli continuously. Numbers in this note are copied from the script's output (run 4 December 2026).

## References

- Borsuk (1948), *On the imbedding of systems of compacta in simplicial complexes*, Fund. Math. 35; Weil (1952), Comment. Math. Helv. 26; McCord (1967), Proc. AMS 18, Thm. 2; Hatcher, *Algebraic Topology*, Cor. 4G.3 — nerve theorem for good open covers of paracompact spaces (as stated and attributed on the nLab page "nerve theorem", read 4 December 2026; the primary sources were not re-read).
- Stone (1948), *Paracompactness and product spaces*, Bull. AMS (metrizable spaces are paracompact; standard).
- Govc and Skraba (2018), approximate nerve theorem (via the framing note §5.2).
- W8: [embedding-dimension.md](embedding-dimension.md), Theorems E1, E2 (informal proofs, project).
