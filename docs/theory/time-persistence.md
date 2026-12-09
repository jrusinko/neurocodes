# Time-persistent homology, relations and varieties

*Research note, 8 December 2026, MATH track. Joe's question (8 December): persistent barcodes and the persistent varieties vary the detection threshold θ, but on a lap task the code itself may change over time (patterns reinforced, fields appearing or moving). Does a time-persistent homology make sense, for a fixed threshold or with time and threshold together, and can it be formalised and computed? This note answers yes, with one change of tool: across time the complexes are not nested, so the object is a **zigzag**, not a filtration. Software: `neurocodes.timepersist`. Checks: [`time_persistence_checks.py`](time_persistence_checks.py) (T1–T8, about 15 s, run in CI). Data: [results page](../results/time-persistence.md).*

**Status labels** as in the other notes: *Proved here* (complete proof below), *Known* (cited, used as stated), *Checked numerically* (supports, does not prove), *Conjecture*. Every proof here is an informal proof (project) until an independent review row exists in `research/EVIDENCE.md`; no review has been done.

## Summary

| # | Result | Status | What it means |
|---|---|---|---|
| D1–D7 | Definitions: lap windows, the time-indexed family $\Delta_t(\theta)$, the **time zigzag**, the **learning filtration**, the time × threshold object, **time-persistent relations/codewords**, **time-persistent varieties** | Definitions | The vocabulary for Joe's idea. |
| Z1 | The time zigzag of homology splits into interval bars | Known (Gabriel; Carlsson–de Silva 2010) | "Time-persistent homology" is well defined at a fixed threshold: a bar is a component or loop present without a break from window $a$ to window $b$. |
| Z2 | For sets (codewords, relations, variety components) the zigzag bars are the maximal runs of presence | Proved here; checked (T2) | Time-persistence of relations and varieties needs no algebra beyond runs. |
| Z3 | The bars are computed exactly from the generalised rank (limit → colimit) by Möbius inversion | Proved here; checked (T1: equals standard persistence on 60/60 nested sequences) | `zigzag_barcode`, `union_zigzag`, pure NumPy/Python. |
| B1 | Time × threshold: the per-window family is **not** a bifiltration; the cumulative (learning) family $K_t(\theta)$ is | Proved here | Multiparameter persistence applies only to the cumulative object; the window family is a zigzag of filtrations (summarise by slices: per-θ zigzags and the per-window vineyard). |
| B2 | The learning filtration inflates: a simplex that flickers with probability $p$ per window is present by window $t$ with probability $1-(1-p)^t\to1$ | Proved here; checked (T6) | "Ever seen" is not "established". Dabaghian et al.'s learning time uses this object; on noisy data it needs a threshold on persistence. |
| S1 | Each window's threshold diagram moves by ≤ ε when its maps move by ≤ ε | Proved here from W3 Theorem 1 and Known stability | The vineyard (per-window diagrams) is stable. |
| S2 | **Sandwich theorem.** If every window is within ε of one map λ, every loop (or component) of λ that lives across $[\theta-\varepsilon,\theta+\varepsilon]$ gives a **full-length** zigzag bar at θ | Proved here; checked (T3, can fail when ε > margin) | Without drift, real features are bars spanning the session; short bars are noise or drift. |
| S3 | The fixed-θ zigzag is **not** stable: an overlap at θ ± 10⁻³ splits one loop into one bar per window | Proved here (example); checked (T4) | Report fixed-θ zigzags at several θ, and read a bar as real only with S2's margin. |
| V3 | Over ℝ, the variety of a pooled code can have components no window has; equality iff every maximal cube of the pooled code lies in one window's code | Proved here; checked (T5: 300/300 random pairs) | Time-persistent varieties must be computed per window, never on laps pooled across windows. |
| D1 | **Lap-permutation drift test** (window distance grows with time lag): exact under exchangeable laps | Known (randomisation tests), applied; checked (T7: size 0.055 at α = 0.05, power 1.00) | Separates "the code changes over the session" from lap-to-lap sampling noise. Rejection does not by itself mean learning (D3). |
| D3 | Gain changes alone barely move the test (rejection 0.08 in 100 simulated sessions with rates doubling) | Checked numerically (T8) | The normalised maps remove gain, as intended, but not all non-learning changes (speed, recording drift). |

**Answer to Joe in one paragraph.** Yes, the ideas make sense, and they are three different objects. (1) At a fixed threshold, the codes of successive lap windows form a *zigzag* $\Delta_1\hookrightarrow\Delta_1\cup\Delta_2\hookleftarrow\Delta_2\hookrightarrow\cdots$, because a field can appear while another disappears, so neither window contains the other. Zigzag persistence (Carlsson–de Silva 2010) gives bars in time, and that is *time-persistent homology*. (2) Relations and varieties are sets of objects (pseudo-monomials, irreducible components), and their time persistence is just the runs of windows in which each one is present (Proposition Z2). For varieties over ℝ there is a trap: pooling laps creates components that no window has (Proposition V3). (3) Time and threshold together are a *zigzag of filtrations*, not a bifiltration. Only the cumulative "ever seen" complex is a bifiltration, and it fills up with noise (Proposition B2). So, as W3 found for the time scale $s$ (Proposition 10 there), the honest summaries are slices: zigzag barcodes at several thresholds and the vineyard of per-window threshold diagrams. The hard part is not the algebra but telling change from noise. A real loop with margin gives a full-length bar (Theorem S2), but noise also makes short bars, and the fixed-threshold zigzag is unstable (Proposition S3). So the data question "did the map change?" is answered with a lap-permutation test (Proposition D1), and the barcodes describe *what* changed.

**Literature (8 December 2026; access labels in §8).** Zigzag persistence: Carlsson and de Silva (*Found. Comput. Math.* 2010; arXiv:0812.0197); union and intersection zigzags and the levelset zigzag: Carlsson, de Silva and Morozov (SoCG 2009). Vineyards: Cohen-Steiner, Edelsbrunner and Morozov (SoCG 2006). Generalised rank invariant and Möbius inversion: Kim and Mémoli (arXiv:1810.11517). Cumulative complexes of place-cell co-firing and a "learning time" $T_{\min}$: Dabaghian, Mémoli, Frank and Carlsson (*PLoS Comput. Biol.* 8, e1002581, 2012), simulated data. Sliding-window "flickering" co-activity complexes with Betti numbers per window: Babichev and Dabaghian (arXiv:1602.00681, arXiv:1606.02765), simulated data; we did not see zigzag maps between their windows in the text we could read. A 2025 review by Babichev, Vashin and Dabaghian (arXiv:2502.05680) cites zigzag homology for hippocampal maps (its references 49–50; we could not load the reference list). Zigzag persistence of recorded visual-cortex responses (intersection zigzag of per-frame complexes): Gardinazzi et al. (PMLR 325, 2026). Representational drift of CA1 place codes over days: Ziv et al. (*Nat. Neurosci.* 2013). Experience-dependent backward expansion of place fields over laps: Mehta, Barnes and McNaughton (*PNAS* 1997). The 000044 data come from Grosmark and Buzsáki (*Science* 2016), who studied novel-track sequences. **So zigzag persistence on neural data is not new, and the cumulative learning filtration is Dabaghian et al.'s.** What this note adds, as far as this search went (not a novelty claim): the time persistence of *neural ideals, canonical forms and varieties*, the sandwich and instability results for the threshold-indexed zigzag, the pooling result for varieties, and an exact lap-permutation test on recorded CA1 laps.

## 1. Setting and definitions

Throughout, $X$ is a finite set of stimulus points (the visited spatial bins of a track), $n$ cells, and θ ∈ (0, 1] a threshold, as in W3 ([persistent-canonical-form.md](persistent-canonical-form.md) §0). Laps $\ell=1,\dots,L$ are in time order.

**Definition D1 (lap windows).** For a window length $w$ and step $w$ (non-overlapping), window $W_t=\{(t-1)w+1,\dots,tw\}$, $t=1,\dots,T=\lfloor L/w\rfloor$. Window $t$'s *rate map* of cell $i$ is $r^{(t)}_i(x)=\big(\sum_{\ell\in W_t}N_{\ell i}(x)\big)/\big(\sum_{\ell\in W_t}O_\ell(x)\big)$ (spike counts over occupancy, each smoothed by the same Gaussian kernel), and its *normalised map* is $\lambda^{(t)}_i=r^{(t)}_i/\max_x r^{(t)}_i$. A cell with fewer than $m$ spikes in $W_t$ (default 5) gets $\lambda^{(t)}_i\equiv0$: it is absent from window $t$ (dropout).

**Definition D2 (time-indexed family).** At threshold θ, window $t$ has the code $C_t(\theta)=\{\{i:\lambda^{(t)}_i(x)\ge\theta\}:x\in X\}$, the Type-1 complex $\Delta_t(\theta)=\{\sigma:\theta^{*(t)}_\sigma\ge\theta\}$ with $\theta^{*(t)}_\sigma=\max_x\min_{i\in\sigma}\lambda^{(t)}_i(x)$ (the simplicial complex of the code, W3 Theorem 8(b)), the neural ideal $J_t(\theta)=J_{C_t(\theta)}$ and its canonical form $CF_t(\theta)$.

**Definition D3 (time zigzag; time-persistent homology).** Fix θ. The *union zigzag* is
$$\Delta_1\hookrightarrow\Delta_1\cup\Delta_2\hookleftarrow\Delta_2\hookrightarrow\Delta_2\cup\Delta_3\hookleftarrow\cdots\hookleftarrow\Delta_T,$$
indexed by positions $1,1\tfrac12,2,\dots,T$ (position $t+\tfrac12$ is the union of windows $t$ and $t+1$). Applying $H_p(\,\cdot\,;\mathbb F_2)$ gives a zigzag persistence module $\mathbb Z_p(\theta)$. Its barcode (Proposition Z1) is the **time-persistent homology** of the code at θ. A bar $[a,b]$ is a $p$-dimensional feature (component for $p=0$, loop for $p=1$) present at every position from $a$ to $b$ and connected by the inclusions; a half-integer end means the feature exists in the union of two windows but not in the window beyond. The *intersection zigzag* $\Delta_1\hookleftarrow\Delta_1\cap\Delta_2\hookrightarrow\Delta_2\cdots$ is defined the same way (`intersection_zigzag`). Carlsson and de Silva relate the two barcodes by a Mayer–Vietoris "diamond" (Known); we did not check the exact correspondence, so the software offers both and the results use the union zigzag.

**Definition D4 (learning filtration).** $K_t(\theta)=\Delta_1(\theta)\cup\cdots\cup\Delta_t(\theta)$: every simplex seen in some window up to $t$. Its persistence in $t$ (`cumulative_persistence`) is the barcode of what has ever been seen; it is the object whose stabilisation time Dabaghian et al. (2012) call the learning time.

**Definition D5 (the time × threshold object).** The assignment $(t,\theta)\mapsto\Delta_t(\theta)$ with the threshold inclusions $\Delta_t(\theta)\subseteq\Delta_t(\theta')$ for $\theta\ge\theta'$ and the union zigzag in $t$ is a diagram of complexes over the product of the zigzag poset and $(\mathbb R,\ge)$, a *zigzag of filtrations*. Its slices are: at fixed θ, the time zigzag (D3); at fixed $t$, the threshold filtration of window $t$ with diagram $D_t$; the family $t\mapsto D_t$ is the **vineyard** (Cohen-Steiner, Edelsbrunner and Morozov 2006; W3's `scale_profile` computes the same object with "scale" replaced by window).

**Definition D6 (time-persistent relations and codewords).** For a pseudo-monomial $f$, its *time-presence set at θ* is $P_f(\theta)=\{t:f\in CF_t(\theta)\}$, and its *time bars* are the maximal runs of consecutive windows in $P_f(\theta)$. The same for a codeword $c$ with $\{t:c\in C_t(\theta)\}$ and for a Type-1 edge with $\{t:\{i,j\}\in\Delta_t(\theta)\}$. With W3's canonical margin computed on window $t$'s maps, $c_f(t,\theta)>0$ implies $t\in P_f(\theta)$ (W3 Lemma 2), so the margin gives a two-parameter picture $\{(t,\theta):c_f(t,\theta)>0\}$ of where $f$ is in the canonical form.

**Definition D7 (time-persistent varieties).** In the notation of the persistent-varieties note ([persistent-varieties.md](persistent-varieties.md), PR #100, Definition 5): over an infinite field $k$ (we use ℝ), $V_t(\theta)=V_k(J^k_{C_t(\theta)})$, whose irreducible components are the affine subspaces $L_Q$ of the maximal cubes $Q$ of $C_t(\theta)$ (their Proposition 1(c)). The **time bars of a component** $Q$ are the maximal runs of $\{t:L_Q\text{ is a component of }V_t(\theta)\}$. Over $\mathbb F_2$ the variety is the code itself, $V_{\mathbb F_2}(J_{C_t(\theta)})=C_t(\theta)$, and its time bars are the codewords' runs (D6).

## 2. The algebra of the time zigzag

**Proposition Z1 (Known).** For each $p$ and θ, $\mathbb Z_p(\theta)$ is isomorphic to a direct sum of interval modules $\mathbb I_{[a,b]}$ (a copy of $\mathbb F_2$ at positions $a$ to $b$, identity maps between them, zero elsewhere), and the multiset of intervals is unique. This is Gabriel's theorem for type-A quivers, stated for persistence by Carlsson and de Silva (2010, §2–3).

**Proposition Z2 (sets give runs; proved here, checked T2).** Let $S_1,\dots,S_T$ be finite sets and form the union zigzag of the vector spaces $\mathbb F_2[S_t]$ with the inclusion maps. Its bars are, for each element $x$ and each maximal run $a..b$ of windows containing $x$, the interval $[a-\tfrac12,b+\tfrac12]$ clipped to $[1,T]$.

*Proof.* Every space in the zigzag has the basis of its elements, and every map sends basis elements to basis elements. So the module is the direct sum over $x\in\bigcup S_t$ of the modules $M_x$ with $M_x$ = $\mathbb F_2$ at the positions whose set contains $x$ and 0 elsewhere, identities between nonzero neighbours. Position $t+\tfrac12$ contains $x$ iff $t$ or $t+1$ does. So the support of $M_x$ is a union of position intervals: the run $a..b$ gives positions $a-\tfrac12$ to $b+\tfrac12$ (clipped), and two runs separated by at least one window without $x$ are separated by that window's position. Each such interval, with identity maps inside, is an interval module, and $M_x$ is their direct sum. $\square$

So for codewords, relations and variety components (sets of combinatorial objects), "time-persistent" means "present in an unbroken run of windows", and `presence_runs` returns the runs in window units.

**Theorem Z3 (the algorithm; proved here, checked T1).** Let $\mathbb V$ be a zigzag module on positions $1..m$. For $a\le b$ let $\mathrm{rk}[a,b]$ be the rank of the canonical map $\varprojlim\mathbb V|_{[a,b]}\to\varinjlim\mathbb V|_{[a,b]}$, and $\mathrm{rk}=0$ outside $1\le a\le b\le m$. Then the number of bars equal to $[a,b]$ is
$$\mu[a,b]=\mathrm{rk}[a,b]-\mathrm{rk}[a-1,b]-\mathrm{rk}[a,b+1]+\mathrm{rk}[a-1,b+1].$$

*Proof.* Limits, colimits and the canonical map commute with finite direct sums, so by Z1 $\mathrm{rk}[a,b]=\sum_{\text{bars }J}\mathrm{rk}_{\mathbb I_J}[a,b]$. Claim: $\mathrm{rk}_{\mathbb I_J}[a,b]=1$ if $[a,b]\subseteq J$ and 0 otherwise. If $[a,b]\subseteq J$ the restriction is the constant module $\mathbb F_2$ with identities, whose limit and colimit are $\mathbb F_2$ and the map is the identity. If $J\cap[a,b]=\emptyset$ the restriction is 0. Otherwise $J'=J\cap[a,b]$ is a nonempty proper subinterval, so it has an end $c$ inside $[a,b]$ with a neighbour $c'\in[a,b]\setminus J'$; the arrow between them connects $\mathbb F_2$ at $c$ to $0$ at $c'$. If it points into $c$, every element of the limit has $v_c=f(v_{c'})=0$, and by the identities inside $J'$ the whole limit is 0. If it points out of $c$, then in the colimit $[v_c]=[f(v_c)]=[0]$, so the colimit is 0. Either way the map has rank 0. Hence $\mathrm{rk}[a,b]$ is the number of bars containing $[a,b]$. A bar $[s,e]$ contains $[a,b]$ iff $s\le a$ and $e\ge b$, so inclusion–exclusion over the four corners counts the bars with $s=a$ and $e=b$ exactly. $\square$

*Computation.* `zigzag_barcode` computes a basis of $H_p$ of every complex (cycles modulo boundaries over $\mathbb F_2$), the matrices of the induced maps, and for each $[a,b]$: the limit as the kernel of the compatibility conditions, the colimit as the quotient by the relations $v\sim f(v)$, and the rank of the composite (the limit's component at $a$, taken modulo the relations). It stops early when some space in $[a,b]$ is 0 (the map factors through it). The cost is about (positions)² × (sum of Betti numbers)², small for tens of windows. Check T1: on 60 random nested sequences (all arrows forward) the bars equal the standard persistence diagram computed by `persistence_diagram` (a different algorithm); on 30 random 5-window zigzags, reversing time reflects the bars and the bars cover each window's Betti numbers exactly.

## 3. Time and threshold together

**Proposition B1 (proved here).** (a) $K_t(\theta)\subseteq K_{t'}(\theta')$ whenever $t\le t'$ and $\theta\ge\theta'$: the learning family is a bifiltration in (time, threshold). (b) The per-window family is not monotone in $t$, even after re-indexing the threshold: there are windows $t$, $t+1$ and a threshold θ with $\Delta_t(\theta)\not\subseteq\Delta_{t+1}(\theta')$ for **every** θ′ and $\Delta_{t+1}(\theta)\not\subseteq\Delta_t(\theta')$ for every $\theta'$ above some $\theta_0$.

*Proof.* (a) Each $\Delta_s(\theta)$ grows as θ falls (it is $\{\sigma:\theta^{*(s)}_\sigma\ge\theta\}$), and unions preserve both inclusions. (b) Take window 2 of the worked example (§7), where $\theta^{*(2)}_{13}=0.6$ (cells 1 and 3 meet at $p_5$) while $\theta^{*(1)}_{13}=0.1$ in window 1, and add a fourth cell that fires in window 1 and is silent in window 2 (dropout). At θ = 0.5, $\Delta_1(0.5)$ contains the fourth cell's vertex, which no $\Delta_2(\theta')$ contains; and $\Delta_2(0.5)$ contains the edge $\{1,3\}$, which $\Delta_1(\theta')$ contains only for $\theta'\le0.1=\theta_0$. $\square$

So multiparameter persistence (Carlsson and Zomorodian 2009) applies to the learning family only. For the window family the right summaries are the slices of D5: the time zigzag at a few thresholds and the vineyard. This is the same conclusion W3 reached for threshold × time scale (Proposition 10 there: the $(\theta,s)$ family is a bifiltration only for Gaussian fields). A two-parameter *zigzag* module (zigzag in $t$, linear in θ) need not split into simple pieces, and we do not attempt a decomposition; Botnan and Lesnick (2018) study stability for the block-decomposable modules that levelset zigzags give, which is not our case.

**Proposition B2 (inflation of the learning filtration; proved here, checked T6).** Suppose a simplex σ is in $\Delta_t(\theta)$ independently in each window with probability $p_\sigma>0$. Then $P(\sigma\in K_t(\theta))=1-(1-p_\sigma)^t\to1$.

*Proof.* σ is absent from $K_t$ iff it is absent from all $t$ windows, which has probability $(1-p_\sigma)^t$. $\square$

So with noisy windows the learning complex converges to the complex of everything that *can* flicker, not to the true map. Check T6: ten cells with no real overlaps, each edge present with probability 0.05 per window: after 40 windows 91% of all edges are in the learning complex (predicted 87%). Dabaghian et al. deal with this by keeping only persistent co-firing; on data the learning filtration needs a noise floor (e.g. W3's band or the MATH T4 band) before its barcode is read.

## 4. Stability, and what a time bar means

**Proposition S1 (proved here).** If $\|\lambda^{(t)}_i-\lambda'^{(t)}_i\|_\infty\le\varepsilon$ for all $i$, then $|\theta^{*(t)}_\sigma-\theta'^{*(t)}_\sigma|\le\varepsilon$ for every σ, the bottleneck distance between the window's threshold diagrams is at most ε, and $|c_f(t,\theta)-c'_f(t,\theta)|\le\varepsilon$ for every pseudo-monomial $f$.

*Proof.* The first and last statements are W3 Theorem 1 applied to window $t$; the diagram statement follows from the stability theorem for filtrations (Cohen-Steiner, Edelsbrunner and Harer 2007, Known), as in W3 Theorem 2. $\square$

**Theorem S2 (sandwich; proved here, checked T3).** Let λ be a set of normalised maps with Type-1 complex filtration $\Delta(\cdot)$. Suppose every window satisfies $\|\lambda^{(t)}_i-\lambda_i\|_\infty\le\varepsilon$ for all $i$ (no drift; noise at most ε). Let $\beta_p^{\theta+\varepsilon,\theta-\varepsilon}$ be the rank of $H_p(\Delta(\theta+\varepsilon))\to H_p(\Delta(\theta-\varepsilon))$ (the number of bars of λ's threshold diagram alive on all of $[\theta-\varepsilon,\theta+\varepsilon]$). Then the time zigzag at θ has at least $\beta_p^{\theta+\varepsilon,\theta-\varepsilon}$ bars of full length $[1,T]$, and every window has $\beta_p(\Delta_t(\theta))\ge\beta_p^{\theta+\varepsilon,\theta-\varepsilon}$.

*Proof.* By S1, $\theta^{*(t)}_\sigma\ge\theta^*_\sigma-\varepsilon$, so $\Delta(\theta+\varepsilon)\subseteq\Delta_t(\theta)$, and $\theta^{*(t)}_\sigma\le\theta^*_\sigma+\varepsilon$, so $\Delta_t(\theta)\subseteq\Delta(\theta-\varepsilon)$. Unions of windows are sandwiched the same way. Write $A=H_p(\Delta(\theta+\varepsilon))$, $B=H_p(\Delta(\theta-\varepsilon))$, $\varphi:A\to B$ the inclusion map, and $V_k$ the zigzag spaces. All maps are induced by inclusions of subcomplexes of $\Delta(\theta-\varepsilon)$ that contain $\Delta(\theta+\varepsilon)$, so the maps $\alpha_k:A\to V_k$ and $\beta_k:V_k\to B$ commute with the zigzag arrows and $\beta_k\alpha_k=\varphi$ for all $k$. For $a\in A$, the tuple $(\alpha_k(a))_k$ is compatible with every arrow, so it is an element of the limit over $[1,T]$. The maps $\beta_k$ form a cocone, so they factor through the colimit, and the composite limit → colimit → $B$ sends this tuple to $\beta_1\alpha_1(a)=\varphi(a)$. Hence the rank of limit → colimit is at least $\operatorname{rank}\varphi$. By the proof of Z3 this rank is the number of bars containing $[1,T]$, i.e. the number of full-length bars. For the second statement, $\varphi=\beta_t\alpha_t$ factors through $H_p(\Delta_t(\theta))$. $\square$

Check T3: eight Gaussian fields on a ring have one loop in the threshold diagram, alive over an interval of half-length $m$ (its margin). Six windows of noisy maps (sup error ε) at the loop's middle threshold: with ε = 0.8 m every one of 20 sessions has a full-length H1 bar; with ε = 1.6 m, 19 of 20 do not, so the condition matters.

The theorem has no converse for short bars: without drift, noise can still create short bars at any threshold (next proposition). What it does give is the reading "a feature with margin above the noise spans the whole session unless the map changed".

**Proposition S3 (the fixed-threshold zigzag is unstable; proved here, checked T4).** For every δ > 0 there are window maps within δ of one another in the sup norm whose time zigzags at θ have $\lceil T/2\rceil$ H1 bars where maps differing by 0 would have one.

*Proof.* Take four cells whose overlap graph at θ is the 4-cycle 1–2–3–4–1, with the chord $\{1,3\}$ having $\theta^*_{13}=\theta-\delta/2$ in odd windows and $\theta+\delta/2$ in even ones (and the triangles $\{1,2,3\},\{1,3,4\}$ entering with the chord). Odd windows have the hollow square (one loop), even windows the filled square (none). In the union zigzag the union of neighbours is the filled square, so each odd window's loop is born at that window and dies in the adjacent unions: one bar per odd window. With constant maps the loop is one bar $[1,T]$. $\square$

**Corollary S4 (what to report).** Report time zigzags at several thresholds, and call a time bar of a loop *real* only when the window's maps have a margin above their noise band at that threshold (S2, with the band from W3 Theorem 9 or the MATH T4 band). A bar that is full-length at one threshold but broken at a neighbouring one is not evidence of change.

## 5. Time-persistent varieties

**Proposition V1 (over $\mathbb F_2$; Known/elementary).** $V_{\mathbb F_2}(J_C)=C$ (Curto, Itskov, Veliz-Cuba and Youngs 2013), so pooling codes pools varieties: $V(J_{C\cup C'})=V(J_C)\cup V(J_{C'})$, and a pseudo-monomial lies in $J_{C\cup C'}$ iff it lies in $J_C$ and $J_{C'}$ (it must vanish on both; CIVY Lemma 4.2). Over $\mathbb F_2$, time-persistent varieties are the codewords' runs.

**Proposition V3 (pooling over ℝ creates components; proved here, checked T5).** For codes $C,C'$ on $n$ neurons and $k$ infinite, $V_k(J^k_{C\cup C'})\supseteq V_k(J^k_C)\cup V_k(J^k_{C'})$, with equality iff every maximal cube of $C\cup C'$ lies inside $C$ or inside $C'$.

*Proof.* By the persistent-varieties note, Proposition 1(b)–(c) (PR #100), $V_k(J^k_D)=\bigcup\{L_Q:Q\text{ a cube in }D\}$ for any code $D$, where $L_Q=\{x:x_i=1\ (i\in\sigma),\ x_j=0\ (j\in\tau)\}$. A cube in $C$ or $C'$ is a cube in $C\cup C'$, which gives ⊇. If every maximal cube of $C\cup C'$ lies in $C$ or $C'$, then every $L_Q$ of the left side lies in the right side, so equality. Conversely, let $Q$ be a maximal cube of $C\cup C'$ lying in neither. If $L_Q\subseteq V(J_C)\cup V(J_{C'})$, then since $L_Q$ is irreducible and the right side is a finite union of closed sets $L_{Q'}$, $L_Q\subseteq L_{Q'}$ for one cube $Q'$ of $C$ or $C'$. The 0/1 points of $L_Q$ are exactly the words of $Q$'s cube, so $\mathrm{cube}(Q)\subseteq\mathrm{cube}(Q')\subseteq C$ (or $C'$), a contradiction. So $L_Q$ is not inside the right side and the inclusion is strict. $\square$

*Example.* $C=\{00\}$, $C'=\{01\}$: each variety is a point, but the pooled code contains the cube $0{*}$, so its variety is the line $x_1=0$. Check T5 compares the criterion with a test that uses only the ideal's generators (a random real point of each pooled component is substituted into the $\rho_v$, $v\notin C$): it agrees on 300 of 300 random pairs of codes with $n\le4$, and pooling created a new component in 189 of them.

So time-persistent varieties are computed window by window (D7), and a component of the variety of all laps pooled is not evidence that any window had it. The same applies across thresholds, where the persistent-varieties note's family is also not nested.

**Stability of component bars.** The persistent-varieties note gives each pattern $Q$ a component margin $k_Q(\theta)$ that moves by at most ε when the maps move by ε (its Theorem 5). Computed on window $t$'s maps it gives $k_Q(t,\theta)$, and $\{(t,\theta):k_Q(t,\theta)>\varepsilon_t\}$ ($\varepsilon_t$ the window's band) is where $L_Q$ is certified to be a component. Since windows have few laps, $\varepsilon_t$ is large (W3: band width 0.20 at 20 laps; wider at 5), so few components will be certified per window; we did not compute component bars on data here; `neurocodes.varieties` (PR #100, merged on 8 December while this note was written) now makes it possible.

## 6. Change or noise: the lap-permutation test

Each window's maps are noisy, so successive windows always differ. The question "did the code change over the session?" is the null hypothesis

**H0 (exchangeable laps):** the joint law of the laps' data $(O_\ell,N_\ell)_{\ell=1}^L$ is invariant under permutations of $\ell$.

It holds if the laps are independent and identically distributed (no learning, no drift, no fatigue), and it does not need Poisson spiking or a model of fields.

**Proposition D1 (Known: randomisation test; applied here).** Let $S$ be any statistic of the windows formed from the laps in a given order, $S_0$ its value in time order, and $S_1,\dots,S_N$ its values on $N$ independent uniform random permutations of the laps. Under H0 the p-value $\hat p=(1+\#\{k:S_k\ge S_0\})/(1+N)$ satisfies $P(\hat p\le\alpha)\le\alpha$ for every α.

*Proof sketch (Known; e.g. Lehmann and Romano, Testing Statistical Hypotheses, §15.2, and the "+1" of Phipson and Smyth 2010).* Under H0 the observed order is one more uniform random permutation, so $S_0,S_1,\dots,S_N$ are exchangeable and the rank of $S_0$ among them is uniform (ties only make $\hat p$ larger). $\square$

**The statistics used** (`drift_test`, `lap_permutation_test`):
- *map drift slope:* the least-squares slope of $d(W_s,W_t)$ against $|s-t|$, with $d$ the mean absolute difference of normalised maps over cells present in both windows and bins visited in both. Without change every lag has the same expected distance; with gradual change far windows differ more.
- *edge drift slope:* the same with $d$ = Jaccard distance between the Type-1 edge sets at θ = 0.3 (the code's own complex).
- *edge fragmentation:* the mean number of runs per edge that ever appears (D6). Gradual change gives one run per edge; flicker gives several. Tested in the "less" direction.
- *field-centre shift:* the mean over cells of the slope of a cell's map centre of mass against window, signed so that positive is with the running direction (two-sided).

Check T7 (simulated: ten Gaussian fields, 40 laps, Poisson spikes): with fixed fields the map test rejects at α = 0.05 in 0.055 of 200 sessions (within Monte Carlo error of 0.05); when every field shifts by 15% of the track over the session it rejects in 60 of 60.

**Remark D2 (order-free summaries cannot see change).** A statistic that is a symmetric function of the laps (for example, the rate map of all laps pooled, or how often each simplex appears over the whole session if computed lap by lap) has the same value under every permutation, so its permutation p-value is 1. Anything that is to detect learning must use the time order, and its significance must come from comparing with the same statistic on permuted laps.

**Remark D3 (what a rejection means).** H0 fails under learning, but also under anything else that changes with time: running speed, theta state, recording drift, a cell's rate fading. Normalised maps remove changes in a cell's overall rate in expectation, and check T8 shows the map test is nearly unaffected by a doubling of all rates over the session (rejection 0.08 in 100 sessions, Monte Carlo SE 0.02). Speed changes the time spent per bin and so the map's noise and smoothing, and the test does not separate that from learning. The results page reports the lap-duration trend for this reason.

## 7. A worked example by hand

Three cells, five stimulus points $p_1,\dots,p_5$ along a short track, three lap windows, threshold θ = 0.5. Normalised maps (rows: cells; columns: points):

| window 1 | $p_1$ | $p_2$ | $p_3$ | $p_4$ | $p_5$ |
|---|---|---|---|---|---|
| cell 1 | 1 | 0.8 | 0.2 | 0 | 0 |
| cell 2 | 0 | 0.7 | 1 | 0.6 | 0 |
| cell 3 | 0 | 0 | 0.1 | 0.9 | 1 |

Window 2: as window 1, except cell 1 has 0.6 at $p_5$ (a second field appears) and cell 3 has 0.3 at $p_1$. Window 3: as window 2, except at $p_3$ cell 1 has 0.6 and cell 3 has 0.7 (the fields of cells 1 and 3 now also meet inside cell 2's field).

**Step 1: codes (D2).** A word lists the cells with value ≥ 0.5 at a point.
- $C_1=\{1,12,2,23,3\}$ (points $p_1..p_5$).
- $C_2=\{1,12,2,23,13\}$: at $p_5$ cells 1 and 3 are both on.
- $C_3=\{1,12,123,23,13\}$: at $p_3$ all three are on.

**Step 2: complexes.** $\Delta_1$ is the path 1–2–3 (edges 12, 23). $\Delta_2$ has edges 12, 23, 13 and no triangle (no word contains 123): a hollow triangle, one loop. $\Delta_3$ is the filled triangle.

**Step 3: the time zigzag (D3).** Positions 1, 1½, 2, 2½, 3 hold $\Delta_1$, $\Delta_1\cup\Delta_2=\Delta_2$, $\Delta_2$, $\Delta_2\cup\Delta_3=\Delta_3$, $\Delta_3$. $H_0$ is $\mathbb F_2$ everywhere with identity maps: one bar $[1,3]$. $H_1$ is $\mathbb F_2$ at positions 1½ and 2 and zero elsewhere, with the identity between them: one bar $[1\tfrac12,2]$. Reading: a loop exists in window 2 only. It is already present in the union of windows 1 and 2 (because window 2 alone has it), and it is filled in window 3. `union_zigzag` returns `H0 [0, 2]`, `H1 [0.5, 1]` in 0-based windows.

**Step 4: the learning filtration (D4).** $K_1=\Delta_1$, $K_2=\Delta_2$, $K_3=\Delta_3$, nested. Bars: $H_0$ $[1,3]$, $H_1$ $[2,2]$ (born when window 2 is added, killed by window 3). Here it agrees with the zigzag because the windows happen to be nested; in general it does not (Proposition B2).

**Step 5: relations (D6).** Type-1 relations in the canonical form: $x_1x_3$ in window 1 (no word contains 1 and 3, while 1 and 3 each occur); $x_1x_2x_3$ in window 2 (no word contains 123, but every pair occurs: the minimal non-face that *is* the loop); neither in window 3. Time bars: $x_1x_3$: run {1}; $x_1x_2x_3$: run {2}. The relation that disappears between windows 1 and 2 is exactly where the new field of cell 1 makes cells 1 and 3 overlap.

**Step 6: varieties over ℝ (D7).** Write words as 0/1 strings for cells 1, 2, 3 (so $C_1=\{100,110,010,011,001\}$). The maximal cubes (components, persistent-varieties note Proposition 1(c)) are:
- window 1: the lines $1{*}0$, ${*}10$, $01{*}$, $0{*}1$;
- window 2: $1{*}0$, ${*}10$, $01{*}$, $10{*}$;
- window 3: the plane $1{*}{*}$ (all four words 100, 101, 110, 111 are in $C_3$) and the line ${*}11$.

Component time bars: $1{*}0$, ${*}10$, $01{*}$: windows 1–2 (in window 3 they are absorbed by the plane); $0{*}1$: window 1; $10{*}$: window 2; $1{*}{*}$ and ${*}11$: window 3. The dimension of the variety rises from 1 to 2 in window 3, when cell 1's field covers cell 3's both alone and with cell 2.

**Step 7: pooling (Proposition V3).** $C_1\cup C_2=\{100,110,010,011,001,101\}$ contains the cube ${*}01=\{001,101\}$, which is in neither $C_1$ (no 101) nor $C_2$ (no 001). So the variety of windows 1 and 2 pooled has a component, the line $x_2=0,x_3=1$, that neither window's variety has.

## 8. Literature check: sources and access

Searched 8 December 2026 (web search; names of published work only). Access labels: *read* = the relevant passage was read; *abstract/metadata* = only title, abstract or summary seen.

| Source | Used for | Access |
|---|---|---|
| G. Carlsson, V. de Silva, Zigzag persistence, Found. Comput. Math. 10 (2010) 367–405, arXiv:0812.0197 | Z1, diamond principle (mentioned, not used) | metadata (search results); Z1 is the standard statement |
| G. Carlsson, V. de Silva, D. Morozov, Zigzag persistent homology and real-valued functions, SoCG 2009 | union/intersection zigzags | metadata |
| D. Cohen-Steiner, H. Edelsbrunner, D. Morozov, Vines and vineyards by updating persistence in linear time, SoCG 2006 | vineyard (D5) | metadata |
| W. Kim, F. Mémoli, Generalized persistence diagrams for persistence modules over posets, arXiv:1810.11517 | generalised rank (lim → colim) and Möbius inversion | read: definitions (§1.2, Def. 3.5, 3.13, Thm 3.14); the zigzag section (§4) did not load, so Z3 is proved here directly |
| Y. Dabaghian, F. Mémoli, L. Frank, G. Carlsson, A topological paradigm for hippocampal spatial map formation using persistent homology, PLoS Comput. Biol. 8 (2012) e1002581 | learning filtration, $T_{\min}$ | read (summary of the article: cumulative complex, simulated data) |
| A. Babichev, Y. Dabaghian, Persistent memories in transient networks, arXiv:1602.00681; Transient cell assembly networks encode persistent spatial memories, arXiv:1606.02765 (Sci. Rep. 2017) | sliding windows, flickering complexes | read (first ~100k characters): per-window Betti numbers, simulated; no zigzag seen in that part |
| A. Babichev, D. Ji, F. Mémoli, Y. Dabaghian, A topological model of the hippocampal cell assembly network, Front. Comput. Neurosci. 2016 | assembly complexes | read (summary): standard persistence, simulated |
| A. Babichev, V. Vashin, Y. Dabaghian, Spaces and sequences in the hippocampus: a homological perspective, arXiv:2502.05680 (2025) | zigzag homology cited for hippocampal maps | read (introduction); reference list did not load, so refs. 49–50 are unidentified |
| Y. Gardinazzi et al., Zigzag persistence of neural responses to time-varying stimuli, PMLR 325 (2026) | zigzag on recorded neural data | abstract/summary |
| Y. Ziv et al., Long-term dynamics of CA1 hippocampal place codes, Nat. Neurosci. 16 (2013) | representational drift (days) | metadata |
| M. Mehta, C. Barnes, B. McNaughton, Experience-dependent, asymmetric expansion of hippocampal place fields, PNAS 94 (1997) | within-session field change over laps | metadata |
| A. Grosmark, G. Buzsáki, Diversity in neural firing dynamics supports both rigid and learned hippocampal sequences, Science 351 (2016) | source of the 000044 data | metadata |
| M. Botnan, M. Lesnick, Algebraic stability of zigzag persistence modules, Algebr. Geom. Topol. 18 (2018), arXiv:1604.00655 | stability of block-decomposable modules (mentioned only) | metadata |

Not searched: multiparameter software (RIVET), crocker plots and other time-varying TDA summaries, zigzag algorithms faster than ours (Dey and Hou's fast zigzag, arXiv:2204.11080, appeared in results but was not read). None of the cited results is applied beyond its statement above.

## 9. What is not proved, and next questions

1. **A stable time barcode.** S3 shows the fixed-θ zigzag is unstable. Is there a natural stable invariant of the zigzag of filtrations (D5), for example the zigzag of the ε-thickened complexes $\Delta_t(\theta+\varepsilon)\to\Delta_t(\theta-\varepsilon)$ (persistent images per window, then zigzag), with a stability theorem in the sup norm of the window maps? *Open.*
2. **A converse to S2 under drift.** If the true maps change between two blocks of windows and a loop with margin exists only in the first block, does the zigzag necessarily have a bar that ends inside the session, with an interval for where? *Open.*
3. **Component bars on data** with `neurocodes.varieties` (PR #100, now merged): compute $k_Q(t,\theta)$ per window with a per-window band. *Next step.*
4. **Separating learning from speed.** A permutation test stratified by lap duration, or a regression of window distance on lag with lap duration as a covariate. *Open.*
5. **Independent review** of Z2, Z3, B1, B2, S2, S3 and V3 in another thread.
