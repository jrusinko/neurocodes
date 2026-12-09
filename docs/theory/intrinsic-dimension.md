# Reading the intrinsic dimension from a noisy code (T2)

*Math track, 4 December 2026. Written by the thread that proved these results; **not yet independently reviewed** (the review goes to a separate thread). Status labels follow `research/EVIDENCE.md`. Checks: `docs/theory/intrinsic_dimension_checks.py` (D1–D5, about 10 s, prints ALL PASS). Builds on [loop-recovery.md](loop-recovery.md) (T1: setting, Lemma N, Lemma W, Theorem T1, P3) and answers T2 of [embeddability-framing.md](embeddability-framing.md) §4.2.*

---

## What we learned and what it means (plain language)

**The question.** A ring (head direction) and an annulus (a ring-shaped arena) have the same loops: one piece, one loop. So the loop count of T1 cannot tell a 1-dimensional map from a 2-dimensional one. Can the code itself say how many numbers the brain needs to locate a stimulus?

**Answer 1: yes, by looking around each cell.** Take one cell and list its *neighbours*, the cells whose fields overlap its field. Throw out the neighbours that fire together with it in one chosen codeword, and look at the shape the remaining neighbours make (which of them co-fire with the cell and with each other).

- On a 1-dimensional map the remaining neighbours split into two groups that never co-fire (the ones on the left and the ones on the right): a gap, a 0-dimensional hole.
- On a 2-dimensional map they form a ring around the cell: a loop, a 1-dimensional hole.
- On a 3-dimensional map they form a hollow shell around it: a 2-dimensional hole.

The **local dimension** is one more than the largest such hole found anywhere in the code. We proved that it equals the dimension of the space the fields cover, under two conditions: the fields form a *good cover* (as in T1: every overlap is one blob without holes), and **enclosure**: somewhere in the map there is a stimulus seen only by cells whose fields stay away from the edge of the explored region. Closed maps (a ring, a torus, a sphere) always satisfy enclosure.

**Answer 2: the reading never overshoots.** With a good cover alone (no enclosure needed), the local dimension can never exceed the true dimension. So if the data show local dimension 2, the map is not a ring. A reading below the truth is possible; a reading above it is not.

**Answer 3: the group size limits what can be seen.** To see dimension $d$ the estimator must look at groups of $d+2$ cells (`max_size` $=d+2$): groups of 4 tell a ring (1) from an annulus or a torus (2); groups of 5 are needed to see 3. With groups that are too small the number can be far too *low*: an annulus read with groups of 3 shows 0 (a ring shows 1), and a 3-sphere covered by 5 cells shows 0 with groups of 4 and 3 with groups of 5. So the report must say "at least", and the honest reading of a value $v$ below the largest value visible is "the dimension is $v$, or it is at least `max_size` − 1".

**Answer 4: noise works exactly as for loops.** If the co-firing threshold sits in T1's window, the estimated complex is eventually exact, so the local dimension computed from data equals the one computed from the true fields. Independent, steady dropout of active time bins does not move the window (P3). False positives can: with too many, the reading follows the distorted complex (in the check, a ring with 12% false positives reads 0).

**A thin annulus looks like a ring, and that is correct.** If the ring-shaped arena is narrower than the fields, every cell touches both edges and the code is the same as a ring's; it reads 1. The method measures dimension *at the scale of the fields*.

**What this means for the project.**

1. The tool can report a **dimension** for head-direction and grid-cell data with a theorem behind it: compute the local dimension of the estimated complex with `max_size=4`, and report "1" or "at least 2". Grid modules should read 2, head-direction cells 1.
2. For a headline such as "mice smell in three dimensions" the run needs `max_size=5`, the window conditions, and the good-cover assumption stated; a reading of 3 is then a lower bound that cannot be produced by a 2-dimensional map with a good cover.
3. The computation is cheap: one small homology computation per pair (cell, face containing it). It is implemented in the check script (`dhat`); porting it into `neurocodes.dimension` is a TOOL/W8 task.
4. As for loops, certifying the needed faces from a finite recording is the bottleneck (W8, T4), not done here.

**Status.** Theorem T2, Lemma 3.1, Lemma E and Corollaries T2-m and T2′: informal proofs (project), awaiting independent review. Nerve theorem and three manifold facts: cited. All numbers: computational, from the check script.

---

## Claims in this note

| ID | Claim | Status |
|---|---|---|
| 3.1 | Links of the code complex are nerves: $\lvert\mathrm{lk}(\sigma)[W]\rvert\simeq U^V_\sigma\cap\bigcup_{j\in W}U^V_j$ under (G) | informal proof (project), from the nerve theorem (cited) |
| T2(a) | Good cover of a $d$-manifold: $\tilde H_k(\mathrm{lk}(\sigma)[W])=0$ for all nonempty faces $\sigma$, all $W$, all $k\ge d$; so local dimension $\le d$ | informal proof (project); checked on exact nerves, exhaustive or sampled $W$ (D1, D2); control without (G) (D3) |
| T2(b) | With enclosure (E): $\tilde H_{d-1}(\mathrm{lk}(i)[V_i\setminus\tau])\ne0$; so local dimension $=d$ | informal proof (project); checked (D1, D2); controls without (E) (D3) |
| E | (E2) "some stimulus is seen only by interior cells" implies (E); a compact covered region (ring, torus, sphere) implies (E2) | informal proof (project); (E2) verified from exact atoms in D1, D2 |
| T2-m | Truncated statistic: $\hat d_m(\Delta^{\le m})\le\min(d,m-2)$, with equality $=d$ when $m\ge d+2$ and (E) holds with $\lvert\tau\rvert\le m$ | informal proof (project); checked (D1, D2); truncation examples (D3) |
| T2′ | Noisy codes: under T1's hypotheses, $\hat d_m(\hat\Delta_T)$ eventually equals $\hat d_m(\Delta^{\le m})$, with exponentially small error | informal proof (project), from T1 (reviewed) and T2-m; checked in simulation (D5) |
| X1 | 3-sphere covered by 5 cells: $\hat d_4=0$, $\hat d_5=3$; annulus with $m=3$: $\hat d_3=0$ | computational (exact nerves) |
| — | Nerve theorem; four facts about manifolds (§2) | cited (not re-read in this thread) |

---

## 1. Definitions

Everything is in the setting of [loop-recovery.md](loop-recovery.md) §1 (stimulus space $X$, occupancy $\mu$, visited region $V$, fields $U_i$, visited fields $U^V_i=U_i\cap V$, covered visited region $R=\bigcup_iU^V_i$, code complex $\Delta$, model M1). As there, if occupancy lives on a lower-dimensional set, $V$ is the support of $\mu$ and the results below concern that set.

- **Manifold.** A **$d$-manifold** is a Hausdorff, second-countable space in which every point has an open neighbourhood homeomorphic to $\mathbb R^d$. Circles are 1-manifolds; open arenas, annuli, tori and spheres are 2-manifolds. An open subset of a $d$-manifold is a $d$-manifold. "Compact $d$-manifold" means compact without boundary (circle, torus, sphere).
- **Intrinsic dimension.** The $d$ for which $R$ is a $d$-manifold (well defined by invariance of domain). This is the dimension of the explored stimulus space, not the Euclidean dimension needed to draw the fields as convex sets (framing note §4.3; all notions compared in [dimension-notions.md](dimension-notions.md), DN16 and DN19).
- **Codeword at a stimulus.** $\sigma(x)=\{i:x\in U^V_i\}$ for $x\in R$; it is nonempty. The **codewords** are the sets $\sigma(x)$, $x\in R$.
- **Link and induced subcomplex.** For a complex $K$ and a face $\sigma$, $\mathrm{lk}_K(\sigma)=\{\tau:\tau\cap\sigma=\emptyset,\ \tau\cup\sigma\in K\}$. For a set of vertices $W$, $K[W]=\{\tau\in K:\tau\subseteq W\}$. $V_i$ is the vertex set of $\mathrm{lk}_K(\{i\})$: the **neighbours** of $i$, the cells $j\ne i$ with $\{i,j\}\in K$. We write $\mathrm{lk}(i)$ for $\mathrm{lk}(\{i\})$.
- **Good cover (G).** As in T1: the visited fields $\{U^V_i\}$ are a good cover of $R$, i.e. every nonempty finite intersection $U^V_\sigma=\bigcap_{i\in\sigma}U^V_i$ ($\sigma\ne\emptyset$), including each single field, is contractible.
- **Interior cell.** Cell $i$ is **interior** if the closure of $U^V_i$ in $R$ is compact: its field stays away from the edge of the explored region. When $R$ is compact every cell is interior.
- **Enclosure (E).** There are a cell $i$ and a codeword $\tau\ni i$ such that
$$B_{i,\tau}=\{x\in U^V_i:\ \sigma(x)\subseteq\tau\}$$
is compact. ($B_{i,\tau}$ is nonempty: it contains any $x$ with $\sigma(x)=\tau$.) In words: the stimuli in cell $i$'s field at which no cell outside $\tau$ fires form a compact patch, surrounded inside $U^V_i$ by stimuli where some cell outside $\tau$ fires.
- **(E2).** Some stimulus $x\in R$ is covered only by interior cells.
- **Local dimension.** For a complex $K$,
$$\dim_{\rm loc}(K)=1+\max\{k\ge0:\ \tilde H_k(\mathrm{lk}_K(i)[W];\mathbb F)\ne0\text{ for some vertex }i\text{ and some }W\subseteq V_i\},$$
and $0$ if there is no such $k$. It is the largest Leray number of a vertex link ([embedding-dimension.md](embedding-dimension.md) §1 defines the Leray number). $\mathbb F$ is a field; the code uses GF(2).
- **Truncated local dimension (the statistic).** For $m\ge3$,
$$\hat d_m(K)=1+\max\{k\le m-3:\ \tilde H_k(\mathrm{lk}_K(i)[V_i\setminus\tau])\ne0\text{ for a face }\tau\in K\text{ of size}\le m\text{ and a vertex }i\in\tau\},$$
and $0$ if there is no such $k$. Only the faces of size $\le m$ of $K$ are used, so $\hat d_m(K)=\hat d_m(K^{\le m})$. It needs one homology computation per pair $(i,\tau)$; the check script's `dhat` implements it.

---

## 2. Facts used (cited)

- **Nerve theorem** (as in T1, cited there): a good open cover of a paracompact space has nerve homotopy equivalent to the space.
- **M1.** A nonempty compact connected $d$-manifold $M$, $d\ge1$, has $H_d(M;\mathbb Z/2)\cong\mathbb Z/2$; in particular it is not contractible (Hatcher, *Algebraic Topology*, Thm. 3.26).
- **M2.** A connected noncompact $d$-manifold $M$ has $H_k(M;\mathbb F)=0$ for all $k\ge d$ (Hatcher, Prop. 3.29).
- **M3.** If $M$ is a $d$-manifold, $A\subseteq M$ is compact and $M$ is $\mathbb F$-orientable, there is a class in $H_d(M,M\setminus A;\mathbb F)$ whose image in $H_d(M,M\setminus x;\mathbb F)\cong\mathbb F$ is a generator for every $x\in A$ (Hatcher, Lemma 3.27(a)). Every manifold is GF(2)-orientable, and a simply connected manifold is orientable (Hatcher, Prop. 3.25).
- **M4.** Manifolds are locally connected, so the components of an open subset of a manifold are open.

*Citation status.* Hatcher's statement numbers are as recalled; the book was not re-read in this thread (the container could not download it). The reviewer should confirm M1–M3 against the source.

---

## 3. Theorem T2

**Lemma 3.1 (links are nerves; informal proof, project).** Assume (G). Let $\sigma$ be a nonempty face of $\Delta$ and $W\subseteq[n]\setminus\sigma$. Then $\mathrm{lk}_\Delta(\sigma)[W]$ is the nerve of $\{U^V_j\cap U^V_\sigma: j\in W\}$ (empty sets dropped), and
$$\lvert\mathrm{lk}_\Delta(\sigma)[W]\rvert\simeq Y_{\sigma,W}:=U^V_\sigma\cap\bigcup_{j\in W}U^V_j .$$

*Proof.* For $\tau\subseteq W$: $\tau\in\mathrm{lk}(\sigma)$ iff $\tau\cup\sigma\in\Delta$ iff $U^V_{\tau\cup\sigma}\ne\emptyset$ (Lemma N of T1, $\Delta=N(\{U^V_i\})$) iff $\bigcap_{j\in\tau}(U^V_j\cap U^V_\sigma)\ne\emptyset$. So the two complexes agree. The sets $U^V_j\cap U^V_\sigma$ are open; their nonempty finite intersections are sets $U^V_{\tau\cup\sigma}$, contractible by (G). $Y_{\sigma,W}$ is an open subset of the metrizable space $X$, so paracompact. The nerve theorem gives the homotopy equivalence. If $Y_{\sigma,W}=\emptyset$ both sides are empty. $\square$

**Theorem T2 (informal proof, project).** Assume the setting of T1 §1 with $V$ a $d$-manifold, $d\ge1$ (for example $V$ open in a $d$-manifold $X$), and (G). Let $\mathbb F$ be any field.

- **(a) Upper bound.** For every nonempty face $\sigma$, every $W\subseteq[n]\setminus\sigma$ and every $k\ge d$: $\tilde H_k(\mathrm{lk}_\Delta(\sigma)[W];\mathbb F)=0$. In particular $\dim_{\rm loc}(\Delta)\le d$.
- **(b) Lower bound.** If (E) holds with $(i,\tau)$, then $\tilde H_{d-1}(\mathrm{lk}_\Delta(i)[V_i\setminus\tau];\mathbb F)\ne0$. In particular $\dim_{\rm loc}(\Delta)=d$.

*Proof of (a).* By Lemma 3.1, $\tilde H_k(\mathrm{lk}(\sigma)[W])\cong\tilde H_k(Y)$ with $Y=Y_{\sigma,W}$, an open subset of $R$, hence a $d$-manifold (or empty, in which case $\tilde H_k(\emptyset)=0$ for $k\ge0$). Let $C$ be a component of $Y$. By M4 it is open in $R$. Suppose $C$ is compact. Then it is closed in the Hausdorff space $R$, so $C$ is open and closed in $U^V_\sigma\supseteq Y$. $U^V_\sigma$ is contractible by (G), hence connected, so $C=U^V_\sigma$: a nonempty compact connected $d$-manifold that is contractible, which M1 forbids. So every component of $Y$ is a connected noncompact $d$-manifold and has $H_k=0$ for $k\ge d$ (M2). Homology of a space is the direct sum over its path components (the components, by M4), so $H_k(Y)=0$, and $\tilde H_k=H_k$ for $k\ge d\ge1$. $\square$

*Proof of (b).* Let $U=U^V_i$ and $B=B_{i,\tau}$, nonempty and compact by (E). $U$ is open in $V$, so it is a $d$-manifold, and it is contractible by (G), hence simply connected, hence $\mathbb F$-orientable (M3). By M3 there is a class in $H_d(U,U\setminus B;\mathbb F)$ mapping to a generator of $H_d(U,U\setminus x)$ for $x\in B$, so $H_d(U,U\setminus B;\mathbb F)\ne0$. $U\setminus B\ne\emptyset$: otherwise $U=B$ is a compact contractible $d$-manifold, which M1 forbids. The reduced long exact sequence of the pair contains
$$0=H_d(U)\to H_d(U,U\setminus B)\xrightarrow{\ \partial\ }\tilde H_{d-1}(U\setminus B),$$
so $\partial$ is injective ($U$ is contractible and $d\ge1$) and $\tilde H_{d-1}(U\setminus B)\ne0$. Now identify $U\setminus B$. A point $x\in U$ is outside $B$ iff some $j\notin\tau$ has $x\in U^V_j$; such a $j$ is not $i$ (as $i\in\tau$) and lies in $V_i$ (as $x\in U^V_i\cap U^V_j$). So $U\setminus B=U\cap\bigcup_{j\in V_i\setminus\tau}U^V_j=Y_{\{i\},V_i\setminus\tau}$. Lemma 3.1 with $\sigma=\{i\}$ gives $\tilde H_{d-1}(\mathrm{lk}(i)[V_i\setminus\tau])\cong\tilde H_{d-1}(U\setminus B)\ne0$. With (a), $\dim_{\rm loc}(\Delta)=d$. $\square$

**Lemma E (sufficient conditions for enclosure; informal proof, project).** (E2) implies (E). If $R$ is compact, (E2) holds.

*Proof.* Let $D$ be the set of $x\in R$ covered only by interior cells, nonempty by (E2). Choose $x_0\in D$ with $\lvert\sigma(x_0)\rvert$ smallest among points of $D$, put $\tau=\sigma(x_0)$, and pick $i\in\tau$ (an interior cell). Let $y$ be in the closure of $B=B_{i,\tau}$ in $R$. For each $j\in\sigma(y)$, $U^V_j$ is a neighbourhood of $y$, so it meets $B$, so $j\in\sigma(b)\subseteq\tau$ for some $b\in B$. Hence $\sigma(y)\subseteq\tau$, and $\sigma(y)\ne\emptyset$ because $y\in R$. All cells of $\tau$ are interior, so $y\in D$, and minimality gives $\lvert\sigma(y)\rvert\ge\lvert\tau\rvert$, so $\sigma(y)=\tau\ni i$: $y\in U^V_i$ and $y\in B$. So $B$ is closed in $R$. It lies in the closure of $U^V_i$ in $R$, which is compact because $i$ is interior, so $B$ is compact. If $R$ is compact, every closed subset is compact, every cell is interior, and every point of $R$ is in $D$. $\square$

The proof also says which $\tau$ to use: a smallest codeword among stimuli seen only by interior cells. Its size is what Corollary T2-m needs to be at most $m$.

**Corollary T2-m (the truncated statistic; informal proof, project).** Assume the hypotheses of T2. For every $m\ge3$, $\hat d_m(\Delta^{\le m})\le\min(d,m-2)$. If moreover (E) holds with $\lvert\tau\rvert\le m$ and $m\ge d+2$, then $\hat d_m(\Delta^{\le m})=d$. Consequently, under (G) and (E) with $\lvert\tau\rvert\le m$, a value $\hat d_m=v<m-2$ means $d=v$ or $d\ge m-1$.

*Proof.* The vertex sets $V_i$ are the same in $\Delta$ and $\Delta^{\le m}$ (edges have size $2\le m$), and $\mathrm{lk}_{\Delta^{\le m}}(i)[W]=(\mathrm{lk}_\Delta(i)[W])^{\le m-1}$. Reduced homology in degree $k$ uses only faces of size $\le k+2$ (T1, step 5), so for $k\le m-3$ the homology of the truncated link equals that of the full link. Hence every $k$ counted in $\hat d_m(\Delta^{\le m})$ has $\tilde H_k(\mathrm{lk}_\Delta(i)[V_i\setminus\tau])\ne0$, so $k\le d-1$ by T2(a), and $k\le m-3$ by definition: $\hat d_m\le\min(d,m-2)$. With (E) and $\lvert\tau\rvert\le m$, $\tau$ is a face of $\Delta^{\le m}$ containing $i$, and T2(b) gives a nonzero group in degree $d-1\le m-3$, so $\hat d_m\ge d$. For the last sentence: if $d\le m-2$ then $\hat d_m=d$; otherwise $d\ge m-1$. $\square$

**Corollary T2′ (noisy codes; informal proof, project).** Assume the hypotheses of Theorem T1 ([loop-recovery.md](loop-recovery.md) §5: M1, (G), and the window (W) for a fixed $m\ge3$), with $V$ a $d$-manifold. Then almost surely, for all large $T$, $\hat d_m(\hat\Delta_T)=\hat d_m(\Delta^{\le m})$; so $\hat d_m(\hat\Delta_T)\le\min(d,m-2)$, and $\hat d_m(\hat\Delta_T)=d$ if also (E) holds with $\lvert\tau\rvert\le m$ and $m\ge d+2$. The probability that $\hat d_m(\hat\Delta_T)\ne\hat d_m(\Delta^{\le m})$ is at most $Ce^{-cT}$.

*Proof.* T1 gives $\hat\Delta_T=\Delta^{\le m}$ almost surely for all large $T$, with $\Pr(\hat\Delta_T\ne\Delta^{\le m})\le Ce^{-cT}$; apply T2-m. $\square$

By P3, independent and stationary deletion of active time bins leaves every ratio, hence the window and the limit, unchanged; spike-level or drifting dropout does not (T1 note, Remark 4).

**Remarks.**

1. *What the data can certify.* A witness found in a complex that is right (window, enough data) proves $d\ge k+1$ under (G) alone. The upper side needs (E) and $m\ge d+2$, neither of which the data certify; that is why the report says "at least".
2. *Relation to the framing sketch.* T2(a) is the framing note's claim (links are $d$-Leray) under a weaker hypothesis: a good cover of a $d$-manifold instead of geodesically convex fields in strongly convex balls. The sketch's last step needs the component argument of the proof of (a).
3. *All faces, not just vertices.* T2(a) holds for links of all nonempty faces. By Kalai and Meshulam's link criterion for Leray numbers (cited in [embedding-dimension.md](embedding-dimension.md) §1), $\dim_{\rm loc}(K)=1+\max\{k:\tilde H_k(\mathrm{lk}_K\sigma)\ne0,\ \sigma\ne\emptyset\}$; this identity is not needed for the proofs above.
4. *Relation to local obstructions.* Lemma 3.1 is the identity behind local obstructions to convexity (Curto et al. 2017; W4): there, a non-codeword $\sigma$ has $Y_{\sigma,[n]\setminus\sigma}=U_\sigma$, which is contractible. T2(b) is a converse in spirit: an enclosed patch makes the link a sphere of dimension $d-1$ up to homology.
5. *Graded tuning and multi-field cells.* As in T1 (review §2.4), smooth tuning curves are handled by taking $U_i=\{s_i>c\}$ for a level $c$; T2 then needs (G) for those sets. A cell with two fields usually breaks (G).

---

## 4. Where it fails (computational, D3 and D5)

| Hypothesis removed | Example | Result |
|---|---|---|
| (G) | circle: an arc of length 0.9 (more than half) plus three arcs; the long arc misses one point outside all pairwise overlaps | nerve = cone over a hollow triangle, Betti $(1,0,0)$, $\hat d_4=2$ on a 1-dimensional space (witness: the hollow triangle in the long arc's link) |
| (E) | thin annulus: 8 arcs × one radial interval covering the whole width | same code as a ring, $\hat d_4=1<2$ |
| (E) | three sectors of a disc meeting at the centre (every field touches the wall) | full triangle, $\hat d_4=0<2$ |
| $m\ge d+2$ | 3-sphere covered by 5 cells (nerve = boundary of the 4-simplex) | $\hat d_4=0$, $\hat d_5=3$ |
| $m\ge d+2$ | annulus, 8 arcs × 3 intervals | $\hat d_3=0$ (the ring has $\hat d_3=1$), $\hat d_4=2$ |
| window (W) | ring of 8 arcs with false-positive rate 0.12 | window $(0.650,\,0.844)$ misses $r=0.3$; $\Delta_r$ has $\hat d_4=0$ and the estimator returns it in 6 of 6 runs |

The first row is the check that T2(a) can fail: without (G) the statistic overshoots. The 3-sphere shows that witnesses in lower degrees are not guaranteed: its vertex links are boundaries of tetrahedra, whose induced subcomplexes have no holes except the whole 2-sphere.

---

## 5. Worked examples

**Worked example 1 (a ring: three head-direction cells).** The arcs of T1's worked example 1: $U_1=(0°,150°)$, $U_2=(120°,270°)$, $U_3=(240°,30°)$, uniform occupancy, so $R=S^1$ ($d=1$).

1. *Complex.* All pairs overlap, the triple does not: $\Delta$ is the hollow triangle.
2. *Good cover.* Arcs of $150°<180°$ (T1, Lemma L1).
3. *Enclosure.* $R$ is compact, so every cell is interior (Lemma E). The smallest codewords have size 1, for example $\tau=\{1\}$ on $(30°,120°)$. $B_{1,\{1\}}=[30°,120°]$, compact.
4. *Witness.* $V_1=\{2,3\}$, and $\mathrm{lk}(1)$ has the two vertices $2,3$ but no edge (because $\{1,2,3\}\notin\Delta$). With $W=V_1\setminus\tau=\{2,3\}$: two points, $\tilde H_0=\mathbb F$. Geometrically: the part of $U_1$ where cell 2 or 3 also fires is $(0°,30°)\cup(120°,150°)$, two pieces on either side of the patch where cell 1 fires alone.
5. *Upper bound.* Every vertex link is two points, with no edges, so $\tilde H_k=0$ for $k\ge1$.
6. *Conclusion.* $\hat d_3=\dim_{\rm loc}=1$. (D4 checks this.)

**Worked example 2 (an arena: one central cell and three wall cells).** Let $V$ be the open disc of radius 2 in the plane (uniform occupancy), $u_1,u_2,u_3$ unit vectors at $90°,210°,330°$, and
$$U_0=\{\lvert x\rvert<1.2\},\qquad U_j=\{x\in V:\langle x,u_j\rangle>1/2\}\ (j=1,2,3).$$

1. *Good cover.* All fields are convex, so every intersection is convex, hence contractible. $d=2$.
2. *Complex.* $\langle x,u_1+u_2+u_3\rangle=0<3/2$, so $U_1\cap U_2\cap U_3=\emptyset$. For $j\ne k$ and $l$ the third index, the point $x=-1.1\,u_l$ has $\langle x,u_j\rangle=-1.1\langle u_l,u_j\rangle=0.55>1/2$ for both $j,k$, and $\lvert x\rvert=1.1<1.2$, so $\{0,j,k\}$ is a face. $\Delta$ is the cone with apex 0 over the hollow triangle $123$: contractible, like the disc.
3. *Covering.* The points in no $U_j$ form the closed triangle $T=\{\langle x,u_j\rangle\le1/2\ \forall j\}$, whose inradius is $1/2$ and whose corners are at distance $1<1.2$ from the centre. So $T\subset U_0$ and $R=V$.
4. *Enclosure.* Cell 0 is interior (its closure, the closed disc of radius 1.2, is compact inside $V$); cells $1,2,3$ touch the wall. The centre is covered only by cell 0, so (E2) holds; the smallest such codeword is $\tau=\{0\}$, and $B_{0,\{0\}}=T$, compact.
5. *Witness.* $V_0=\{1,2,3\}$, and $\mathrm{lk}(0)$ has the edges $12,23,13$ (the faces $\{0,j,k\}$) and no triangle (as $\{1,2,3\}\notin\Delta$): a hollow triangle, $\tilde H_1=\mathbb F$. Geometrically: the part of $U_0$ where a wall cell also fires is the disc minus the triangle, an annulus around $T$.
6. *Conclusion.* $\hat d_4=2$, the dimension of the arena. With `max_size=4` the face $\{0,j,k\}$ and the non-face $\{0,1,2,3\}$ (size 4) are both visible. (D4 checks the complex from codewords on a grid and $\hat d_4=2$.)

**Worked example 3 (ring versus annulus).** Same Betti numbers, different dimensions.

- *Ring:* worked example 1, Betti $(1,1)$, $\hat d_4=1$ (T2-m: at most $d=1$).
- *Annulus:* the cylinder $S^1\times(0,1)$ (an annulus) with uniform occupancy, and nine cells $(a,b)$, $U_{(a,b)}=I_a\times J_b$, where $I_1,I_2,I_3$ are three arcs of $150°$ as in worked example 1 and $J_{\rm in}=(0,0.4)$, $J_{\rm mid}=(0.3,0.7)$, $J_{\rm out}=(0.6,1)$ are radial bands. (The script centres the arcs at $60°,180°,300°$, a rotation of worked example 1, with the same complex.)

1. *Good cover.* An intersection of products is the product of the intersections: a single arc (L1) times a single interval, contractible. $d=2$.
2. *Complex.* A set $S$ of cells is a face iff its arcs have a common point and its bands have a common point: the arcs used must not be all three, and the bands used must not include both $J_{\rm in}$ and $J_{\rm out}$. The nerve has Betti $(1,1,0)$, like the ring.
3. *Enclosure.* The middle cells $(a,{\rm mid})$ are interior (closure $\bar I_a\times[0.3,0.7]$, compact in the open cylinder). A stimulus at radius $0.5$ in $I_1$ only is covered by $(1,{\rm mid})$ alone: (E2), with $\tau=\{(1,{\rm mid})\}$ and $B=A\times[0.4,0.6]$, where $A$ is the closed arc of points of $I_1$ in no other arc.
4. *Witness.* Take cell $c=(1,{\rm mid})$ and its four neighbours "right" $(2,{\rm mid})$, "left" $(3,{\rm mid})$, "outer" $(1,{\rm out})$, "inner" $(1,{\rm in})$. In $\mathrm{lk}(c)$: right–outer, right–inner, left–outer, left–inner are edges (two arcs plus $I_1$ is fine; bands mid plus one of in/out is fine). Right–left is not (arcs $I_1,I_2,I_3$ together) and outer–inner is not (bands in and out together). So these four neighbours form a chordless 4-cycle, a loop, $\tilde H_1\ne0$. Geometrically, the cells around $c$ form a ring around the patch where $c$ fires alone. (The full witness of T2(b), $W=V_c\setminus\tau$, has 8 vertices and the same $\tilde H_1$.)
5. *Conclusion.* $\hat d_4=2$, and $\hat d_4\le2$ by T2-m. The ring cannot produce a loop in a link (T2(a) with $d=1$), so `max_size=4` separates the two maps. (D1 and D4 check the cycle, the Betti numbers and both values.)

---

## 6. Check map

| Check | What it compares | Control (must fail when the hypothesis is removed) |
|---|---|---|
| D1 | exact nerves of product covers (codewords from exact atoms): ring $\hat d_3=1$; annulus 8×3 and 3×3, 2-torus 4×4, open square 4×4: $\hat d_4=2$; 3-torus 4×4×4 (Betti $(1,3,3,1)$): $\hat d_5=3$. Local Leray over all $W$ (or, when a link has more than 12 vertices and always for the 3-torus, 150 or 25 random $W$ per vertex) never exceeds $d$; (E2) verified | annulus with $m=3$ reads 0 |
| D2 | 60 random jittered covers that provably cover (15 each: circle, 2-torus, annulus, 3-torus): $\hat d_{d+2}=d$, upper bound and (E2) in 15/15 each; cylinder covered by 30 discs of radius 0.16 (500×500 grid codewords): Betti $(1,1,0)$, $\hat d_4=2$ | — |
| D3 | — | (G) removed: $\hat d_4=2$ on a circle; (E) removed: thin annulus 1, three sectors 0; 3-sphere $\hat d_4=0$, $\hat d_5=3$ |
| D4 | worked examples 1–3 | — |
| D5 | `estimate_complex` ($r=0.3$, $\alpha=10^{-3}$, `max_size=4`) on simulated M1 codes with continuous stimuli: ring ($\varepsilon=0.01$, $\delta\in[0,0.5]$, $T=20{,}000$) 1 in 10/10; ring with $\delta=0.7$ ($T=60{,}000$) 1 in 6/6; annulus 6×3 ($T=40{,}000$) 2 in 6/6; 2-torus 4×4 ($\varepsilon=0.005$, $T=40{,}000$) 2 in 6/6. Population window and $\Delta_r=$ nerve checked first | thin annulus reads 1 in 6/6 (as its nerve); ring with $\varepsilon=0.12$: window fails, reads 0 in 6/6 |

In D5 the estimate equalled $\Delta_r$ exactly in 4 of 6 annulus runs and 3 of 6 torus runs; in the other runs the estimate differed from $\Delta_r$ at this $T$, but $\hat d_4$ was still right. Numbers in this note are copied from the script's output (run 4 December 2026).

---

## 7. Not done, and open

- **Finite samples.** T2′ inherits T1's unspecified constants. The witness needs the faces and non-faces in one vertex link to be certified, which is W8's face-test bottleneck (T4, T6).
- **Lower-degree witnesses.** The 3-sphere example shows that a good cover of a $d$-manifold need not have link witnesses in degrees below $d-1$. Whether fine covers (many cells per unit of the map) always have them is open; if they do, a reading $\hat d_m<m-2$ would certify $d$ without assuming $d\le m-2$.
- **Certifying (E) from data.** (E) is a statement about fields, not about the code. A witness found in the data is evidence for the lower bound whatever (E) says.
- **Real data.** Not run here. Head-direction sessions should read 1 and grid modules 2 with `max_size=4`; that is a TOOL/DATA task once the function is ported.

## References

- Hatcher, *Algebraic Topology* (Cambridge, 2002), §3.3: Thm. 3.26, Lemma 3.27, Prop. 3.25, Prop. 3.29 (numbering as recalled; not re-read in this thread).
- Nerve theorem: as cited in [loop-recovery.md](loop-recovery.md) (Borsuk 1948; McCord 1967; Hatcher Cor. 4G.3).
- Kalai and Meshulam (2008), link criterion for Leray numbers (via [embedding-dimension.md](embedding-dimension.md); used only in Remark 3).
- Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu, Youngs (2017), *What makes a neural code convex?*, SIAGA (local obstructions; via the framing note, abstract level).
- Theorems T1, P3, Lemmas N and W: [loop-recovery.md](loop-recovery.md) (independently reviewed, [research/reviews/2026-12-04-math-loop-recovery-review.md](../../research/reviews/2026-12-04-math-loop-recovery-review.md)).
