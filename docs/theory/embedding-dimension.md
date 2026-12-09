# Embedding dimension from noisy codes: Leray and Helly bounds (W8, OP7)

Status labels as in the other theory notes: *Known* (cited, not re-proved), *Proved here*, *Checked numerically* (in `docs/theory/dimension_checks.py`, run by CI), *Conjecture*. Notation and the observation model M1 are those of `statistical-canonical-form.md` §0. Code: `src/neurocodes/dimension.py`. Data: `examples/embedding_dimension_dandi_000552.py`, results in `docs/results/embedding-dimension.md`.

## Summary

1. If the receptive fields are convex open sets in $\mathbb R^d$, the code's simplicial complex is their nerve, so it is $d$-Leray, and every *witness* (an induced subcomplex with nonzero homology in degree $d$) shows the dimension is at least $d+1$. The witnesses used here are empty simplices (the Helly bound), chordless cycles (dimension ≥ 2, impossible for intervals) and octahedra (dimension ≥ 3). *Known.*
2. With noise the raw code's complex is the full simplex (Proposition 5 of the theory notes), so the complex has to be estimated. We estimate it with a co-activity ratio $\hat\nu_\sigma$ that compares each set with its facets, and we prove the estimate is consistent under M1 for the population complex $\Delta_r$ (Theorem E1), and that $\Delta_r$ equals the true complex when false positives are rare and overlaps are not too small (Theorem E2). *Proved here.*
3. The ratio $\hat\kappa_\sigma=O_\sigma/(T\prod\hat p_i)$ used by `significant_relations` is the wrong scale for sets of three or more neurons: with any false-positive rate it calls high-order non-faces faces (Remark E3). This also affects Type-1 relations of degree ≥ 3 in the statistical canonical form. *Proved here; checked numerically.*
4. Thresholding can create witnesses that the fields do not have: two large fields with a moderate overlap lose their edge, and four intervals can then give a chordless cycle, i.e. a false bound of 2 on a line (Proposition E4). It needs a large threshold ($r=0.5$) and was rare in random searches; no false bound of 3 appeared for convex sets in the plane. *Proved here (explicit example); frequencies checked numerically.*
5. The Leray number of the whole estimated complex is not a usable statistic: it is a maximum over exponentially many induced subcomplexes, and a single misjudged high-order set can create a sphere. In simulation it ranged up to 4 for both an open field and a linear track, depending on the threshold. Bounds from small, fully decided witnesses gave 2 and 1. *Checked numerically.* Witnesses found by searching should be confirmed on held-out bins.
6. Data (DANDI 000552, CA1): with held-out confirmation and single-field cells, the open field gives **2** in every session with at least 37 such cells (3 of 3), and linear tracks give **1** in every direction with enough cells, including the same cells that give 2 in the open field. Searched and reported on the same bins, the bound overshoots to 3. These held-out tests are Poisson tests that treat bins as independent; with W1's calibrated tests (thinning and circular shifts) no session confirms more than 1, for lack of effective sample size. See §7 and `docs/results/embedding-dimension.md`.

## 1. Background: bounds from the complex (*Known*)

For a code $\mathcal C$ write $\Delta(\mathcal C)$ for its simplicial complex (all subsets of codewords). If $\mathcal C=\mathrm{code}(\mathcal U,X)$ for open sets $U_i\subseteq X\subseteq\mathbb R^d$, then $\Delta(\mathcal C)=\{\sigma: U_\sigma\neq\emptyset\}$ is the nerve of $\mathcal U$. In the measure version of the theory notes, $\Delta=\{\sigma:\mu(U_\sigma)>0\}$; for open fields and an occupancy $\mu$ with positive density on the arena these agree.

- **Nerve lemma and Leray number.** If the $U_i$ are convex, every nonempty intersection is contractible, so for each $W\subseteq[n]$ the induced subcomplex $\Delta[W]$ is homotopy equivalent to $\bigcup_{i\in W}U_i$ (Borsuk 1948; Björner 2003 survey). An open subset of $\mathbb R^d$ has $\tilde H_i=0$ for $i\ge d$. Hence $\Delta$ is **$d$-Leray**: $\tilde H_i(\Delta[W];\mathbb F)=0$ for all $W$ and all $i\ge d$ (Wegner 1975 proves the stronger $d$-collapsibility). The **Leray number** $L(\Delta)$ is the least such $d$, so the minimal embedding dimension of a convex realization is at least $L(\Delta)$. We use $\mathbb F=\mathrm{GF}(2)$.
- **Helly.** A minimal non-face $\sigma$ (every proper subset a face) makes $\Delta[\sigma]$ the boundary of a simplex, a $(|\sigma|-2)$-sphere. So $L(\Delta)\ge|\sigma|-1$: Helly's theorem.
- **Links.** $\Delta$ is $d$-Leray iff $\tilde H_i(\mathrm{lk}_\Delta\sigma)=0$ for every face $\sigma$ (including $\emptyset$) and every $i\ge d$ (Kalai and Meshulam 2008, Prop. 3.1). *Known; checked numerically here* (check C1: the link computation equals the definition on 400 random complexes). `leray_number` uses links; restricting to links of small faces or to low degrees still gives a valid lower bound, because each nonzero group is a certificate.
- **Intervals.** On a line, the 1-skeleton of the nerve is an interval graph, which is chordal (no induced cycle of length ≥ 4), and Helly's number is 2. So chordless cycles and empty triangles are the two simplest witnesses of dimension ≥ 2.

**Correction to OP7.** The research update says the bounds are "monotone in the complex". The Leray number is monotone under taking *induced* subcomplexes (dropping neurons can only lower it, so a bound from any subset of neurons is valid). It is not monotone under adding or removing faces on a fixed vertex set: a path ($L=1$) is contained in a hollow triangle ($L=2$), which is contained in a solid triangle ($L=0$). Noise adds and removes faces, so it can move the bound either way. This is why consistency has to be proved, and why the bound can be inflated (§4).

## 2. The estimator

Data: a code with counts, $T$ observations. For $\sigma\subseteq[n]$ let $O_\sigma=\#\{t:\sigma\subseteq W_t\}$, $\hat p_i=O_{\{i\}}/T$, and for $|\sigma|\ge2$
$$\hat E_\sigma=\frac1{|\sigma|}\sum_{i\in\sigma}\hat p_i\,O_{\sigma\setminus i},\qquad \hat\nu_\sigma=O_\sigma/\hat E_\sigma .$$
$\hat E_\sigma$ is the count expected if neuron $i$ fired independently of the rest of $\sigma$, averaged over $i$. For pairs $\hat\nu=\hat\kappa$, the ratio of `significant_relations`. Population versions: $q_\sigma=\Pr(\sigma\subseteq W)$, $e_\sigma=\frac1{|\sigma|}\sum_i p_iq_{\sigma\setminus i}$, $\nu_\sigma=q_\sigma/e_\sigma$. If the cells fire independently, $\nu_\sigma=1$.

`estimate_complex` visits sets level by level; $\sigma$ is a candidate when all its facets are faces. With $r\in(0,1)$ and $\alpha$:

- **certified non-face** if $O_\sigma\le r\hat E_\sigma$ and $F_{\mathrm{Pois}}(O_\sigma;\hat E_\sigma)\le\alpha$;
- **certified face** if $O_\sigma>r\hat E_\sigma$ and $\Pr(\mathrm{Pois}(r\hat E_\sigma)\ge O_\sigma)\le\alpha$;
- **undetermined** otherwise.

Vertices are the neurons ever active. The population complex is
$$\Delta_r=\{\sigma:\ p_i>0\ \forall i\in\sigma,\ \nu_\rho>r\text{ for every }\rho\subseteq\sigma\text{ with }|\rho|\ge2\}.$$
`max_size` $=m$ stops at sets of size $m$; write $\Delta^{\le m}$ for faces of size $\le m$.

**Witnesses** (`EstimatedComplex.witnesses`) use only decided sets:
- *empty simplex*: a certified non-face whose facets are certified faces; bound $|\sigma|-1$;
- *chordless cycle* $v_1\dots v_k$, $4\le k\le6$: consecutive pairs certified faces, all other pairs certified non-faces. $\Delta[W]$ has no triangles (a triangle needs three edges among $W$), so it is a circle; bound 2;
- *octahedron*: three certified non-face pairs, the other 12 pairs and all 8 transversal triples certified faces. Any 4 of the 6 vertices contain a non-face pair, so $\Delta[W]$ is the octahedral 2-sphere; bound 3.

A certified non-face pair gives bound 1 (two disjoint fields). The reported **bound** is the largest witness bound. Witnesses of bound ≤ 3 use sets of at most 4 neurons, so the default is $m=4$.

## 3. Consistency

**Theorem E1 (Proved here).** Assume M1 (any $s_i$), $T\to\infty$, a fixed $m\ge2$, and $r\in(0,1)$. Let $\mathcal B$ be the finite family of sets of size $2..m$ that are faces or minimal non-faces of $\Delta_r$, and assume $\nu_\sigma\ne r$ for $\sigma\in\mathcal B$ (genericity). Then almost surely, for all large $T$, the estimated complex equals $\Delta_r^{\le m}$ (whichever way undetermined sets are treated), every set in $\mathcal B$ gets the verdict "face" iff $\nu_\sigma>r$, and the witnesses found are exactly the witnesses of $\Delta_r^{\le m}$. The error probability decays exponentially in $T$.

*Proof.* Under M1 the words are i.i.d., so by the strong law $O_\sigma/T\to q_\sigma$ and $\hat p_i\to p_i$ a.s. for each of the finitely many sets involved, hence $\hat E_\sigma/T\to e_\sigma$.

*Faces.* Let $\sigma\in\Delta_r$, $|\sigma|\ge2$. Its facets are in $\Delta_r$, so $q_{\sigma\setminus i}>0$ (for $|\sigma\setminus i|\ge2$ because $\nu>r>0$ forces $q>0$; for singletons because $p_i>0$), hence $e_\sigma>0$; and $\nu_\sigma>r$ forces $q_\sigma>0$. Then $O_\sigma-r\hat E_\sigma=T(q_\sigma-re_\sigma+o(1))\to+\infty$, so the non-face test fails, and with $\lambda=r\hat E_\sigma\sim Tre_\sigma$ and $O_\sigma/\lambda\to c=\nu_\sigma/r>1$ the Chernoff bound $\Pr(\mathrm{Pois}(\lambda)\ge c'\lambda)\le e^{-\lambda h(c')}$, $h(c)=c\log c-c+1>0$, applied with $c'\in(1,c)$, sends the face test's p-value to 0. So $\sigma$ is certified a face.

*Minimal non-faces.* Let $\sigma\notin\Delta_r$ with all facets in $\Delta_r$. As above $e_\sigma>0$, and since all proper subsets have ratio $>r$, $\nu_\sigma\le r$, hence $\nu_\sigma<r$ by genericity. Then $O_\sigma\le r\hat E_\sigma$ eventually and $F_{\mathrm{Pois}}(O_\sigma;\hat E_\sigma)\le e^{-\hat E_\sigma h(O_\sigma/\hat E_\sigma)}$ with $O_\sigma/\hat E_\sigma\to\nu_\sigma<1$ (for $q_\sigma=0$, $O_\sigma=0$ and the p-value is $e^{-\hat E_\sigma}$). So $\sigma$ is certified a non-face. Neither test can pass for both verdicts, since they need $O\le r\hat E$ and $O>r\hat E$.

*Induction.* On the event that every set in $\mathcal B$ gets its correct verdict (which holds for all large $T$ a.s., $\mathcal B$ being finite), induction on size shows the candidates at each level are exactly the sets of $\mathcal B$ of that size: a candidate has all facets in the current complex, which by induction equals $\Delta_r$ at lower sizes, so it is a face or a minimal non-face of $\Delta_r$. No set is undetermined, so the treatment of undetermined sets does not matter. Witnesses are defined by verdicts on sets in $\mathcal B$, so they agree too. Exponential rates follow from Hoeffding's inequality for the finitely many frequencies together with the Chernoff bounds. $\square$

*Check C3:* five disks around a hole, bit-flip noise ($\varepsilon=0.01,\delta=0.2$), $r=0.3$: $\Delta_r=\Delta$ and the fraction of 20 runs with estimate $=\Delta_r$ and bound 2 is 0, 0, 1 at $T=300$, 3000, 30000.

**Corollary.** The bound converges a.s. to $b(\Delta_r^{\le m})$, the largest witness bound of $\Delta_r$, and $b(\Delta_r)\le L(\Delta_r)$. Theorem E1 is about i.i.d. bins. Real bins are dependent (smoothing, episodes); consistency survives for stationary ergodic bins (the strong law still holds), but the Poisson p-values are then anti-conservative (theory notes, Theorem 9; W1). So the finite-sample error control is the open part, and the holdout confirmation (§6) is the practical remedy.

**Theorem E2 (Proved here: when $\Delta_r=\Delta$).** Assume M1 with bit-flip noise, $\Delta=\{\sigma:\mu(U_\sigma)>0\}$, all $p_i>0$.

(a) If $\mu(U_\sigma)=0$ then $q_\sigma\le\sum_{i\in\sigma}\varepsilon_iq_{\sigma\setminus i}$, so $\nu_\sigma\le|\sigma|\max_{i\in\sigma}\varepsilon_i/p_i$.

(b) If $\mu(U_\sigma)>0$ then $\nu_\sigma\ge\mu(U_\sigma)\prod_{i\in\sigma}(1-\delta_i)\big/\max_{i\in\sigma}p_iq_{\sigma\setminus i}$.

(c) Hence $\Delta_r^{\le m}=\Delta^{\le m}$ if (i) $|\sigma|\max_i\varepsilon_i/p_i<r$ for every minimal non-face $\sigma$ of $\Delta$ of size $\le m$, and (ii) $\mu(U_\sigma)\prod_{i\in\sigma}(1-\delta_i)>r\max_{i\in\sigma}p_iq_{\sigma\setminus i}$ for every face of size $2..m$.

*Proof.* (a) For $\mu$-a.e. $x$ some $i\in\sigma$ has $x\notin U_i$, so $s_i(x)=\varepsilon_i$ and $\prod_{j\in\sigma}s_j(x)=\varepsilon_i\prod_{j\ne i}s_j(x)\le\sum_{i\in\sigma}\varepsilon_i\prod_{j\in\sigma\setminus i}s_j(x)$. Integrate. Then $\nu_\sigma=|\sigma|q_\sigma/\sum_ip_iq_{\sigma\setminus i}\le|\sigma|\sum_i\varepsilon_iq_{\sigma\setminus i}/\sum_ip_iq_{\sigma\setminus i}\le|\sigma|\max_i\varepsilon_i/p_i$. (b) On $U_\sigma$ every $s_i\ge1-\delta_i$, so $q_\sigma\ge\mu(U_\sigma)\prod(1-\delta_i)$, and the mean of the $p_iq_{\sigma\setminus i}$ is at most their maximum. (c) By (ii) every face of $\Delta$ of size $\le m$ has all its subsets of size ≥ 2 with $\nu>r$, so $\Delta^{\le m}\subseteq\Delta_r$. A set $\sigma\notin\Delta$ of size $\le m$ contains a minimal non-face $\rho$ of $\Delta$; if $\rho$'s facets are in $\Delta_r$, (i) and (a) give $\nu_\rho<r$, so $\rho\notin\Delta_r$, and in every case $\sigma\notin\Delta_r$. $\square$

*Check C2:* the inequality in (a), on 820 non-faces of random disk configurations with random $\varepsilon,\delta$: max ratio 1.000 (it is tight).

Reading the conditions: (i) asks false positives per bin to be below $r p_i/|\sigma|$, e.g. $\varepsilon_i<0.005$ for $p_i=0.05$, $r=0.3$, triples. (ii) says each overlap must not be small compared with its facets: roughly $\Pr(x\in U_i\mid x\in U_{\sigma\setminus i})>r\,p_i/\prod(1-\delta)$.

**Remark E3 (Proved here: the independence baseline fails at high order).** Replace $\hat E_\sigma$ by $T\prod_{i\in\sigma}\hat p_i$ (ratio $\kappa_\sigma$). Let $\rho$ be a face and $j$ a cell with $\mu(U_\rho\setminus U_j)>0$. On $U_\rho\setminus U_j$ the product of the $s$'s is at least $\varepsilon_j\prod_{i\in\rho}(1-\delta_i)$, so
$$\kappa_{\rho\cup j}\ \ge\ \frac{\varepsilon_j\prod_{i\in\rho}(1-\delta_i)\,\mu(U_\rho\setminus U_j)}{p_j\prod_{i\in\rho}p_i}.$$
The denominator shrinks geometrically with $|\rho|$, so for any $\varepsilon_j>0$ and any fixed $r$ the non-face $\rho\cup j$ has $\kappa>r$ once $\rho$ is large or its cells are sparse: the test with $\kappa$ cannot certify such non-faces, and the complex fills up (in the first simulation, with the $\kappa$ baseline, faces reached 14 neurons). The ratio $\nu$ has the bound of E2(a), which does not degrade with $|\sigma|$. *Check C5:* three nearly coincident disks and a distant fourth, $\varepsilon=0.003$: $\kappa_\sigma=7.5$, $\nu_\sigma=0.20<r=0.3$ (E2(a) bound 0.20).

*Consequence for the statistical canonical form:* `significant_relations` tests Type-1 relations $x_\sigma$ of degree ≥ 3 with $\kappa$. By the same bound such a relation is not accepted for any `max_ratio` below $\kappa_{\rho\cup j}$, so with false positives, degree-3 Type-1 relations next to strong pairwise overlaps are missed. W1 has since adopted a leave-one-out version of the facet baseline for relations of degree ≥ 3 (`neurocodes.calibrated`, `baseline="facets"`; calibration note, Theorem 14), which is a valid level-$\alpha$ test of "some factor is independent of the rest". The averaged baseline used here is the natural statistic for consistency (Theorem E1); the leave-one-out version is the one with finite-sample error control.

## 4. Thresholding can inflate the bound

**Proposition E4 (Proved here, by an explicit example).** Noise-free ($\varepsilon=\delta=0$), $X=[0,1]$, $\mu$ uniform, intervals $U_0=(0.582,0.608)$, $U_1=(0.022,0.654)$, $U_2=(0.614,0.673)$, $U_3=(0.555,0.882)$. Then $\nu_{13}=0.099/(0.632\cdot0.327)=0.479$, the other overlapping pairs have $\nu>1$, and $U_0\cap U_2=\emptyset$. So for $0.479<r<1$ the population complex $\Delta_r$ is the 4-cycle $0\!-\!1\!-\!2\!-\!3\!-\!0$, a chordless cycle, and $L(\Delta_r)=2$, although the fields are intervals. For $r<0.479$, $L(\Delta_r)=1$. *Check C4.*

The mechanism: two large fields ($U_1$, $U_3$) overlapping by less than $r\,p_1p_3$ lose their edge, while two small fields sitting in and next to the overlap keep the cycle closed. No amount of data removes it, since it is a property of $\Delta_r$. Two safeguards follow: report the bound over a grid of $r$ and use the value reached by at least half of the grid (`consensus` in the example script), and prefer moderate $r$.

*Frequencies (Checked numerically, `docs/theory/dimension_search.py`, not run by CI).* Random noise-free configurations, ratio $\nu$, $r\in\{0.1,0.2,0.3,0.5\}$:
- 1826 random sets of 4–7 intervals: $L(\Delta_r)\le1$ in every case except one at $r=0.5$.
- 1496 random sets of 4–7 convex sets in the unit square (disks, half-planes, ellipses): $L(\Delta_r)\le2$ in every case and every $r$.

**Open question E5 (OP7, next).** Is $\Delta_r$ of convex open sets in $\mathbb R^d$ always $(d+1)$-Leray, or is there an example in the plane with $L(\Delta_r)=3$? The intervals example loses an edge; a planar example would need a 2-sphere, e.g. a solid tetrahedron of four fields whose common overlap is small compared with its triples, or an octahedron. Quantitative Helly theorems (Bárány, Katchalski, Pach 1982: in $\mathbb R^d$ the volume version needs $2d$ sets, not $d+1$) suggest that small common overlaps of 4 sets in the plane are possible, so $L(\Delta_r)=3$ may occur for special configurations even though random search did not find one.

## 5. Why not the Leray number of the whole estimated complex

$L(\hat\Delta)$ is a maximum over all induced subcomplexes. Each set of size $k$ is a test, and sets of size ≥ 4 have small expected counts, so many are undetermined; whichever way they are treated, a single wrong verdict can create a sphere in some link. In simulation (30 cells, 30 min, `dimension_lower_bound(..., leray=True, max_size=None)`), $L(\hat\Delta)$ ranged from 2 to 4 (the cap) in the open field and from 1 to 4 on the linear track, depending on $r$ and on whether undetermined sets were treated as faces or non-faces — while the spatial nerve of the same fields had $L=2$, and the witness bounds were 2 and 1. Theorem E1 still applies to $L(\hat\Delta)$, but the sample size it needs grows with the number of high-order sets. Witnesses use a handful of pairs and triples with large expected counts. *Checked numerically* (C6 for the witness bounds).

## 6. Selection and held-out confirmation

Searching all pairs, triples and quadruples for witnesses at per-test level $\alpha$ selects false witnesses at a rate that grows with the number of candidates, and bins are dependent. `dimension_lower_bound(code, holdout=...)` searches on one part of the data and re-tests, on the other part, the `max_verify` strongest witnesses of each level, at level $\alpha/(\text{tests at that level})$. With independent bins, a false claim "bound ≥ b" then survives with probability at most $\alpha$ (union bound over the re-tested sets of that level; the search part only chooses which sets are tested). `split_code(B, block=...)` alternates blocks of bins between the parts, which keeps slow drift of place fields (common in a novel arena) out of the comparison; splitting the session into first and second halves confirmed fewer witnesses in the first session tried. This is the same remedy W4 adopted for local obstructions.

## 6a. A finite-sample face test (Proposition E6)

Held-out confirmation of a witness needs each of its faces certified, $\nu_\sigma>r$. The block KL bounds of `verify_witness_calibrated` (margin note, Lemma B) do this with a finite-sample guarantee but bound $q_\sigma$, every $p_i$ and every $q_{\sigma\setminus i}$ separately, at level $\alpha/(1+2k)$ each, multiply two upper bounds, and pay $\ln(\text{spacing})$ for the interleaved subsequences. On the open-field data they certify no edge (§7). This section replaces them by one test of the one quantity that matters.

**Setting and definitions.** Let $W_1,\dots,W_T\subseteq\sigma$ be the patterns of the cells of $\sigma$ in consecutive bins, $k=|\sigma|\ge2$. Write $X_i(t)=1[i\in W_t]$, $Y_i(t)=1[\sigma\setminus i\subseteq W_t]$ and $1_\sigma(t)=1[\sigma\subseteq W_t]$. The sequence is *stationary* if the law of $(W_{t+h})_h$ does not depend on $t$, and *jointly $(S-1)$-dependent* if $(W_u)_{u\le a}$ is independent of $(W_u)_{u\ge a+S}$ for every $a$. (The KL bounds apply Lemma B to one indicator series at a time; here the assumption is made for the pattern sequence, which also makes different cells independent at lags $\ge S$.) Fix a lag $D\ge S$, a threshold $r>0$ and $c\in(0,1)$, and set, for $1\le t\le T-D$,
$$Z_t=\tfrac12\bigl(1_\sigma(t)+1_\sigma(t+D)\bigr)-\frac{r}{2k}\sum_{i\in\sigma}\bigl(X_i(t)Y_i(t+D)+X_i(t+D)Y_i(t)\bigr).$$
A *bet* is a number $\lambda_t\in[0,c/r]$ that is a function of $W_1,\dots,W_{t-S}$ only. For $j=1,\dots,D+S$ let $R_j=\{t\le T-D:\ t\equiv j \bmod (D+S)\}$ and
$$E_j=\prod_{t\in R_j}(1+\lambda_tZ_t),\qquad \bar E=\frac1{D+S}\sum_jE_j .$$

**Proposition E6.** *Assume stationarity and joint $(S-1)$-dependence. (a) $Z_t\in[-r,1]$ and $\mathbb E Z_t=q_\sigma-r\,e_\sigma$. (b) If $\nu_\sigma\le r$, then $\mathbb E E_j\le1$ for every $j$, whatever bets are used. (c) If $\nu_\sigma\le r$, then $\Pr(\bar E\ge1/\alpha)\le\alpha$ for every $\alpha\in(0,1]$; so $\min(1,1/\bar E)$ is a valid p-value for the null $\nu_\sigma\le r$.* *Proved here.*

*Proof.* (a) The first term lies in $[0,1]$; the sum has $2k$ terms in $\{0,1\}$, so the subtracted term lies in $[0,r]$. By stationarity $\mathbb E1_\sigma(t)=\mathbb E1_\sigma(t+D)=q_\sigma$. Since $D\ge S$, $W_t$ and $W_{t+D}$ are independent, so $\mathbb E X_i(t)Y_i(t+D)=p_iq_{\sigma\setminus i}$, and likewise with $t$ and $t+D$ swapped. Hence $\mathbb EZ_t=q_\sigma-\frac{r}{2k}\cdot2\sum_ip_iq_{\sigma\setminus i}=q_\sigma-r e_\sigma$.
(b) Each factor is at least $1-(c/r)r=1-c>0$, so every partial product is positive and bounded. List $R_j$ as $t_1<t_2<\dots$, so $t_{l+1}=t_l+D+S$, and let $M_l=\prod_{h\le l}(1+\lambda_{t_h}Z_{t_h})$. For $h\le l$, $Z_{t_h}$ depends on $W$ at times $t_h,t_h+D\le t_l+D=t_{l+1}-S$, and $\lambda_{t_{l+1}}$ on times $\le t_{l+1}-S$; so both are functions of $\mathcal F=\sigma(W_u:u\le t_{l+1}-S)$. $Z_{t_{l+1}}$ depends on $W$ at times $\ge t_{l+1}$ only, hence is independent of $\mathcal F$. Therefore $\mathbb E[M_{l+1}\mid\mathcal F]=M_l\,(1+\lambda_{t_{l+1}}\mathbb EZ_{t_{l+1}})\le M_l$, because $\lambda\ge0$ and, by (a), $\mathbb EZ=q_\sigma-re_\sigma=e_\sigma(\nu_\sigma-r)\le0$ (for $e_\sigma=0$ see the remark below). Taking expectations and inducting, $\mathbb EE_j=\mathbb EM_{|R_j|}\le1$.
(c) $\mathbb E\bar E\le1$ by linearity (no independence between the $E_j$ is needed), and Markov's inequality gives $\Pr(\bar E\ge1/\alpha)\le\alpha\,\mathbb E\bar E\le\alpha$. $\square$

*Remark on $e_\sigma=0$.* $\nu_\sigma$ is defined only when $e_\sigma>0$; if $e_\sigma=0$ then some $p_iq_{\sigma\setminus i}=0$, so $q_\sigma\le\min(p_i,q_{\sigma\setminus i})=0$ and $\mathbb EZ_t=0$, and (b)–(c) still hold.

**The bet used** (`_face_e_value`). $Z_t$ takes at most $3(2k+1)$ values. The bet $\lambda_t$ maximizes, over 64 grid points in $[0,c/r]$ with $c=0.95$, the log-growth $\sum\log(1+\lambda Z_u)$ over every $Z_u$ already complete by time $t-S$ (that is, $u+D\le t-S$; all residues are used), plus two pseudo-observations $+1$ and $-r$ weighted to have mean 0, so that the first bets are 0. Any bet that looks only at bins up to $t-S$ is valid; this one is close to the growth-optimal fixed bet once a few hundred bins are in. Default lag $D=S$.

**What it buys, and its price.** Check C7 (`dimension_checks.py`): on a jointly 15-dependent null with $\nu=0.26<r=0.3$ and $S=16$, the test rejects in 0 of 400 runs at 5% (it is conservative: Markov's inequality is loose); with $S=1$, i.e. the dependence assumption broken, it rejects in 99% — the assumption is not decorative. On an alternative with $\nu\approx2.5$, $T=10\,000$ bins and $S=20$ (pair co-active in 1.5% of bins), the median p-value is 0.012, against 1 for the block KL bounds. The price is the lag: $\mathbb EZ_t$ equals $q_\sigma-re_\sigma$ only if the cells are independent at lag $D$. Place cells are not: the animal's position links cells over seconds. If $\mathbb E X_i(t)Y_i(t+D)=\rho\,p_iq_{\sigma\setminus i}$, the test actually tests $\nu_\sigma\le\rho r$, so $\rho<1$ makes it anti-conservative. `lagged_independence_ratio` estimates $\rho$; on the data it is far from 1 for some edges (§7).

**Worked example (independent bins, $k=2$).** Take $S=D=1$, $r=0.3$, and suppose bins 1–4 of a pair $\{a,b\}$ show patterns $ab,\ a,\ \emptyset,\ ab$. Then $1_\sigma=(1,0,0,1)$, $X_a=(1,1,0,1)$, $X_b=(1,0,0,1)$, $Y_a=X_b$, $Y_b=X_a$. For $t=1$: $\tfrac12(1+0)-\tfrac{0.3}{4}\bigl(X_a(1)X_b(2)+X_a(2)X_b(1)+X_b(1)X_a(2)+X_b(2)X_a(1)\bigr)=0.5-0.075\cdot(0+1+1+0)=0.35$. For $t=2$: $0-0.075\cdot(0+0+0+0)=0$. For $t=3$: $\tfrac12(0+1)-0.075\cdot(0+0+0+0)=0.5$. With residues mod $D+S=2$, $R_1=\{1,3\}$ and $R_2=\{2\}$. The first bet that may use data is $\lambda_3$ (it may use $Z_1$, complete at time $2=3-S$); say $\lambda_1=\lambda_2=0$, $\lambda_3=2$. Then $E_1=(1+0)(1+2\cdot0.5)=2$, $E_2=1$, $\bar E=1.5$, p-value $2/3$. Four bins cannot certify an edge; the e-value grows by a factor $1+\lambda Z_t$ per co-active bin and shrinks a little in bins where the lagged products fire without $\sigma$, so a few thousand bins with a co-activity rate well above $r$ times the lagged baseline drive $\bar E$ past $1/\alpha$.

Background (not relied on; the proof above is self-contained): testing by betting with predictable bets (Waudby-Smith and Ramdas 2024, *JRSSB*) and averaging e-values under arbitrary dependence (Vovk and Wang 2021, *Ann. Statist.*). Not verified against the sources in this PR.

## 6b. A spikes-only test for cells with several fields (Lemma E7)

A place cell with two fields is not a convex receptive field, and it can close a chordless cycle on a line, i.e. a false bound of 2 (§8; on the e15-13f1 220118 track the held-out bound is 2 with all place cells and 1 with single-field cells). The filter used so far counts fields on the rate map, which needs position. This section gives a test from spikes alone, based on the link of a vertex.

**Definitions.** Let $U_1,\dots,U_n$ be open subsets of $\mathbb R^d$ (the fields). The *neighbours* of $i$ are $N(i)=\{j\ne i: U_i\cap U_j\ne\emptyset\}$. The *link graph* $G_i$ has vertex set $N(i)$ and an edge $jk$ when $U_i\cap U_j\cap U_k\neq\emptyset$; it is the 1-skeleton of the link of $i$ in the nerve. The part of $U_i$ *covered by the other cells* is $X_i=U_i\cap\bigcup_{j\in N(i)}U_j$.

**Lemma E7.** *If $X_i$ is connected, then $G_i$ is connected. In particular, if $U_i$ is convex (or just connected) and $U_i\subseteq\bigcup_{j\ne i}U_j$, then $G_i$ is connected.* *Proved here.*

*Proof.* Suppose $N(i)=P\sqcup Q$ with $P,Q$ nonempty and no edge between $P$ and $Q$. Put $A=\bigcup_{j\in P}(U_i\cap U_j)$ and $B=\bigcup_{k\in Q}(U_i\cap U_k)$. Both are open, nonempty (each $j\in N(i)$ has $U_i\cap U_j\ne\emptyset$), and $A\cup B=X_i$. A point of $A\cap B$ lies in $U_i\cap U_j\cap U_k$ for some $j\in P$, $k\in Q$, which would be an edge; so $A\cap B=\emptyset$ and $X_i$ is not connected. For the second sentence, the covering assumption gives $X_i=U_i$, which is connected. $\square$

**Removing cells.** Deleting a set $C$ of neighbours from the family gives the link graph $G_i-C$ (the edges of $G_i$ only involve $i$, $j$, $k$), so the lemma applies to $G_i-C$ with $X_i$ replaced by $U_i\cap\bigcup_{j\in N(i)\setminus C}U_j$. And deleting a cell from the code deletes one vertex of the complex: every induced subcomplex on the other vertices is unchanged, so **removing cells can only remove witnesses**, never create one. A screen that removes too many cells costs power, not validity.

**The tests** (`neurocodes.dimension`). `link_components(est, i)` builds $G_i$ from an estimated complex (`max_size` ≥ 3): neighbours are certified face pairs $\{i,j\}$, edges certified face triples $\{i,j,k\}$. If the estimate equals the population complex and that equals the nerve (Theorem E2's window), a split $G_i$ means $X_i$ is disconnected: $i$ has several fields, or the recorded cells cover its field with a gap. Other cells with two fields often *bridge* the two groups, so `multi_field_cells` removes every set of at most `max_cut` (default 1) neighbours in turn and flags $i$ when two components of at least `min_component` (default 3) neighbours remain. `link_conductance(B, i)` is a graded heuristic: partners weighted by how often they fire together while $i$ fires, scored by the best spectral sweep cut (0: two groups that never co-fire); no threshold for it is proved.

**Worked example.** A track $[0,10]$. Cell 0 has two fields, $U_0=(0.5,3.5)\cup(6.5,9.5)$. Cells 1–4 tile the left: $(0,1.6),(0.8,2.4),(1.6,3.2),(2.4,4.0)$; cells 5–8 tile the right: $(6,7.6),(6.8,8.4),(7.6,9.2),(8.4,10)$; cell 9 is $(3.8,6.2)$.
- *Neighbours of 0:* cells 1–8 (each meets one of the two pieces of $U_0$); cell 9 does not meet $U_0$.
- *Edges of $G_0$:* $\{0,1,2\}$: $(0.5,3.5)\cap(0,1.6)\cap(0.8,2.4)=(0.8,1.6)\ne\emptyset$, so 1–2 is an edge; likewise 2–3, 3–4 on the left and 5–6, 6–7, 7–8 on the right. 1–3 is not ($(0,1.6)\cap(1.6,3.2)=\emptyset$). No left cell meets a right cell, so there is no edge across.
- So $G_0$ has two components, the paths 1–2–3–4 and 5–6–7–8, and $X_0=(0.5,3.5)\cup(6.5,9.5)$ is disconnected, as the lemma requires.
- *The false witness:* 0–4–9–5–0 is a 4-cycle of the nerve ($U_0\cap U_4=(2.4,3.5)$, $U_4\cap U_9=(3.8,4.0)$, $U_9\cap U_5=(6,6.2)$, $U_5\cap U_0=(6.5,7.6)$) with no chord ($U_0\cap U_9=\emptyset$, $U_4\cap U_5=\emptyset$): a chordless cycle, hence a bound of 2, on a line. With components of size 4, `multi_field_cells` flags cell 0 with no cut, and removing it removes the cycle; no other witness appears. `tests/test_dimension.py::test_link_split_flags_two_field_cell` runs this layout (without cell 9) on noisy samples.

**What it does not catch.** (i) Two fields close enough that a single cell meets both: then $X_i$ can be connected, $G_i$ is connected, and the test is silent. Such a cell may or may not create a false witness. (ii) A split bridged by more than `max_cut` other multi-field cells. In simulation (check C8 and the results page) the test flags merged two-field units with far-apart fields and never flags single-field cells, but when 6 of 40 cells have two random fields it catches about 1 in 6 of them.

## 7. Data

Full tables: `docs/results/embedding-dimension.md`. DANDI 000552, CA1 pyramidal place cells, 7 open-field sessions (3 mice), 3 of them with a linear track in the same recording. Single-field cells only; held-out confirmation on alternating 30 s blocks.

- **Open field:** bound 2 in the three sessions with 37, 86 and 109 single-field cells, from chordless cycles of 4–6 cells; 1 in the sessions with 13–32 cells (too few for a confirmed cycle).
- **Linear track:** bound 1 in all four directions with 23–84 cells, including e15-13f1 220118, whose cells give 2 in the open field.
- **Same bins:** 3 in two open-field sessions and 2–3 on the tracks. The held-out step removed every such witness except one empty tetrahedron at r = 0.1, so the threshold consensus stays at 2.
- **All place cells (no single-field filter):** the e15-13f1 220118 track gives 2 held out. Multi-field cells are not convex fields, and they create the cycles.

- **Calibrated confirmation** (`dimension_lower_bound(..., holdout=<matrix>)`: non-faces by W1's thinned exact test or circular shifts, faces by block KL confidence bounds, family-wise 5% per level): 1 in every session. The witnesses are there (a non-face pair with 0 co-active bins against 20 expected), but 12–24 min of held-out activity in 1–2 s episodes is not enough to certify them at a valid level after correction.

- **Whole-session, cross-fitted evidence** (`session_evidence`): search on even blocks, test on odd ones and the reverse; a witness's p-value is the largest over its sets; non-faces by thinned exact or shift tests, faces by a circular block bootstrap of $\hat\nu$ (asymptotically valid, Künsch 1989); Bonferroni over the ~20 witnesses tested. e15-13f1 220119 gives p = 0.012 for dimension ≥ 2; pooled over the 5 open-field recordings with witnesses, min-p × 5 = 0.062 and Fisher 0.31; every track recording gives 1. With KL face bounds instead of the bootstrap every witness gets p = 1: certifying faces, not non-faces, is now the limit.

- **Finite-sample e-value face test** (Proposition E6, `face_test="evalue"`, run 20261208T061159Z-w8-evalue-face-test-000552): the best 220119 witness gets p = 0.023 (KL bounds: 1), 0.45 after the correction over 20 witnesses; no recording confirms 2 at a finite-sample level. The lagged co-activity ratio of the witnesses' edges is 0.39–2.49, so E6's lag-independence assumption does not hold well for place cells.

- **Spikes-only screen for multi-field cells** (Lemma E7, run 20261209T082619Z-w8-multifield-link-test-000552): the strict link test flags no cell in any recording with more than 55 place cells; the graded score ranks multi-field cells lower (AUC 0.68–0.78 in the recordings with at least 54 cells), but no drop level both restores 1 on the 220118 track and keeps 2 in the open fields. The position-based filter stays.

So OP7's target is met in the Poisson-calibrated sense, with the linear track as a negative control, and in one recording with an asymptotically valid face test, but not yet with finite-sample tests throughout. Closing that gap needs a tighter finite-sample face test or more open-field recordings to pool.

## 8. What is not proved

- Finite-sample error control with dependent bins: Proposition E6 gives a finite-sample face test, but it assumes cells are independent at lag `spacing`, which place cells violate (§6a), and on these data it confirms nothing after correction. The calibrated confirmation (W1's thinned and shift tests with KL face bounds) is valid but, on these data, too weak to confirm 2; the whole-session evidence that does confirm 2 in one recording uses a block bootstrap for faces, valid only asymptotically; the search step still uses Poisson tests.
- E5: whether $\Delta_r$ of planar convex sets can have $L=3$.
- Place cells with several fields are not convex receptive fields; a cell with two fields can create a chordless cycle on a line, and without the single-field filter one track did give 2. Lemma E7 (§6b) gives a spikes-only test that is sound in the population limit but misses most two-field cells on real data (§7); the position-based filter stays.
- Upper bounds on dimension: none here. A bound of 2 with no confirmed witness of 3 is consistent with, not a proof of, a planar convex realization.

## References

- Borsuk (1948), *On the imbedding of systems of compacta in simplicial complexes*, Fund. Math.; Björner (2003), *Nerves, fibers and homotopy groups*, JCTA.
- Wegner (1975), *d-collapsing and nerves of families of convex sets*, Arch. Math.
- Kalai and Meshulam (2008), *Leray numbers of projections and a topological Helly-type theorem*, J. Topology.
- Bárány, Katchalski, Pach (1982), *Quantitative Helly-type theorems*, Proc. AMS.
- Curto, Gross, Jeffries, Morrison, Omar, Rosen, Shiu, Youngs (2017), *What makes a neural code convex?*, SIAGA.
- Huszár, Zhang, Blockus, Buzsáki (2022), *Preconfigured dynamics in the hippocampus are guided by embryonic birthdate and rate of neurogenesis*, Nat. Neurosci. (DANDI 000552).
