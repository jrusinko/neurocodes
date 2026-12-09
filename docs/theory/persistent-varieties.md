# Persistent varieties of neural ideals

*Research notes, 8 December 2026, Math track (Joe's question of 8 December: "is there something like a persistent variety, a family of varieties as a function of the threshold, with components that persist?"). The software is `neurocodes.varieties`; numerical checks are in [`persistent_varieties_checks.py`](persistent_varieties_checks.py) (run `python docs/theory/persistent_varieties_checks.py`, about 30 seconds; CI runs it). The figure is made by [`examples/persistent_variety_simulated.py`](../../examples/persistent_variety_simulated.py). This note builds on the threshold family of [persistent-canonical-form.md](persistent-canonical-form.md) (W3, cited as W3) and does not change any earlier result.*

**Status labels**, as in the other notes: *Proved here* (complete proof below; counts as informal-proof until an independent review row exists in `research/EVIDENCE.md`), *Known* (cited, used as stated, hypotheses checked), *Cited, not checked* (the statement is quoted but its source was not read in full), *Checked numerically* (supports, does not prove), *Conjecture* / *Open*.

## Summary

**Short answer to the question.** Partly yes, partly new as far as this search went.

1. For the *monotone* part of the code, its simplicial complex, the idea exists: Suwayyid and Wei (*Persistent Stanley–Reisner theory*, arXiv:2503.23482, 2025) track the minimal primes ("facet ideals") of the Stanley–Reisner ideal along a filtration and give them birth and death times. The zero set of the Stanley–Reisner ideal is a union of coordinate subspaces, one per facet, so their facet barcode *is* a barcode of irreducible components of a family of varieties. On our threshold filtration these bars have a closed form (Proposition 8).
2. For the *whole* neural ideal, the picture at one threshold is known: Curto, Itskov, Veliz-Cuba and Youngs (*The neural ring*, Bull. Math. Biol. 2013, Section 5) show that the minimal primes of $J_C$ correspond to the maximal "patterns" of the code, the maximal intervals of the Boolean lattice inside $C$. We found no treatment of the family of these varieties across a threshold. This note defines it (the **persistent variety**), shows it is *not* a filtration, and proves the basic properties: what the components are, a component margin whose sign decides membership, stability under noise, a dimension bound for one-dimensional stimulus spaces, and the relation to the Stanley–Reisner level. `neurocodes.varieties.persistent_variety` computes the whole family as one object.

| # | Result | Status | What it means for the project |
|---|---|---|---|
| P1 | Over any infinite field (we use $\mathbb R$), the variety of the neural ideal is the union of the affine subspaces $L_Q$ of the **maximal cubes** $Q\subseteq C$; these are its irreducible components, and $\dim V=\max\lvert\text{free set}\rvert$. Over $\mathbb F_2$ the same decomposition is the primary decomposition of Curto et al. | Over $\mathbb F_2$: Known (CIVY Thm 5.4, Cor 5.5, Lemma 5.6). Over infinite fields and the point criterion: Proved here; checked numerically (V1) | The variety has real geometry: each component is a set of neurons that fire in every combination while the others are fixed. Over $\mathbb F_2$ the variety is just the code. |
| P2 | **Duality**: the components of $V(J_C)$ are the canonical form of the complementary code, and the canonical form of $J_C$ is the set of maximal cubes of the complement | Proved here; checked numerically (V1) | Components and canonical form are the same computation on complementary codes (prime implicants). The software uses cube merging and checks it against this route. |
| P3 | The family $\theta\mapsto V(\theta)$ is **not nested** in either direction, and a component can be present on several separate threshold intervals | Proved here (examples); checked numerically (V4) | There is no persistence module by inclusion. The persistent variety is recorded as lifetime sets, one per component. |
| T5 | **Component margin** $k_Q(\theta)$: positive exactly where $L_Q$ is a component, negative where not; 1-Lipschitz in $\theta$; moves by at most $\varepsilon$ when every normalised tuning curve moves by $\varepsilon$. Hence components with margin $>\varepsilon$ persist under any $\varepsilon$-perturbation, and $\dim V(\theta)$ has a two-sided band | Proved here; checked numerically (V2, V3) | With a confidence band $\varepsilon$ for the rate maps (W3's lap bootstrap), components with margin $>\varepsilon$ are certified. In simulation: 13 certified, none wrong (Section 6). |
| P7 | If every field is an interval of a path or an arc of a cycle (unimodal tuning on a track or a ring), every component has **dimension at most 2**, at every threshold; the bound is sharp. Convex fields in the plane allow any dimension | Proved here; checked numerically (V5) | A certified component of dimension $\ge3$ rules out one-dimensional unimodal fields. It does not tell a track from a ring. |
| P7c | Closed balls in $\mathbb R^m$ in general position: at most $m+1$ can be independent, so ball-shaped fields give $\dim V\le m+1$ | Cited, not checked (Attali and Edelsbrunner 2005 state the bound; the original source was not loaded) | A possible dimension witness for isotropic fields; open until the source is checked. |
| P8 | **Stanley–Reisner level**: $V(\theta)\subseteq V(I_{\Delta(\theta)})$; the latter is monotone, its components are the facets $F$, and $F$ is a component exactly for $\theta\in(\max_v\theta^*_{F\cup v},\,\theta^*_F]$, a single bar whose ends move by at most $\varepsilon$ | Definitions Known (Suwayyid–Wei 2025); statements Proved here; checked numerically (V6) | The facet barcode is the monotone shadow of the persistent variety, and the dual of W3's minimal-non-face bars. |

## 1. Literature review (8 December 2026)

**What was searched.** Web search (standard mode) with the queries: persistent Stanley–Reisner theory / persistent facet ideals; "persistent algebraic variety" or "persistent varieties", filtration of ideals, irreducible components; neural ring primary decomposition, pseudo-monomial ideal minimal primes; persistent commutative algebra, persistent graded Betti numbers; neural code threshold filtration neural ideal; canonical form and prime implicants of the complement code; persistence of irreducible components of a parametrised family (zigzag); independent families of balls. Only names of published work and general terms were sent.

**What was read** (through automated summaries of the PDFs; we quote definitions and theorem numbers, not proofs):

| Source | What it contains that matters here |
|---|---|
| F. Suwayyid, G.-W. Wei, *Persistent Stanley–Reisner theory*, arXiv:2503.23482 (2025) | Persistent Stanley–Reisner ideals $I(\Delta^t)$ along a filtration; facet ideals $P_\sigma$ (Def. 3.5) with $I(\Delta)=\bigcap_\sigma P_\sigma$ over facets; birth, death and barcodes of facets (Defs. 3.8, 3.10); facet persistence module (Def. 3.11; structure maps send a prime to itself while it stays minimal, else to 0); persistent graded Betti numbers (Def. 3.2, a persistent Hochster formula); a stability statement (Thm. 3.19). The summary flags that the stability proof is a sketch. No variety or zero set is defined as such. |
| F. Suwayyid, G.-W. Wei, *Persistent commutative algebra on graphs and hypergraphs*, arXiv:2512.17619 (2025) | Persistent Betti numbers of edge ideals, a persistent Hochster formula (Thm. 3.2), persistent minimal primes from minimal vertex covers (Section 4). No persistent variety. |
| C. Curto, V. Itskov, A. Veliz-Cuba, N. Youngs, *The neural ring*, Bull. Math. Biol. 75 (2013), Section 5 (published PDF) | For $a\in\{0,1,*\}^n$: $V_a\subseteq\{0,1\}^n$ the points agreeing with $a$, $p_a=\langle x_i-a_i: a_i\ne *\rangle$. Lemma 5.1: $J_C\subseteq p_a$ iff $V_a\subseteq C$. Lemma 5.3: $a$ maximal iff $p_a$ is a minimal prime of $J_C$. Theorem 5.4: $J_C=\bigcap p_{a_i}$ is the unique irredundant primary decomposition. Corollary 5.5, Lemma 5.6: $C=\bigcup V_{a_i}$ over maximal $a_i$; $V_a$ is an interval of the Boolean lattice. Field: $\mathbb F_2$; varieties are subsets of $\{0,1\}^n$. No threshold family. |
| V. S. Yerrapati, R. Dixit, A. K. Shukla, arXiv:2609.30279 (2026) | Neural ideals of trained networks, one fixed threshold per neuron; a stabilisation theorem in the number of samples. No family over thresholds. |
| D. Attali, H. Edelsbrunner, *Inclusion–exclusion formulas from independent complexes*, SoCG 2005 | States that at most $d+1$ closed balls in general position in $\mathbb R^d$ are independent (all $2^{d+1}$ Boolean atoms non-empty), with the four-disk example (14 regions < 16). No source is cited on that page. |

**What did not load or was not searched.** The ar5iv HTML of *The neural ring* was truncated before Section 5 (the published PDF was used instead). Only titles were seen for *Localized persistent commutative algebra* (arXiv:2609.02858), *Commutative algebra-enhanced topological data analysis* (arXiv:2504.09174) and *Asymptotic properties of filtrations of ideals* (arXiv:2601.13794; "filtration" there is the commutative-algebra sense, such as symbolic powers). The classical source for independent balls (usually attributed to Rényi, Rényi and Surányi, 1951) was not loaded. alphaXiv and OpenAlex were not searched this round. A different question also called "persistence of varieties" (persistent homology of point samples *from* a variety, e.g. Breiding, Kališnik, Sturmfels and Weinstein, *Learning algebraic varieties from samples*, 2018) was not read; it is not about families of ideals.

**What this means.** Suwayyid–Wei's facet barcodes are the components of a monotone family of Stanley–Reisner varieties; Section 5 places our threshold filtration in that framework. For the full neural ideal along a threshold we found nothing, but a search that finds nothing does not show novelty, so this note claims no novelty.

## 2. Setting and definitions

Throughout, $[n]=\{1,\dots,n\}$ are the neurons, $X$ is a finite non-empty set of stimulus points (the visited spatial bins of a rate map, or a finite stimulus set), and each neuron has a normalised tuning curve $\lambda_i:X\to[0,1]$ with $\max_X\lambda_i=1$, as in W3 Section 0 (in the software, a matrix `values` of shape points × neurons).

**Definition 1 (the code at a threshold; W3 Section 0).** At threshold $\theta\in(0,1]$ the receptive field of neuron $i$ is $U_i(\theta)=\{x:\lambda_i(x)\ge\theta\}$, the codeword at $x$ is $w_\theta(x)=\{i:\lambda_i(x)\ge\theta\}$, and the code is $C(\theta)=\{w_\theta(x):x\in X\}\subseteq 2^{[n]}$. A codeword is identified with its 0/1 indicator vector in $\{0,1\}^n$.

**Definition 2 (neural ideal over a field).** Let $k$ be a field and $k[x]=k[x_1,\dots,x_n]$. For disjoint $\sigma,\tau\subseteq[n]$ the *pseudo-monomial* is $f_{\sigma,\tau}=\prod_{i\in\sigma}x_i\prod_{j\in\tau}(1-x_j)$. For a word $v\subseteq[n]$ the *characteristic pseudo-monomial* is $\rho_v=f_{v,[n]\setminus v}$; at a 0/1 point $u$, $\rho_v(u)=1$ if $u=v$ and $0$ otherwise. The *neural ideal* of a code $C$ is $J_C^k=\langle\rho_v: v\notin C\rangle\subseteq k[x]$. For $k=\mathbb F_2$ this is the neural ideal $J_C$ of Curto et al.; the canonical form $CF(J_C)$ is the set of minimal pseudo-monomials in $J_C$ (W3, `neurocodes.algebra.canonical_form`).

**Definition 3 (variety).** For an ideal $J\subseteq k[x]$, $V_k(J)=\{x\in k^n: f(x)=0\text{ for all }f\in J\}$, with the Zariski topology (closed sets are varieties). A variety is *irreducible* if it is not the union of two proper closed subsets; every variety is a finite union of irreducible ones, and the union with no member contained in another is unique; its members are the *irreducible components* (standard; e.g. Cox, Little and O'Shea, *Ideals, Varieties, and Algorithms*, Ch. 4 §6, *Known*). The *dimension* of a finite union of affine subspaces is the largest of their dimensions.

**Definition 4 (pattern, cube, affine subspace).** A *pattern* $Q=(\sigma,\tau,S)$ is a partition of $[n]$ into neurons that are on ($\sigma$), off ($\tau$) and free ($S$). We write it as a string over $\{1,0,*\}$, neuron 1 first (Curto et al.'s $a\in\{0,1,*\}^n$). Its
* *cube* is $\mathrm{cube}(Q)=\{w:\sigma\subseteq w\subseteq\sigma\cup S\}$, the interval $[\sigma,\sigma\cup S]$ of the Boolean lattice, with $2^{|S|}$ words; its *top* is $\sigma\cup S$;
* *affine subspace* is $L_Q=\{x\in k^n: x_i=1\ (i\in\sigma),\ x_j=0\ (j\in\tau)\}$, of dimension $\dim Q=|S|$; its 0/1 points are exactly $\mathrm{cube}(Q)$;
* *one-step extensions* are $Q{+}i$ for $i\in\sigma\cup\tau$: the pattern with $i$ made free.

$Q$ is a *cube in $C$* if $\mathrm{cube}(Q)\subseteq C$, and a *maximal cube in $C$* if no cube in $C$ strictly contains its cube. The *pattern of a point* $x\in k^n$ is $a(x)=(\{i:x_i=1\},\{i:x_i=0\},\{i:x_i\notin\{0,1\}\})$.

**Definition 5 (persistent variety).** Fix an infinite field $k$ (we use $k=\mathbb R$; the algebraic closure of $\mathbb F_2$ gives the same combinatorics) and a threshold range $(\theta_{\min},\theta_{\max}]$. The *persistent variety* of the tuning curves is the family
$$\theta\longmapsto V(\theta)=V_k\big(J^k_{C(\theta)}\big)\subseteq k^n,$$
recorded through, for every pattern $Q$, its **presence set** $P_Q=\{\theta:\mathrm{cube}(Q)\subseteq C(\theta)\}$ and its **lifetime** $\Lambda_Q=\{\theta: L_Q\text{ is an irreducible component of }V(\theta)\}$. The **barcode** is the list of maximal intervals of all non-empty $\Lambda_Q$, each labelled by $Q$ and coloured by $\dim Q$. The **dimension profile** is $\theta\mapsto\dim V(\theta)$.

## 3. One threshold: what the components are

**Proposition 1.** Let $C\ne\emptyset$ be a code on $n$ neurons and $k$ any field.

(a) *(Proved here.)* A point $x\in k^n$ lies on $V_k(J^k_C)$ if and only if the cube of its pattern lies in $C$: $\mathrm{cube}(a(x))\subseteq C$.

(b) *(Proved here; over $\mathbb F_2$ this is CIVY Lemma 5.6.)* $V_k(J^k_C)=\bigcup_{Q}L_Q$ over the maximal cubes $Q$ in $C$, and $V_k(J^k_C)\cap\{0,1\}^n=C$.

(c) *(Proved here; the ideal-level statement over $\mathbb F_2$ is CIVY Theorem 5.4 and Corollary 5.5.)* If $k$ is infinite, the irreducible components of $V_k(J^k_C)$ are exactly the $L_Q$ for maximal cubes $Q$ in $C$; distinct maximal cubes give distinct, non-nested components; and $\dim V_k(J^k_C)=\max\{\dim Q: Q\text{ a cube in }C\}$.

(d) Over $k=\mathbb F_2$, $V(J_C)=C$, a finite set whose components are its points. *(Known: CIVY, stated in the proof of Lemma 3.2, Section 6.1.2; it also follows from (b).)*

*Proof.* (a) A product of field elements is non-zero iff every factor is, so $\rho_v(x)\ne0$ iff $x_i\ne0$ for all $i\in v$ and $x_j\ne1$ for all $j\notin v$; that is, iff ($x_i=0\Rightarrow i\notin v$) and ($x_j=1\Rightarrow j\in v$); that is, iff $v\in\mathrm{cube}(a(x))$. Now $x\in V(J_C^k)$ iff every generator $\rho_v$, $v\notin C$, vanishes at $x$ (an ideal's zero set is the common zero set of its generators), iff no $v\notin C$ lies in $\mathrm{cube}(a(x))$, iff $\mathrm{cube}(a(x))\subseteq C$.

(b) If $x\in V$, then by (a) $Q=a(x)$ is a cube in $C$ and $x\in L_{Q}$; it lies in some maximal cube $Q'$ in $C$ (cubes in $C$ are finitely many), and $L_Q\subseteq L_{Q'}$ by the claim below. Conversely, let $Q$ be a cube in $C$ and $x\in L_Q$. Every coordinate fixed by $Q$ is fixed by $a(x)$ with the same value, so $\mathrm{cube}(a(x))\subseteq\mathrm{cube}(Q)\subseteq C$, and $x\in V$ by (a). The 0/1 points of $L_Q$ are $\mathrm{cube}(Q)$, and every word $w\in C$ is the cube of the pattern $(w,[n]\setminus w,\emptyset)$, so $V\cap\{0,1\}^n=C$.

*Claim: $L_Q\subseteq L_{Q'}$ iff $\mathrm{cube}(Q)\subseteq\mathrm{cube}(Q')$.* ($\Rightarrow$) take 0/1 points. ($\Leftarrow$) $\mathrm{cube}(Q)$ contains $\sigma$ and $\sigma\cup S$. If $i\in\sigma'$, every word of $\mathrm{cube}(Q')$, hence of $\mathrm{cube}(Q)$, contains $i$; since $\sigma\in\mathrm{cube}(Q)$, $i\in\sigma$. If $j\in\tau'$, no word of $\mathrm{cube}(Q)$ contains $j$; since $\sigma\cup S\in\mathrm{cube}(Q)$, $j\in\tau$. So every equation of $L_{Q'}$ is an equation of $L_Q$.

(c) Each $L_Q$ is an affine subspace; over an infinite field its coordinate ring is a polynomial ring in $|S|$ variables, a domain, so $L_Q$ is irreducible of dimension $|S|$. By the claim, distinct maximal cubes give subspaces neither of which contains the other. So (b) writes $V$ as a finite union of irreducible closed sets with no containments, which is the (unique) decomposition into irreducible components (Definition 3). The dimension statement follows because every cube lies in a maximal one.

(d) Over $\mathbb F_2$ every point is 0/1, so by (b) $V=C$; finite sets in the Zariski topology are unions of points. $\square$

*Why work over an infinite field.* Over $\mathbb F_2$ the variety forgets the cube structure (the code $\{\emptyset,\{1\},\{2\},\{1,2\}\}$ is four points); over $\mathbb R$ it is one plane, because neurons 1 and 2 occur in every combination (check V1c). The geometry, components and dimension, lives over an infinite field, while the 0/1 points are always the code.

**Reading for neuroscience.** A component $Q=(\sigma,\tau,S)$ says: whenever the neurons of $\sigma$ are on and those of $\tau$ are off, the neurons of $S$ are seen in every on/off combination (they are "independent given the context"), and no further neuron can be added to $S$. A component of dimension 0 is a codeword none of whose Hamming neighbours is in the code. A one-dimensional component with $\sigma=\emptyset$ and $S=\{i\}$ says "$\emptyset$ and $\{i\}$ both occur and nothing more combines with them": at a high threshold on a track, each cell's field is surrounded by silence.

**Proposition 2 (duality; Proved here).** Let $C^c=\{0,1\}^n\setminus C$. For a pattern $Q=(\sigma,\tau,S)$, $f_{\sigma,\tau}(w)=1$ exactly for $w\in\mathrm{cube}(Q)$. Hence $\mathrm{cube}(Q)\subseteq C$ iff $f_{\sigma,\tau}$ vanishes on $C^c$ iff $f_{\sigma,\tau}\in J_{C^c}$, and
$$\{\text{components of }V(J_C)\}\ \longleftrightarrow\ CF(J_{C^c}),\qquad CF(J_C)\ \longleftrightarrow\ \{\text{maximal cubes of }C^c\},\qquad Q\mapsto f_{\sigma,\tau}.$$
(If $C^c=\emptyset$, $V=k^n$ is one component and $J_{C^c}$ is the whole ring with canonical form $\{1\}$, which matches $Q=(\emptyset,\emptyset,[n])$.)

*Proof.* $f_{\sigma,\tau}(w)=1$ iff $\sigma\subseteq w$ and $w\cap\tau=\emptyset$, i.e. $w\in\mathrm{cube}(Q)$. A pseudo-monomial lies in the neural ideal of a code $D$, over any field, iff it vanishes on $D$: expanding $\prod_{s\in S}\big(x_s+(1-x_s)\big)=1$ gives $f_{\sigma,\tau}=\sum_{w\in\mathrm{cube}(Q)}\rho_w$, so if $f_{\sigma,\tau}$ vanishes on $D$ every $\rho_w$ in the sum is a generator of $J^k_D$; conversely every element of $J^k_D$ vanishes on $D$, because $\rho_v(u)=0$ for 0/1 points $u\ne v$. (The same expansion with $\sigma=\tau=\emptyset$ gives $\sum_v\rho_v=1$, so $J_\emptyset$ is the whole ring.) *[Review, 9 December 2026: this argument replaces a citation to CIVY Lemma 4.2, which states a different fact (about the ideal of a receptive-field cover) and is over $\mathbb F_2$ only.]* A larger cube means smaller $\sigma$ and $\tau$, i.e. a divisor; so maximal cubes in $C$ correspond to minimal pseudo-monomials in $J_{C^c}$, which is the canonical form. The second correspondence is the first applied to $C^c$. $\square$

In Boolean-function language: the canonical form lists the prime implicants of the indicator of the non-codewords, and the components list the prime implicants of the indicator of the code. `maximal_patterns` computes components by merging cubes that differ in one fixed coordinate (as in the Quine–McCluskey method); `components_via_complement` uses Proposition 2. Check V1 compares both with brute force on every code with $n\le3$ and 3000 random codes with $n=4$ to $6$ (no mismatch), and checks (a) with exact rational arithmetic on 2400 points of $\mathbb Q^n$.

## 4. Across thresholds

**Lemma 4 (codeword lifetimes; Proved here, a special case of W3 (0.1)).** For a word $w$ put $b_w(x)=\min_{i\in w}\lambda_i(x)$ ($+\infty$ if $w=\emptyset$) and $a_w(x)=\max_{j\notin w}\lambda_j(x)$ ($-\infty$ if $w=[n]$). Then
$$w\in C(\theta)\iff\theta\in\bigcup_{x\in X}\big(a_w(x),\,b_w(x)\big],$$
a union of at most $|X|$ intervals (for $w=\emptyset$ the interval is $(a_\emptyset(x),+\infty)$; lifetimes are read inside the threshold range, as in Section 5). With the **codeword margin** $g_w(\theta)=\max_x\min\big(b_w(x)-\theta,\ \theta-a_w(x)\big)$ (W3's $g_{\rho_w}$): $g_w(\theta)>0\Rightarrow w\in C(\theta)$; $w\in C(\theta)\Rightarrow g_w(\theta)\ge0$; $g_w(\theta)<0\Rightarrow w\notin C(\theta)$.

*Proof.* $w_\theta(x)=w$ iff $\lambda_i(x)\ge\theta$ for $i\in w$ and $\lambda_j(x)<\theta$ for $j\notin w$, iff $a_w(x)<\theta\le b_w(x)$. If $g_w(\theta)>0$, some $x$ has $b_w(x)>\theta>a_w(x)$. If $w\in C(\theta)$, some $x$ has $a_w(x)<\theta\le b_w(x)$, so the inner minimum is $\ge0$ there. The third statement is the contrapositive of the second. $\square$

**Proposition 3 (the family is not a filtration; Proved here by example, checked numerically V4).**
(a) In the worked example of Section 5, $V(0.9)\not\subseteq V(0.7)$ and $V(0.55)\not\subseteq V(0.7)$: as $\theta$ falls, the variety first loses points and then gains them.
(b) With two neurons and three points, $(\lambda_1,\lambda_2)=(0.4,0.2),(0.9,0.7),(1,1)$ (both curves increasing along the three points, so unimodal on a track), the pattern $1*$ is a component exactly for $\theta\in(0.2,0.4]\cup(0.7,0.9]$: two bars.

*Proof.* (a) is read off Section 5: $V(0.9)$ contains the whole $x_1$-axis, $V(0.7)$ only three points; $V(0.55)$ contains the line $\{x_1=1,x_3=0\}$, which $V(0.7)$ does not. (b) By Lemma 4, $\{1\}\in C(\theta)$ iff $\theta\in(0.2,0.4]\cup(0.7,0.9]$ (points one and two); $\{1,2\}\in C(\theta)$ for all $\theta\le1$ (point three); $\emptyset\in C(\theta)$ iff $\theta>0.4$; $\{2\}$ never ($\lambda_1\ge\lambda_2$ everywhere). So the cube $1*=\{\{1\},\{1,2\}\}$ is present exactly on $(0.2,0.4]\cup(0.7,0.9]$, and its only extension $**$ would need $\{2\}$, which never occurs, so it is maximal whenever present. $\square$

The reason is biological: lowering the threshold enlarges every field, so a codeword such as $\{1\}$ ("cell 1 alone") disappears once field 1 is swallowed by field 2, and can come back where field 1 extends past field 2 at a lower level. The code, unlike its simplicial complex, is not monotone in $\theta$. So the persistent variety is not a persistence module by inclusion; we record it by lifetime sets, which can have several bars. (A zigzag or sheaf-theoretic structure is open, Section 8.)

**Definition 6 (margins).** For a pattern $Q$, the **cube margin** and **component margin** are
$$h_Q(\theta)=\min_{w\in\mathrm{cube}(Q)}g_w(\theta),\qquad k_Q(\theta)=\min\Big(h_Q(\theta),\ \min_{i\in\sigma\cup\tau}\big(-h_{Q+i}(\theta)\big)\Big).$$

**Theorem 5 (Proved here; checked numerically V2, V3).** Let $X$ be finite and $\lambda,\lambda'$ two families of tuning values on $X$.

(a) *Sign rule.* $h_Q(\theta)>0\Rightarrow\theta\in P_Q$ and $h_Q(\theta)<0\Rightarrow\theta\notin P_Q$. $k_Q(\theta)>0\Rightarrow\theta\in\Lambda_Q$ ($L_Q$ is a component of $V(\theta)$), and $k_Q(\theta)<0\Rightarrow\theta\notin\Lambda_Q$.

(b) *Lipschitz.* $h_Q$ and $k_Q$ are 1-Lipschitz in $\theta$. So a maximal interval of $\{k_Q>0\}$ on which $k_Q$ reaches height $m$ has length at least $2m$, unless it touches an end of the threshold range.

(c) *Stability.* If $\|\lambda_i-\lambda'_i\|_\infty\le\varepsilon$ for every $i$, then $|h_Q-h'_Q|\le\varepsilon$ and $|k_Q-k'_Q|\le\varepsilon$ everywhere, and
$$\{k_Q>\varepsilon\}\ \subseteq\ \{k'_Q>0\}\ \subseteq\ \Lambda'_Q\ \subseteq\ \{k'_Q\ge0\}\ \subseteq\ \{k_Q\ge-\varepsilon\}.$$

(d) *Dimension band.* Under the hypothesis of (c), at every $\theta$
$$\max\{\dim Q: h_Q(\theta)>\varepsilon\}\ \le\ \dim V'(\theta)\ \le\ \max\{\dim Q: h_Q(\theta)\ge-\varepsilon\}$$
(with $\max\emptyset=-\infty$; the right-hand set is never empty).

*Proof.* (a) By Lemma 4, $h_Q>0$ makes every word of the cube a codeword, and $h_Q<0$ makes some word of the cube a non-codeword. *Maximality is local:* a cube $Q$ in $C$ is maximal iff no one-step extension is a cube in $C$. Indeed, if $\mathrm{cube}(Q)\subsetneq\mathrm{cube}(Q')$, then $\sigma'\subseteq\sigma$, $\tau'\subseteq\tau$ (claim in the proof of Proposition 1) with one inclusion strict; for $i$ in $(\sigma\setminus\sigma')\cup(\tau\setminus\tau')$, $\mathrm{cube}(Q{+}i)\subseteq\mathrm{cube}(Q')$, so if $Q'$ is a cube in $C$ then so is $Q{+}i$. Now if $k_Q(\theta)>0$, then $h_Q>0$ (the cube is in $C(\theta)$) and every $h_{Q+i}<0$ (no extension is), so $Q$ is maximal and $L_Q$ is a component by Proposition 1(c). If $k_Q(\theta)<0$, either $h_Q<0$ (the cube is not in $C(\theta)$) or some $h_{Q+i}>0$ (an extension is, so $Q$ is not maximal); either way $L_Q$ is not a component.

(b) For fixed $x$, $\theta\mapsto\min(b_w(x)-\theta,\theta-a_w(x))$ has slopes in $\{-1,+1\}$ (or is a single line when $a$ or $b$ is infinite; both cannot be infinite when $n\ge1$), so it is 1-Lipschitz, and maxima and minima of finitely many 1-Lipschitz functions are 1-Lipschitz; negation preserves it. The length statement: on such an interval, $k_Q$ rises from 0 to $m$ and falls back to 0 with slope at most 1.

(c) $b_w$ and $a_w$ are a minimum and a maximum of the $\lambda_i(x)$, so they move by at most $\varepsilon$ at each $x$ (and are equal where infinite). Then each inner minimum moves by at most $\varepsilon$, and so does the maximum over $x$, so $|g_w-g'_w|\le\varepsilon$ (this is W3 Theorem 1's argument). Minima and negations of finitely many such functions also move by at most $\varepsilon$. The inclusions: $k_Q>\varepsilon\Rightarrow k'_Q>0$; $k'_Q>0\Rightarrow\theta\in\Lambda'_Q$ by (a); $\theta\in\Lambda'_Q\Rightarrow k'_Q\ge0$ by (a); $k'_Q\ge0\Rightarrow k_Q\ge-\varepsilon$.

(d) If $h_Q(\theta)>\varepsilon$ then $h'_Q(\theta)>0$, so $Q$ is a cube in $C'(\theta)$ and $\dim V'(\theta)\ge\dim Q$ (Proposition 1(c)). If $Q$ is a component of $V'(\theta)$ of the largest dimension, every word of its cube is in $C'(\theta)$, so $g'_w(\theta)\ge0$ for each (Lemma 4), $h'_Q(\theta)\ge0$, and $h_Q(\theta)\ge-\varepsilon$. $\square$

**Corollary 6 (what persists).** Given a band $\varepsilon$ for the normalised tuning curves (for instance the lap-bootstrap band of W3 Theorem 9, valid asymptotically for single-peak rate maps), report a component $Q$ on $\{k_Q>\varepsilon\}$ (`PersistentVariety.robust(Q, eps)`). If the true curves are within $\varepsilon$ of the estimate, each reported component is a true component on that set, and every true component lies in $\{k_Q\ge-\varepsilon\}$ of the estimate. Since each $k_Q$ is a 1-Lipschitz, piecewise-linear function of $\theta$, the stability theorem for persistence diagrams of functions (Cohen-Steiner, Edelsbrunner and Harer 2007, *Known*, applied as in W3 Theorem 2) also bounds the bottleneck distance between the superlevel-set diagrams of $k_Q$ and $k'_Q$ by $\varepsilon$, one pattern at a time (apply it to $k_Q$ extended continuously to the closed interval $[\theta_{\min},\theta_{\max}]$).

## 5. A worked example

Three cells on a track of five spatial bins, with normalised tuning values

| bin | $\lambda_1$ | $\lambda_2$ | $\lambda_3$ |
|---|---|---|---|
| 1 | 1.0 | 0.2 | 0.0 |
| 2 | 0.8 | 0.6 | 0.1 |
| 3 | 0.4 | 1.0 | 0.5 |
| 4 | 0.1 | 0.6 | 0.9 |
| 5 | 0.0 | 0.2 | 1.0 |

(cell 1 fires at the left end, cell 2 in the middle, cell 3 at the right; all three are unimodal along the track). All numbers below are printed by check V7.

**Step 1: codeword lifetimes (Lemma 4).** For each word, the union of $(a_w(x),b_w(x)]$ over bins:
$\emptyset$: $(0.8,1]$ (the silent word needs every cell below $\theta$ somewhere; bin 2's largest rate is 0.8, the smallest of the bins' maxima);
$\{1\}$: $(0.2,1]$; $\{2\}$: $(0.5,1]$; $\{3\}$: $(0.2,1]$; $\{1,2\}$: $(0.05,0.6]$; $\{2,3\}$: $(0.05,0.6]$; $\{1,2,3\}$: $(0.05,0.4]$ (bin 3, where the smallest rate is 0.4); $\{1,3\}$: never (cells 1 and 3 are never above $\theta$ while cell 2 is below it).

**Step 2: the variety at six thresholds (Proposition 1).** Writing patterns as strings for cells 1, 2, 3:

| $\theta$ | $C(\theta)$ | components (maximal cubes) | $\dim V(\theta)$ |
|---|---|---|---|
| 0.9 | $\emptyset,\{1\},\{2\},\{3\}$ | `*00`, `0*0`, `00*` (the three coordinate axes) | 1 |
| 0.7 | $\{1\},\{2\},\{3\}$ | `100`, `010`, `001` (three points) | 0 |
| 0.55 | $\{1\},\{2\},\{3\},\{1,2\},\{2,3\}$ | `1*0`, `*10`, `01*`, `0*1` (four lines) | 1 |
| 0.45 | $\{1\},\{3\},\{1,2\},\{2,3\}$ | `1*0`, `0*1` | 1 |
| 0.3 | $\{1\},\{3\},\{1,2\},\{2,3\},\{1,2,3\}$ | `1*0`, `0*1`, `11*`, `*11` | 1 |
| 0.1 | $\{1,2\},\{2,3\},\{1,2,3\}$ | `11*`, `*11` | 1 |

For instance at $\theta=0.55$, `1*0` is the line $\{x\in\mathbb R^3:x_1=1,x_3=0\}$: its 0/1 points are $\{1\}$ and $\{1,2\}$, both codewords, and neither extension is a cube in the code: `**0` would need $\emptyset$, which is missing, and `1**` would need $\{1,3\}$, which never occurs. The drop from dimension 1 to 0 between 0.9 and 0.7 happens at $\theta=0.8$, when the silent word disappears: from there on the three fields **cover the track**. That is a Type-3 relation ($U_1\cup U_2\cup U_3=X$), which the simplicial complex cannot see but the variety does: the three axes shrink to their unit points.

**Step 3: the barcode.** Over $(0.05,1]$ there are 12 components:

| pattern | dim | lifetime $\Lambda_Q$ |
|---|---|---|
| `*00`, `0*0`, `00*` | 1 | $(0.8,1]$ |
| `100`, `010`, `001` | 0 | $(0.6,0.8]$ |
| `1*0`, `0*1` | 1 | $(0.2,0.6]$ |
| `*10`, `01*` | 1 | $(0.5,0.6]$ |
| `11*`, `*11` | 1 | $(0.05,0.4]$ |

Proposition 3(a) is visible here: the points of $(0.6,0.8]$ are not in the axes' lifetime, and the lines born at $0.6$ were not present at $0.7$.

**Step 4: a margin by hand (Definition 6, Theorem 5).** Take $Q=$ `1*0` at $\theta=0.4$. Its cube is $\{\{1\},\{1,2\}\}$.
* $g_{\{1\}}(0.4)=\max_x\min(\lambda_1-0.4,\ 0.4-\max(\lambda_2,\lambda_3))$; bin by bin: $\min(0.6,0.2)=0.2$, $\min(0.4,-0.2)=-0.2$, $-0.6$, $-0.5$, $-0.6$; so $0.2$.
* $g_{\{1,2\}}(0.4)$: bin by bin $-0.2,\ \min(0.2,0.3)=0.2,\ -0.1,\ -0.5,\ -0.6$; so $0.2$. Hence $h_Q(0.4)=0.2$.
* Extensions: `**0` has words $\emptyset,\{1\},\{2\},\{1,2\}$ with margins $-0.4, 0.2, -0.1, 0.2$, so $h=-0.4$ and $-h=0.4$; `1**` has words $\{1\},\{1,2\},\{1,3\},\{1,2,3\}$ with margins $0.2,0.2,-0.3,0.0$, so $-h=0.3$.
* $k_Q(0.4)=\min(0.2,0.4,0.3)=0.2$.

So if every rate is perturbed by less than $0.2$, `1*0` remains a component at $\theta=0.4$. With $\varepsilon=0.1$ the certified set is $\{k_Q>0.1\}=(0.3,0.5)$, inside the true lifetime $(0.2,0.6]$, as Theorem 5(c) requires.

**Step 5: the Stanley–Reisner shadow (Proposition 8).** The facet bars are $\{1\},\{2\},\{3\}$: $(0.6,1]$; $\{1,2\},\{2,3\}$: $(0.4,0.6]$; $\{1,2,3\}$: $(0.05,0.4]$. On $(0.6,0.8]$ the Stanley–Reisner variety is still the three axes, while $V(\theta)$ is three points: the persistent variety records the cover that the complex misses.

## 6. Simulated place cells, from spikes

![Persistent variety of a simulated track](../figures/persistent_varieties/simulated_track.png)

*Figure (`examples/persistent_variety_simulated.py`).* Five place cells with Gaussian fields on a 1.6 m track, 15 Hz peak, 0.2 Hz background firing, 120 laps; rate maps in 5 cm bins with the package's default smoothing. (a) Estimated normalised maps (colour) and the population maps (grey: the same binning and smoothing applied to the expected spike counts, which is what the maps estimate). (b) The true persistent variety, one row per component, colour = dimension. (c) The variety from spikes, rows aligned with (b): solid where the component margin exceeds the 90% lap-bootstrap band, faded elsewhere; a cross would mark a component that is not a true component (none here). (d) $\dim V(\theta)$ and the number of components, from spikes (solid) and truth (dashed). Noise handled: Poisson spiking, background firing and finite laps, through the band; no dropout is simulated.

Numbers (check V8): the 90% band is $\varepsilon=0.088$; the actual sup error against the population maps is 0.070; the true variety has 21 components; 13 are certified (margin $>\varepsilon$) and none of them is wrong. The true dimension is 2 for mid thresholds (for example `**000`: cells 1 and 2 seen alone, together and both silent), never more, as Proposition 7 requires.

*A caution the example also shows.* Measured against the tuning curves at bin centres instead of the population maps, the sup error is 0.139, above the band, and one certified component (`000**`) is not a component of the curves there. The band covers sampling noise around what the maps estimate at that resolution, not the smoothing bias (W3 Theorem 3). Compare at matched scales.

## 7. Dimension and the shape of the stimulus space

**Proposition 7.** Fix $\theta$.

(a) *(Proved here.)* Let $X=\{1,\dots,G\}$ be a path (consecutive points adjacent), and suppose every field $U_i(\theta)$ is a set of consecutive points (as when each $\lambda_i$ is unimodal along the path). Then every cube in $C(\theta)$ has dimension at most 2. The same holds on a cycle when every field is an arc. The bound is attained.

(b) *(Proved here.)* For convex fields in the plane there is no such bound: for every $d$ there are $d$ convex sets whose code contains all $2^d$ words, so $V=k^d$ has dimension $d$.

(c) *(Cited, not checked.)* At most $m+1$ closed balls in general position in $\mathbb R^m$ are independent (Attali and Edelsbrunner, SoCG 2005; original source not loaded). If so, for fields that are balls in general position, $\dim V(\theta)\le m+1$.

*Proof.* (a) Let $Q=(\sigma,\tau,S)$ be a cube in $C(\theta)$, $d=|S|$. Each word of the cube is $w_\theta(x)$ for some point $x$, so the $S$-part $w_\theta(x)\cap S$ takes all $2^d$ values as $x$ runs over $X$. Walk along the path: each $U_s$, $s\in S$, is a run of consecutive points, so membership in it switches on at most once and off at most once, and the $S$-part changes at most $2d$ times. It therefore takes at most $2d+1$ distinct values, so $2^d\le2d+1$, which forces $d\le2$. On a cycle each arc switches at most twice around the loop, the $S$-part changes at most $2d$ times cyclically, and takes at most $\max(2d,1)$ values; $2^d\le2d$ again forces $d\le2$. Attained: on a path of four points with $U_1=\{1,2\}$, $U_2=\{2,3\}$ the code is $\{\{1\},\{1,2\},\{2\},\emptyset\}$, one plane.
(b) Place $2^d$ points $p_w$, one per word $w\subseteq[d]$, on a circle and let $U_i$ be the convex hull of $\{p_w: i\in w\}$. A point in convex position is not in the convex hull of the others, so $p_w\in U_i$ iff $i\in w$, and the word at $p_w$ is $w$. (Check V5 confirms this for $d=4$: 16 of 16 words.) $\square$

**What this gives.** A component of dimension $\ge3$ that is certified (Theorem 5(d): $h_Q>\varepsilon$ with $\varepsilon$ at least the error of the maps) shows that at that threshold the fields cannot all be intervals of a line or arcs of a ring. It is a weak obstruction next to W5's interval tests, and it does not separate a track from a ring (both give $\le2$), so it does not answer Joe's head-direction ring-or-horseshoe question; that thread uses other invariants. Check V5: 200 random unimodal families on a path and 200 on a ring never exceed dimension 2 at any threshold, and reach 2; random non-unimodal curves reach 3 (the check can fail).

## 8. The Stanley–Reisner level

Let $\Delta(\theta)$ be the simplicial complex of $C(\theta)$ (all subsets of codewords), $\theta^*_\sigma=\max_x\min_{i\in\sigma}\lambda_i(x)$, and $I_{\Delta}=\langle x_\sigma:\sigma\notin\Delta\rangle$ its Stanley–Reisner ideal. For $F\subseteq[n]$ let $E_F=\{x: x_j=0\text{ for }j\notin F\}$, the coordinate subspace.

**Proposition 8.** (a) *(Proved here.)* $I_{\Delta(\theta)}\subseteq J^k_{C(\theta)}$, so $V(\theta)\subseteq V(I_{\Delta(\theta)})$; more precisely each component $L_Q\subseteq E_{\sigma\cup S}$, and $\sigma\cup S$ is a face.
(b) *(Known.)* $V(I_\Delta)=\bigcup_{F\text{ facet}}E_F$, with the $E_F$ its irreducible components (the minimal primes $P_F=\langle x_j:j\notin F\rangle$ of $I_\Delta$; Suwayyid–Wei Def. 3.5; standard Stanley–Reisner theory). The family is monotone: $\Delta(\theta)\subseteq\Delta(\theta')$ for $\theta'\le\theta$ (W3, from T8(b): $\sigma\in\Delta(\theta)$ iff $\theta\le\theta^*_\sigma$).
(c) *(Proved here.)* $F$ is a facet of $\Delta(\theta)$ exactly for $\theta\in\big(\max_{v\notin F}\theta^*_{F\cup v},\ \theta^*_F\big]$, a single interval (with $\theta^*_\emptyset=+\infty$ and $\max\emptyset=-\infty$, so $F=[n]$ has left end $-\infty$, clipped to the range). These are Suwayyid–Wei's facet bars $[b,d)$ for the threshold filtration, read in the variable $t=-\theta$ (their filtrations grow with $t$), and they are dual to W3's minimal-non-face bars $(\theta^*_\sigma,\min_k\theta^*_{\sigma\setminus k}]$.
(d) *(Proved here.)* Under an $\varepsilon$-perturbation of the curves, both ends of each facet bar move by at most $\varepsilon$. An empty bar can become non-empty and conversely, so bars of length at most $2\varepsilon$ can appear or vanish.

*Proof.* (a) $x_\sigma=f_{\sigma,\emptyset}\in J^k_C$ iff no codeword contains $\sigma$ (the criterion in the proof of Proposition 2) iff $\sigma\notin\Delta$; so every generator of $I_\Delta$ is in $J_C$, and zero sets reverse inclusions. On $L_Q$ every coordinate outside $\sigma\cup S$ is in $\tau$ and is 0, so $L_Q\subseteq E_{\sigma\cup S}$; $\sigma\cup S$ is the top word of a cube in $C$, a codeword, hence a face. (c) $F\in\Delta(\theta)$ iff $\theta\le\theta^*_F$, and $F$ is a facet iff in addition no $F\cup v$ is a face, i.e. $\theta>\theta^*_{F\cup v}$ for all $v$. Since $\theta^*_{F\cup v}\le\theta^*_F$, this is one interval. (d) Each $\theta^*$ moves by at most $\varepsilon$ (a max of mins). $\square$

The two levels differ: the codes $\{\emptyset,\{1\},\{1,2\}\}$ and $\{\emptyset,\{1\},\{2\},\{1,2\}\}$ have the same complex (one edge, so $V(I_\Delta)$ is the plane $E_{\{1,2\}}$), but the first variety is two lines (`*0`, `1*`) and the second is the plane. The variety sees Type-2 and Type-3 relations; the complex sees only Type 1. Check V6: on 600 thresholds the facet bars reproduce the facets of $\Delta(C(\theta))$, $\Delta$ is monotone, and every component lies in a face's coordinate subspace.

## 9. Software

`neurocodes.varieties`:

* `Pattern(ones, zeros, free)`: a cube and its subspace; `.words()`, `.dim`, `.symbol()` (e.g. `"1*0"`), `.equations()`, `.extensions()`, `.contains_point(x)`.
* `maximal_patterns(code, n)`: the components of $V(J_C)$ for one code (Proposition 1), by cube merging; `components_via_complement` (Proposition 2, for checking, $n\le14$); `in_variety(x, code)` (Proposition 1(a)).
* `persistent_variety(values, theta_min=0.05, theta_max=1.0)` → `PersistentVariety`: exact codeword lifetimes (`.words`), cube presence sets (`.cubes`), component lifetimes (`.bars`, each a `ComponentBars` with `.component` intervals); `.at(theta)`, `.code_at(theta)`, `.dimension_at(theta)`, `.dimension_profile(thetas)`, `.margin(Q, thetas)` ($k_Q$), `.cube_margin(Q, thetas)` ($h_Q$), `.robust(Q, eps)` ($\{k_Q>\varepsilon\}$), `.robust_components(theta, eps)`, `.barcode()`, `.summary()`.
* `stanley_reisner_barcode(values, theta_min, max_size)` → facet bars (Proposition 8).
* Figures: `neurocodes.viz.plot_variety_barcode(pv, eps=..., reference=..., order=...)` and `plot_variety_dimension(pv, reference=...)`.

Cost: the number of codewords that ever occur is at most $|X|(n+1)$ (each point contributes its top-$k$ sets), and a cube of dimension $d$ needs $2^d$ of them, so on place-cell data (dimension $\le2$ by Proposition 7) the computation is small. Typical use with W3's band:

```python
from neurocodes.threshold import bootstrap_band, rate_map_values
from neurocodes.varieties import persistent_variety
pv = persistent_variety(rate_map_values(maps))
band = bootstrap_band(counts, pos, 0.05, [edges], lap_index)
certified = [(b.pattern.symbol(), pv.robust(b.pattern, band.eps)) for b in pv.bars if pv.robust(b.pattern, band.eps)]
```

## 10. What is not proved, and next questions

1. **Algebraic structure.** Because the family is not nested (Proposition 3), there is no persistence module by inclusion. Is there a natural zigzag (through $V(\theta)\cap V(\theta')$ or $V(\theta)\cup V(\theta')$) or a constructible cosheaf on the threshold line whose barcode is the lifetime family, with a stability theorem for the whole barcode rather than one pattern at a time? *Open.*
2. **From spikes without position.** Lifetimes here come from rate maps. A spike-only version needs a presence test for whole codewords under dropout and false positives (W2, W3 Section 8). *Open.*
3. **Balls in $\mathbb R^m$.** Load the original independence result, check the general-position hypothesis against Gaussian superlevel sets, and decide whether $\dim V\le m+1$ gives a usable dimension witness next to W8's. *Open.*
4. **Data.** Run on CA1 rate maps (DANDI 000044, with W3's band) and on head-direction rings (DATA): how many components are certified, and does the certified dimension ever exceed 2? *Not run.*
5. **Homological invariants of the components.** Persistent graded Betti numbers (Suwayyid–Wei) of $J_{C(\theta)}$ itself, or of its polarization (W9), along the threshold. *Open.*
6. **Independent review** of Propositions 1–3, 7, 8 and Theorem 5: done 9 December 2026 in a separate thread: no failing step; verdicts *confirmed* or *confirmed with fixes* per result (Section 11), fixes applied above. Record: [`research/reviews/2026-12-09-math-persistent-varieties-review.md`](../../research/reviews/2026-12-09-math-persistent-varieties-review.md). P7(c) remains *Cited, not checked*.

## 11. Audit record

Written 8 December 2026 (Math track) from Joe's question 2. Checks V1–V8 pass (`python docs/theory/persistent_varieties_checks.py`); unit tests in `tests/test_varieties.py`. Independent review, 9 December 2026 (fresh AI sessions, opus; [record](../../research/reviews/2026-12-09-math-persistent-varieties-review.md)): Proposition 1, Lemma 4, Proposition 3, Theorem 5(a)–(c) and Proposition 7(a)(b) *confirmed*; Proposition 2, Theorem 5(d), Corollary 6 and Proposition 8(a)(c)(d) *confirmed with fixes*. No step fails. The fixes (a citation to CIVY Lemma 4.2 replaced by a two-line argument, conventions for empty sets and range ends, the appearance of short facet bars, $X$ non-empty and curves normalised) are in the text above. Proposition 7(c) was not reviewed and stays *Cited, not checked*. Tiers follow the verdict rows in `research/EVIDENCE.md`.
