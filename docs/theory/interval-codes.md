# Noisy interval codes (open problem OP6, workstream W5)

*Research notes, 1 December 2026. Code: [`neurocodes.interval`](../../src/neurocodes/interval.py). Numerical checks: [`interval_checks.py`](interval_checks.py) (run `python docs/theory/interval_checks.py`, about 15 seconds; CI runs it). CA1 results: [`results/interval-codes.md`](../results/interval-codes.md).*

**Status labels** are as in [`statistical-canonical-form.md`](statistical-canonical-form.md): *Proved here* (complete proof below, elementary), *Known* (cited and used as stated in the source; "source checked" means the statement was read in the source for this note), *Checked numerically*, *Conjecture*.

## Summary

| # | Result | Status | What it says for the project |
|---|---|---|---|
| P1 | A code is realisable by intervals on a line observed at finitely many points (a discretised track) iff its codewords can be ordered so that every neuron's words are consecutive (consecutive-ones property, C1P). With every point observed and open intervals, also every pair of neighbouring incomparable words must have its intersection in the code. | Known, source checked (Rosen–Zhang 2017) | The exact 1-D convexity test reduces to C1P. |
| A1 | `neurocodes.interval` decides C1P with a PQ-tree, and the circular version via Tucker's complementation | Checked numerically (exhaustive on small cases) | Exact test for 1-D codes, on a line or a circle. Quadratic, not linear, time: fine for our sizes. |
| P2 | Weighted "fewest deleted observations" to reach an interval code is NP-hard | Known (Consecutive Ones Submatrix) + one-line reduction | No exact algorithm should be expected; we need a statistical version. |
| P3 | For a fixed order, "fewest bit flips" to reach intervals is solved exactly by one maximum-subarray scan per neuron | Proved here | The hard part is only the order. |
| T5 | Plug-in consistency: under bit-flip noise, keeping words with frequency ≥ τ recovers the true code with probability ≥ 1 − (explicit bound) when e·β < τ < γ′ | Proved here, checked numerically | The PQ-tree test applied to the frequent words is consistent, with an explicit sample size, when noise per bit is small relative to the smallest atom. |
| P6–P7 | The greedy interval subcode keeps the whole true code under the margin condition, and its first rejected frequency θ̂ is exactly the threshold above which the frequent-word code is an interval code | Proved here, checked numerically | θ̂ is a threshold-free statistic for "how far from 1-D" a noisy code is. |
| T9 | Along the true order, the maximum-subarray interval is consistent for the fewest-flip fit when ε, δ < ½, and for the likelihood fit whenever ε < 1 − δ | Proved here, checked numerically | With heavy dropout (δ > ½, common on a novel track) use the likelihood version, not fewest flips. |
| C10 | Fewest bit flips over all orders is NP-hard | Conjecture | |
| L11, TH | The overlap of any three intervals equals the overlap of two of them. Hence, under bit-flip noise with *any* dropout < 1 (even varying along the track), interval fields satisfy a three-cell inequality; `helly_test` rejects it at level α. | Proved here, checked numerically | A test of 1-D convexity that needs no global margin, only bounds on the noise rates of the three cells. No false rejections on simulated tracks; many in 2-D arenas. |
| K | Deciding whether a code has an order with at most $k\ge2$ intervals per neuron ($k$-C1P) is NP-complete | Known (Goldberg et al. 1995; cited via Chauve–Maňuch–Patterson, primary not read) | No PQ-tree analogue for cells with two fields; the order must come from positions or the one-interval methods. |
| P12, T13 | Along a fixed order, the fewest-flip (or likelihood) fit with at most $k$ intervals per neuron is exact by an $O(mk)$ recursion; along the true order it recovers every cell's fields, and their number, with the bound of T9, for every $k$ at least the true number | Proved here, checked numerically | Two-field cells can be fitted and counted from spikes along the track; with dropout > ½ use the likelihood or alternating fit. |

## 0. Setting

Neurons are $[n]$. A *code* is a set $\mathcal C$ of codewords $w\subseteq[n]$; with data we also have counts $N_w$ with $\sum_w N_w=N$ (time bins).

**Discretised track (sensor-sparse).** A *path code* is the code of a cover of the path $\{1,\dots,m\}$ (spatial bins) by sets of consecutive bins $U_1,\dots,U_n$ (possibly empty): $\mathcal C=\{w(x):x\in[m]\}$ with $w(x)=\{i:x\in U_i\}$. Rosen and Zhang call this *sensor-sparse realisable in $\mathbb R^1$*: open intervals in $\mathbb R$ observed at finitely many points. Their Proposition A.1 shows that for finitely many observation points it makes no difference whether the intervals are open, closed or neither.

**Continuous track (sensor-dense).** $\mathcal C=\{w(x):x\in\mathbb R\}$ for open intervals $U_i\subseteq\mathbb R$ (bounded, rays, $\mathbb R$ or empty). This is the usual meaning of "convex code in dimension 1". Every sensor-dense code is a path code (observe one point of each region), not conversely: $\{\emptyset,\{1,2\},\{1,3\}\}$ is a path code (bins 1-2 with $U_1=\{1,2\}$, $U_2=\{1\}$, $U_3=\{2\}$), but on $\mathbb R$ an open interval $U_1$ cannot be the union of two disjoint open sets $U_2\cap U_1$ and $U_3\cap U_1$.

**Which notion for data?** Spike codes are recorded at finitely many time bins, so the observed code is always a sample of points, and the path notion is the one a finite sample can test. Place fields are continuous, so the true code is sensor-dense (Theorem 8a of the main notes); `is_interval_code(code, dense=True)` tests that stronger property.

## 1. The exact test

**Proposition 1** (*Known, source checked*: Rosen and Zhang, *Convex neural codes in dimension 1*, arXiv:1702.06907, Proposition 2.1, Corollary 3.2, Proposition 3.8 and Theorem 3.11).
(a) $\mathcal C$ is a path code iff the 0/1 matrix with one column per codeword and one row per neuron has the consecutive-ones property: the columns can be ordered so that each row's 1s are consecutive. Repeated columns can be dropped (deleting a column keeps each row consecutive), so one order of the *distinct* codewords suffices. The all-zero column (the empty word) can always go at an end, so it can be left out.
(b) $\mathcal C$ is sensor-dense realisable on $\mathbb R$ iff it has a C1P order in which, for every two adjacent codewords $x,y$ that are incomparable (neither contains the other), $x\cap y\in\mathcal C$; and if $\mathcal C$ has any C1P order, this can be checked on any one of them.

Part (b) is the non-obvious one: Rosen and Zhang show that *any* C1P order can be repaired by inserting $x\cap y$ between incomparable neighbours, and that this is forced. Their construction for the converse direction produces bounded intervals, which always leaves the empty word at $\pm\infty$; when $\emptyset\notin\mathcal C$ one needs rays or $\mathbb R$ itself (e.g. $\{\{1\},\{1,2\},\{2\}\}$ needs $U_1=(-\infty,b)$, $U_2=(a,\infty)$). With rays allowed the statement holds; our test enumerates all arrangements of open intervals and rays with endpoints on a 6-point grid for $n\le3$ and agrees with (b) on every code (`tests/test_interval.py::test_dense_against_geometric_enumeration`, *Checked numerically*).

**Algorithm A1.** `interval_tree` builds a PQ-tree (Booth and Lueker 1976, *Known*) over the nonempty codewords and reduces it by the set of words containing each neuron; the result represents *all* interval orders, and `None` means the code is not a path code. A P-node's children may be permuted and a Q-node's reversed, so the tree also says how much of the order the code determines. We apply the standard templates but relabel the whole tree on every reduction instead of Booth and Lueker's amortised bookkeeping, so the $n$ reductions cost $O(nW)$ in total for a code with $W$ words on $n$ neurons, not linear time. For our codes ($W\le 400$) this takes milliseconds.

*Checked numerically.* For every random family of subsets of at most 6 items in the tests (600 families) and at most 5 items in `interval_checks.py` (1,500 families), the set of orders the tree represents equals the set found by enumerating all permutations. Independently, the verdicts agree with McConnell's certificate (C1P iff an "incompatibility graph" is bipartite; Rosen–Zhang Theorem 3.4) on 200 random codes.

**Circular tracks.** Arcs of a circle observed at finitely many points correspond to the *circular*-ones property. We decide it with Tucker's reduction (*Known*: Tucker 1971; also Hsu and McConnell 2003): complement every row that has a 1 in one fixed column; the original matrix is circular-ones iff the new one is consecutive-ones, and any C1P order of the new matrix is a cyclic order of the original. Here the empty word must be kept as a column, since on a circle silence sits between arcs. *Checked numerically* against enumeration of cyclic orders on 300 random codes (`test_circular_against_bruteforce`).

## 2. Fewest changes

For a code with counts $N_w$ define

- **deletion distance** $d_{\rm del}=\min\{\sum_{w\notin\mathcal C'}N_w:\ \mathcal C'\subseteq\mathcal C \text{ a path code}\}$: the fewest observations to discard;
- **flip distance** $d_{\rm flip}=\min_{\mathcal C' \text{ path code}}\ \sum_w N_w\,\min_{v\in\mathcal C'}|w\triangle v|$: the fewest bit flips that move every observation into one path code.

Both are 0 exactly for path codes. Since sub-codes of path codes are path codes, the feasible sets in $d_{\rm del}$ are closed downwards.

**Proposition 2** (*Known* + reduction). Deciding $d_{\rm del}\le K$ is NP-complete, already with all $N_w=1$. *Source:* the Consecutive Ones Submatrix problem (Garey and Johnson, *Computers and Intractability*, problem SR14, attributed to Booth 1975): given a 0/1 matrix and $K$, are there $K$ columns forming a C1P submatrix? This is our problem with columns = codewords and unit weights, except that SR14 allows repeated columns; repeated columns are one codeword with a count, and a C1P column set may keep or drop all copies of a codeword without loss (keeping one copy keeps the others). So the weighted problem with distinct words is the same problem. *Not source checked here*: we rely on the standard citation.

**Proposition 3** (*Proved here*). Fix an order of the observations (rows of the $N\times n$ matrix $B$, or of positions with multiplicities). Among all assignments of one interval of the order to each neuron, the fewest flips is
$$\sum_{i}\Big(\#\{t:B_{ti}=1\}-\max_{a\le b}\sum_{t=a}^{b}(2B_{ti}-1)\Big),$$
attained by a maximum-subarray block for each neuron, computable in $O(Nn)$ (Kadane).

*Proof.* For neuron $i$ and block $I$, the flips are the 1s outside $I$ plus the 0s inside: $\#\{t:B_{ti}=1\}-\sum_{t\in I}B_{ti}+\sum_{t\in I}(1-B_{ti})=\#\{t:B_{ti}=1\}-\sum_{t\in I}(2B_{ti}-1)$. Neurons do not interact, so each is minimised separately. ∎

So $d_{\rm flip}=\min$ over orders of the expression in Proposition 3 (each fitted interval system is a path code, and conversely each path code with its nearest-word assignment induces an order of the observations along which its intervals are blocks). The order is the only hard part.

**Conjecture 10.** Deciding $d_{\rm flip}\le K$ is NP-hard. (It is a consecutive-ones *editing* problem with 1→0 and 0→1 flips; we have not found or checked a source for this exact variant.)

## 3. A tractable statistical version

**Model** (M1 of the main notes, specialised). Positions $x_t$ are i.i.d. with law $\mu$; true fields are intervals, so the true code $\mathcal C_0=\{w:\ p(w)>0\}$ with $p(w)=\mu(A_w)$ is an interval code; bits flip independently with false-positive rate $\varepsilon_i$ and dropout $\delta_i$. The observed word distribution is
$$q(v)=\sum_{w\in\mathcal C_0}p(w)K(v\mid w),\qquad K(v\mid w)=\prod_{i\in w}(1-\delta_i)^{[i\in v]}\delta_i^{[i\notin v]}\prod_{i\notin w}\varepsilon_i^{[i\in v]}(1-\varepsilon_i)^{[i\notin v]}.$$

**Lemma 4** (*Proved here*). Let $\beta=\max_i\max(\varepsilon_i,\delta_i)$ and $\rho_w=K(w\mid w)$. Then $q(w)\ge p(w)\rho_w$ for $w\in\mathcal C_0$ and $q(v)\le\beta$ for every $v\notin\mathcal C_0$.

*Proof.* The first bound keeps one term of the sum. For $v\notin\mathcal C_0$ and any $w\in\mathcal C_0$, $v\ne w$, so some $i\in v\triangle w$ contributes a factor $\varepsilon_i$ or $\delta_i\le\beta$ to $K(v\mid w)$, and all other factors are $\le1$. Hence $q(v)\le\beta\sum_w p(w)=\beta$. ∎

**Theorem 5** (*Proved here*: plug-in consistency). Let $\gamma'=\min_{w\in\mathcal C_0}q(w)$, $\eta=\sum_{v\notin\mathcal C_0}q(v)$, and fix $\tau$ with $e\beta<\tau<\gamma'$. Let $\widehat{\mathcal C}_\tau=\{v:N_v\ge\tau N\}$ and $k=\lceil\tau N\rceil$. Then
$$\Pr\big(\widehat{\mathcal C}_\tau\ne\mathcal C_0\big)\ \le\ \sum_{w\in\mathcal C_0}e^{-2N(q(w)-\tau)^2}\ +\ \frac{\eta}{\beta}\Big(\frac{e\beta}{\tau}\Big)^{k}.$$
On the complementary event the PQ-tree test applied to $\widehat{\mathcal C}_\tau$ returns the correct verdict (path code or not, and dense or not) and the PQ-tree of $\mathcal C_0$.

*Proof.* Missing a true word: $N_w\sim\mathrm{Bin}(N,q(w))$ and Hoeffding gives $\Pr(N_w<\tau N)\le e^{-2N(q(w)-\tau)^2}$. Adding a false word: for $v\notin\mathcal C_0$, $\Pr(N_v\ge k)\le\binom Nk q(v)^k\le(eNq(v)/k)^k\le(eq(v)/\tau)^k$ (union over the $k$-subsets of bins, then $\binom Nk\le(eN/k)^k$ and $k\ge\tau N$). Summing over $v$ and using $q(v)\le\beta$ (Lemma 4), $\sum_v q(v)^k\le\beta^{k-1}\sum_v q(v)=\beta^{k-1}\eta$. A union bound finishes the proof. ∎

*Checked numerically* (check 2): a 40-bin track with six interval fields, $\varepsilon=\delta=0.01$, $\tau=0.035$: the observed failure rate is 0 in 100 runs at $N=5{,}000$ and $20{,}000$, below the bound (0.12 and $<10^{-3}$).

**Reading.** The condition $e\beta<\gamma'$ asks that every bit flips less often than about a third of the rarest true word. For place cells on a novel track, dropout $\delta$ is 0.3 or more, so Theorem 5 does not apply to CA1 and we cannot pick $\tau$ in advance. That is why the data analysis below compares with a null instead of fixing $\tau$. Theorem 5 also assumes independent bins; with 50 ms bins and smoothing they are not, and Theorem 9 of the main notes shows how badly a nominal level can then fail. Here the effect is that $N$ should be read as an effective number of independent episodes.

**Greedy interval subcode.** Add the distinct words in decreasing count, keeping a word when the kept words remain a path code (`greedy_interval_subcode`). Let $\hat\theta$ be the count of the first rejected word, divided by $N$ (0 if none).

**Proposition 6** (*Proved here*). On the event that $N_w>N_v$ for all $w\in\mathcal C_0$, $v\notin\mathcal C_0$ (which contains the good event of Theorem 5):
(a) if $\mathcal C_0$ is a path code, greedy keeps all of it, $\hat\theta<\min_{w\in\mathcal C_0} N_w/N$, and every order greedy returns, restricted to $\mathcal C_0$, is an interval order of $\mathcal C_0$;
(b) if $\mathcal C_0$ is not a path code, greedy rejects a word of $\mathcal C_0$, so $\hat\theta\ge\min_{w\in\mathcal C_0}N_w/N$.

*Proof.* Greedy meets the words of $\mathcal C_0$ first. (a) Each set of words met so far is a subset of $\mathcal C_0$, hence a path code, so nothing is rejected until all of $\mathcal C_0$ is kept; later additions only restrict the PQ-tree, and deleting words from an admissible order leaves an admissible order. (b) If all of $\mathcal C_0$ were kept, the kept set would contain $\mathcal C_0$, but a superset of a non-path code is not a path code. ∎

**Proposition 7** (*Proved here*: $\hat\theta$ is the interval threshold). For every count level $\ell$, the code $\{w:N_w\ge\ell\}$ is a path code iff $\ell>N\hat\theta$.

*Proof.* If $\ell>N\hat\theta$, every word with $N_w\ge\ell$ was met before the first rejection, so it was kept, and subsets of the kept path code are path codes. If $\ell\le N\hat\theta$, the code contains the first rejected word $r$ and every word met before it (their counts are $\ge N_r\ge\ell$); greedy rejected $r$ because those words plus $r$ are not a path code, and a superset of a non-path code is not one. ∎

So $\hat\theta$ needs no tuning parameter: it is the frequency at which a frequency-thresholded code stops being 1-D. Under Theorem 5's conditions, $\hat\theta<\tau$ for interval truths and $\hat\theta\ge\tau$ otherwise (*checked numerically*, check 3, including a truth where one field has a second component).

**Fitting intervals along an order.** Given positions in their true order, let $S_{ix}=\sum_{t:x_t=x}s_i(B_{ti})$ with scores $s_i(1)=a_i$, $s_i(0)=-b_i$, and take for neuron $i$ the maximum-subarray block of $(S_{i1},\dots,S_{im})$. Fewest flips is $a_i=b_i=1$; the bit-flip likelihood is $a_i=\log\frac{1-\delta_i}{\varepsilon_i}$, $-b_i=\log\frac{\delta_i}{1-\varepsilon_i}$.

**Theorem 9** (*Proved here*). Assume $\mu(x)>0$ for all $m$ positions and let $g_i=\min_x|\mathbb E S_{ix}|/N$. If $g_i>0$, the block is $U_i$ with probability at least $1-2m\exp\!\big(-Ng_i^2/(2m^2c_i^2)\big)$, where $c_i=\max(a_i,b_i)$. $g_i>0$ holds for fewest flips when $\varepsilon_i<\tfrac12$ and $\delta_i<\tfrac12$, and for the likelihood scores whenever $\varepsilon_i<1-\delta_i$.

*Proof.* Per bin at $x\in U_i$ the expected score is $(1-\delta_i)a_i-\delta_ib_i$; at $x\notin U_i$ it is $\varepsilon_ia_i-(1-\varepsilon_i)b_i$. For fewest flips these are $1-2\delta_i>0$ and $2\varepsilon_i-1<0$. For the likelihood they are $\mathrm{KL}(\mathrm{Ber}(1-\delta_i)\,\|\,\mathrm{Ber}(\varepsilon_i))>0$ and $-\mathrm{KL}(\mathrm{Ber}(\varepsilon_i)\,\|\,\mathrm{Ber}(1-\delta_i))<0$, both nonzero iff $1-\delta_i\ne\varepsilon_i$. So the expected sequence $\mathbb ES_{ix}$ is positive exactly on the interval $U_i$ and negative elsewhere, and every block $J\ne U_i$ has expected value at least $Ng_i$ below that of $U_i$ (it misses a positive position or includes a negative one). Each $S_{ix}/N$ is an average of $N$ independent terms in $[-c_i,c_i]$, so by Hoeffding $|S_{ix}/N-\mathbb ES_{ix}/N|<g_i/(2m)$ for all $x$ except with probability $2m\exp(-Ng_i^2/(2m^2c_i^2))$. On that event every block value moves by less than $Ng_i/2$, so $U_i$ stays the unique maximiser. (If $U_i=\emptyset$, all expected scores are negative and the empty block wins.) ∎

*Checked numerically* (check 4): with $\delta=0.3$ fewest flips recovers all six fields exactly; with $\delta=0.6$ fewest flips loses every field while the likelihood fit recovers them all.

**The practical estimator** (`analyze_code_intervals`): order the frequent words by the greedy interval subcode, place each observation at its nearest kept word, and fit fewest-flip intervals along that order (Proposition 3). Its flip count is an upper bound on $d_{\rm flip}$. Theorem 9 covers the last step when the placement is right; consistency of the placement step under noise is open (it holds on the event of Theorem 5 when nearest-word decoding is correct, which needs flips per word to be rare).

## 3b. A Helly-type test without a global margin

Theorem 5 needs every bit to flip much less often than the rarest true word appears, which fails for CA1. The test here looks at three cells at a time and only needs upper bounds on their noise rates. It uses a fact special to dimension 1.

**Lemma 11** (*Proved here*). For any three intervals $I_1,I_2,I_3$ of $\mathbb R$ (open, closed or half-open, possibly empty), or any three sets of consecutive bins of a path, $I_1\cap I_2\cap I_3=I_p\cap I_q$ for some $p
e q$.

*Proof.* Write each nonempty $I_s=L_s\cap R_s$ with $L_s$ a left-bounded half-line ($(a_s,\infty)$ or $[a_s,\infty)$, or $\mathbb R$) and $R_s$ a right-bounded one. Left half-lines are totally ordered by inclusion, and so are right half-lines. Let $L_p$ be the smallest of $L_1,L_2,L_3$ and $R_q$ the smallest of the $R_s$. Then $I_1\cap I_2\cap I_3=L_p\cap R_q$. If $p
e q$, $I_p\cap I_q=(L_p\cap L_q)\cap(R_p\cap R_q)=L_p\cap R_q$. If $p=q$, then for any $r
e p$, $I_p\cap I_r=L_p\cap R_p=I_p=L_p\cap R_q$. If some $I_s$ is empty, take $p=s$ and any $q$. For a path, use half-lines of integers. ∎

In $\mathbb R^2$ this fails badly: three discs can meet pairwise in large regions and all together in an arbitrarily small one (or not at all). That is why the test below is specific to dimension 1, and why the Helly number $d+1$ in dimension $d$ gives only a combinatorial obstruction without a noise-robust version (a question for W8).

**Noise model.** As M1 (bins i.i.d., cells independent given the stimulus $x$), with fields $U_i$ and firing probabilities $s_i(x)$ that only need to satisfy
$$s_i(x)\ge1-\delta_i\ \text{ on }U_i,\qquad s_i(x)\le\varepsilon_i\ \text{ off }U_i.$$
So dropout and false positives may vary along the track; $\delta_i,\varepsilon_i$ are upper bounds. Write $p_i=\Pr(i\text{ on})$, $q_{pq}=\Pr(p,q\text{ on})$, $q_{ijk}=\Pr(i,j,k\text{ on})$.

**Theorem H** (*Proved here*). (a) If $U_i,U_j,U_k$ are intervals, then for the pair $\{p,q\}$ of Lemma 11 and the third cell $r$,
$$q_{ijk}\ \ge\ (1-\delta_r)\big(q_{pq}-\varepsilon_p\,p_q-\varepsilon_q\,p_p\big).\tag{H}$$
(b) If $U_p\cap U_q=\emptyset$, then $q_{pq}\le\varepsilon_q p_p+\varepsilon_p p_q$. If $U_i\cap U_j\cap U_k=\emptyset$, then $q_{ijk}\le\varepsilon_i q_{jk}+\varepsilon_j q_{ik}+\varepsilon_k q_{ij}$.

*Proof.* (a) $q_{ijk}\ge\Pr(i,j,k\text{ on},\,x\in U_{pq})=\mathbb E[\mathbf 1_{U_{pq}}(x)s_p s_q s_r]$. By Lemma 11, $U_{pq}=U_{ijk}\subseteq U_r$, so $s_r\ge1-\delta_r$ there, and the expectation is at least $(1-\delta_r)\Pr(p,q\text{ on},x\in U_{pq})$. Finally $\Pr(p,q\text{ on},x\notin U_{pq})\le\mathbb E[\mathbf 1_{U_p^c}s_ps_q]+\mathbb E[\mathbf 1_{U_q^c}s_ps_q]\le\varepsilon_p\,\mathbb E[s_q]+\varepsilon_q\,\mathbb E[s_p]$. (b) The same bound, since then $x\notin U_{pq}$ always. For the triple, each bin with all three on has $x$ outside some $U_s$; on $U_i^c$ the probability is $\le\varepsilon_i\,\mathbb E[s_js_k]$ by conditional independence, and so on. ∎

**The test** (`helly_test`). For each triple, take Chernoff upper confidence bounds for $q_{ijk}$, $p_p$, $p_q$ and a lower bound for $q_{pq}$, each at level $\alpha/4$ (`binomial_upper`/`binomial_lower` of the margin notes, with `block` for dependent bins). Reject "these three cells have interval fields" when, **for all three pairs**, the upper bound for $q_{ijk}$ is below the lower bound for the right side of (H).

**Corollary H1** (*Proved here*: level). If the three fields are intervals, the test rejects with probability at most $\alpha$, for i.i.d. bins, and for $(b-1)$-dependent stationary bins with `block` $=b$ (Lemma B of [`margin-certificates.md`](margin-certificates.md)). *Proof.* By Lemma 11 one pair $\{p,q\}$ satisfies (H). Rejection needs the inequality to fail for that pair between the bounds; if all four bounds for that pair hold (probability $\ge1-\alpha$), the bounds respect (H) and the test cannot reject. ∎

**Corollary H2** (*Proved here*: consistency). If, for each pair $\{p,q\}$ of the triple, $(1-\delta_r)(q_{pq}-\varepsilon_pp_q-\varepsilon_qp_p)>q_{ijk}$ (with the assumed bounds $\delta,\varepsilon$), the rejection probability tends to 1 as $N\to\infty$ (with fixed `block`). By (b) this holds when the triple overlap is empty, the pairs overlap enough and $\varepsilon$ is small; dropout only enters through the factor $1-\delta_r$. *Proof.* The confidence bounds converge to the true values (their width is $O(\sqrt{\log(b/\alpha)\,b/N})$). ∎

**What is gained over Theorem 5.** The condition is local (three cells, their pair co-firing against their false-positive rates) instead of global (every word against the rarest atom), and dropout of any size below 1 is allowed, including dropout that varies along the track. The price: one must supply upper bounds $\varepsilon,\delta$, and a $\delta$ that is too small makes the test anti-conservative. With W2's estimates (CA1 dropout 0.6–0.8) the factor $1-\delta$ is small, so more data per triple are needed.

**Dependent bins.** `helly_test_thinned` applies W1's thinning: each triple is tested on every $s$-th bin, with $s$ the largest autocorrelation time of its cells. For stationary $(s-1)$-dependent activity the kept bins are i.i.d. (calibration note, Theorem 11), so Corollary H1 applies with `block = 1` on the kept bins. A data-chosen $s$ is not covered by that theorem (W1's open question 3). Power: with zero triple co-firing, rejection needs roughly $(1-\delta)\,k\gtrsim\ln(4/\alpha)$ plus a confidence margin, where $k$ is the number of kept bins with the pair co-firing; at $\delta=0.5$ and $\alpha=0.05$ that is about 15–20 independent pair co-firings.

*Not covered:* dropout shared across cells on a lap (a lap-level gain) breaks conditional independence. When lap gains are positively correlated, firing of $p$ and $q$ makes $r$'s lap more likely to be "up", which should only raise $q_{ijk}$ (*Conjecture*: the test stays valid; compare W2's result D3a).

*Checked numerically* (checks 6–8): with three identical intervals (the equality case of (H), the hardest null) and $\delta=0.5$, the rejection rate is far below α; for three arcs of a circle (pairwise overlapping, empty triple) the power is 1 at $\delta=0.3$ and 5,000 bins, and at $\delta=0.6$ with 20,000 bins; on simulated place cells on a track (30 cells, 30% lap dropout, 0.5 Hz noise; ≈ 6,000 triples, 3 seeds) there is no false rejection at any `block`, while in a simulated 2-D arena about 100 triples per session are rejected at `block = 1`.

## 3c. Cells with more than one field: at most $k$ intervals per cell

*Added 7 December 2026.* In 8 of the 10 CA1 direction-runs some measured field has two components (§4), and in Gatsby cells firing at both track ends glue the ends of the recovered order. Both say that "one interval per cell" is too strict for real place cells. This section relaxes it to "at most $k$ intervals per cell", keeps what stays tractable, and says what does not.

**Definitions.**
- A *block* of a 0/1 sequence $(b_1,\dots,b_m)$ is a maximal run of consecutive 1s. A set $U\subseteq[m]$ of positions is a *union of at most $k$ intervals* if its indicator sequence has at most $k$ blocks.
- A *$k$-interval path code* is the code of a cover of the path $[m]$ by sets $U_1,\dots,U_n$ that are each a union of at most $k$ intervals: $\mathcal C=\{w(x):x\in[m]\}$, $w(x)=\{i:x\in U_i\}$. For $k=1$ this is a path code (§0).
- A 0/1 matrix has the *$k$-consecutive-ones property* ($k$-C1P) if its columns can be ordered so that every row has at most $k$ blocks. As in Proposition 1(a), $\mathcal C$ is a $k$-interval path code iff its neurons × codewords matrix has the $k$-C1P (read the codewords from one end of the path to the other; conversely, place the codewords at positions $1,\dots,|\mathcal C|$ in the $k$-C1P order).
- For a fixed order and scores $s_x$, a *selection of at most $k$ blocks* is a set $S\subseteq[m]$ with at most $k$ blocks; its *value* is $\sum_{x\in S}s_x$.

**Why this is the right relaxation for the data.** A cell with two place fields has a firing set that is two intervals of the track. A circular arc that crosses the point where a circle is cut open becomes two intervals at the ends of the line, so every circular-arc code (Tucker, §1) is a 2-interval path code along any cut; the Gatsby failure (cells active at both ends) is exactly of that kind.

**Known** (*cited, primary source not read here*: Goldberg, Golumbic, Kaplan and Shamir, *Four strikes against physical mapping of DNA*, J. Comput. Biol. 2 (1995) 139–152, as stated in Chauve, Maňuch and Patterson, *Hardness results for the gapped consecutive-ones property*, arXiv:0912.0309: "deciding if a binary matrix has the $k$-C1P is NP-complete, even if $k=2$"; their definition permutes columns and bounds the blocks of every row, which is our matrix with rows = neurons and columns = codewords). So for $k\ge2$ even the *noise-free* question "is this a $k$-interval path code?" has no polynomial algorithm unless P = NP. There is no PQ-tree analogue to look for; for data, the order has to come from elsewhere: the measured positions, or an order recovered by the one-interval methods of §3.

**Proposition 12** (*Proved here*: fixed order, exact). Fix an order of positions and scores $s_1,\dots,s_m$. The largest value of a selection of at most $k$ blocks is computed exactly in $O(mk)$ time by the recursion
$$\mathrm{in}_t(j)=s_t+\max\big(\mathrm{in}_{t-1}(j),\ \mathrm{out}_{t-1}(j-1)\big),\qquad \mathrm{out}_t(j)=\max\big(\mathrm{out}_{t-1}(j),\ \mathrm{in}_{t-1}(j)\big),$$
with $\mathrm{out}_0(0)=0$ and all other initial values $-\infty$; the answer is $\max_{j\le k}\max(\mathrm{in}_m(j),\mathrm{out}_m(j))$. Hence, for a fixed order of observations, the fewest bit flips that make every neuron's set a union of at most $k$ intervals is $\sum_i\big(\#\{t:B_{ti}=1\}-V_i\big)$, where $V_i$ is that largest value for the scores $2B_{ti}-1$; with the scores of Theorem 9 the same recursion gives the maximum-likelihood fit (`max_k_subarrays`, `fit_k_intervals`).

*Proof.* $\mathrm{in}_t(j)$ is the largest value of a selection inside $\{1,\dots,t\}$ with exactly $j$ blocks whose last block contains $t$; $\mathrm{out}_t(j)$ the same with $t$ not selected. A selection with $t$ selected either continues the block that contains $t-1$ (same $j$) or opens block $j$ at $t$, in which case $t-1$ is not selected and the earlier part has $j-1$ blocks. A selection with $t$ not selected has $t-1$ either selected or not, with the same $j$. Induction on $t$ gives the claim, and every optimal selection is recovered by following the choices back. Two blocks are separated by at least one unselected position; two adjacent runs are one block, so nothing is lost. The flip identity is Proposition 3's computation applied to the union of blocks: flips $=\#\{1\text{s outside}\}+\#\{0\text{s inside}\}=\#\{t:B_{ti}=1\}-\sum_{t\in S}(2B_{ti}-1)$, and neurons do not interact. ∎

**Theorem 13** (*Proved here*: consistency along the true order, any number of fields). Under the model of Theorem 9 (positions with $\mu(x)>0$, independent bins, bit-flip noise with rates $\varepsilon_i,\delta_i$), let $U_i$ be a union of $c_i$ intervals and $k\ge c_i$. With $g_i$ and $c$ as in Theorem 9 (so $g_i>0$ for fewest flips when $\varepsilon_i,\delta_i<\tfrac12$, and for the likelihood scores whenever $\varepsilon_i<1-\delta_i$), the at-most-$k$-block fit for neuron $i$ equals $U_i$ with probability at least
$$1-2m\exp\!\big(-Ng_i^2/(2m^2c_i^2)\big),$$
the same bound as Theorem 9, for every $k\ge c_i$. In particular the number of blocks of the fit is a consistent estimate of the number of fields $c_i$, whatever upper bound $k$ is used.

*Proof.* As in Theorem 9, $\mathbb ES_{ix}$ is positive exactly on $U_i$ and negative off it, with $|\mathbb ES_{ix}|\ge Ng_i$. The value of any selection $S$ is at most the sum of the positive parts, $\sum_{x\in U_i}\mathbb ES_{ix}$, and this bound is attained by $S=U_i$, which has $c_i\le k$ blocks and so is allowed. Any other selection misses a position of $U_i$ or includes a position outside it, so its expected value is at least $Ng_i$ lower. On the Hoeffding event of Theorem 9 ($|S_{ix}-\mathbb ES_{ix}|<Ng_i/(2m)$ for every $x$) every selection's value moves by less than $Ng_i/2$, so $U_i$ stays the unique best selection. The event does not depend on $k$. ∎

*What the theorem does not say.* It assumes the true order and known noise rates (or fewest flips with $\varepsilon,\delta<\tfrac12$). Choosing $k$ too large costs nothing in the limit, but at finite $N$ a large $k$ lets the fit pick up short spurious blocks wherever the scores fluctuate upward; the bound above controls this only through the margin $g_i$. That is why the data analysis below chooses $k$ by held-out likelihood rather than by fitting with a large $k$.

**Unknown rates: the alternating fit.** On data $\varepsilon_i,\delta_i$ are not known and vary along the track. `fit_piecewise_rate` fits, for one cell along a fixed order, the model "firing probability $p_{\rm in}$ on at most $k$ blocks, $p_{\rm out}$ elsewhere": it alternates the exact block fit for given rates (Proposition 12 with likelihood scores $\log\frac{p_{\rm in}}{p_{\rm out}}$ for an active bin and $\log\frac{1-p_{\rm in}}{1-p_{\rm out}}$ for an inactive one) with the pooled rates inside and outside the blocks. Each half-step maximises the likelihood over one set of variables with the other fixed, so the likelihood never decreases and the loop reaches a fixed point (finitely many block sets). *Not proved:* that the fixed point is the global maximum. *Checked numerically* (check 10c): with $\delta=0.6$, where fewest flips loses every field (check 10b), the alternating fit recovers all four cells' fields exactly, including a cell with three fields.

### Worked example

Take a track of $m=8$ positions and one cell observed twice at each position (two laps), with active counts per position
$$\text{on}=(0,\,2,\,2,\,0,\,0,\,1,\,2,\,0),\qquad\text{total}=(2,2,2,2,2,2,2,2).$$
*Fewest flips.* The score of a position is (active) − (inactive) $=2\,\text{on}-2$: $s=(-2,\,2,\,2,\,-2,\,-2,\,0,\,2,\,-2)$.
- $k=1$: the best single block is $\{2,3\}$ (value 4); $\{2,\dots,7\}$ has value $2+2-2-2+0+2=2$, and $\{6,7\}$ or $\{7\}$ has value 2. The cell has $7$ active observations, so the fewest flips are $7-4=3$: the three active observations at positions 6 and 7 are turned off.
- $k=2$: the recursion of Proposition 12 gives value $4+2=6$, with blocks $\{2,3\}$ and $\{7\}$ (or $\{6,7\}$, a tie: position 6 has score 0). Fewest flips $7-6=1$ (the single active observation at position 6, or the inactive one there).
- $k=3$: no third block has positive value, so the value stays 6 and the fit still has two blocks: allowing more blocks than needed changes nothing, as Theorem 13 says.

So two fields, $\{2,3\}$ and $\{6,7\}$ or $\{7\}$, explain this cell with one flip, against three for one field. Whether the second block is a real field or noise is a statistical question; with two laps it cannot be settled, which is what the held-out comparison on the CA1 data addresses.

## 4. What the CA1 data say

See [`results/interval-codes.md`](../results/interval-codes.md). In short: the measured place fields themselves are usually *not* an interval code at the 30% threshold (in 7 of 10 runs the field code fails the exact test, and 8 of 10 have a two-component field), so "is the code 1-D?" has answer "no" already for the truth, and the useful questions are how much of the track order the spike code determines and how far it is from 1-D compared with chance. With 15 or more place cells (Buddy "out", both Achilles runs) the order of cells along the recovered line matches their place-field order (|ρ| 0.51–0.89, shuffle p = 0.01) from spikes alone; with fewer cells it does not. Counting fields from spikes along the track (§3c, held-out laps), only 15 of 182 place cells have two fields that reproduce across laps, while 54 have a split map field; so much of the "not 1-D" verdict for the measured fields comes from thresholding noisy maps.

## 5. Next questions (W5 stays open)

1. **Helly test, continued** (§3b). The thinned version is calibrated (W1) but has no power on single CA1 sessions; pool laps across sessions (W6), combine the s residue classes without losing exactness (W1 open question 4), prove or refute the shared-dropout conjecture, and combine triples into a global test with better power than Bonferroni.
2. **Consistency of the two-step estimator** (greedy order, nearest-word placement, interval fit) under dropout $\delta>\tfrac12$, with the likelihood scores.
3. **Conjecture 10** (NP-hardness of $d_{\rm flip}$) and an approximation algorithm with a guarantee.
4. **Circular and multi-field codes.** Partly answered in §3c: there is no PQ-tree analogue for "at most two intervals per neuron" (NP-complete, Known), but along a given order the fit is exact and consistent (P12, T13), and the CA1 field counts are in the results page. Tried on CA1 (results page, 9 December): pruning cells by two-interval gain, a circular order, spectral seriation, and the greedy order on one-field cells; none beats random cell subsets of the same size, so with 5–55 cells per run the data cannot rank them. Open: an order-recovery method with a guarantee when a known fraction of cells have two fields (simulation first, then pooled sessions of the same cells), and the consistency of choosing $k$ by held-out likelihood with dependent bins.
5. **Taste (W7, OP8).** The neurons × tastes matrix asks the same consecutive-ones question with tastes as positions; Theorem 5 and Proposition 7 apply with trials in place of time bins, where independence is more plausible.
