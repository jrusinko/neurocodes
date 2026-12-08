# Independent review of T2 (intrinsic dimension from codes)

*Math track, 4–5 December 2026. Reviewer: a fresh AI session (Claude Opus), not the session that wrote the proofs, working from the note (`docs/theory/intrinsic-dimension.md` at commit `85390cb`, PR #70; the note is unchanged on `main` since). Method: `nc-theorem-verify`: re-run of the check script, line-by-line audit of every proof by this session, a second audit by an `nc-prover-auditor` subagent that saw only the note's §§1–3 and T1's setting, the cited manifold facts checked against open sources, a counterexample search, and a mutation test of the check script. Adversarial computations: [`intrinsic_dimension_review_adversarial.py`](../../docs/theory/intrinsic_dimension_review_adversarial.py) (R1–R5; not run by CI). The review changes no conclusion of the note; the wording fixes it asks for are in §4, for the note's owner.*

---

## What we learned and what it means (plain language)

**The proofs hold.** Every step of the dimension theorem checks out: the lemma that turns a cell's neighbourhood in the code into a piece of the map, the upper bound (the reading never exceeds the true dimension), the lower bound (with an enclosed patch it equals the true dimension), the lemma that closed maps such as a ring or a torus always have an enclosed patch, the rule that groups of $d+2$ cells are needed to see dimension $d$, and the noisy-data version. Two reviewers, working separately, found no logical gap.

**One condition must be said out loud: the map must have no edge.** The theorem assumes the explored region is a manifold *without boundary*: every point, including points near the walls, has a neighbourhood that looks like an open interval, an open disc or an open ball. That is how the note defines "manifold", but the T1 setting also allows the visited region to be a closed arena or a closed track, and then the lower bound fails. Example: a linear track $[0,1]$ with one field on the left half and one on the right. The track is compact, so the enclosure lemma would say there is an enclosed patch, but the code is a single edge and reads dimension 0, not 1. The fix costs nothing when the animal spends no time exactly on the wall (true for any continuous occupancy): take the visited region to be the *open* inside of the arena. The code does not change, but cells that touch the wall then do not count as "interior", so enclosure needs a cell whose field stays away from the walls. The upper bound is not affected.

**The cited textbook facts are right.** The three facts about manifolds that the author quoted from memory (a closed manifold has a top homology class; an open, unbounded manifold has none; the orientation class over a compact set) are confirmed against MIT's open lecture notes for 18.905 (Haynes Miller, 2016), and the second one was re-proved in this review from the first. Hatcher's book itself still could not be opened here, so the *theorem numbers* (3.25–3.29) remain unverified; the content is not in doubt.

**The check script is honest.** It reproduces every number in the note (23 checks, about 11 s). An independently written homology routine gives the same readings on every test space. When we broke the statistic or a hypothesis on purpose, the script failed in 6 of 6 cases. A search over 90 random box covers of an interval and a square (not the product covers the script uses) found no case where the reading exceeded the dimension, and every cover with an enclosed patch read the right dimension.

**What it means for the project.** T2 and its corollaries can be cited as proof-reviewed, with the wording fixes in §4. For the tool: when the report reads a dimension, it should (a) describe the explored region as open (an arena without its walls) and (b) say "1" with `max_size=4` only when the map is known to have at most 2 dimensions; otherwise "1, or at least 3".

---

## 1. Verdict per claim

| Claim | Verdict | Notes |
|---|---|---|
| 3.1 (links are nerves) | **confirmed** | Face membership via Lemma N; the cover sets $U^V_j\cap U^V_\sigma=U^V_{\sigma\cup j}$ are open with contractible nonempty intersections by (G); $Y_{\sigma,W}$ is open in the metrizable $X$, hence paracompact. Empty case consistent. |
| T2(a) (upper bound) | **confirmed** | A compact component of $Y$ is open (M4) and closed (Hausdorff) in $R$, hence equals the connected $U^V_\sigma$, which M1 forbids; the rest is M2. Cosmetic: homology splits over *path* components; these are the components because manifolds are locally path-connected (M4 says only "locally connected"). |
| T2(b) (lower bound) | **confirmed** | $B\neq\emptyset$, $U\setminus B\neq\emptyset$ (M1), reduced exact sequence with $\tilde H_d(U)=0$; $U\setminus B=Y_{\{i\},V_i\setminus\tau}$ checked in both directions; contractible ⇒ simply connected ⇒ orientable. Needs $V$ (or $R$) without boundary, which the theorem assumes (§3). |
| E (enclosure lemma) | **confirmed** | Closure and minimality argument correct; it does not use the manifold hypothesis, which is why it combines badly with a $V$ that has boundary (§3). |
| T2-m (truncated statistic) | **confirmed with fixes** | Link identity $\mathrm{lk}_{\Delta^{\le m}}(i)[W]=(\mathrm{lk}_\Delta(i)[W])^{\le m-1}$ and the degree argument correct; upper bound needs $\tau$ only to be a face, lower bound needs $\tau$ a codeword (it is). Fix: the "Consequently" sentence names only (G) and (E); it should say "under the hypotheses of T2 (in particular $V$ without boundary)". The restriction $v<m-2$ is not needed: "$d=v$ or $d\ge m-1$" holds for every $v$. |
| T2′ (noisy codes) | **confirmed** | The event $\hat d_m(\hat\Delta_T)\ne\hat d_m(\Delta^{\le m})$ lies inside $\{\hat\Delta_T\ne\Delta^{\le m}\}$, so T1's almost-sure and $Ce^{-cT}$ statements carry over (T1 itself proof-reviewed, PR #64). |
| X1 (3-sphere $\hat d_4=0$, $\hat d_5=3$; annulus $\hat d_3=0$) | computational, **reproduced** | Also recomputed with independent homology (R1). |
| Remark 3 (Kalai–Meshulam identity) | **confirmed** (not needed by the proofs) | Apply the link criterion to each $\mathrm{lk}(i)$: $\mathrm{lk}_{\mathrm{lk}(i)}(\rho)=\mathrm{lk}(\rho\cup i)$. |
| Worked examples 1–3 | **confirmed** | Every inclusion and non-inclusion re-derived by hand (e.g. example 2: $-1.1u_l$ gives $0.55>1/2$; $T$ has inradius $1/2$, corners at distance $1<1.2$). |

No logical gap was found. The second audit (`nc-prover-auditor`, opus, from the note's §§1–3 and T1's setting only) reached the same verdicts and independently found the boundary example of §3.

## 2. Cited facts (M1–M4)

Hatcher's *Algebraic Topology* could not be opened: the container's shell is blocked from the author's site (proxy 403), and the web-fetch tool returns only the first ~83,000 characters of `AT.pdf` and of the Chapter 3 file `ATch3.pdf` (pages 186–215), which stop before §3.3. The content was checked against H. Miller, *MIT 18.905 Algebraic Topology I*, Fall 2016, lecture notes 31 and 32 (MIT OpenCourseWare):

| Fact | Status | Source checked |
|---|---|---|
| M1 (closed connected $d$-manifold: $H_d(M;\mathbb Z/2)\cong\mathbb Z/2$) | cited, **checked** | Lecture 31, Thm 31.9: for compact $M$, $H_n(M;R)\to\Gamma(M;o_M\otimes R)$ is an isomorphism; and "when $R=\mathbb F_2$, every manifold is orientable, and uniquely so". On a connected $M$ a section of this covering is fixed by its value at one point, so $\Gamma=\mathbb F_2$. |
| M3 (class in $H_d(M,M\setminus A)$ restricting to a generator at each $x\in A$, $A$ compact, $M$ $\mathbb F$-orientable) | cited, **checked** | Lecture 32, Thm 32.1: for compact $A\subseteq M$, $H_q(M\mid A;R)=0$ for $q>n$ and $H_n(M\mid A;R)\to\Gamma(A;o_M\otimes R)$ is an isomorphism; an $R$-orientation (Def. 31.8, a section of $(o_M\otimes R)^\times$) restricts to such a section. Simply connected ⇒ orientable: Lecture 31 describes non-orientability by the homomorphism $w_1:\pi_1(M)\to\{\pm1\}$, trivial when $\pi_1=1$. Every manifold $\mathbb F_2$-orientable: Lecture 31 (above). |
| M2 (connected noncompact $d$-manifold: $H_k(M;\mathbb F)=0$ for $k\ge d$) | **re-proved in this review** from Thm 32.1 | Not found as a statement in the open sources (only as an exercise with $\mathbb Z$ coefficients). Proof: a cycle $z$ for $\alpha\in H_k(M)$ lies in an open $U$ with compact closure; put $V=M\setminus\bar U$, $A=\bar U\setminus U$ (compact). In the triple $(M,U\cup V,V)$, $H_{k+1}(M\mid A)=0$, so $H_k(U)\cong H_k(U\cup V,V)\to H_k(M\mid\bar U)$ is injective. For $k>d$ the target is 0. For $k=d$, the target injects into sections over $\bar U$; the section $x\mapsto\alpha_x$ of the orientation covering over all of $M$ vanishes off the compact support of $z$, which is not all of $M$, so it vanishes on the connected $M$. Hence $z$ bounds in $U$. Works for any coefficient ring. |
| M4 (manifolds locally connected) | elementary | Use "locally path-connected" (§1, T2(a)). |
| Nerve theorem | cited, hypotheses checked | As in the T1 review (Hatcher Cor. 4G.3 via Tancer 2011); here applied to $Y_{\sigma,W}$, open in a metrizable space, with the good cover of Lemma 3.1. |

**Hatcher's numbering** (Prop. 3.25, Thm. 3.26, Lemma 3.27, Prop. 3.29): **unverified**. The contents match the reviewer's recollection of those statements, but that is not a check.

## 3. Scope: the visited region must have no boundary

T2 assumes "$V$ a $d$-manifold", and the note's definition of manifold has no boundary. The T1 setting, however, allows $V=X$ for a closed arena or a closed track, and when occupancy lives on a lower-dimensional set it takes $V=S$, the support of $\mu$, which is closed. Then T2(b) and Lemma E's last clause ("if $R$ is compact, (E2) holds") combine into a false statement:

- **Counterexample (R4; also found by the subagent).** $X=V=[0,1]$, uniform occupancy, $U_1=[0,0.5)$, $U_2=(0.4,1]$ (open in $X$). (G) holds, $R=[0,1]$ is compact, so Lemma E gives (E) with $i=1$, $\tau=\{1\}$, $B=[0,0.4]$. But $\Delta$ is one edge, $\mathrm{lk}(1)[V_1\setminus\tau]$ is one point, $\tilde H_0=0$, and $\hat d_3=0\neq1$. The proof breaks at M3: $U=[0,0.5)$ is not a manifold and $H_1(U,U\setminus B)=0$. The same happens for three sectors of a *closed* disc.
- **What survives.** (i) Every proof uses only that $R$ is a $d$-manifold, so "$R$ is a $d$-manifold without boundary" can replace "$V$ is a $d$-manifold". (ii) When the boundary has occupancy zero (any continuous occupancy density), $V$ may be taken to be the open interior; T1 allows this choice (its $V$ is not unique), $\Delta$ is unchanged, and T2 applies, with wall cells not interior. (iii) T2(a), and so Remark 1's certified lower bound $d\ge k+1$, very likely also holds when $R$ is a manifold with boundary (a collar gives $Y\simeq\operatorname{int}Y$); this is a sketch by both reviewers, **not proved**, and not needed if (ii) is used. (iv) If occupancy puts positive mass on the boundary itself (an animal hugging a wall), no open $V$ exists and T2 does not apply.

## 4. Fixes requested from the note's owner (wording only)

1. §1 *Manifold* (L57) and Theorem T2 (L95): say "without boundary" explicitly, and that for an arena or track $V$ should be the open interior (allowed when the walls have occupancy 0); give the $[0,1]$ example in §4's table as the control for "$V$ has boundary".
2. Lemma E (L106): "If $R$ is compact" → "If $R$ is a compact manifold without boundary".
3. Plain-language Answer 1 (L17): "Closed maps (a ring, a torus, a sphere)" → add "closed in the sense of having no edge; a closed arena or track does not count".
4. Plain-language Answer 2 (L19): "if the data show local dimension 2" → "if the estimated complex is right (T1's window) and shows local dimension 2".
5. Answer 3 (L21) and "What this means" item 1 (L29): the reading "the dimension is $v$, or at least `max_size` − 1" needs enclosure with a codeword of at most `max_size` cells; and with `max_size=4` a reading of 1 means "1, or at least 3" (T2-m), so "report '1'" should be "report 1 if the map has at most 2 dimensions".
6. Corollary T2-m (L112): "under (G) and (E)" → "under the hypotheses of T2 and (E)"; drop "$v<m-2$" or note it is not needed.
7. T2(a) proof (L100): "path components (the components, by M4)" → "components; each is a connected manifold, hence path-connected".
8. Definition of $\hat d_m$ (L71): add $k\ge0$ (the case $k=-1$ gives 0 either way).
9. §2 citation status (L84) and References (L204): M1, M3 checked against MIT 18.905 lectures 31–32; M2 re-proved (this review §2); Hatcher numbering unverified.
10. Check script docstring: "about one minute" (the run takes about 11 s); it cites "Definition 2.3", which the note does not number; the D1 line lists the thin annulus, which is in D3.

## 5. Checks run

- `python docs/theory/intrinsic_dimension_checks.py` at `85390cb`: ALL PASS, 23 checks, 11 s; every number in the note's §§4–6 reproduced.
- **R1** (independent homology): the statistic on ring, annuli 8×3 and 3×3, 2-torus, open square, the circle without (G), the thin annulus and the 3-sphere ($m=4,5$) agrees with the script and with the note.
- **R2**: the script's upper-bound check reads 2 > 1 on the circle cover without (G), so the "local Leray ≤ d" checks in D1–D2 can fail.
- **R3** (counterexample search beyond product covers): random open boxes covering $(0,1)$ and $(0,1)^2$; 45 covers in each dimension (seed 1: 30 + 30 with 7 or 14 boxes; seed 2: 15 + 15 with 8 or 24 smaller boxes). Upper bound held in all 90; (E2) with $|\tau|\le d+2$ held in 14 interval covers and 16 square covers, and each of those read exactly $d$. Range searched: these 90 covers only; 3-D random boxes were too slow and were not run (the script's D1–D2 cover the 3-torus).
- **R5** (mutation test, `--mutations`, 9 min): 6 of 6 sabotages caught: $W=V_i$ (exit 1), truncation $k\le m-2$ (3 FAIL lines), off-by-one reading (6), only $\tau=\{i\}$ (exit 1), every cell interior (1), threshold $r=0.9$ outside the windows (3). Two of them are caught by a crash (no witness found) rather than a FAIL line; a cleaner script would report "no witness" as a FAIL.

## 6. Not done

- Hatcher's §3.3 was not opened; theorem numbers unverified (§2).
- T2(a) for manifolds with boundary: sketched only (§3 (iii)).
- No finite-sample statement reviewed (the note makes none beyond T1's exponential decay).
- Full `pytest -q` was not run by this review; CI runs it.
