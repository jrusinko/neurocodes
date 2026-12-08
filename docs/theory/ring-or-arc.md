# Ring or horseshoe? When a code closes its circle (Theorem G)

*Workstream DATA, 8 December 2026, at Joe's question: does a head-direction code describe a full ring, or a horseshoe whose two ends ("all the way round to the left", "all the way round to the right") the brain keeps apart? Status labels follow `research/EVIDENCE.md`: every result here is an **informal proof (project), not yet independently reviewed**. Checks: [`ring_or_arc_checks.py`](ring_or_arc_checks.py) (G1–G7, about 20 s, prints ALL PASS). Builds on [loop-recovery.md](loop-recovery.md) (Lemma L1, Lemma N, Lemma W, Theorem T1; independently reviewed). Data, simulations and biology: [results/ring-or-arc.md](../results/ring-or-arc.md). Code: `neurocodes.ring_gap`.*

## What we learned (plain language)

A code can only "know" that two directions are the same if some neuron says so. The exact statement: take head-direction cells whose receptive fields are arcs of at most half the circle and together cover it, and remove from the circle a closed arc $G$ (a *gap*: directions the head never points to, or directions the network does not represent). Then the co-firing pattern of the cells (the nerve of their fields on what is left) has **one loop if some single cell's field contains the whole gap, and no loop otherwise** (Theorem G). So

- a gap narrower than every overlap between fields changes nothing at all: the code is still a ring (Corollary G1);
- a gap at least as wide as the widest field always breaks the ring: the code is a horseshoe (Corollary G2);
- in between, it depends on where the gap falls: for $n$ equal, evenly spaced fields of width $L$ (as fractions of the circle), a gap of width $g$ at a random place leaves the loop with probability $\min(1, n(L-g)^+)$ (Corollary G3);
- a code whose cells tile an interval (a "neural arc", like the angle of the head relative to the body) or tile the *cumulative* rotation of the head (a "helix") has no loop at all, even if the head turns through every direction (Proposition A, Corollary H);
- with noise and dropout the same answer is recovered from spikes once the recording is long and the threshold lies in T1's window (Corollary G4), with two finite-data artefacts to watch: thin field pieces next to the gap lose the loop early, and fast head turns through the gap combined with time smoothing can bridge it (§6).

What this means for head direction: a loop in the co-firing complex says that some cells fire on both sides of every possible seam, which is the code-level meaning of "left all the way round = right all the way round". It does not say what the animal perceives or does.

## Claims in this note

| ID | Statement | Status |
|---|---|---|
| A | Open intervals of a line (or of an open arc): nerve has no loops ($\beta_k=0$ for $k\ge1$) | informal proof (standard: nerve theorem); checked G4 |
| G | Arcs $\le\frac12$ covering the circle, closed gap $G$: nerve of the visited fields is $(1,1)$ iff some field contains $G$, else $(1,0)$ | informal proof (project); checked G1, control G5 |
| G1 | Gap shorter than every nonempty intersection of fields: nerve unchanged | informal proof (project); checked G2 |
| G2 | Gap at least as long as every field: no loop | informal proof (project); checked G3 |
| G3 | $n$ equal evenly spaced arcs of length $L$, gap of length $g$ at a uniformly random place: $\Pr(\text{loop})=\min(1,n(L-g)^+)$ | informal proof (project) |
| G4 | Under T1's noise model with the window for $K=N(\{U_i\setminus G\})$: the estimated complex recovers G's answer | informal proof (project; T1 is reviewed, the combination is not) |
| H | Cells tuned to cumulative rotation or to an interval variable give no loop, whatever the head does | informal proof (from A) |

## 1. Definitions

Everything is on the circle $S^1=\mathbb R/\mathbb Z$ (circumference 1; multiply by 360° for degrees).

- **Arc.** An *open arc* $(s,s+L)$ with $0<L<1$ is the image of the interval $(s,s+L)$; its **length** is $L$. A *closed arc* $[c,c+g]$ with $0\le g<1$ is the image of $[c,c+g]$ (a point when $g=0$).
- **Fields.** Open arcs $U_1,\dots,U_n$, one per cell, each of length at most $\frac12$, that **cover** the circle: $\bigcup_iU_i=S^1$. For $\sigma\subseteq[n]$, $U_\sigma=\bigcap_{i\in\sigma}U_i$.
- **Gap.** A closed arc $G$ of length $g\in[0,1)$. In the stimulus reading, $G$ is the set of directions the head never points to; in the neural reading, the set of directions no cell represents.
- **Visited region and visited fields.** $V=S^1\setminus G$ (an open arc when $g>0$) and $U_i^V=U_i\setminus G$. Cells with $U_i\subseteq G$ have empty visited fields and are dropped; $I=\{i:U_i\not\subseteq G\}$.
- **Nerve.** $N(\{A_i\})=\{\sigma:\bigcap_{i\in\sigma}A_i\ne\emptyset\}$. The **code complex** of the gapped circle is $N_G=N(\{U_i^V\}_{i\in I})$; with $g=0$ and $G$ a point it is the nerve of the fields minus that point, and by L1 it has the circle's Betti numbers.
- **Straddle.** Cell $i$ *straddles* $G$ when $G\subseteq U_i$. Its visited field then has two pieces, one on each side of the gap: it is active both "just left" and "just right" of the seam.
- **Ring code, horseshoe code.** A code whose complex has Betti numbers $(1,1)$ (one piece, one loop) is a *ring*; $(1,0)$ (one piece, no loop) is a *horseshoe* (an arc). Only $\beta_0,\beta_1$ are used, so the 2-skeleton (faces of up to 3 cells) suffices (T1 step 5).
- **Neural arc and helix.** A *neural arc* code has fields that are intervals of an interval variable $y\in(a,b)$ (for example the angle of the head relative to the body, which is limited to roughly a half-turn either way). A *helix* code has fields that are intervals of the *cumulative* rotation $\varphi\in\mathbb R$ of the head (the angle unwrapped over full turns), so that the same direction reached after one more full turn left activates different cells.
- **Betti numbers** $\beta_k$ over any field (the code uses GF(2)); the circle has $(1,1)$, a point or interval $(1,0)$.

## 2. Intervals give no loop (Proposition A)

**Proposition A (informal proof; standard).** Let $J_1,\dots,J_n$ be nonempty open intervals of $\mathbb R$ (or of an open arc of $S^1$, which is homeomorphic to an open interval). Then every component of $|N(\{J_i\})|$ is contractible; in particular $\beta_k(N)=0$ for $k\ge1$ and $\beta_0(N)$ is the number of components of $\bigcup_iJ_i$.

*Proof.* Every nonempty intersection of intervals is an interval (intervals are the convex subsets of $\mathbb R$), hence contractible, so $\{J_i\}$ is a good open cover of its union $R$. The nerve theorem for finite good open covers (cited, as in T1 step 4) gives $|N|\simeq R$. $R$ is an open subset of $\mathbb R$, a disjoint union of open intervals, each contractible. $\square$

**Corollary H (neural arc, helix).** If every cell's field, as a set of states of the variable the cells encode, is an interval of that variable (an interval variable, or cumulative rotation), the nerve has no loop, whatever path the stimulus takes. *Proof.* Proposition A, applied to the fields as subsets of the encoded variable; the nerve depends only on which fields intersect. $\square$

For a helix this is the point: the head may turn through every direction many times, so the *stimulus* is a circle, but the code still has no loop, because the cells that fire at a direction after one more full turn are not those that fired before. A loop in a recorded head-direction code therefore excludes a pure helix code.

## 3. Theorem G

**Theorem G (informal proof, project).** Let $U_1,\dots,U_n$ be open arcs of length at most $\frac12$ covering $S^1$, and $G$ a closed arc of length $g\in[0,1)$. Then
$$\beta(N_G)=\begin{cases}(1,1)&\text{if some }U_k\supseteq G,\\(1,0)&\text{otherwise.}\end{cases}$$

*Proof.*

1. *Shape of a visited field.* Let $i\in I$. If $G\subseteq U_i$, then $U_i\setminus G$ has two pieces (when $g>0$) and $i$ straddles. If $G\not\subseteq U_i$: $G$ is connected and contains a point outside $U_i$, so each component of $G\cap U_i$ (there are at most two) reaches an end of $U_i$; removing such end pieces from the open interval $U_i$ leaves an open interval. So **a non-straddling visited field is a single open arc of length at most $\frac12$**.
2. *No straddler.* Then every visited field is an open interval of $V$, which is an open arc (if $g>0$; if $g=0$ every arc covering the point $G$ straddles, so this case needs $g>0$). By Proposition A, $|N_G|\simeq\bigcup_{i\in I}U_i^V=V$ (the $U_i$ cover $S^1$, so the visited fields cover $V$), and $V$ is contractible: $\beta(N_G)=(1,0)$.
3. *Some straddler: a good cover with the same nerve.* Put $U_i''=U_i$ if $i$ straddles and $U_i''=U_i\setminus G$ otherwise ($i\in I$). Then:
   - each $U_i''$ is an open arc of length at most $\frac12$ (step 1);
   - they cover $S^1$: points of $V$ lie in some $U_i\setminus G\subseteq U_i''$, points of $G$ lie in a straddler's field;
   - $N(\{U_i''\})=N_G$. Since $U_i''\supseteq U_i^V$, every face of $N_G$ is a face of $N(\{U''\})$. Conversely let $x\in\bigcap_{i\in\sigma}U_i''$. If $x\in V$, then $x\in U_i''\cap V=U_i^V$ for every $i\in\sigma$, so $\sigma\in N_G$. If $x\in G$, every $i\in\sigma$ straddles (non-straddlers' $U_i''$ avoid $G$), so $U_\sigma$ is an open set containing the compact arc $G\ne S^1$, hence it contains points just beyond an end of $G$, which lie in $V$; so again $\sigma\in N_G$.
4. *Conclusion.* By Lemma L1 ([loop-recovery.md](loop-recovery.md) §3; reviewed) open arcs of length at most $\frac12$ form a good cover of their union, here $S^1$. The nerve theorem gives $|N_G|=|N(\{U''\})|\simeq S^1$, so $\beta(N_G)=(1,1)$. $\square$

**Where each hypothesis is used.** "At most $\frac12$" is used in step 1 (a non-straddler's visited field is connected only because $U_i$ is an arc; this needs only $L_i<1$) and in step 4 (L1). The control G5 shows it is needed: among random covers by arcs of length up to 0.95 with a straddler, most have no single loop (long arcs overlap in two pieces and fill the loop). "Cover the circle" is used in steps 2 and 3; without it a second gap is already present and Theorem G applies to each gap in turn (the nerve of arcs leaving two gaps has two pieces and no loop).

## 4. Corollaries

**Corollary G1 (small gaps change nothing).** Let $\delta=\min\{\text{length of }U_\sigma:\sigma\in N(\{U_i\}),\ \sigma\ne\emptyset\}$. If $g<\delta$ then $N_G=N(\{U_i\})$ (every face survives, not only the loop). *Proof.* By L1 each nonempty $U_\sigma$ is an open arc, of length $\ge\delta>g$, so it is not contained in the closed arc $G$ of length $g$; hence $U_\sigma\cap V\ne\emptyset$. $\square$

**Corollary G2 (wide gaps always break the ring).** If $g\ge\max_iL_i$, then $\beta(N_G)=(1,0)$. *Proof.* An open arc of length $L$ contains a closed arc of length $g$ only if $L>g$; so nothing straddles; Theorem G. $\square$

**Corollary G3 (equal, evenly spaced fields; random gap position).** If $U_i=(i/n,\,i/n+L)$ with $1/n<L\le\frac12$ and the gap $[c,c+g]$ has $c$ uniform on $S^1$, then $\Pr(\beta(N_G)=(1,1))=\min\bigl(1,\,n(L-g)^+\bigr)$. *Proof.* $[c,c+g]\subseteq(i/n,i/n+L)$ iff $c\in(i/n,\,i/n+L-g)$. These $n$ arcs of length $(L-g)^+$ start $1/n$ apart, so they are disjoint if $L-g\le1/n$ (total length $n(L-g)^+$) and cover the circle otherwise. Theorem G. $\square$

So with 20 cells whose fields are 90° wide, a gap of up to $90°-18°=72°$ never breaks the ring, and the chance falls linearly to 0 at 90°. With narrower or fewer fields the ring breaks sooner.

**Corollary G4 (from spikes, with noise and dropout).** Assume the setting of T1 ([loop-recovery.md](loop-recovery.md) §1) with $X=S^1$, fields as in Theorem G, occupancy whose visited region is $V=S^1\setminus G$, observation model M1 with dropout $\delta_i<1$ and false-positive rates $\varepsilon_i$, and the window (W) of Lemma W for $K=N_G$ at threshold $r$, with $m\ge3$. Then almost surely, for all large $T$, the estimated complex has $\beta_0,\beta_1$ equal to Theorem G's answer. *Proof.* Steps 1–3 and 5 of T1's proof do not use condition (G); with Lemma N ($\Delta=N(\{U_i^V\})=N_G$) they give $\hat\Delta_T=N_G^{\le m}$ a.s. for large $T$, and $H_k$ for $k\le m-2=1$ is that of $N_G$. Theorem G finishes. $\square$ (Note: when a cell straddles, its visited field has two pieces, so T1's condition (G) *fails* and T1 itself would predict the homology of $V$, a contractible arc. The code complex then has *more* topology than the region the head visited: the loop is made by the cells, not by the path of the head.)

## 5. What the three readings predict

| Model | Stimulus (what the head does) | Fields as the cells see it | Loop in the co-firing complex | Winding test (§6 of the results page) | Sleep (no head direction) |
|---|---|---|---|---|---|
| **Ring** (ring attractor) | turns freely | arcs covering the circle | yes (T1, L1) | same tuning after a net turn left or right | loop can persist (internal) |
| **Ring, head never enters a gap** | arc of directions | arcs, some straddling the gap | yes iff a field spans the gap (G) | — (head cannot wind) | loop can persist |
| **Neural arc** (e.g. head-on-body angle) | interval | intervals | never (A) | — | no loop |
| **Helix** (cumulative rotation) | turns freely | intervals of $\varphi$ | never (H) | tuning differs with net turns | no loop |

The first and the last two rows are distinguished by the loop count alone; the second row is the subtle one, and Theorem G says exactly when it looks like a ring.

## 6. Finite data, noise and dropout

- **Thin pieces next to the gap.** As the gap grows inside a straddling field, its two visited pieces shrink; the co-firing of that cell with its neighbours on each side then rests on few bins, so condition (ii) of T1 (overlaps not thin) fails first there and the loop is lost in finite data *before* the exact transition of Theorem G. In finite data a horseshoe reading can therefore be a thin-overlap artefact.
- **Bridging through time.** Binning (100 ms) and smoothing (100 ms Gaussian) mix activity from neighbouring moments. If the head sweeps quickly through the gap, a bin just outside it can contain activity of cells on both sides, which creates co-firing across the gap that no single moment had. On recorded data where a gap is imposed by deleting bins, bins within a margin of the gap in time must be deleted too (the results page uses 0.5 s); without the margin the loop survives gaps far wider than any field (results page §4). In a real animal that does turn through the gap this bridge is not an artefact: the network was driven continuously through those directions.
- **Which level is the "field"?** With graded tuning and each cell binarized relative to its own peak, a cell whose preferred direction lies *inside* a gap the head never enters fires weakly at both edges, and that is its peak over what is visited, so it is active there: it straddles the gap at a level far below 30% of its true peak. In simulations this keeps the loop for gaps about 1.3 times the 30%-level field width (check G7 and the results page §4). For this question the field is what the binarized code says, not a fixed fraction of the tuning peak.
- **Graded tuning.** Real tuning curves are graded and the binarized code fires somewhat beyond the measured arc ($\varepsilon_i>0$ near the arc). A cell whose measured arc stops short of the gap can still bridge it at a low threshold, so Theorem G's prediction from measured arcs is conservative at low $r$ (false bridges) and the window of T1 is typically closed on these data ([results/head-direction.md](../results/head-direction.md) §4). Agreement between the prediction and the data is therefore an empirical question, measured on the results page.
- **Dropout.** Independent bin-level dropout leaves every ratio unchanged (P3), so it does not move the transition; it lengthens the recording needed. Spike-level dropout thins the pieces next to the gap and acts like the first item.
- **Population barcodes.** For population vectors sampled from a circle with an angular gap, the Vietoris–Rips $H_1$ bar of a point cloud should be born only once the scale exceeds the chord across the gap, so a gap would show as a *late birth* rather than a missing bar, until the gap is too wide for any loop. This is a heuristic here (not proved, not computed: the package has no Rips implementation and installing one needs Joe's approval).

## 7. Worked example (four cells)

Measure angles in degrees. Fields $U_1=(0,120)$, $U_2=(90,210)$, $U_3=(180,300)$, $U_4=(270,390)=(270,30)$: each 120° (one third of the circle, below one half), neighbouring overlaps 30° wide, no three fields meet. The nerve is the 4-cycle $1\!-\!2\!-\!3\!-\!4\!-\!1$, a ring $(1,1)$; $\delta=30°$.

1. **Gap $[20,25]$** ($g=5°<\delta$). Corollary G1: nothing changes. Directly: $U_4\cap U_1=(0,30)$ loses $[20,25]$ but keeps $(0,20)\cup(25,30)$. Ring.
2. **Gap $[10,100]$** ($g=90°$, wider than every overlap). $U_1=(0,120)\supseteq[10,100]$: cell 1 straddles, so Theorem G says ring. Directly: cell 1's visited field is $(0,10)\cup(100,120)$; it still meets cell 4 in $(0,10)$ and cell 2 in $(100,120)$; the 4-cycle survives. Cell 1 is the single neuron that "knows" that 10° and 100° are joined through the directions the head never takes.
3. **Same width, another place.** Gap $[100,190]$ ($g=90°$): $U_2=(90,210)$ contains it, so cell 2 straddles: ring. Gap $[85,175]$ ($g=90°$): $U_2$ starts at 90 and $U_1$ ends at 120, so no field contains it. Visited fields $U_1\setminus G=(0,85)$, $U_2\setminus G=(175,210)$, $U_3=(180,300)$, $U_4=(270,30)$: edges $14$, $23$, $34$ survive and $12$ is lost ($(0,85)\cap(175,210)=\emptyset$). The nerve is the path $1\!-\!4\!-\!3\!-\!2$, a horseshoe $(1,0)$. The answer depends on whether one field is wide enough *at that place*, which Corollary G3 averages over places.
4. **Gap $[350,130]$** ($g=140°$, wider than every field). Corollary G2: horseshoe. Directly: $U_1\subseteq G$ (dropped), $U_2\setminus G=(130,210)$, $U_3$, $U_4\setminus G=(270,350)$: path $2\!-\!3\!-\!4$, $(1,0)$.
5. **Corollary G3 check.** These fields are not of the evenly spaced form with $L>1/n$ and $n=4$? They are: starts $0,90,180,270$ ($1/n=90°$) and $L=120°>90°$. A 90° gap at a random place leaves the loop with probability $\min(1,4(120-90)/360)=1/3$. In item 3, positions $c\in(90,120)$ for cell 2 (and likewise for each cell) give a ring: 4 windows of 30° out of 360°, one third.

## 8. Check map

| Check | What it compares | Control |
|---|---|---|
| G1 | Theorem G against exact nerves on 1,499 random covers (arcs ≤ ½, random gaps) | both outcomes occur (1,136 and 363) |
| G2 | Corollary G1: nerve unchanged for $g<0.9\delta$ (399 covers) | — |
| G3 | Corollary G2: no loop for $g\ge\max L$ (400 covers) | — |
| G4 | Proposition A on 400 families of intervals | — |
| G5 | — | arcs up to 0.95: Theorem G's "if" fails on most covers with a straddler |
| G6 | simulated cells (`simulate_gap`): ring and a 20° gap keep the loop; 180° gap, neural arc, helix lose it | — |
| G7 | simulated stimulus gaps wider than the 30%-level fields (κ = 4, 120°; κ = 8, 90°): the loop is kept (4 of 4) and is lost when the cells preferring directions inside the gap are removed (0 of 4): they are the straddlers | the removal is the control |

## References

- Nerve theorem for good open covers of paracompact spaces: cited exactly as in [loop-recovery.md](loop-recovery.md) (Borsuk 1948; Weil 1952; McCord 1967; Hatcher, *Algebraic Topology*, Cor. 4G.3; via the nLab page "nerve theorem"; primary sources not re-read). Only finite covers of the circle and of open intervals are used here.
- Lemma L1, Lemma N, Lemma W, Theorem T1: [loop-recovery.md](loop-recovery.md) (reviewed 4 December 2026, [review](../../research/reviews/2026-12-04-math-loop-recovery-review.md)).
