# What shape is the brain's map? Framing the embeddability and topology questions (Math track)

*Math track, 3 December 2026. A framing document, not a results note: it states questions, collects what is known, and proposes an order of work. No long proofs were attempted. The few short arguments below are marked "informal proof (here, not reviewed)" and should be checked before anything cites them. Status labels follow `research/EVIDENCE.md`: **cited (read)** means the statement was read in the source for this note; **cited (abstract)** means only the abstract or a summary page was read; **informal proof (project)** means a proof in one of this project's notes that no independent reviewer has checked; **computational**, **conjecture**, **open** as usual. The search log is at the end.*

---

## Five-minute summary

**The goal.** Joe wants to know what *shape* a population of neurons is describing: a line, a loop, a sheet, a torus, a sphere, or something with no physical counterpart (a taste map, a memory map). The project's raw material is the *neural code*: which sets of neurons fire together. Mathematics can turn that code into two kinds of statements:

1. **Dimension statements.** "These neurons' firing fields *can* be drawn as convex regions in d dimensions" (an *upper* bound) and "they *cannot* be drawn in fewer than d dimensions" (a *lower* bound).
2. **Shape (topology) statements.** "The space the fields cover has one loop" (head direction), "two loops and a hollow" (a torus, grid cells), "a hollow but no loop" (a sphere).

Each must survive **noise**: cells that stay silent inside their field (dropout) and cells that fire outside it (false positives).

**What is already known, in one paragraph each.**

- **Lower bounds are solid.** If the fields are convex, any "hole" in a sub-collection of fields forces extra dimensions: a ring of fields with nothing in the middle forces at least 2, a hollow shell forces at least 3 (the Helly and Leray bounds; cited, read). This project already estimates these "witnesses" from noisy spikes, proves the estimator converges (W8, informal proof), and finds 2 for open-field place cells and 1 for linear tracks (computational).
- **Upper bounds are weak in general.** There is **no universal dimension** that all codes fit in. A code on n neurons can need n − 1 dimensions (cited, read), and some codes cannot be drawn with convex fields in *any* dimension (cited, read). For codes with extra structure there are bounds: for example, closed convex fields always suffice in 2d + 1 dimensions when the code is "intersection complete" and at most d + 1 fields ever overlap, but *open* fields can need a number of dimensions that grows exponentially with the number of neurons (Jeffs; cited, abstract). Deciding whether a code is convex at all is computationally hard (cited, abstract).
- **Topology is the strongest tool.** The *nerve theorem* (cited, read) says that if every overlap of fields is a simple blob, the overlap pattern alone determines the shape of the covered space up to deformation: loops, hollows and all. Published work used this idea to find a ring in head-direction cells and a torus in grid cells, from point clouds of population activity rather than from codes (cited, abstract/summary).
- **Noise.** For persistent homology on point clouds there are confidence bands that separate real features from noise, under independent-sample assumptions (cited, read). For codes, this project has consistency results (W8) but no finite-sample band yet. One useful fact (informal proof here, Section 5.1): the co-firing ratios the project uses are *exactly unchanged* by independent dropout; false positives are the real enemy.

**Two things that change how claims must be worded.** (i) *Which dimension?* A ring is 1-dimensional as a space but needs 2 dimensions to be drawn with convex fields; a torus is 2-dimensional but needs at least 3. A headline like "mice smell in three dimensions" must say which one. We recommend headlines use the **intrinsic** dimension (the dimension of the space itself) and the math report both. (ii) *Finite sampling.* If the stimulus is sampled at finitely many points (four tastes, eight odours), **every** code can be drawn in 2 dimensions (informal proof here, Section 3.1). Dimension claims therefore need stimuli that vary continuously (movement, mixtures, concentrations) or trial-to-trial variability, never a handful of discrete stimuli alone.

**Candidate theorems (details in Sections 3 to 6).**

| # | Question, in plain words | Status today | Looks |
|---|---|---|---|
| T1 | From noisy spikes, do we recover the right loops and hollows (ring, torus, sphere) when fields are blobs on that space? | Follows from W8's E1–E2 plus the nerve theorem; needs writing out | Easy |
| T2 | Can we read the *intrinsic* dimension (1 for a ring, 2 for a torus) from the code, not just a Euclidean bound? | **Done 4 Dec 2026** ([intrinsic-dimension.md](intrinsic-dimension.md)): local dimension of vertex links = $d$ for a good cover of a $d$-manifold with an enclosed patch; never more than $d$ with a good cover alone; informal proof, awaiting review | Easy to moderate |
| T3 | How many cells (with how much noise) are needed before a ring or a torus can be seen? | Ring: 3 noise-free (known); torus: open | Moderate |
| T4 | A finite-sample confidence band for the barcode of the co-firing complex: which bars are real? | **Done 4 Dec 2026, unreviewed** ([barcode-band.md](barcode-band.md)): exact finite-sample box for independent bins, certified/possible loop counts at any thresholds; lap bootstrap (approximate) for laps. Certified bars are real in the population filtration, not necessarily in the stimulus space (four intervals: a certified false loop); inside T1's window the counts equal the true Betti numbers | Moderate (independent bins), hard (dependent bins) |
| T5 | When does the co-firing filtration show the true shape, and when does it invent holes? | We show here it can invent a long false loop on a line (Section 5.3) | Moderate to hard |
| T6 | "Cannot embed in d" from data with error control (finite-sample witnesses) | W8 in progress (consistency proved; finite-sample faces open) | Moderate |
| T7 | Can thresholding make planar fields look 3-dimensional? (W8's E5) | Open | Moderate |
| T8 | Useful upper bounds: "this code embeds in d dimensions if ..." in terms of quantities we can measure | Literature gives weak general bounds; data claims will come from fitted realizations | Hard as theorems; practical as software |
| T9 | Exact embedding dimension of a given code; identifiability of a map from finite stimuli | Hard in general (NP-hard, ∃ℝ-hard) | Hard |

**Recommended order.** T1 and the dropout fact first (days; they directly support the head-direction and grid-cell step of the tool). Then T2 (gives the tool a "dimension" output for ring and torus data). Then T4 together with W8 (error bars on barcodes), then T5 (protects headlines from false holes). T6 and T7 stay with W8. T8 is handled in software as "fit and check" rather than as theorems; T9 is long-term. **Decisions for Joe** are listed at the end of Section 7.

---

## 1. Vocabulary (plain words, then the precise definition)

Each term below gets an everyday description and then the definition used in the project's notes ([statistical-canonical-form.md](statistical-canonical-form.md), [embedding-dimension.md](embedding-dimension.md)).

- **Neurons and codewords.** We label neurons $1,\dots,n$. A *codeword* is the set of neurons active in one time bin (or trial). The *code* $\mathcal C$ is the set of codewords that occur. *Example:* $\{1,2\}$ means neurons 1 and 2 fired and nothing else did.
- **Receptive field.** The part of a stimulus space $X$ where a neuron fires. For a place cell, a stretch of track or a patch of arena; for a head-direction cell, an arc of angles. *Definition:* an open set $U_i\subseteq X$. The code of fields $U_1,\dots,U_n$ is $\mathrm{code}(\mathcal U,X)=\{\{i:x\in U_i\}:x\in X\}$.
- **Convex.** A region is convex if the straight segment between any two of its points stays inside it. Blobs and discs are convex; a ring-shaped or C-shaped region is not. A code is **(open) convex in dimension $d$** if it equals $\mathrm{code}(\mathcal U,X)$ for open convex $U_i\subseteq\mathbb R^d$ (and $X\subseteq\mathbb R^d$ open). Closed convex is the same with closed sets.
- **Embedding dimension.** The smallest $d$ that works. Written $\mathrm{odim}(\mathcal C)$ for open fields and $\mathrm{cdim}(\mathcal C)$ for closed ones ($\infty$ if none exists). "Embeds in $\mathbb R^d$" means "dimension $\le d$". *All the notions of dimension used in the project (23 of them, from the number of neurons to the variety of the neural ideal) are defined and compared in [dimension-notions.md](dimension-notions.md) (8 December 2026); "embedding dimension" always means this one.*
- **Simplicial complex and nerve.** Record which groups of neurons ever fire together: $\Delta(\mathcal C)=\{\sigma:\sigma\subseteq c\text{ for some }c\in\mathcal C\}$. Drawn as points (neurons), edges (pairs), filled triangles (triples) and so on. When the code comes from fields, $\Delta$ is the **nerve**: a set of neurons is a simplex exactly when their fields share a point.
- **Holes and homology.** $\tilde H_k(\Delta)$ counts $k$-dimensional holes: $k=0$ counts extra pieces, $k=1$ loops that are not filled in, $k=2$ hollow shells. The **Betti numbers** $\beta_k$ are these counts. A circle has $\beta_1=1$; a torus has $\beta_1=2,\beta_2=1$; a sphere has $\beta_1=0,\beta_2=1$.
- **Good cover.** Fields whose every nonempty overlap is a single "blob" with no holes (contractible). Convex fields in $\mathbb R^d$ always form a good cover. Arcs on a circle shorter than half the circle do too.
- **Leray number.** $L(\Delta)$ is the smallest $d$ such that no sub-collection of neurons $W$ has a hole of dimension $\ge d$ in its complex $\Delta[W]$. A **witness** is one sub-collection with a hole of dimension $d-1$; it proves $L\ge d$.
- **Intrinsic dimension** versus **embedding dimension.** Intrinsic: the dimension of the space $X$ itself (a circle is 1, a torus 2). Embedding: the dimension of the Euclidean space needed to draw the fields as convex sets. They differ (Section 4.3).
- **Persistent homology, barcode.** Build the complex step by step, adding the most strongly co-firing groups first. Each hole is "born" at some step and "dies" when it is filled. A **barcode** draws each hole as a bar from birth to death. Long bars are usually read as real; Section 5.3 shows that this can fail.
- **Noise model M1** ([statistical-canonical-form.md](statistical-canonical-form.md) §0). In each bin, a neuron inside its field fires with probability $1-\delta_i$ (dropout $\delta_i$) and outside it with probability $\varepsilon_i$ (false positives), independently across neurons given the stimulus.

**Worked example 1 (a ring of three head-direction cells).** Three cells with arcs $U_1=(0°,150°)$, $U_2=(120°,270°)$, $U_3=(240°,30°)$ on the circle of directions. Each pair overlaps (for example $U_1\cap U_2=(120°,150°)$) but no direction is in all three. The arcs cover the whole circle, so the code is $\{\{1\},\{2\},\{3\},\{1,2\},\{2,3\},\{1,3\}\}$ (for example $\{1\}$ alone on $(30°,120°)$), and the complex is a hollow triangle: three edges, no filled face. So $\beta_1=1$: one loop, the right answer for a circle (nerve theorem, Section 4.1). Can the same code come from *intervals on a line*? No: three intervals that pairwise overlap always share a common point (Helly's theorem in dimension 1), so $\{1,2,3\}$ would appear. The hollow triangle is a witness that the embedding dimension is at least 2, although the space (a circle) has intrinsic dimension 1. Three convex sets in the plane, such as three thickened sides of a triangle, do realise it, so $\mathrm{odim}=2$.

---

## 2. Where the project stands

| Topic | What we have | Where | Tier |
|---|---|---|---|
| Lower bounds from convexity (Helly, Leray, witnesses) | Used throughout | [embedding-dimension.md](embedding-dimension.md) §1 | cited (read) |
| Estimating the complex from noisy spikes; consistency; conditions for recovering the true complex | Theorems E1, E2 | [embedding-dimension.md](embedding-dimension.md) §3 | informal proof (project) |
| Thresholding can create a false witness (a 4-cycle from intervals) | Proposition E4 | same, §4 | informal proof (project, explicit example) |
| Open field 2, linear track 1 (place cells) | Data | [results/embedding-dimension.md](../results/embedding-dimension.md) | computational |
| Exact 1-D (interval) and circular tests | `neurocodes.interval` | [interval-codes.md](interval-codes.md) | cited (read) + computational |
| Stability of threshold persistence (sup-norm) | Theorems 1, 2 | [persistent-canonical-form.md](persistent-canonical-form.md) §2 | informal proof (project) / cited |
| Taste as a map; dimension witnesses from noise correlations | S1–S7 | [perceptual-space.md](perceptual-space.md) | informal proof (project) / cited |
| Track picture: co-firing nerve, barcode, manifold, dropout-robust lift | VIZ | [results/track-topology.md](../results/track-topology.md) | computational |
| Certified *non*-convexity (local obstructions) | W4 | [margin-certificates.md](margin-certificates.md) | informal proof (project) |

The weak spots for Joe's goals: (a) everything is lower bounds; (b) finite-sample error control for faces (W8 §8); (c) no theory yet for spaces with loops (ring, torus), only for convex fields in $\mathbb R^d$; (d) barcodes have a shuffle null but no theorem saying which bars are real.

---

## 3. Upper bounds: "the code embeds in $\mathbb R^d$ when ..."

### 3.1 A warning first: finitely many stimuli say nothing about dimension

**Observation U0 (informal proof, here, not reviewed; extends W10's S1).** Suppose the code is only required to be correct at finitely many sampled stimuli (four tastes, a set of odours, the time bins of a discretised track) — Rosen and Zhang call this *sensor-sparse* realisability. Then *every* code is realisable by open convex sets in $\mathbb R^2$.

*Proof.* List the codewords $c_1,\dots,c_m$ and put a point $p_k$ for each on a circle in the plane. For neuron $i$ let $U_i$ be a thin open neighbourhood of the convex hull of $\{p_k:i\in c_k\}$. A point on a circle is never in the convex hull of other points on the circle, so for thin enough neighbourhoods $p_k\in U_i$ exactly when $i\in c_k$. ∎

So "the brain's taste space is $d$-dimensional" cannot follow from responses to a fixed list of stimuli alone. Dimension claims need one of: a continuously varied stimulus where every region the fields create is visited (*sensor-dense*: a moving animal; a series of mixtures or concentrations, [perceptual-space.md](perceptual-space.md) §4), or trial-to-trial variability that samples a neighbourhood of each stimulus ([perceptual-space.md](perceptual-space.md) §5). In dimension 1 the sensor-sparse question is still informative (it is the consecutive-ones property; Rosen and Zhang, Prop. 2.1, cited (read)); from dimension 2 on it is empty.

**Worked example 2 (why sampling matters).** Take four neurons and every codeword except $\{1,2,3,4\}$. In the dense sense this code needs $\mathbb R^3$: its complex is the hollow boundary of a tetrahedron, a 2-sphere, which is a witness for dimension $\ge 3$ (Leray), and four half-spaces cutting out a tetrahedron realise it in $\mathbb R^3$. Sampled at its 15 codewords only, U0 draws it in the plane with 15 points on a circle. Both are correct; they answer different questions.

### 3.2 Is there a universal dimension?

Joe asked whether all such models might have to embed in some fixed dimension. The literature answers this, and the answer is no, but there are structured bounds.

| Statement | Source | Tier |
|---|---|---|
| The code of all subsets of $[n]$ except $[n]$ itself needs dimension $\ge n-1$ (its complex is an $(n-2)$-sphere, a Helly/Leray witness), and $n$ half-spaces around a simplex realise it in $\mathbb R^{n-1}$. So no fixed dimension works for all $n$. | Helly; Leray bound, [embedding-dimension.md](embedding-dimension.md) §1 | cited (read) |
| Some codes have no convex realisation in any dimension. Local obstructions characterise the simplest reason (Curto et al. 2017). A 5-neuron code with no local obstruction is still not convex (Lienkaemper, Shiu, Woodstock, Theorem 3.1); for codes on at most 4 neurons, convex, good-cover, no-local-obstruction and max-intersection-complete are equivalent (their Prop. 2.12). | Curto et al. 2017 (abstract); Lienkaemper et al. 2017 | cited (abstract); cited (read) |
| **Max-intersection-complete** codes (closed under intersecting maximal codewords) with $k$ maximal codewords are open and closed convex with $\mathrm{odim},\mathrm{cdim}\le\max\{2,k-1\}$. | Cruz, Giusti, Itskov, Kronholm 2019, Theorem 1.2 | cited (read) |
| Adding codewords below the same maximal codewords keeps open convexity and raises $\mathrm{odim}$ by at most 1. | Cruz et al., Theorem 1.3 | cited (read) |
| For **intersection-complete** codes on $n\ge2$ neurons: $\mathrm{cdim}\le\mathrm{odim}$ and $\mathrm{cdim}\le\min\{2d+1,n-1\}$, with $d$ the dimension of the complex (at most $d+1$ fields share a point). But for each $n\ge3$ there is one with $\mathrm{odim}=\binom{n-1}{\lfloor (n-1)/2\rfloor}$, exponential in $n$. | Jeffs, Selecta Math. 2022 | cited (abstract) |
| Every simplicial complex of dimension $k$ is the nerve of convex sets in $\mathbb R^{2k+1}$, and $2k+1$ cannot be lowered (Wegner 1967; Perel'man 1985). | Tancer survey, Theorem 3.1 | cited (read) |
| Open, closed and "non-degenerate" embedding dimensions can be chosen almost independently: every triple $(a,b,c)$ with $2\le\min\{a,b\}$, $\max\{a,b\}\le c\le\infty$ occurs. | Jeffs, DCG 2023 | cited (abstract) |
| Codes with up to 3 maximal codewords are convex iff they have no local obstruction (Johnston, Shiu, Spinner); with 4, convexity is characterised for 15 of 20 nerve types. | Ahmed et al. 2025 (introduction and Table 1) | cited (read) |
| Every binary code can be realised by convex sets that are neither required to be open nor closed. | Franke and Muthiah 2018 (title; the abstract did not load) | cited (title only) |
| Deciding convexity is NP-hard and ∃ℝ-hard; planar convexity is decidable. | Kunin, Lienkaemper, Rosen 2023; Bukh and Jeffs (as summarised in [theory/research-update-2026-12.md](research-update-2026-12.md)) | cited (abstract) |

**What this means for us.** Upper bounds that hold for *all* codes do not exist, and the structured ones are large: in CA1 dozens of fields overlap at a point, so $2d+1$ or $k-1$ is far above 2. A sharp general theorem of the form "the brain's code embeds in $\mathbb R^3$" is therefore not available from combinatorics alone. Two realistic routes:

1. **Fit and check (software, statistics).** Fit fields of a simple shape (balls, ellipses, intervals, arcs) in $\mathbb R^d$ for $d=1,2,3,\dots$ and test whether the fitted code explains the data as well as a free model. An upper bound is then a *goodness-of-fit* statement ("consistent with $d=2$"), and the lower bound is a witness. Reporting $[\text{lower},\text{upper}]$ with uncertainty is exactly the tool output Joe described.
2. **Structured theorems for the codes we expect.** For example, codes of convex fields that are all roughly the same size and spread evenly (as place fields or grid fields are). Such bounds would use measurable quantities: the largest number of overlapping fields, the number of maximal codewords, field-size ratios. *Status: open; no source found that states one for neural codes (bounded search, not a novelty claim).*

**T8 (candidate).** *Precise question:* given $\varepsilon>0$ and fields that are balls in $\mathbb R^d$ with radii in $[r,\,Kr]$, is every code that is realisable by such balls in *some* dimension also realisable in dimension $f(d,K)$? Equivalently: do "balls of comparable size" force a dimension bound that the combinatorics can certify? *Tractability:* hard as a theorem (related to sphericity of graphs, which is NP-hard to decide); the software route above is the practical one.

---

## 4. Lower bounds and shape: "the code cannot embed in $\mathbb R^d$ when ..." and "it has a loop"

### 4.1 What is known

- **Nerve theorem (cited, read: Borsuk 1948, Björner 2003 via [embedding-dimension.md](embedding-dimension.md) §1).** If the fields form a good cover of their union $R$, then the nerve $\Delta$ is homotopy equivalent to $R$: same pieces, loops, hollows. This holds in *any* space, not only $\mathbb R^d$: arcs on a circle, blobs on a torus, caps on a sphere.
- **Helly and Leray bounds (cited, read).** For convex open fields in $\mathbb R^d$, every induced subcomplex has no holes in dimension $\ge d$, so a hole of dimension $d-1$ in some $\Delta[W]$ proves the dimension is $\ge d$ ([embedding-dimension.md](embedding-dimension.md) §1). Curto and Vera define the *Leray dimension* $d_L(\mathcal C)$ (in this project called the *Leray number*, [dimension-notions.md](dimension-notions.md) DN14) as one more than the largest $k$ with $\tilde H_k(\Delta[W])\ne0$ for some $W$ (the same number as our $L(\Delta)$), note $d(\mathcal C)\ge d_L(\mathcal C)$, and show it is computable from Betti numbers of the Stanley–Reisner ideal by Hochster's formula, and it can exceed both the Helly bound and the bound from the homology of the whole complex by any amount (their Theorem 1.1; cited (read)). This is the bridge between the *algebra* (ideals, free resolutions) and the *dimension* question.
- **The chain d-representable ⊂ d-collapsible ⊂ d-Leray (Wegner 1975), with both inclusions strict** (Tancer survey, §§2–3; cited, read). So a $d$-Leray complex need not be the nerve of convex sets in $\mathbb R^d$: Leray gives lower bounds only. Recognising $d$-representability is NP-hard for $d\ge2$; the Leray number is computable in polynomial time (Tancer, §4).
- **Beyond Leray: sunflowers.** Lienkaemper et al. use a geometric lemma (their Lemma 3.2): if three convex open sets meet, and every pairwise intersection equals the triple intersection, then any line meeting all three meets the common part. Jeffs turns "sunflowers" of convex sets into dimension lower bounds that the complex cannot see (Selecta 2022, via Tverberg's theorem). *Cited (read) for the lemma; cited (abstract) for the bounds.* Whether sunflower patterns occur in neural data is unknown.
- **This project.** Witnesses estimated from noisy spikes with held-out confirmation (W8); dimension witnesses from noise-correlation signs for discrete stimuli ([perceptual-space.md](perceptual-space.md) S4); a one-dimensional Helly test that needs only noise-rate bounds ([interval-codes.md](interval-codes.md) L11).
- **Published topology of real circuits** (all from point clouds of population vectors, not from codes): a ring in head-direction cells (Chaudhuri et al., Nat. Neurosci. 2019; cited (abstract): the bioRxiv page did not load); a torus in grid cells, Betti numbers $(1,2,1)$, using persistent cohomology on 6 principal components with 1,000 shuffles, 66–189 grid cells per module, data deposited on figshare (Gardner et al., Nature 2022; cited (read, partly; the data location is from a summary of the unread part and must be checked)); loops in place-cell co-firing (Dabaghian et al. 2012) and geometric versus random structure in correlations (Giusti et al. 2015) (cited, title and abstract).

### 4.2 Candidate theorems for shapes other than flat space

**T1 (noisy recovery of loops and hollows).** *Question:* fields $U_1,\dots,U_n$ form a good cover of a region $R$ of some space $X$ (circle, torus, sphere, or unknown), observed through noise model M1. Does the estimated complex of W8 have the homology of $R$, with probability tending to 1?

*Why it should be easy.* W8's Theorem E2 bounds the facet ratio $\nu_\sigma$ using only the noise model and the occupancy measure; it never uses convexity or $\mathbb R^d$. Theorem E1 (consistency for $\Delta_r$) does not either. So under E2's conditions (i) rare false positives and (ii) overlaps not small compared with their facets, $\Delta_r^{\le m}=\Delta^{\le m}$, the estimate converges to it, and the nerve theorem gives $H_k(\hat\Delta)\cong H_k(R)$ for $k\le m-2$ (homology in degree $k$ depends only on simplices of size $\le k+2$). For a torus, $m=4$ suffices to see $\beta_2$. *Status:* corollary of informal proofs (project) plus a cited theorem; to be written out with explicit conditions (good cover of the *visited* region; occupancy with positive density; arcs shorter than a half circle; blobs small relative to the torus). *Example:* worked example 1 with noise.

**T2 (intrinsic dimension from links).** *Question:* can the code tell a ring (intrinsic dimension 1) from an annulus (dimension 2)? They have the same homology, so the whole-complex barcode cannot. *Proposed tool: local Leray numbers.* For a face $\sigma$, the **link** $\mathrm{lk}(\sigma)$ is the complex of neurons whose fields meet $U_\sigma$, restricted to $U_\sigma$.

*Update 4 December 2026:* proved under weaker hypotheses (a good cover of a $d$-manifold), with a matching lower bound and a noisy version, in [intrinsic-dimension.md](intrinsic-dimension.md) (Theorem T2). *Claim (informal proof sketch, here, not reviewed).* If the fields are geodesically convex sets inside strongly convex balls of a Riemannian $d$-manifold $X$, then for every nonempty face $\sigma$, $\mathrm{lk}(\sigma)$ is $d$-Leray. *Sketch:* the sets $V_i=U_i\cap U_\sigma$ ($i\notin\sigma$) have nerve $\mathrm{lk}(\sigma)$ and form a good cover (intersections of geodesically convex sets in a strongly convex ball are geodesically convex, hence contractible); by the nerve theorem each $\mathrm{lk}(\sigma)[W]$ is homotopy equivalent to an open subset of the small ball $U_\sigma$, which is a non-compact $d$-manifold and so has no homology in degree $\ge d$. ∎ (sketch)

So the *global* complex carries the shape (a torus has $\beta_2=1$, which forces Euclidean dimension $\ge3$), while the *links* carry the intrinsic dimension (a torus map is locally 2-dimensional). A witness in a link (a chordless cycle among the cells around one face) shows intrinsic dimension $\ge2$ near that face, which a ring cannot produce. *Tractability:* the statement is elementary; the work is the noisy version (links involve fewer bins, so the face test is harder; ties to W8's bottleneck). *Literature:* not found in the bounded search; may well be known in the $d$-representability literature on manifolds.

**T3 (how many cells to see a shape).** Noise-free: a ring needs 3 arcs (worked example 1). A torus needs enough blobs that the nerve has $\beta_1=2,\beta_2=1$; the smallest triangulated torus has 7 vertices (Möbius–Császár; classical, not re-read here), so we *conjecture* 7 blobs are needed and suffice in the good-cover setting. With noise the number is set by the face test: how many bins are needed to certify each face and non-face (W8 §8). Gardner et al. used 66–189 cells per module with point-cloud methods. *Use:* planning which DANDI sessions are big enough before downloading them. *Tractability:* moderate (the noise-free part is combinatorics; the noisy part is a sample-size calculation like [margin-certificates.md](margin-certificates.md) G).

**T6 (finite-sample "cannot embed" with error control).** W8's open item: witnesses need certified faces, and finite-sample face tests (KL bounds) are too weak on 12–24 min of data. Leave with W8; the framing adds only that the same test powers T2 and T4.

**T7 (can thresholding fake a dimension?).** W8's E5: can $\Delta_r$ of convex sets in the plane have Leray number 3? E4 shows a line can be pushed to 2. Leave with W8.

### 4.3 Which dimension does a headline mean?

| Space | Intrinsic dimension | Smallest Euclidean dimension for convex fields with this nerve | Why |
|---|---|---|---|
| Linear track | 1 | 1 | intervals |
| Circle (head direction) | 1 | 2 | hollow triangle forbids $\mathbb R^1$ (Helly); planar sets realise it (worked example 1) |
| Open arena | 2 | 2 | discs |
| Torus (grid module) | 2 | $\ge3$ | $\beta_2=1$ of the whole nerve is a Leray witness; whether 3 always suffices is *open* here |
| Sphere (W10's hollow taste map) | 2 | $\ge3$ | same |

The intrinsic dimension is the one with a meaning outside the model ("how many numbers does the brain need to locate a taste"); the Euclidean dimension is an artefact of insisting on flat convex fields. For "mice smell in three dimensions" we recommend: intrinsic dimension 3 established by a link witness of dimension 3 (T2), plus a fitted 3-dimensional model that explains the data (Section 3.2), plus no witness of 4.

---

## 5. Persistent homology under noise

### 5.1 Dropout does not move the co-firing ratios

**Proposition P3 (informal proof, here, not reviewed; the pairwise case is in the docstring of `neurocodes.topology` and tested there).** Suppose observed activity is $X_i=Y_iZ_i$, where $Y$ is the noise-free activity and the keep variables $Z_i$ are independent of $Y$ and of each other with $\Pr(Z_i=1)=1-\delta_i$ (per bin, or constant over a lap). Then the pairwise lift $\Pr(X_iX_j)/\Pr(X_i)\Pr(X_j)$ and W8's facet ratio $\nu_\sigma$ (for every $\sigma$) are the same for $X$ as for $Y$.

*Proof.* Write $q_\sigma=\Pr(Y_i=1\ \forall i\in\sigma)$ and $\tilde q_\sigma$ for $X$. Independence gives $\tilde q_\sigma=q_\sigma\prod_{i\in\sigma}(1-\delta_i)$, in particular $\tilde p_i=(1-\delta_i)p_i$. Then $\tilde e_\sigma=\frac1{|\sigma|}\sum_{i\in\sigma}\tilde p_i\,\tilde q_{\sigma\setminus i}=\prod_{i\in\sigma}(1-\delta_i)\,e_\sigma$, so $\tilde\nu_\sigma=\tilde q_\sigma/\tilde e_\sigma=\nu_\sigma$. The lift is the case $|\sigma|=2$ with the product baseline. ∎

*Plain reading:* a cell that skips 70% of its passes makes the co-firing counts smaller, but the *ratios* the project uses to decide faces are unchanged in expectation; dropout only costs sample size. False positives are different: they enter W8's E2(a) as $|\sigma|\max\varepsilon_i/p_i$ and can create faces. Dropout that is *shared* across cells (a whole lap silent) does change the ratios; the VIZ module removes it by using only laps on which both cells fired.

**Worked example 3.** Two cells with $p_1=p_2=0.1$ and $q_{12}=0.05$ (their fields overlap on half of each): lift $=0.05/0.01=5$. Add dropout $\delta_1=0.6$, $\delta_2=0.2$: observed $\tilde p_1=0.04$, $\tilde p_2=0.08$, $\tilde q_{12}=0.05\cdot0.4\cdot0.8=0.016$, lift $=0.016/0.0032=5$. The Jaccard index $q_{12}/(p_1+p_2-q_{12})$ drops from $0.333$ to $0.016/0.104=0.154$.

### 5.2 What stability theorems give

- **Stability (cited, read: Cohen-Steiner, Edelsbrunner, Harer 2007, as applied in [persistent-canonical-form.md](persistent-canonical-form.md) Theorem 2).** For filtrations of a fixed complex by a function on simplices, the bottleneck distance between two barcodes is at most the sup-norm difference of the functions. So if every estimated co-firing score is within $\eta$ of its true value, every bar moves by at most $\eta$, and bars longer than $2\eta$ cannot be created or destroyed by the error.
- **Point clouds (cited, read: Fasy et al. 2014).** For i.i.d. samples from a distribution on a compact manifold with positive reach, a confidence set for the Hausdorff distance gives a band around the diagonal of the persistence diagram; points inside the band "are consistent with being noise". Methods include subsampling, concentration bounds and kernel density bands. Distance-based bands are fragile to outliers; density-based ones are more stable (from the paper's experiments). Our bins are not i.i.d. (episodes, smoothing), so the bands do not apply as stated.
- **Approximate nerve theorem (cited, read: Govc and Skraba 2018, Result 1.3).** If every nonempty intersection of the cover is only *approximately* hole-free ($\varepsilon$-acyclic in persistence), then the persistence diagrams of the union and of the nerve are within bottleneck distance $2(Q+1)\varepsilon$, with $Q$ the smaller of the dimensions of the space and the nerve. This is the right tool for fields that are not perfect blobs (place cells with a small second field, smoothing).

**T4 (candidate: a confidence band for the co-firing barcode; worked out in [barcode-band.md](barcode-band.md)).** *Question:* for the filtration of the co-activity complex by $\hat\nu_\sigma$ (or the lift), find $\eta_T$ with $\Pr(\max_\sigma|\hat\nu_\sigma-\nu_\sigma|\le\eta_T)\ge1-\alpha$; then every bar longer than $2\eta_T$ is real (by stability). *Independent bins:* a union bound over the sets up to size $m$ with Bernstein or KL bounds on ratios; elementary but the bound will be loose for sets with small expected counts, the same bottleneck as W8's face test. *Dependent bins:* block versions (W4's Lemma B for $(b-1)$-dependent bins; W1's thinning) or a block bootstrap (asymptotic). *Tractability:* moderate; hard for sharp finite-sample constants. *Payoff:* "this loop is real at 95%" on the tool's barcode figures.

### 5.3 Long bars can be false

The usual reading "long bar = real feature" fails for the ratio filtration that spike-only analyses use.

**Proposition P4 (informal proof, here, by exact computation on W8's Proposition E4 example).** Four intervals on $[0,1]$, uniform occupancy, no noise: $U_0=(0.582,0.608)$, $U_1=(0.022,0.654)$, $U_2=(0.614,0.673)$, $U_3=(0.555,0.882)$. Their facet ratios are $\nu_{01}=1.582$, $\nu_{03}=3.058$, $\nu_{12}=1.073$, $\nu_{23}=3.058$, $\nu_{13}=0.479$, $\nu_{013}=2.836$, $\nu_{123}=2.135$, and the sets $\{0,2\}$, $\{0,1,2\}$, $\{0,2,3\}$ never co-occur. Add simplices in decreasing order of $\nu$ (a set enters at $r$ when it and all its subsets have $\nu>r$). The 4-cycle $0\!-\!1\!-\!2\!-\!3\!-\!0$ is complete at $r=1.073$ and is filled only at $r=0.479$, when edge $\{1,3\}$ and both triangles enter. So the $H_1$ barcode has a bar $[0.479,1.073)$, a long loop, although the fields are intervals on a line and the true nerve has no loop. ∎ (exact arithmetic; numbers from a direct computation of the four lengths)

*Mechanism:* the ratio divides by the fields' sizes, so two large fields with a modest overlap get a *low* score and enter late, while small fields next to their overlap enter early and close a loop. *Contrast:* W3's field-threshold filtration (thresholding each cell's tuning curve) does not have this problem when tuning curves are quasi-concave, because every threshold level is a convex code ([statistical-canonical-form.md](statistical-canonical-form.md), Theorem 8(a)), so every complex in that filtration is a nerve of convex sets and has the right homotopy type. That filtration needs rate maps (position), which is exactly what we lack for taste or memory.

**T5 (candidate: when does a spike-only filtration show the true shape?).** *Question:* find conditions on the fields (comparable sizes, overlaps not small relative to the fields) under which every complex in the $\nu$-filtration above some level $r_0$ is a good-cover nerve, so every bar above $r_0$ is real topology; or design a spike-only score whose filtration is guaranteed to be nested nerves. *Tractability:* moderate to hard. *Payoff:* protection against false holes in exactly the senses (taste, smell, memory) where no position is available.

---

## 6. Worked example 4: a grid-cell torus, end to end (illustration, not a result)

A grid-cell module's cells each fire at one phase of a 2-dimensional periodic pattern, so on the torus of phases each cell has *one* blob, even though in the arena it has many fields. Take 9 cells whose blobs are discs of radius 0.24 centred on a $3\times3$ lattice of the unit flat torus (spacing 1/3; radius above $\sqrt2/6\approx0.236$ so the discs cover the torus, and below $1/4$ so each disc and each overlap is geodesically convex).

1. *Shape (T1).* The blobs form a good cover of the whole torus, so the nerve has Betti numbers $(1,2,1)$: one piece, two independent loops, one hollow. *Computational:* the codewords of a $200\times200$ grid of points on the torus give a complex with at most 4 cells per face and GF(2) Betti numbers $(1,2,1)$. With radius 0.2 the discs leave gaps and the same computation gives $(1,10,0)$: holes in the *coverage* show up as false loops, which is why T1 is about the visited region. With noise, under E2's conditions the estimate converges to the nerve.
2. *Euclidean dimension.* $\beta_2=1$ of the whole complex is a Leray witness: these fields cannot be convex in the plane, nor can any 2-dimensional convex picture of them exist. So the multi-field appearance of grid cells in the arena is forced, not accidental.
3. *Intrinsic dimension (T2).* The link of any one cell is the ring of cells whose blobs surround it; a chordless cycle in that link is a witness of local dimension 2. T2 predicts that no link has a hollow (dimension at most 2 locally); this has not been computed for the example.
4. *Barcode (Section 5).* Filtering by co-firing ratio should show one long $H_0$ bar, two $H_1$ bars and one $H_2$ bar; T4 would say which of them are certified, and T5 would say whether the filtration can also create false bars here (equal-size discs on a lattice are the favourable case).

The Betti numbers in step 1 come from a one-off computation in the thread that wrote this note (exact on the 200 × 200 sample, GF(2) coefficients); they should be added to a check script before anything cites them.

*Update (4 December 2026, [loop-recovery.md](loop-recovery.md) §6).* The Betti numbers $(1,2,1)$ and $(1,10,0)$ of step 1 are now checked exactly (`loop_recovery_checks.py`, K2). The sentence "with noise, under E2's conditions the estimate converges to the nerve" is true but the conditions fail for this example at the usual threshold: the diagonal overlaps are slivers (ratio 0.016), so at $r=0.3$ the population complex is the $3\times3$ grid graph with Betti $(1,10,0)$ for every dropout level, and with false positives of 0.3% per bin no threshold recovers the torus. A $4\times4$ lattice of discs of radius 0.22 is recovered.

---

## 7. Tractability and recommended order

| Order | Item | Why now | Size | Feeds |
|---|---|---|---|---|
| 1 | **T1** noisy loops and hollows (ring, torus, sphere) and **P3** dropout invariance written out with conditions; check script on simulated ring and torus codes | Short; needed before the head-direction and grid-cell data step | 1 thread, days | Tool (shape report), Software track |
| 2 | **T2** local Leray / intrinsic dimension, noise-free statement and a simulation check; literature check on representability in manifolds | Gives the tool a dimension output that distinguishes ring from annulus | 1 thread | Tool, headlines |
| 3 | **T3** cell counts for ring/torus, noise-free part | Decides which DANDI sessions are worth downloading | small | Data track |
| 4 | **T4** confidence band for barcodes, independent bins first | Error bars on the tool's barcode figures | 1–2 threads; with W8 | Tool, W8 |
| 5 | **T5** false holes in spike-only filtrations | Protects taste/smell/memory claims | open-ended | W10, headlines |
| 6 | **T6, T7** | Already W8's | — | W8 |
| 7 | **T8** upper bounds: software "fit and check" now; theorems later | Weak as theorems | software | Tool |
| 8 | **T9** exact dimension, identifiability from finite stimuli ([perceptual-space.md](perceptual-space.md) §9) | Hard | long-term | — |

Each proof task should go to a fresh thread with its success and failure criteria written first (`research/archive/2026-12-03-assignments.md`), and each proof gets an independent review in another thread before the article cites it.

**Decisions for Joe.**

1. **Dimension in headlines.** Use intrinsic dimension (T2) for headline claims and report the Euclidean convex dimension as supporting math? (Recommended.)
2. **Order.** Start with T1 + P3, then T2? (Recommended, because it unblocks the head-direction/grid-cell step.)
3. **Upper bounds.** Accept that "embeds in $d$" claims about data will be goodness-of-fit statements for fitted field models, with theorems reserved for lower bounds and topology? (Recommended; Section 3.2 explains why general upper-bound theorems are weak.)

---

## 8. Search log

```
Date: 2026-12-03
Tools: OpenAlex resolve_references (25 references, 24 matched), OpenAlex search_works
       ("open and closed convex codes"; "embedding dimension" neural codes convex;
       circle/torus convex codes), web search (4 queries, names of published work only),
       three page-reading sub-agents on public arXiv/ar5iv/journal pages.
Read (statements quoted or checked in the source):
  Cruz–Giusti–Itskov–Kronholm 2019, Defs 1.1, Thms 1.2–1.3 (ar5iv; Section 2.3 not reached)
  Lienkaemper–Shiu–Woodstock 2017, Ex. 2.13, Thm 3.1, Lemma 3.2, Prop. 2.12 (ar5iv; partly)
  Tancer survey (arXiv 1102.0417), Thm 3.1, Sections 2–4
  Rosen–Zhang (arXiv 1702.06907), Props 1.5, 1.9, 2.1, Thm 1.6, Sec. 3.2
  Curto–Vera (arXiv 1612.07797), eqs (3)–(4), Thm 1.1, Remark 2.4
  Ahmed et al. 2025 (arXiv 2510.20323), introduction and Table 1
  Govc–Skraba (arXiv 1608.06956), Thm 1.2, Result 1.3 (first half read)
  Fasy et al. 2014 (arXiv 1303.7117), setup, Thm 2, methods I–IV (first half read)
  Gardner et al. 2022 (Nature PDF), results on topology and methods (first ~40% read)
Abstract only: Curto et al. 2017 (SIAGA); Jeffs 2022 (Selecta); Jeffs 2023 (DCG);
  Kunin–Lienkaemper–Rosen 2023 (via theory/research-update-2026-12.md)
Title only: Franke–Muthiah 2018; Dabaghian et al. 2012; Giusti et al. 2015;
  Rybakken–Baas–Dunn 2019; Chaudhuri et al. 2019 (abstract page did not load).
Blocked: export.arxiv.org and arxiv.org from the container (proxy 403); the sub-agents
  read arXiv pages through their own fetcher. Franke–Muthiah DOI landed on an Elsevier
  redirect stub. Chaudhuri et al. bioRxiv DOI returned an error.
Not found in this bounded search (not a novelty claim): a noisy-data consistency result for
  homology of codes on circles or tori; local Leray numbers as intrinsic dimension; a
  finite-sample confidence band for co-firing barcodes; bounds for codes of comparable-size balls.
Stopped: yes. This is a framing search, not a review.
```

## References

- Björner, A. (2003). Nerves, fibers and homotopy groups. *J. Combin. Theory Ser. A* 102. (Via [embedding-dimension.md](embedding-dimension.md).)
- Chaudhuri, R., Gerçek, B., Pandey, B., Peyrache, A., Fiete, I. (2019). The intrinsic attractor manifold and population dynamics of a canonical cognitive circuit across waking and sleep. *Nat. Neurosci.* 22, 1512–1520. doi:10.1038/s41593-019-0460-x
- Cohen-Steiner, D., Edelsbrunner, H., Harer, J. (2007). Stability of persistence diagrams. *Discrete Comput. Geom.* 37. doi:10.1007/s00454-006-1276-5
- Cruz, J., Giusti, C., Itskov, V., Kronholm, B. (2019). On open and closed convex codes. *Discrete Comput. Geom.* 61, 247–270. doi:10.1007/s00454-018-00050-1
- Curto, C., Gross, E., Jeffries, J., Morrison, K., Omar, M., Rosen, Z., Shiu, A., Youngs, N. (2017). What makes a neural code convex? *SIAM J. Appl. Algebra Geom.* 1, 222–238. doi:10.1137/16M1073170
- Curto, C., Itskov, V. (2008). Cell groups reveal structure of stimulus space. *PLoS Comput. Biol.* doi:10.1371/journal.pcbi.1000205
- Curto, C., Vera, R. (2016). The Leray dimension of a convex code. arXiv:1612.07797
- Dabaghian, Y., Mémoli, F., Frank, L., Carlsson, G. (2012). A topological paradigm for hippocampal spatial map formation using persistent homology. *PLoS Comput. Biol.* doi:10.1371/journal.pcbi.1002581
- Fasy, B. T., Lecci, F., Rinaldo, A., Wasserman, L., Balakrishnan, S., Singh, A. (2014). Confidence sets for persistence diagrams. *Ann. Statist.* 42. doi:10.1214/14-AOS1252
- Franke, M., Muthiah, S. (2018). Every binary code can be realized by convex sets. *Adv. Appl. Math.* 99, 83–93. doi:10.1016/j.aam.2018.04.004
- Gardner, R. J., Hermansen, E., Pachitariu, M., Burak, Y., Baas, N. A., et al. (2022). Toroidal topology of population activity in grid cells. *Nature*. doi:10.1038/s41586-021-04268-7
- Giusti, C., Pastalkova, E., Curto, C., Itskov, V. (2015). Clique topology reveals intrinsic geometric structure in neural correlations. *PNAS*. doi:10.1073/pnas.1506407112
- Govc, D., Skraba, P. (2018). An approximate nerve theorem. *Found. Comput. Math.* doi:10.1007/s10208-017-9368-6
- Jeffs, R. A. (2022). Embedding dimension phenomena in intersection complete codes. *Selecta Math.* 28, 18. doi:10.1007/s00029-021-00742-2
- Jeffs, R. A. (2023). Open, closed, and non-degenerate embedding dimensions of neural codes. *Discrete Comput. Geom.* 71, 764–786. doi:10.1007/s00454-023-00512-1
- Johnston, K., Shiu, A., Spinner, C. (2022). Neural codes with three maximal codewords: convexity and minimal embedding dimension. *Involve* 15. doi:10.2140/involve.2022.15.333
- Ahmed et al. (2025). Convexity of neural codes with four maximal codewords. arXiv:2510.20323
- Kunin, A., Lienkaemper, C., Rosen, Z. (2023). Oriented matroids and combinatorial neural codes. *Combinatorial Theory* 3. doi:10.5070/C63160427
- Lienkaemper, C., Shiu, A., Woodstock, Z. (2017). Obstructions to convexity in neural codes. *Adv. Appl. Math.* 85. doi:10.1016/j.aam.2016.11.006
- Matoušek, J., Tancer, M. (2009). Dimension gaps between representability and collapsibility. *Discrete Comput. Geom.* doi:10.1007/s00454-008-9091-9
- Rosen, Z., Zhang, Y. X. (2017). Convex neural codes in dimension 1. arXiv:1702.06907
- Tancer, M. (2013). Intersection patterns of convex sets via simplicial complexes: a survey. In *Thirty Essays on Geometric Graph Theory*. doi:10.1007/978-1-4614-0110-0_28 (arXiv:1102.0417)
