# Brainstorm: what could "the map" mean for other senses, and for activity that is not sensory?

*Started 7 December 2026 at Joe's request. Owner: EXP (see [`research/ownership.json`](../../research/ownership.json)); companion to the living list [hypotheses.md](hypotheses.md). **This page is a brainstorm. Every interpretation, prediction and experiment on it is a conjecture (tier *conjecture*, or *derived here (unreviewed)*) unless a line says otherwise.** The only results on the page are the worked-example computations X1–X7, which are *computational* (exact, noise-free codes; script [`brainstorm_checks.py`](brainstorm_checks.py), prints ALL PASS in about 1 s). Nothing here is scheduled; the experiments are proposals for collaborators with a lab, as in [hypotheses.md](hypotheses.md). Public datasets are named only as places to look; whether they hold the right recordings is checked by the data-survey work, not here.*

## Plain-language summary

The project's model says: each neuron fires in a patch (its *field*) of some space, the fields overlap the way patches of a map overlap, and the pattern of which neurons fire together reveals the shape and dimension of that space. For place cells the space is the track; for head-direction cells, a ring; for a grid module, a torus. Joe asked what the same machinery would say for senses where no such space is obvious, including senses humans lack, and for activity that is not about the outside world at all (memory, decisions), and to run it anyway and see what comes out.

Three things came out of the brainstorm that seem worth Joe's attention.

1. **Every population gets a reading, and there is a small dictionary for reading it** (Section 3). The report's answer always falls into one of about seven shapes: separate points, a line, a branching tree, a loop, a surface (torus, sphere, or a twisted "projective plane"), a solid blob with no structure, or a hollow-riddled tangle. Each shape has a meaning even when the sense has no natural map: separate points mean "labelled lines"; a blob means "the cells code *how much*, not *where*"; a tangle means "no low-dimensional space at all", which is itself a finding about, for example, insect smell or decision-making areas.
2. **"How much" is invisible to the dimension reading** (Section 4, the worked example, computed). Cells that fire more as a stimulus gets stronger (a *monotone* code: concentration, temperature, loudness, a ramp of accumulating evidence) give a reading of 0, as if there were no space at all. A 2-dimensional stimulus coded as "where" along one axis and "how much" along the other reads 1, not 2. And a few cells that fire across the whole space can hide the dimension of every other cell. This matters for taste right now: W7 found 302 neurons that respond to all four tastes, and the taste report needs to be read with and without them.
3. **Two quick additions to the tool would make readings for strange senses safer**: a "no geometry" comparison (what a random population with the same firing rates reads; a random population reads the highest dimension the tool can see, X4), and homology counted two ways (over GF(2) and over the rationals), which tells a ring-shaped compass from an *axial* one (a compass that cannot tell north from south, as some magnetic and polarisation senses are reported to be). Both are cheap.

Section 5 goes sense by sense (vision, hearing, touch, body position, balance, temperature, smell, taste, then echolocation, electric and magnetic senses, polarised light, insect and worm nervous systems), then non-sensory data (time, evidence and choices, working memory, concepts, imagined navigation, sleep). Section 6 turns the brainstorm into twelve new mathematical and statistical questions; Section 7 into ten proposed experiments in the format of [hypotheses.md](hypotheses.md).

---

## 1. Definitions

The core terms are those of [hypotheses.md](hypotheses.md) §1 (stimulus space, field, neural code, co-firing complex, nerve, good cover, window, Betti numbers, intrinsic and Euclidean dimension, dropout, false positive). Their precise statements are in the notes linked there; [`research/CONVENTIONS.md`](../../research/CONVENTIONS.md) is the index. The terms below are new to this page or used here in a specific way.

- **Model space (map).** A space $X$ together with fields $U_1,\dots,U_n\subseteq X$, one per neuron, such that the codewords observed are (up to noise) the sets $\sigma(x)=\{i: x\in U_i\}$ for the points $x$ the animal visits. The *visited region* $V\subseteq X$ is where the animal or the stimulus actually goes ([loop-recovery.md](../theory/loop-recovery.md) §1). For a sense, $X$ is a candidate *perceptual space*; for non-sensory activity, $X$ is a candidate *latent variable space* (elapsed time, accumulated evidence, a remembered angle). The model never says $X$ is unique: many spaces give the same code, and the code determines only the shape of the covered region, at the scale of the fields.
- **Tuned field.** A field that is bounded along every direction of $X$ that the population codes: the neuron fires in a patch and is silent on both sides of it (place fields, head-direction arcs, orientation tuning).
- **Monotone field (up-set).** For an ordered coordinate $y$ of $X$, a field of the form $\{x: y(x)>t\}$ for a threshold $t$: the neuron fires whenever the coordinate is large enough, more so as it grows. "Gain-like" or "intensity" coding. Along a single ordered axis, monotone fields are nested: $U_i\subseteq U_j$ whenever $t_i\ge t_j$, so every pair of monotone cells is in a containment relation (a Type-2 relation of the canonical form). A *down-set* is the mirror image; everything below holds for it too.
- **Labelled line.** A population in which each neuron responds to one stimulus category and the fields are pairwise disjoint: no two neurons fire together on purpose.
- **Mixed selectivity.** A population in which each neuron responds to an unstructured combination of task conditions, with no common space whose patches the fields are (the model's "no geometry" case). As a model for checks: each neuron is active on an independent random subset of the conditions (X4).
- **Link and local dimension.** For a neuron $i$ in a complex $K$, its *neighbours* $V_i$ are the neurons $j$ with $\{i,j\}\in K$; its *link* is the complex of sets $\tau$ with $i\notin\tau$ and $\tau\cup\{i\}\in K$. The **truncated local dimension** $\hat d_m$ of MATH T2 ([intrinsic-dimension.md](../theory/intrinsic-dimension.md), Definition 2.3) is $1+$ the largest $k\le m-3$ such that, for some face $\tau\ni i$, the link of $i$ restricted to $V_i\setminus\tau$ has a nonzero reduced homology group $\tilde H_k$ ("a $k$-dimensional hole around $i$"), and 0 if there is none. Here $m$ is `max_size`, the largest group of cells examined. T2 (informal proof, independently reviewed 5 December 2026 with fixes; [EVIDENCE.md](../../research/EVIDENCE.md)): with a good cover of a $d$-manifold without boundary, $\hat d_m\le d$; with the enclosure condition and $m\ge d+2$, $\hat d_m=d$.
- **Enclosure (E).** T2's condition that some stimulus is seen only by cells whose fields stay away from the edge of the explored region ([intrinsic-dimension.md](../theory/intrinsic-dimension.md), Lemma E). Monotone fields violate it by construction: every up-set reaches the top of its axis.
- **Cone cell.** A neuron $j$ that, inside the link of $i$, is joined to every other neighbour of $i$ (for instance because $U_j\supseteq U_i$). A link with a cone cell has no holes (a cone is contractible), so a cone cell hides every hole around $i$ unless the chosen face $\tau$ removes it.
- **Branching (tree-like) space.** A space made of line segments glued at junction points (a maze, a decision tree). Away from junctions it is 1-dimensional; at a junction with $b$ branches a cell's link has $b$ pieces instead of 2.
- **Axial variable and projective space.** A variable that is a *line through the origin* rather than a direction: an orientation of a bar (0° and 180° are the same), a polarisation angle, an inclination compass that registers the axis of the magnetic field but not its sign. The axial versions of the circle and the sphere are $\mathbb{RP}^1$ (which is again a circle) and the **projective plane** $\mathbb{RP}^2$, a closed surface that cannot be given a consistent "inside" and "outside" (it is *non-orientable*).
- **Homology over a field.** The Betti numbers depend on the number system used to count holes. The project's code counts over GF(2) (arithmetic mod 2). Over GF(2) the projective plane has Betti numbers $(1,1,1)$; over the rational numbers $\mathbb Q$ it has $(1,0,0)$ (cited, standard; checked on a 6-vertex triangulation in X6). Orientable surfaces (sphere, torus) give the same numbers over both. So counting both ways detects twisting.
- **Report sections.** The tool `neurocodes report` ([user guide](../tool/user-guide.md)) has the sections `map` (shape: co-firing nerve, barcodes, layout), `relations` (containment and disjointness from spikes), `dimension` (convex-dimension lower bounds) and, for rings and tori, `shape`. "What the report would say" below refers to these sections.

## 2. A recipe for interpreting the model space of any population

For a new population, ask three questions before reading any output.

1. **What could $X$ be?** List every variable the experiment varies or the animal tracks (stimulus identity, intensity, position, time, choice). If the stimuli are a finite set of discrete conditions only, the code cannot show any dimension above 2 (W10.1, informal proof: every code on finitely many stimuli has a convex realisation in the plane; framing note §3.1). Dimension then has to come from continuous variation or from trial-to-trial variability.
2. **Is each coordinate coded by tuned fields or by monotone fields?** Tuned coordinates are what the shape and dimension readings see. Monotone coordinates show up as chains of containments in the `relations` section and are invisible to `map` and `dimension` (Section 4). A single population can do both: tuned for taste quality and monotone for concentration, say.
3. **Is there a known geometry to check against at the same cell count?** If not, the reading has to be set beside two comparisons: a structure-free shuffle (already in the tool) and a "no geometry" population with the same firing rates (proposed, Q3), because an unstructured population does not read "nothing", it reads "as much as the tool can see" (X4).

## 3. A dictionary for reading the output when there is no natural space

| The report shows | Example population | What it would mean | What it would *not* mean |
|---|---|---|---|
| Several separate pieces ($\beta_0>1$), dimension 0 | Labelled lines (X3) | Categories are coded by separate cells; no "between" | That there is no perceptual similarity; similarity might live in timing or rates, which a binary code discards |
| One piece, no loops, dimension 1, links with 2 pieces | Place cells on a track, time cells, a concentration series coded by tuned cells | A line: one ordered variable coded by patches | Which variable it is (the code is the same for any reparametrisation of the line) |
| One piece, no loops, dimension 1, some links with 3 or more pieces | A Y-maze (X5), a decision that splits into two or three choice-specific sequences | A branching space; junction cells are where the branches meet | A loop; branching is invisible to Betti numbers and visible only in the links |
| One loop, dimension 1 | Head direction (X7), a hue circle, a polarisation compass, an orientation, a repeating song or gait cycle | A circular variable | Whether the variable is a direction or an axis (both are circles) |
| Loops and a hollow, dimension 2 | Torus $(1,2,1)$: grid module, two joint angles; sphere $(1,0,1)$: 3-D direction; projective plane $(1,1,1)$ over GF(2) but $(1,0,0)$ over $\mathbb Q$: an axial 3-D direction (X6) | A closed 2-dimensional space; the Betti numbers over two fields tell which one | That the fields are convex in the plane (a torus needs convex dimension at least 3; framing note §4.3) |
| One piece, nothing else, dimension 0 | Monotone cells (X1), or a population with a few cells that fire everywhere (X2) | The cells code "how much" along a coordinate, or the reading is hidden by cone cells; look at the containment chains in `relations` and re-read without the broad cells | That the population carries no information |
| Many hollows, dimension at the largest value the tool can see ($m-2$) | Random mixed selectivity (X4) | No low-dimensional space, *if* a matched "no geometry" population reads the same; a finding in itself (for example, the expansion layer of insect smell) | A high-dimensional map; the reading is capped by `max_size` and a reading at the cap means "at least" |

The table is a brainstorm built from the noise-free examples of Section 4 and the theorems T1, T2 (informal proofs, reviewed) and W10.1; the rows for spaces with boundary (monotone coordinates, open-ended intervals) are outside T2's hypotheses, where the reading can fall below the truth but not above it.

## 4. Worked example: why "how much" is invisible, and what the report would say

This example works through the main new observation of the brainstorm by hand and then checks it by computer. It uses only the definitions of Section 1.

### 4.1 By hand: three tuned cells against three monotone cells on a line

**Tuned cells.** Let $X=\mathbb R$ and take fields $U_0=(0,2)$, $U_1=(1,3)$, $U_2=(2,4)$. Walking from left to right, the set of active cells is
$$\{0\},\ \{0,1\},\ \{1\},\ \{1,2\},\ \{2\},$$
so the complex has the vertices 0, 1, 2 and the edges $\{0,1\}$, $\{1,2\}$, and no edge $\{0,2\}$ (fields 0 and 2 meet only at the point 2, which is not in either open set). It is a path: one piece, no loop, Betti $(1,0)$.

Local dimension with $m=3$: take cell $i=1$ and the face $\tau=\{1\}$. Its neighbours are $V_1=\{0,2\}$, so $V_1\setminus\tau=\{0,2\}$. The link of 1 restricted to $\{0,2\}$ contains the two points 0 and 2 and no edge between them (no codeword contains $\{0,1,2\}$). Two separate points have $\tilde H_0\ne0$ (a "0-dimensional hole"). So $k=0$ and $\hat d_3=1+0=1$. The left neighbour and the right neighbour of a cell never fire together: that is what a line looks like from the point of view of one cell.

**Monotone cells.** Now take the up-sets $U_0=(0,\infty)$, $U_1=(1,\infty)$, $U_2=(2,\infty)$ (thresholds 0, 1, 2 along an intensity axis). Walking up the axis the active sets are
$$\{0\},\ \{0,1\},\ \{0,1,2\}.$$
Every pair and the triple fire together, so the complex is the full triangle. Every link is a full simplex or a point: for $i=0$ and $\tau=\{0\}$ the link restricted to $\{1,2\}$ is the edge $\{1,2\}$, which has no hole; for larger $\tau$ what is left is one point or nothing. No hole anywhere, so $\hat d_3=0$. The relations, on the other hand, are maximally informative: $U_2\subset U_1\subset U_0$, a chain of three containments that the `relations` section is built to find (W2's dropout-corrected containment test, W2.1–W2.8).

**Why.** Each monotone field contains every field with a higher threshold, so a neighbour of $i$ with a lower threshold is a *cone cell* in $i$'s link. A cone has no holes. The space is still a line, but nothing in the co-firing pattern says "left" and "right" of a cell, because everything to the right of a cell's threshold is inside its field. This is consistent with T2: the cover is good, so $\hat d\le1$ holds, but enclosure fails (every field reaches the top of the axis), and without enclosure T2 allows a reading below the truth.

### 4.2 By computer: a 2-dimensional stimulus coded two ways

`brainstorm_checks.py` X2 takes the unit square (a 2-dimensional stimulus space, say taste quality along $x$ and concentration along $y$), samples it on a $60\times60$ grid, and builds three populations (numbers copied from the script's output):

| Population | Cells | Betti (GF(2)) | $\hat d_4$ |
|---|---|---|---|
| Tuned in $x$ and tuned in $y$ (boxes of half-width 0.15 on a $6\times6$ lattice) | 36 | $(1,0,0)$ | **2** |
| Tuned in $x$, monotone in $y$ (an interval in $x$ times an up-set $y>t$, 6 positions × 4 thresholds) | 24 | $(1,0,0)$ | **1** |
| Two populations: 6 cells tuned in $x$ only, 4 cells monotone in $y$ only | 10 | $(1,0,0)$ | **0** |

The first row is T2 working as proved. The second shows that a monotone coordinate drops out: the reading is the number of *tuned* coordinates. The third shows cone cells at work: each monotone-$y$ cell fires across the whole width of the square, so inside any tuned cell's link it is joined to every other neighbour; a face $\tau$ of at most 4 cells can remove at most 3 of the 4 monotone cells, so one always remains as a cone point and every hole is filled. Adding four broad cells to a population that, alone, reads 1 lowers the reading to 0.

### 4.3 What the report would say, and what it would mean

For a population like the second row (say gustatory cortex if quality were tuned and concentration monotone), the report would say: one piece, no loop, local dimension 1 (with `max_size=4`), and in `relations` many certified containments among cells with the same quality preference. **The right reading is "one tuned coordinate, plus at least one coordinate coded by intensity"**, not "taste is 1-dimensional". For the third row the report would say dimension 0, and the right reading is "the broad cells hide the map; re-run on the tuned cells" (proposal Q1 and tool item (c) in Section 8). For taste this is concrete: W7 found 302 neurons responding to all four tastes ([results/taste.md](../results/taste.md) §1), and [hypotheses.md](hypotheses.md) T-e asks whether they code intensity; if so, they are cone cells for any taste-map reading.

---

## 5. Sense by sense: candidate spaces and what the report would show

Each row is a conjecture about what the model space *could* be. "Natural?" says whether the space is fixed by the stimulus (yes), plausible but unproved (maybe), or forced on the data to see what comes out (no). "Expected reading" is what the report would show *if* that space is right and the window conditions hold; it is derived here from T1, T2 and Section 4, unreviewed. Literature statements are from memory of the named work and were not re-read in this thread (tier *unverified*).

### 5.1 Senses humans share

| Sense | Candidate space $X$ | Natural? | Expected reading | What a different reading would suggest | Pitfalls |
|---|---|---|---|---|---|
| Vision: position (retinotopy) | Patch of the visual field, a disc | yes | Dimension 2, no loops | Dimension 1: only one axis sampled by the stimuli | Stimulus must move over the visual field continuously |
| Vision: orientation × position (V1) | Disc × circle (orientation is axial, so a circle $\mathbb{RP}^1$) | yes | Dimension **3**, one loop | A loop without the 3: position not varied enough | Needs `max_size=5`; a known-geometry "3" (complements [G6](hypotheses.md#g6-a-3-dimensional-space-gives-local-dimension-3)) |
| Vision: motion direction | Circle | yes | One loop, dimension 1 | Two loops or a line: speed tuning, or direction cells only for few directions | Speed is often monotone (Section 4) |
| Vision: colour | Hue circle; or hue × saturation (a disc whose centre is grey); or cone-contrast space (3-D) | maybe | Hue cells only: a loop. If no cell fires near grey, hue × saturation covers an annulus: still a loop. Cells tuned to grey fill it: a disc | Dimension below 3 in cone space: cone contrasts coded monotonically | Luminance is monotone and hides itself; equiluminant stimuli needed |
| Hearing: frequency (tonotopy) | Line (log frequency) | yes | Line, dimension 1 | A loop: octave-equivalent cells (pitch chroma), Q-E3 | Loudness monotone; level-dependent widening of fields |
| Hearing: pitch with octave equivalence | Helix: chroma circle × octave height | maybe | Loop only if some cells respond to one chroma in several octaves | A line: no chroma cells | Harmonics make every tone excite several frequency cells |
| Hearing: sound location | Circle of azimuths; sphere of directions (azimuth × elevation, as in the barn owl's map of auditory space, Knudsen and Konishi 1978) | yes | Circle: one loop. Full sphere: $(1,0,1)$, dimension 2 | A line: only the frontal half sampled (a hemisphere is a disc) | Head movement; most labs sample azimuth only |
| Touch: body surface | The skin is a closed surface (a sphere if the mouth-to-gut tube is ignored); a whisker pad is a grid of discrete whiskers × a deflection-direction circle | maybe | Small patches: disc, dimension 2. Whiskers: labelled lines (pieces) plus a loop per whisker if deflection direction varies | One piece where pieces were expected: multi-whisker fields | Discrete whiskers are a finite set (W10.1: no dimension from them) |
| Proprioception | Joint angles: one joint a circle or interval, $k$ joints a $k$-torus or box | maybe | A reaching arm (shoulder and elbow): dimension 2 | Dimension 1: cells code the hand's direction, not joint angles | Joint ranges are intervals with ends (enclosure can fail) |
| Balance (vestibular) and head orientation | Azimuth circle (head direction); azimuth × pitch, a torus as reported for 3-D head-direction cells in bats (Finkelstein et al. 2015); full head orientation, the rotation group SO(3) (a 3-manifold, $\mathbb{RP}^3$) | yes | Azimuth: a ring (G1). Azimuth × pitch: torus $(1,2,1)$. SO(3): dimension 3, GF(2) Betti $(1,1,1,1)$ | A ring only: pitch coded monotonically or not sampled | Angular velocity is often monotone; SO(3) needs `max_size=5` |
| Temperature | Line from cold to hot | yes | Monotone warm cells and cold cells: dimension 0, two containment chains; cells tuned to a middle temperature turn it into a line | A loop: a "too hot" and "too cold" pathway meeting at pain | Classic monotone case; the dictionary row "dimension 0" applies |
| Pain, itch | Labelled lines (modalities) × intensity | no | Pieces, each a containment chain | One piece: polymodal cells | Discrete modalities only |
| Interoception (stretch, nutrients, heart rate) | Line per variable, monotone | no | Dimension 0; chains in `relations` | Tuned cells: a set point is coded (a "comfort zone" field) | Slow variables; few repetitions |
| Smell | Unknown; proposals in the literature include a low-dimensional curved (hyperbolic) space (Zhou, Smith and Sharpee 2018) | maybe | Unknown; [O-a, O-b](hypotheses.md#6-smell-and-other-senses) | — | Concentration monotone; odour panels are discrete |
| Taste | Taste map with quality tuned and concentration monotone ([W10](../theory/perceptual-space.md)) | maybe | Section 4 row 2 | Dimension 0: all-taste neurons acting as cone cells | Existing tests in [hypotheses.md](hypotheses.md) §5 |

### 5.2 Senses humans lack, or that work differently

| Sense | Candidate space $X$ | Natural? | Expected reading | What it would test |
|---|---|---|---|---|
| Echolocation (bats; delay-tuned neurons for target range, Suga's work on the mustached bat) | Target range (a line) × azimuth (a circle or an arc); relative velocity from Doppler shift | yes | Range alone: a line; range × azimuth arc: disc, dimension 2 | Whether "distance" is coded by patches (tuned delay) or by gain; a sense built on time |
| Electroreception, active (weakly electric fish) | The body surface as a 2-D sheet on which an "electric image" falls; object distance as blur | yes | Dimension 2 for location on the body; distance monotone (blur) and so invisible | A sensory map on a sheet that is not the retina |
| Electroreception, passive (sharks, platypus) | Direction of a weak electric field: a sphere or a circle | maybe | A loop for a planar sample | Whether the direction cells tile a circle like head-direction cells |
| Magnetoreception (birds' inclination compass is reported to be axial: it senses the axis of the field, not its polarity) | Axial direction: $\mathbb{RP}^1$ for heading, $\mathbb{RP}^2$ for a full 3-D axis; field intensity and inclination as a "map" for navigation (two monotone coordinates) | maybe | Heading: a loop (axial or not). Full 3-D axis: GF(2) $(1,1,1)$ but $\mathbb Q$ $(1,0,0)$ (X6) | Whether the neural compass is axial or polar, from spikes alone (Q4); neural data are scarce, so this is the most speculative row |
| Polarised light (insects' sky compass) | E-vector angle, axial: a circle | yes | A loop | A polarisation compass feeding the head-direction ring |
| Insect head direction (fruit fly central complex; a ring of "compass" neurons, Seelig and Jayaraman 2015) | Circle | yes | One loop with very few neurons per wedge | A known geometry in an invertebrate: the smallest ring the method can see (T3) |
| Insect smell, expansion layer (Kenyon cells receive near-random input, Caron et al. 2013) | None intended | no | Mixed selectivity: dimension at the cap and many hollows (X4) | A **negative control**: a population known to be close to random should read like the "no geometry" null (Q3) |
| Lateral line (fish) | Location along the body (a line) × flow direction (a circle): a cylinder | maybe | One loop, dimension 2 | A cylinder is the simplest space where loop and dimension disagree with a ring |
| Infrared (pit vipers) | A 2-D image like vision | yes | Dimension 2 | A cross-modal map: fused with vision in the tectum |
| Worms (C. elegans), whole-brain imaging | Temperature relative to a remembered set point; locomotion phase (a cycle) | maybe | Locomotion: a loop; thermosensation: monotone or tuned around the set point | Very few neurons (about 300 in the animal); tests the method at its smallest size |

### 5.3 Activity that is not about the outside world

| Activity | Candidate space $X$ | Natural? | Expected reading | What it would distinguish |
|---|---|---|---|---|
| Time since an event ("time cells") | A line; fields widen with elapsed time | maybe | Line, dimension 1; a loop if the task repeats rhythmically without a reset | Time coded by patches (a line) versus by slow ramps (dimension 0, chains) |
| Accumulating evidence before a decision | Two published pictures: neurons that ramp (monotone in evidence), or choice-specific sequences of neurons (Harvey, Coen and Tank 2012) | maybe | Ramps: dimension 0 and long containment chains. Sequences: a line before the choice and a **branching tree** at it (X5) | The two models make opposite predictions for `map`, `relations` and the links; the clearest non-sensory test proposed here (E-acc in Section 7) |
| Working memory of an angle or a colour | A ring | maybe | A loop, held during the delay without input | Whether a remembered variable uses the same ring as the perceived one |
| Concepts and categories ("concept cells" in the human medial temporal lobe) | Labelled lines | no | Pieces | Whether related concepts share cells ("between" two concepts) |
| A task's state space (states of a multi-step task; a cognitive map) | A graph: a cycle for a repeating task, a tree for a decision task | maybe | Loops and branchings that match the task graph | Whether the brain represents the task's structure, not only the current state |
| Imagined navigation among landmarks (DANDI 000897, 001275; [data survey](../surveys/head-direction-grid.md) §5) | The same map as real navigation, a line or a ring between landmarks | maybe | The real map's reading, without sensory input | Whether imagination uses the sensory map |
| Sleep and replay | The waking map | yes | The waking map's shape, if the window conditions hold in sleep (G1 asks this for head direction) | An internally generated map; the occupancy is unknown (Q9) |
| Movement planning (motor cortex, reach direction) | Circle of reach directions | maybe | A loop | Tuned versus monotone (cosine tuning is broad: arcs longer than half a circle break T1's arc condition) |
| Non-spatial variables mapped by spatial cells (entorhinal and hippocampal cells firing at points of a sound-frequency sweep, Aronov, Nevers and Tank 2017) | A line of frequency | yes | A line, from the *same* cells that map space in another context | The same population carrying two maps (Q10) |
| Arousal, motivation, internal state | Monotone variables | no | Dimension 0, chains | Whether internal states are coded as places or as levels |

---

## 6. New mathematical and statistical questions

Each question is *open*. "Depends on" says which of the project's three themes it needs (noise and dropout, embeddability and dimension, persistence) and which existing items it extends: T1–T9 of the [framing note](../theory/embeddability-framing.md) §7, W-items of [plan.md](../plan.md). The questions are proposals for the MATH track and the named workstreams; this page does not edit their notes.

| ID | Question | Source in this brainstorm | Depends on | Extends | Size |
|---|---|---|---|---|---|
| Q1 | **Monotone coordinates and cone cells.** (a) If the fields are products of tuned sets in $k$ coordinates (a good cover with enclosure in those coordinates) and up-sets in the others, is $\hat d_m=k$ for $m\ge k+2$? (b) Give a condition on broad cells (cone cells) under which removing them never *raises* the reading above the true dimension, so that "re-read without the broad cells" is safe. X1 and X2 are the first evidence (computational, noise-free). | §4 | Dimension; noise (broad cells look like false positives) | T2, T5 | 1 thread |
| Q2 | **Detecting monotone coordinates from relations.** Up-sets along one axis form a chain of containments; along $k$ independent monotone axes the containments form a partial order. Is the number of independent monotone coordinates bounded below by the order dimension (Dushnik–Miller) of the certified containment order, and can W2's dropout-corrected test certify it with error control? | §4, temperature, ramps | Noise (dropout), dimension | W2, W3 | 1 thread |
| Q3 | **A "no geometry" null for shape and dimension.** The distribution of Betti numbers and $\hat d_m$ for random codes with the same per-cell (and pairwise) firing rates; a test that rejects it. Random populations read at the cap (X4). Relevant literature by name: random clique complexes (Kahle); clique topology of correlation matrices (Giusti, Pastalkova, Curto and Itskov 2015). | §3, mixed selectivity, Kenyon cells | Persistence, noise | T4, T5, TOOL | 1–2 threads |
| Q4 | **Twisted spaces: homology over two fields.** Under T1's window conditions the estimated complex has the homology of the covered region, so its Betti numbers over GF(2) and $\mathbb Q$ both converge. A difference detects a non-orientable (axial) space. Write the corollary, the noisy version, and a test on simulated $\mathbb{RP}^2$ codes. | X6, magnetoreception, 3-D orientation | Persistence, noise | T1 (corollary) | small |
| Q5 | **Product spaces and pooled populations.** Two populations coding $x$ and $y$ separately give fields $U_i\times Y$ and $X\times V_j$, whose nerve is the *join* of the two nerves (any $x$-field meets any $y$-field); the join has no low-degree homology and cone cells everywhere. Can the code be factored (find the two populations from co-firing alone) and each factor read separately? When does a product code read $d_1+d_2$? | X2 row 3; vision (orientation × position), lateral line, head direction × position | Dimension, persistence | T2, T3 | 1 thread |
| Q6 | **Branching spaces.** For a space made of segments glued at junctions (a metric graph), recover the graph from links (number of pieces of each cell's link), with noise; the thin overlaps at junctions are T1's failure mode. | X5, mazes ([G5](hypotheses.md#g5-a-branching-maze-gives-a-tree-shaped-map)), decision sequences | Noise, persistence | T1, T5 | 1 thread |
| Q7 | **Fields that widen along the axis.** Time cells (and frequency tuning) have fields that grow along the axis, so overlaps near the start are thin relative to the fields. Does T1's window exist, and how many cells are needed, when field width grows linearly with position (a log-scale map)? | Time cells, tonotopy | Noise | T1, T3 | small |
| Q8 | **Dimension from discrete conditions plus variability.** Most non-sensory tasks have a few discrete conditions, where W10.1 says nothing can exceed 2. Which trial-to-trial variability models (jitter of a latent point, as in W10's S3) identify the latent dimension, and with how many trials? Generalises W10's negative-clique bound to non-sensory data. | §5.3, concepts, task states | Noise, dimension | T9, W10 D | long-term |
| Q9 | **Unknown, changing occupancy.** Internally generated activity (sleep, imagination) visits the map with an unknown, non-stationary occupancy. Is there a window that works for every occupancy in a family (for instance, occupancy densities bounded above and below on the visited region), and can it be checked from spikes? P3 needs steady dropout, which sleep may break. | Sleep, replay, imagined navigation | Noise | T1, P3 | 1 thread |
| Q10 | **One population, two maps.** Pooling two contexts (two environments, space and sound frequency) gives the union of two nerves, which can glue into false loops (as in [G4](hypotheses.md#g4-both-running-directions-of-a-linear-track-a-line-or-a-loop)). A test of "one map versus two" from bars that exist only in pooled data. | Remapping; sound-frequency mapping | Persistence | T4, T5 | 1 thread |
| Q11 | **Curvature from codes.** Topology cannot see curvature, but the number of cells within $k$ steps of a cell in the co-firing graph grows polynomially in flat space and exponentially in a hyperbolic one. Can the growth rate be estimated from the noisy 1-skeleton, and with how many cells? Bears on the hyperbolic-smell proposal. | Smell | Noise, dimension | T9, O-b | long-term |
| Q12 | **Spaces with an edge.** Temperature, concentration, joint angles and arcs of azimuth are intervals with ends. T2's review found that a visited region with boundary breaks Lemma E and T2(b) (use the open interior). Is there a boundary-aware version of the local dimension that reads the true value on a closed interval or a half-disc? | Temperature, proprioception, hemisphere of sound directions | Dimension | T2 | small |

---

## 7. Proposed experiments (proposals only)

Format as in [hypotheses.md](hypotheses.md) §2. Every entry rests on claims that are *derived here (unreviewed)* from the cited register claims, and every prediction is a conjecture.

### E-ori. Orientation × position in visual cortex: a known "3"

- **Claim and tier.** MATH T2 and T2-m (informal proof, reviewed with fixes): a good cover of a 3-manifold reads 3 with `max_size=5`. Derived here (unreviewed): V1 neurons tuned to position and orientation tile disc × circle.
- **Prediction.** Local dimension 3 and one loop (orientation), for a population whose receptive fields cover the stimulated patch of the visual field.
- **Experiment.** *Existing data to look at:* large public visual-cortex surveys such as the Allen Brain Observatory (availability of continuous position × orientation stimuli unchecked; the data survey checks). *New experiment:* gratings or bars at many orientations and positions, varied continuously (a sweeping bar of slowly rotating orientation), with enough cells to cover the patch.
- **Falsified by.** A stable reading of 2 with `max_size=5` and many cells (position coded too coarsely, or orientation by broad cells), or of 4 (T2 says above 3 cannot happen under a good cover; it would mean the cover is not good).
- **Noise and dropout caveats.** Groups of 5 need many co-firing events (face-certification bottleneck of [G3](hypotheses.md#g3-the-same-place-cells-dimension-2-in-an-open-field-1-on-a-track)); contrast is monotone and should be held fixed.

### E-hue. Hue ring or colour disc

- **Claim and tier.** T1 (informal proof, reviewed). Derived here (unreviewed): hue-tuned cells cover an annulus of hue × saturation if no cell fires near grey.
- **Prediction.** On equiluminant stimuli of fixed saturation, one loop. Varying saturation down to grey: the loop persists if no cells are tuned to grey; it fills (a disc) if such cells exist.
- **Experiment.** Hue × saturation grid at fixed luminance, interleaved, in a colour-selective area.
- **Falsified by.** No loop at fixed saturation with good coverage of hues (hue coded by a few broad channels, not tiled).
- **Noise and dropout caveats.** Luminance artefacts; the cone-contrast channels are monotone (Section 4).

### E-pitch. Octave equivalence: line or helix?

- **Claim and tier.** T1. Derived here (unreviewed): cells responding to one pitch chroma in several octaves glue the tonotopic line into a helix whose shadow is a circle.
- **Prediction.** Pure tones only: a line. Complex tones with clear pitch across several octaves: a loop appears if chroma cells exist.
- **Experiment.** Tones and harmonic complexes covering at least three octaves in fine steps, in auditory cortex.
- **Falsified by.** No loop with good coverage; then pitch chroma is not coded by patches.
- **Noise and dropout caveats.** Harmonics excite several frequency regions and can create false loops; compare pure and complex tones at matched loudness.

### E-axial. Is a compass axial or polar?

- **Claim and tier.** Q4 (open); X6 (computational: the 6-vertex projective plane has GF(2) Betti $(1,1,1)$ and rational Betti $(1,0,0)$).
- **Prediction.** A population coding the 3-D orientation of a line (an axial variable) gives a complex whose Betti numbers differ over the two fields; one coding a 3-D direction (a vector) gives a sphere $(1,0,1)$ over both.
- **Experiment.** *Feasible now:* 3-D orientation of bars presented stereoscopically, in a visual area with 3-D orientation tuning. *Speculative:* magnetic-field axis in a magnetoreceptive animal; neural recordings are scarce.
- **Falsified by.** Matching Betti numbers over the two fields with the window conditions met (then the space is orientable: the code tells direction, not axis).
- **Noise and dropout caveats.** A surface needs groups of 4; a false loop over GF(2) from thin overlaps would mimic the twist, so the window must be checked.

### E-fly. The smallest ring and a random control in one animal

- **Claim and tier.** T1 and T3 (open: how many cells a ring needs); X4 (computational: random mixed selectivity reads at the cap).
- **Prediction.** Fly compass neurons read a ring; Kenyon cells read like the "no geometry" null (Q3).
- **Experiment.** *Existing data to look at:* public whole-brain or central-complex imaging of flies (to be surveyed). *New experiment:* compass neurons and Kenyon cells imaged in the same animal while it turns in a virtual-reality arena and smells an odour panel.
- **Falsified by.** No ring in compass neurons with good coverage (method fails on a known ring); a low-dimensional reading in Kenyon cells (a structure not expected from random wiring, and interesting).
- **Noise and dropout caveats.** Calcium smoothing; very few compass neurons per wedge.

### E-acc. Ramps or sequences during evidence accumulation

- **Claim and tier.** Section 4 (X1, X5; computational): monotone cells read 0 with chains of containments; sequences read a line, and choice-specific sequences a tree whose junction links have 3 pieces.
- **Prediction.** If accumulation is coded by ramps: dimension 0 in `map`, long containment chains in `relations`. If by sequences: a line before the choice that branches at it.
- **Experiment.** *Existing data to look at:* public decision-making recordings (for example the International Brain Laboratory's; the data survey checks). Bins aligned to evidence or to time within the trial, both analysed.
- **Falsified by.** Neither pattern (no chains, no line): then the population codes evidence neither as a level nor as a position.
- **Noise and dropout caveats.** Ramps on single trials may be steps; trial-averaged firing must not be used to build codewords.

### E-time. Time cells: line, loop, or ramps

- **Claim and tier.** T1, Q7 (open).
- **Prediction.** A delay with a reset each trial: a line. A rhythmic task with no reset: a loop.
- **Experiment.** The same cells in a fixed-delay task and in a continuously repeating cycle of the same length.
- **Falsified by.** A line in the repeating task (time is coded from an event, not as a phase).
- **Noise and dropout caveats.** Widening fields (Q7); trial-to-trial timing jitter thins overlaps.

### E-gain. Intensity is a separate, invisible coordinate

- **Claim and tier.** Q1 (open); X2 (computational).
- **Prediction.** For taste, smell or temperature, varying quality and intensity on a grid: the dimension reading equals the number of tuned coordinates, and `relations` shows containment chains along intensity. Removing broad cells raises the reading to the tuned count and no higher.
- **Experiment.** Concentration × quality grids (extends [T-d and T-e](hypotheses.md#t-d-concentration-gain-or-map-coordinate)); for temperature, a fine series spanning cool to hot.
- **Falsified by.** Bounded (tuned) fields along intensity: then intensity is a map coordinate and should count in the dimension.
- **Noise and dropout caveats.** A shared gain ([hypotheses.md](hypotheses.md) §5) mimics monotone fields; record it.

### E-sound. One population, two maps

- **Claim and tier.** Q10 (open). The report that hippocampal and entorhinal cells fire at points of a sound-frequency sweep (Aronov, Nevers and Tank 2017; unverified here).
- **Prediction.** Each context alone gives its own map (a 2-D arena; a line of frequency); pooled, extra bars appear that exist in neither alone.
- **Experiment.** The same cells recorded in an open field and during a frequency-sweep task.
- **Falsified by.** Pooled and separate readings agree: then the two maps share structure (the frequency line embeds in the spatial map).
- **Noise and dropout caveats.** Cell identity must be tracked across contexts.

### E-sleep. A map with no input

- **Claim and tier.** T1, P3 (reviewed); Q9 (open).
- **Prediction.** The waking map (ring, torus, track) reappears in sleep, with the same Betti numbers.
- **Experiment.** *Existing data:* the head-direction sessions with sleep ([G1](hypotheses.md#g1-head-direction-cells-describe-a-ring)), and track recordings with rest.
- **Falsified by.** A different shape in sleep with the window conditions checked; then the sleeping map is not the waking map.
- **Noise and dropout caveats.** Firing rates change in sleep, so dropout is not steady (P3's condition); report rates per epoch.

---

## 8. How this feeds the pipeline

| Item | Goes to | Why |
|---|---|---|
| Q1, Q12 | MATH (after T2's review fixes), with W10 | Taste's all-taste neurons; every sense with intensity |
| Q2 | W2 / W3 | Uses the dropout-corrected containment test |
| Q3, Q10 | MATH T4/T5, TOOL | Needed before any reading of non-sensory data is shown to a reader |
| Q4 | MATH (small corollary of T1) and TOOL | Cheap; makes the shape catalogue complete for axial senses |
| Q5, Q6, Q7 | MATH (T1–T3 extensions) | Product spaces, mazes, time |
| Q8, Q11 | MATH T9, W10 | Long-term |
| Q9 | MATH (P3 extension) | Sleep and imagination |
| E-entries | [hypotheses.md](hypotheses.md) list | Proposals; the data survey decides which have existing data |

**Tool suggestions (for TOOL; none implemented here).** (a) Report Betti numbers over GF(2) and over $\mathbb Q$ (Q4). (b) Report the longest certified containment chain and flag "monotone population" when `map` reads 0 and chains are long (Q1, Q2). (c) Offer a re-run without the broadest cells (those co-firing with most others) and report both readings (Q1). (d) Compare every shape and dimension reading with a "no geometry" population of matched rates (Q3), next to the existing shuffle. (e) Report, for each cell, the number of pieces of its link, and flag branch points (Q6).

## 9. Changelog

| Date | Change |
|---|---|
| 2026-12-07 | First version: definitions, recipe, reading dictionary, worked example (X1–X2 by hand and by computer; X3–X7 checks), sense catalogue (15 shared senses, 10 others, 10 non-sensory), questions Q1–Q12, experiments E-ori, E-hue, E-pitch, E-axial, E-fly, E-acc, E-time, E-gain, E-sound, E-sleep. |
