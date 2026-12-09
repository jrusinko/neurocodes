# Overlap pictures: codes drawn as convex receptive fields

*Visualization workstream, 9 December 2026 (Joe's request of 8 December: a tool for pictures like Figure 14 of Colleen Boucher's 2022 honors thesis). Code: `neurocodes.overlap.realize_code`, `neurocodes.viz.plot_realization`, command `neurocodes overlap`; user guide [§7d](../tool/user-guide.md#7d-overlap-pictures-a-code-drawn-as-convex-fields-added-9-december-2026). To reproduce: `python examples/overlap_pictures.py` (about 2 minutes, no download). Run `20261209T030657Z-viz-overlap-pictures` ([record](../../research/runs/20261209T030657Z-viz-overlap-pictures.json)); numbers: [`overlap_pictures.json`](overlap_pictures.json).*

![The thesis's five-neuron whisker code drawn as five convex sets in the plane](../figures/overlap/thesis_fig14_2d.png)

*The 20 words of the code in Figure 14 of the thesis (five neurons recorded during whisker touch, DANDI 000005), drawn as five convex polygons. Every region of the drawing is labelled with its codeword (neuron 0 first); small regions are labelled outside with a leader line. The code of these five polygons was computed exactly and equals the 20 words.*

## Definitions

* A **codeword** is the set of neurons active together, written as a 0/1 string with neuron 0 first (`01101` = neurons 1, 2, 4). A **code** is a set of codewords; here the empty word (silence) is always included.
* A **realization** of a code in $\mathbb R^d$ is a list of open convex sets $U_0,\dots,U_{n-1}\subset\mathbb R^d$ such that the words $\{i: x\in U_i\}$, over all points $x\in\mathbb R^d$ including boundary points, are exactly the code.
* The **convex embedding dimension** $\mathrm{odim}$ of a code is the least $d$ with a realization (DN13 of [dimension-notions.md](../theory/dimension-notions.md)). A realization in $\mathbb R^d$ shows $\mathrm{odim}\le d$; a proof of impossibility shows $\mathrm{odim}>d$.
* The **Leray number** $L$ of the code's simplicial complex (DN14) is the least $d$ such that no induced subcomplex has homology in degree $\ge d$. Nerves of convex sets in $\mathbb R^d$ have $L\le d$ (Wegner 1975), so $L>d$ proves $\mathrm{odim}>d$.
* A **local obstruction** (Curto et al. 2017, Theorem 1.3) is a word missing from the code whose link in the code's complex is not contractible; it proves that no realization exists in any dimension.

## Method

`realize_code(code, d)` does two things.

1. **Proofs of impossibility** (`overlap.obstructions`): local obstructions (`convexity.local_obstructions`), the Leray number (`dimension.leray_number`), and for $d=1$ the interval test of Rosen and Zhang (`interval.is_interval_code(dense=True)`).
2. **A search for sets.** One anchor point per nonempty codeword; $U_i$ is the convex hull of balls around the anchors of the words containing $i$ (in the plane, 16-gons stand in for discs). Simulated annealing moves anchors and radii until no word is missing or extra on a search grid, then the code of the final sets is computed **exactly** (1-D: endpoints and the gaps between them; 2-D: the plane cut into convex pieces with constant word, plus every edge and corner of the pieces), so boundary words count. In the plane the sets are then moved again to enlarge the smallest regions, keeping the code, so the picture is readable. In 3-D a planar realization, if found, gives prisms $U_i\times(0,0.3)$ with the same code (exact); otherwise the search runs in space and the code is checked on 221,184 grid points plus the sets' corners and face centres.

The answer is `realized`, `impossible` (with the proof) or `not found` (no proof either way). A proof and a realization can never both be reported: the code raises an error if that happens.

**Checks** (`tests/test_overlap.py`): on all 128 codes on 3 neurons, the answer in dimension 1 equals the answer of a brute-force enumeration of interval arrangements (every order of endpoints, ties allowed); realizations are re-checked on random points independently of the exact computation; the hollow tetrahedron's four sets are checked to have no common point.

## Results

| Code | Words | $d=1$ | $d=2$ | $d=3$ | So $\mathrm{odim}$ |
|---|---|---|---|---|---|
| Thesis Figure 14 (5 neurons) | 20 | impossible: not an interval code (Rosen–Zhang) | realized (exact) | realized: prisms over the planar picture (exact) | $=2$ |
| Hollow tetrahedron (4 neurons, every word but `1111`) | 15 | not run | impossible: Leray number 3 > 2 | realized (sampled check) | $=3$ |
| Open field, true fields of 5 cells | 21 | not run | realized (exact) | not run | $\le2$ |
| Open field, same 5 cells from spikes | 23 | not run | realized (exact) | not run | $\le2$ |

*Evidence: each "realized" is a computation on one code (the sets are in the JSON); each "impossible" applies a cited theorem whose hypotheses are met by construction (open convex sets in $\mathbb R^d$). For the thesis code, $\mathrm{odim}=2$ is therefore computational plus cited; the thesis drew the same code in the plane by hand.*

### Thesis Figure 14

![Best intervals found for the thesis code on a line (not a realization)](../figures/overlap/thesis_fig14_1d.png)

On a line the interval test fails, so no picture exists; the figure shows the best intervals found and lists the 10 words they miss. In the plane (figure at the top) one try was enough. The planar picture is one of many: the thesis drew neuron 4's field inside the union of the others, and any picture with the same 20 regions is equally valid. The shapes and positions carry no information beyond which regions exist.

### A code that needs three dimensions

![The hollow tetrahedron code drawn in space](../figures/overlap/hollow_tetrahedron_3d.png)

Every word on four neurons except `1111`: any three fields meet, all four do not. The empty set's link is the boundary of a tetrahedron, a 2-sphere, so the Leray number is 3 and no planar picture exists (the best planar sets found always add `1111`). In space the search finds four convex sets, thin slabs near the faces of a tetrahedron, after one try.

### A simulated open field: picture from spikes beside the true fields

![True place fields (left), the picture drawn from the true code (middle), and the picture drawn from spikes (right)](../figures/overlap/open_field_true_vs_spikes.png)

*Simulated 30-minute random walk in a unit box (`simulate_open_field`, seed 4, 14 cells, field width 0.11, speed scale 2); the five cells whose centres are closest together. Left: the ground truth, each field drawn as the disc where the rate is above half its peak. Middle: a realization of the code of those discs (21 words). Right: a realization of the code read from spikes alone (0.25 s bins, a cell active with at least 2 spikes, words seen in fewer than 0.2% of the 7,199 bins dropped; 23 of 32 words kept).*

How dropout and noise were handled: rare words were dropped by frequency (`NeuralCode.filter(min_fraction=0.002)`), nothing else. The spike code differs from the true code in four words: it lacks `01011` (a small true region, rarely visited) and has `01000`, `00100` and `01100` (cells 1 and 2 firing while the overlapping cells, whose fields contain theirs, are silent in that bin: dropout). Both codes are realizable in the plane, so the pictures agree with a 2-D arena, but neither picture is a reconstruction of the arena: they show which overlaps exist, not where the fields are.

## What this does not show

* A `not found` is not evidence about $\mathrm{odim}$. The search misses codes that need thin or exactly touching sets: in a development check on all 128 codes on 3 neurons with a short search (4 tries of 1,500 steps, an earlier version of the search, not a recorded run), 3 planar searches failed although all three codes are realizable in the plane (they are max-intersection-complete); one of them was then found with 10 tries of 4,000 steps.
* A realization of a code read from spikes is a statement about the filtered code. Noise adds words (here three) and removes rare ones (here one); a single added word can change the answer. Read $\mathrm{odim}$ of a recorded code together with the noise handling, and do not read it as the dimension of the stimulus space (DN16).
* Up to 12 neurons only; pictures with more than about 8 fields are hard to read.

## Next

* A report section that draws the most active cells of a recording, with the word filter chosen from the noise level (W1/W2 tools).
* An exact check in 3-D (cell decomposition of the polytopes) so that 3-D answers without prisms are exact too.
* The search as an upper bound for $\mathrm{odim}$ in the dimension table (DN13 lists upper bounds as not implemented; MATH owns that table).
