# VIZ: overlap pictures, codes drawn as convex fields in 1-D, 2-D and 3-D (2026-12-09)

- **Thread / PR:** Build overlap-field visualization tool, PR #109 (open), branch `claude/project-thread-3m7lif`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** Joe's request of 8 Dec 2026: a tool that draws a code like Figure 14 of Boucher's 2022 thesis, in two steps (compute an embedded overlap arrangement, then display it), for dimensions 1, 2 and 3.

## Outcome

- `neurocodes.realize_code(code, dim)` (module `overlap`) returns `realized` / `impossible` / `not found`; `viz.plot_realization` draws it; command `neurocodes overlap`. User guide §7d, CHANGELOG, API reference.
- Thesis Figure 14 code: impossible on a line (Rosen–Zhang test, cited), realized in the plane (exact computation), so odim = 2 (computational + cited). Hollow tetrahedron: Leray 3 (cited bound), realized in R^3 (sampled check). Simulated open field: true code and spike code both realized in the plane. Run `20261209T030657Z-viz-overlap-pictures`, [results page](../../docs/results/overlap-pictures.md).
- 1-D answers equal brute force on all 128 codes on 3 neurons (computational, `tests/test_overlap.py`).

## What failed or was ruled out

- Counting only regions of positive area is wrong: it accepted {01, 02} on a line, which has a local obstruction (the boundary point is a word). Fixed: the exact check reads edges and corners too.
- 3-D sets as polytopes in 48 fixed directions are too fat for thin sets (the hollow tetrahedron always gained `1111`); fixed by adding the faces of the anchors' hull. A planar realization lifted to prisms is exact and is tried first in 3-D.
- The search misses some planar codes that need exactly touching sets (3 of 128 codes on 3 neurons with a short search); more tries help.

## State of files

- Changed: `src/neurocodes/overlap.py`, `viz.py` (core), `__init__.py` (core), `cli.py`, `docs/tool/{user-guide,CHANGELOG,api}.md`, `docs/tool/api_reference.py`, `tests/test_overlap.py`, `examples/overlap_pictures.py`, `docs/results/overlap-pictures.md`, `docs/results/overlap_pictures.json`, `docs/figures/overlap/*`, `research/runs/20261209T030657Z-viz-overlap-pictures.json`, `docs/plan.md`, `research/STATE.md`, `research/ownership.json`, `docs/README.md`.
- Uncommitted or on disk only: none.
- Long runs still going: none.

## Next bounded action

Add a report section `overlap` that draws the 5–8 most active cells of a recording after filtering words with W1/W2's noise tools. Success: on `simulated` the section draws a realization in the plane whose words match the filtered code. Failure: the filtered code is `not found` or `impossible` on most simulated seeds (then the filter, not the drawing, needs work).

## Open questions for Joe

None.
