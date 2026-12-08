# MATH: persistent varieties defined, basic properties proved, computed by `neurocodes.varieties` (2026-12-08)

- **Thread / PR:** "Define persistent varieties", PR (open), branch `claude/project-thread-urjgrr`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** answer Joe's question 2 (8 Dec): does a "persistent variety" exist; if not, define one, prove basic properties, and compute it in the package.

## Outcome

- Literature (cited): Suwayyid–Wei 2025 (persistent Stanley–Reisner theory: facet ideals with birth/death) covers the monotone Stanley–Reisner level; Curto et al. 2013 §5 gives the components of V(J_C) for one code (maximal patterns). No treatment of the threshold family found (no novelty claimed). Note §1 lists what did not load.
- Informal proof (project, unreviewed): Propositions 1–3, 7(a,b), 8 and Theorem 5 of `docs/theory/persistent-varieties.md`. Over ℝ, components = maximal cubes of C; components = canonical form of the complement code; the family is not nested (multi-bar lifetimes); component margin k_Q decides membership, is 1-Lipschitz and ε-stable; unimodal fields on a path/cycle give dim ≤ 2; facet bars are single intervals.
- Cited, not checked: P7(c), at most m+1 independent balls in ℝ^m (Attali–Edelsbrunner 2005; original not loaded).
- Computational: checks V1–V8 (`docs/theory/persistent_varieties_checks.py`); simulated track (120 laps, band ε = 0.088): 13 of 21 components certified, none wrong; against bin-centre tuning curves (smoothing bias) one certified component is wrong (note §6).

## What failed or was ruled out

- A filtration/persistence-module structure by inclusion: ruled out (Proposition 3).
- Comparing certified components with tuning curves at bin centres: the lap band does not cover the smoothing bias; compare with population maps at the same resolution.

## State of files

- Changed: `docs/theory/persistent-varieties.md`, `docs/theory/persistent_varieties_checks.py`, `src/neurocodes/varieties.py`, `tests/test_varieties.py`, `src/neurocodes/viz.py` (two new functions), `examples/persistent_variety_simulated.py`, `docs/figures/persistent_varieties/simulated_track.png`, `docs/README.md`, `docs/plan.md` (new MATH section), `research/STATE.md` (MATH row), `research/ownership.json`, `docs/theory/research-update-2026-12.md` (open problem 14).
- Uncommitted or on disk only: none.
- Long runs still going: none.

## Next bounded action

Independent review of Propositions 1–3, 7, 8 and Theorem 5 in a separate thread (`nc-theorem-verify`). Success: a verdict row per result in `research/EVIDENCE.md`. Failure: the first failing step recorded in the note with the strongest surviving statement.

## Open questions for Joe

- Run the persistent variety on CA1 maps and head-direction rings next, or first settle the zigzag/stability question (open problem 14a)?
