# MATH: notions of dimension tabulated, variety of the neural ideal described, nomenclature reviewed (2026-12-08)

- **Thread / PR:** Tabulate notions of dimension, PR (open), branch `claude/project-thread-rf5rhj`
- **Commit at checkpoint:** see the PR's last commit
- **Goal of this session:** Joe's request 2 of 8 Dec: one table of every notion of "dimension" (name, definition, meaning, computability), a table of relations with status, and a nomenclature review of docs and code.

## Outcome

- `docs/theory/dimension-notions.md`: Table 1 (DN1–DN23; Joe's (a)–(g) mapped), Table 2 (DR1–DR27 with tiers), proofs, four worked examples (ring, Venn discs, track, hollow tetrahedron), nomenclature review (§5), open questions (§6, also OP15; OP14 is taken by PR #100). Proposition V duplicates Proposition 1 of PR #100's persistent-varieties note (found after writing); the note says so; unify `notions.maximal_subcubes` with `varieties.maximal_patterns` once both merge.
- Proposition V (informal-proof, unreviewed): over any field, $x\in V_K(J_{\mathcal C})$ iff the subcube of 0/1 words compatible with $x$ lies in $\mathcal C$; over $\mathbb R,\mathbb C$ the variety is the union of the affine spans of the maximal subcubes, so dimension = largest subcube, irreducible components = maximal subcubes, connected components = Hamming-graph components. Over $\mathbb F_2$ the variety is the code (cited, Curto et al. 2013 Lemma 3.2; primary decomposition Thm 5.4 read).
- Independence chain DR8 (informal-proof): dim V ≤ VC ≤ ⌊log2|C|⌋, ⌈log2|C|⌉ ≤ Boolean rank, ≤ rank_GF2 ≤ rank_R ≤ n; all gaps unbounded. Joe's (e) (components of a minimal convex realisation) = β0 of the code complex for every realisation (DR12).
- Computational: `docs/theory/dimension_notions_checks.py` ALL PASS (ranges in its docstring and note §7). New module `neurocodes.notions` (research module, not top-level API) with `tests/test_notions.py`.

## What failed or was ruled out

- The ar5iv HTML of the neural ring paper was truncated before §3; the published PDF on the first author's site was read instead.
- VC dimension does not bound convex dimension (three Venn discs; U0 gives $2^{[k]}$ in the plane), only for half-spaces in general position.

## State of files

- Changed: the note, check script, module, tests; wording-only fixes in `docs/results/embedding-dimension.md` (W8), `docs/results/head-direction.md` (DATA), `docs/manuscript/textbook/07-dimension.md` (MS); pointers in the framing and T2 notes; rows in `docs/README.md`, `research/CONVENTIONS.md`, `research/STATE.md` (MATH row), OP14, `research/ownership.json` (MATH owns the new files).
- Uncommitted or on disk only: none. Long runs: none.

## Next bounded action

Independent review (another thread, `nc-theorem-verify`) of Proposition V, DR6, DR8, DR12 and DR27 from note §3 alone. Success: each confirmed or a first gap named. Failure: a counterexample to Proposition V on $n\le4$ (the check script would then also have to be wrong).

## Open questions for Joe

- Should the code renames in note §5 (`EstimatedComplex.dimension`, `ring_dimension`, the report's `dimension` field) be made, with deprecation aliases and, for the report, a minor release?
