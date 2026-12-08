# W9: polar-complex reg bound proved; restricted Betti tables defined, calibrated, and empty on current data (2026-12-08)

- **Thread / PR:** Advance W9 open plan items, PR #91 (open), branch `claude/project-thread-49cvqy`
- **Commit at checkpoint:** see the PR head
- **Goal of this session:** make progress on W9's two open plan items (conjecture C5; restricted Betti table on CA1 and taste).

## Outcome

- S7 (informal-proof, checked numerically): adding one word raises reg of $I_{\Gamma(\mathcal C)}=P(J_{\mathcal C})+\langle x_iy_i\rangle$ by at most 1 (Mayer–Vietoris). The reverse fails by 2 at n = 4 (star code). Note §6, `check_polar_reg_bound`.
- R1, R3, R5 (informal-proof, checked numerically): Betti numbers supported on a neuron set are those of the projected code; on certified multidegrees the reported Betti numbers are exact for the code at resolution m0 w.p. ≥ 1 − α, given upper bounds on ε, δ. Note §7, worked example §7.3 (also a unit test).
- Simulation (computational, `--sim`): 0 certified errors against the resolution code in all settings; noise-aware calls certify no nonzero entry at 4,000 bins and 26 at 20,000 bins.
- Data (computational, runs `20261208T062206Z-w9-restricted-betti-ca1`, `-taste`): no nonzero Betti number certified in 8 CA1 direction-runs or 24 taste sessions; noise-aware calls certify ≤ 0.03% (CA1) and ≤ 1.9% (taste) of multidegrees. `docs/results/restricted-betti.md`.

## What failed or was ruled out

- C5 (|Δreg| ≤ n − 1 for $P(J_{\mathcal C})$) is still open. reg $P(J_{\mathcal C})$ − reg $I_\Gamma$ is not constant (ranges over [−2, 3] at n = 4), so S7 does not transfer directly; the colon-ideal route through $(P+\langle x_iy_i\rangle_{i<k}):x_ky_k$ was not attempted.
- A two-sided ±1 bound for reg $I_\Gamma$ is false (drop of 2 at n = 4).

## State of files

- Changed: `docs/theory/polarized-stability.md` (§6, §7, summary rows), `docs/theory/polarized_stability.py`, `tests/test_polarized_stability.py`, `examples/w9_restricted_betti.py`, `docs/results/restricted-betti.md`, `docs/results/w9_restricted_betti_*.json`, W9 rows of `docs/plan.md`, `research/STATE.md`, `research/ownership.json`.
- Uncommitted or on disk only: logs under `results/runs/20261208T062206Z-w9-*` (container only).
- Long runs still going: none.

## Next bounded action

Run `examples/w9_restricted_betti.py` on lap-level (pass-level) CA1 codes. Success: at least one nonzero certified Betti number in some run at k = 3. Failure: none certified, which would mean the polarized ideal's homology is out of reach on 000044 at any level tried.

## Open questions for Joe

None. Claim register rows for S7, R1, R3/R5 and the data result are proposed in the PR for the manuscript thread.
