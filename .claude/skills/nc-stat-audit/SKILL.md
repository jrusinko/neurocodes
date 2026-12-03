---
name: nc-stat-audit
description: Audit a neurocodes statistical test, p-value, results page or example script for calibration under dependence, multiplicity, null choice, dropout handling and seeds.
---

# Statistical audit (neurocodes)

Use before a result goes on a results page or into the register, or when asked whether a test or number can be trusted.

## Steps

1. **Lint.** `python scripts/stat_audit.py lint <files>`. Known hazards:
   - P1/P2: the bin-level Poisson test (package default `relation_test="poisson"`, and `significant_relations`) is anti-conservative for autocorrelated bins (T9; `calibration.md` §3). Reported per-relation tests should be `relation_tests(method="thinned")` with exact conditional p-values (T15), or a named alternative.
   - Degree ≥ 3: facet baseline and the *maximum* of leave-one-out p-values; their mean is invalid (P16).
   - α must satisfy α ≤ exp(−1/(1 − r)) for the validity results (0.24 at r = 0.3).
   - Containment under dropout: W2's corrected ratio with cross-fitted reference bins; same-data reference bins bias dropout down (W4, Proposition F′).
   - Certificates on held-out bins only (W4, §4.1).
2. **Multiplicity.** For a results JSON: `python scripts/stat_audit.py pvalues <file> --key <p-key> --alpha <α>`. State how many claims survive Bonferroni, Holm and BH, and which family the page means. Pooled p-values across sessions must say what independence they assume (register T2, D12).
3. **Null and control.** Name the null (independence given marginals, circular shift, shuffled trials, best-order null) and check that the figure or table shows it next to the data (plan, "Visualization").
4. **Power and sample size.** Compare the data's episodes or laps with the practical rule (≈ 7 expected violation episodes to certify; `calibration.md` "The practical rule") and W2's sample-size bound. A non-detection below that is "not testable", not "absent".
5. **Reproducibility.** Seeds fixed; the run has a record (`scripts/run.py`); numbers on the page match the record.
6. **Report** findings as a short table: hazard, file:line, consequence for the stated result, suggested fix. Do not edit results or conclusions; the owning workstream decides.

## Evals

- Should trigger: "can we trust the p = 0.012 in W8?", "audit results-taste.md before it goes into the article".
- Should not trigger: proof checking (use `nc-theorem-verify`).
- Behaviour check: on `examples/place_cells_dandi_000044.py` the audit reports P1 at the `analyze_place_cells` call and explains that the page's numbers come from the Poisson test, without changing the script.
