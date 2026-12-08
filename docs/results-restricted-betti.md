# Certified (restricted) Betti tables on CA1 and taste codes

*Workstream W9, 8 December 2026. Theory: [`theory/polarized-stability.md`](theory/polarized-stability.md) §7 (Proposition R1, Definition R2, Theorems R3 and R5). Script: [`examples/w9_restricted_betti.py`](../examples/w9_restricted_betti.py). Runs: `20261208T062206Z-w9-restricted-betti-ca1` and `20261208T062206Z-w9-restricted-betti-taste` (records in `research/runs/`, code at commit `70b7e4b`). Numbers: [`results/w9_restricted_betti_ca1_k3.json`](results/w9_restricted_betti_ca1_k3.json), [`results/w9_restricted_betti_taste_k2.json`](results/w9_restricted_betti_taste_k2.json), [`results/w9_restricted_betti_taste_k3.json`](results/w9_restricted_betti_taste_k3.json).*

## Short answer

**On the current recordings the restricted Betti table certifies no nonzero Betti number.** Every multidegree that could be certified, in all 8 CA1 direction-runs and all 24 taste sessions, carries Betti number 0. With the noise-aware calls of Theorem R5 almost nothing is certified at all (at most 0.03% of multidegrees in any CA1 run, at most 1.9% in any taste session). So no homological invariant of the polarized neural ideal (reg, pdim, nonzero Betti numbers) is supported by these data at bin or single-trial level. The method itself is calibrated: in simulation it made no error where its theorem applies (note §7.4).

## What was computed

For each run and every set $U$ of $k$ cells (all sets, or 4,000 sampled when there are more), the script counts the $2^k$ projected words, calls each word present, absent or ambiguous at resolution $m_0$, and keeps the multidegrees whose induced complex is the same for every code between "present" and "present + ambiguous". Two kinds of calls:

- **plain:** present if the Chernoff lower bound on the word's frequency exceeds $m_0$, absent if the upper bound is below $m_0$ (correct for the *observed* code at resolution $m_0$, noise words included);
- **noise-aware (R5):** the same after subtracting the largest noise mass that other words could send to this word, using each cell's false-positive rate ε and dropout rate δ (correct for the *noise-free* code at resolution $m_0$).

α = 0.05 with Bonferroni over every bound of every set in a run. CA1 uses the place-analysis binning of [`results-place-cells.md`](results-place-cells.md) with a per-set dependence length (the largest autocorrelation time among the set's cells); ε and δ are the plug-in bin-level rates relative to the measured fields (`neurocodes.predictions.noise_rates`). Taste uses the 48 control trials of each palatability session, the calcium "whole" window, responsive neurons only (nonempty taste field), and ε, δ relative to the taste fields (`neurocodes.taste.field_noise`). These rates are estimates, not the upper bounds R5 asks for.

As an outside reference the script compares the certified entries, and the raw observed code (every word seen at least once), with a model code: the place-field code (one word per 5 cm bin) for CA1, the taste-field code (one word per taste plus the silent word) for taste. The reference is a model, not ground truth.

## CA1 (DANDI 000044, k = 3, 9,449 cell sets)

| run | cells | bins | sets | median ε | median δ | certified, plain, $m_0$ = 0.005 / 0.01 / 0.02 | certified, noise-aware, $m_0$ = 0.01 | raw code agrees with field code |
|---|---|---|---|---|---|---|---|---|
| Buddy-06272013 in | 11 | 1,554 | 165 | 0.013 | 0.80 | 14% / 13% / 12% | 0.0% | 95% |
| Buddy-06272013 out | 17 | 1,756 | 680 | 0.025 | 0.73 | 16% / 13% / 10% | 0.0% | 95% |
| Gatsby-08022013 in | 12 | 4,543 | 220 | 0.032 | 0.69 | 13% / 11% / 9% | 0.0% | 94% |
| Gatsby-08022013 out | 14 | 3,778 | 364 | 0.029 | 0.71 | 24% / 18% / 10% | 0.0% | 94% |
| Achilles-10252013 in | 46 | 2,928 | 4,000 | 0.025 | 0.68 | 20% / 16% / 13% | 0.0% | 94% |
| Achilles-10252013 out | 55 | 2,140 | 4,000 | 0.047 | 0.65 | 21% / 17% / 13% | 0.0% | 95% |
| Cicero-09012014 in | 5 | 7,900 | 10 | 0.042 | 0.59 | 27% / 17% / 12% | 0.0% | 94% |
| Cicero-09012014 out | 5 | 6,103 | 10 | 0.019 | 0.78 | 28% / 21% / 10% | 0.0% | 92% |

"Certified" is the share of multidegrees of full support (27 per set) that are certified. No set was fully certified, $\mathrm{reg}^{\mathrm{cert}}=\mathrm{pdim}^{\mathrm{cert}}=0$ in every run and mode (no nonzero certified entry), and the aggregated restricted tables are empty. The "agrees" column counts multidegrees whose Betti numbers coincide; almost all multidegrees are 0 in both codes, so this agreement says little.

## Taste (DANDI 002009, 24 palatability sessions, 20–192 responsive neurons)

48 control trials per session; median ε = 0.13, median δ = 0.50 (medians over sessions of the per-neuron medians).

| k | sets | certified, plain, $m_0$ = 0.05 / 0.1 (mean over sessions) | certified, noise-aware, $m_0$ = 0.05 / 0.1 | nonzero certified entries | fully certified sets |
|---|---|---|---|---|---|
| 2 | 76,396 | 22.3% / 11.5% | 0.51% / 0.36% | 0 | 0 |
| 3 | 93,140 | 4.1% / 1.6% | 0.03% / 0.02% | 0 | 0 |

## Reading

1. **Why nothing nonzero is certified.** A nonzero Betti number needs a relation (a missing local word) or a syzygy among relations. With bin-level dropout around 0.7 in CA1 and 0.5 in taste, every local word is produced often by noise from its neighbours; the plain calls then find all words present (the local code is the full cube, whose ideal is 0), and the noise-aware calls cannot rule them out, so they stay ambiguous. With 48 trials, the taste confidence bounds are also too wide to separate any word from $m_0$.
2. **This matches the simulation.** Even at ε = 0.02, δ = 0.15 and 4,000 bins per session, the noise-aware calls certified no nonzero entry; 20,000 bins gave 26 (note §7.4). The real recordings have far higher dropout.
3. **What would change it.** Codes with much lower dropout: lap- or pass-level CA1 codes (a cell counts as active on a pass through its field; `noise_rates` also reports this lap-level dropout, which has not been compared here), pooled sessions of the same animal, or taste datasets with many more trials. Lower local resolution ($k=2$) certifies more but only pairwise relations.
4. **What it does not say.** It does not say the codes have no homology or relations: it says these data cannot certify any, at the stated level and resolutions, with these rate estimates.

## Reproduce

```
python scripts/run.py start --name w9-restricted-betti-ca1 --data "DANDI 000044" --outputs "results/w9_restricted_betti_ca1_k3.json" -- python examples/w9_restricted_betti.py ca1 --out results/w9_restricted_betti_ca1_k3.json
python examples/w9_restricted_betti.py taste DATA_DIR --k 2   # and --k 3; DATA_DIR = the 26 palatability files
```

In the recorded runs CA1 (streamed from the public S3 bucket) took 247 s and taste (k = 2 and 3) took 318 s in a cloud container.
