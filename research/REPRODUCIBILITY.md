# Reproducibility and data on disk

## Rules

1. **Every number on a results page has a run.** New runs that produce numbers for `docs/results-*.md` or a theory note go through `scripts/run.py start`, which records the command, commit, dirty flag, package versions, data named with `--data`, wall time and the sha256 of every output. The small record goes to `research/runs/<run-id>.json` and is committed with the page; the page cites "run <run-id>".
2. **Large things stay on disk.** Data caches (`cache*/`), run outputs and logs (`results/`), NWB files and literature PDFs (`.research-cache/`) are git-ignored. A committed summary JSON goes in `docs/results/` only when it is small (under about 1 MB) and a page quotes it.
3. **Read summaries, not dumps.** Agents read logs with `scripts/peek.py log`, JSON with `peek.py json`, notes with `peek.py section`, and return the few lines that matter. Command output printed into a conversation is capped at about 40 lines (`scripts/verify.sh` does this).
4. **Independent reproduction.** A computational claim is reproduced when a different session runs `scripts/run.py reproduce <run-id>` (or the committed check script) from a clean checkout of the recorded commit and gets byte-identical outputs, or the same quoted numbers where floating-point output differs in the last digits. Record the result as a review row in `research/EVIDENCE.md` with verdict `confirmed` and scope "reproduced run <run-id>".
5. **Seeds.** Every random generator is seeded (`numpy.random.default_rng(seed)`); `scripts/stat_audit.py lint` flags unseeded ones. On 3 December 2026 it found none.
6. **Do not rerun to check a number in prose.** Check it against the page or the record (`scripts/claims.py numbers`). Reruns are for reproduction reviews, and they are scheduled, not ad hoc.

## Inventory at 3 December 2026 (before run records existed)

- Theory check scripts: the nine `docs/theory/*check*.py` scripts use fixed seeds; `polarized_stability.py` is exhaustive or seeded search. `calibration_checks.py` (35 s) and `checks_taste.py` (70 s) printed ALL PASS on 3 December but were not run by CI. `tests/test_theory_checks_discovery.py` now runs any check script that the main list misses.
- Results pages that cite outputs that were never committed (git-ignored `results/`), found by `scripts/links.py`:
  - `docs/results-ca1-predictions.md:194`: `results/ca1_predictions/predictions.json`
  - `docs/results-interval-codes.md:3`: `results/dandi_000044_intervals.json`
  - `docs/theory/dropout-containment.md:143`: `results/dropout/dandi_000044.json`
  These numbers can be regenerated only by rerunning the example scripts. Commit the summary JSON (if small) the next time each workstream reruns, under a run record.
- Quoted numbers versus the current check scripts: `docs/theory/calibration.md` §3 quotes bin-Poisson shares 0.242 (regression target, check 3) and 0.168 / 0.232 (table, Markov on-dwell 20). `calibration_checks.py` at `6c3b328` prints 0.1844 for check 3 and 0.182 / 0.242 for that table row. The qualitative result holds in both (Poisson far above nominal, calibrated tests at or near 0), but the quoted numbers do not reproduce from the script as committed. For W1 to reconcile; no conclusion is changed here.
- Committed result data: `docs/results/embedding_dimension_000552_*.json`, `docs/results/track_topology_000044.json`.
- Example scripts cache downloaded sessions as pickles in `--cache` folders (`cache/`, `cache1958/`); these are now git-ignored.
