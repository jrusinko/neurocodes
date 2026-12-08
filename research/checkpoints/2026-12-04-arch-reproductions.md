# Checkpoint: ARCH reproductions, 4 December 2026

- **Task:** reproduce `docs/theory/calibration.md` §3 and the three pages whose outputs were never committed (`results/ca1-predictions.md`, `results/interval-codes.md`, `theory/dropout-containment.md` §5).
- **Done:** 11 run records in `research/runs/*-repro-*.json`; findings table in `research/REPRODUCIBILITY.md` "Reproductions, 4 December 2026"; review rows W1.9, D3, D4, D5, D6 (gap), D7, W2.8, D11 in `research/EVIDENCE.md`. New script `scripts/repro_ca1_unsaved_numbers.py` recomputes CA1 numbers the example script does not write.
- **Outcome:** everything reproduces. Interval codes byte-identical. Discrepancies are wording or rounding only: calibration.md check-5 size sentence stale since 448f47d (thinned 0.007 vs "at most 0.006"); 2 December CA1 tables rounded three-decimal values a second time (five cells off by 0.01); prose 0.13 / 0.04 from a 3-subset run, table from 10.
- **Not done:** the morning "115 relations, 0.89" (superseded Poisson-bound thinned test); other CA1 updates (threshold-free, 001958, pass model, certificates).
- **Next:** W1 and W6 decide whether to fix the wording; workstreams can cite these run ids. Outputs are on disk only in this container and in the project's shared folder `repro/2026-12-04/`.
- **Environment:** cloud container; the DANDI API host was blocked but the S3 bucket was reachable, which is all the loader needs. All runs took under 16 minutes.
