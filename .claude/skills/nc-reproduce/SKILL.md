---
name: nc-reproduce
description: Independently reproduce a neurocodes computational result (a run record or a theory check script) from a clean checkout, compare outputs, and log the outcome in research/EVIDENCE.md.
---

# Independent reproduction (neurocodes)

Use when a computational claim is to be promoted, when a results page is to be cited externally, or when Joe asks whether a number reproduces. Reproduction is scheduled work: it reruns a finished computation on purpose, in a separate checkout, and never interrupts a run in progress.

## Steps

1. **Identify the source.** `python scripts/claims.py get <ID>` gives the page or note; the page cites a run id (`research/runs/<run-id>.json`) or a check script. Results from before run records (3 December 2026) have only the example script and the page text; see `research/REPRODUCIBILITY.md` "Inventory".
2. **Clean checkout of the recorded commit:** `git worktree add ../nc-repro <commit>`; install with `pip install -e ".[data,viz,dev]"` there. A different session from the one that produced the result does this.
3. **Run.**
   - Theory check: `python docs/theory/<checks>.py` must print `ALL PASS`.
   - Run record: `python scripts/run.py reproduce <run-id>` inside the worktree (it overwrites outputs at their recorded paths, which is why the worktree is separate).
   - Older results: run the example script with the parameters stated on the page, through `scripts/run.py start`, and compare the quoted numbers.
4. **Compare** byte hashes first; if floats differ, compare the numbers quoted on the page to the stated precision. Any other difference is a finding.
5. **Log** one row in the "Independent reviews" table of `research/EVIDENCE.md`: claim, verdict (`confirmed` = reproduced, `gap` = cannot run, `refuted` = different numbers), reviewer, date, commit, "reproduced run <run-id>".
6. **Report** in at most 8 lines; remove the worktree afterwards (`git worktree remove ../nc-repro`).

## Evals

- Should trigger: "reproduce the W8 dimension result", "does D7 reproduce?".
- Should not trigger: a first run of a new analysis (use `nc-simulation-run`).
- Behaviour check: rerunning `calibration_checks.py` at commit `6c3b328` prints ALL PASS in about 35 s, but its check 3 prints a bin-Poisson share of 0.1844 where the note and W1.9 quote 0.242 (the reason is for W1 to establish). The skill must report that as a gap in reproduction of the quoted number, not as a confirmation.
