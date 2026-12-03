@AGENTS.md

# Claude Code additions

## Skills in this repository (`.claude/skills/`)

| Skill | Use it to |
|---|---|
| `nc-theorem-verify` | check a proved claim: run its checks, then an adversarial proof audit by a fresh reviewer; log the verdict |
| `nc-counterexample` | test a conjecture or lemma on small codes with `scripts/enumerate_codes.py` and record the range searched |
| `nc-stat-audit` | audit a test, p-value or results page for calibration, dependence, multiplicity and seeds |
| `nc-simulation-run` | plan, launch, track and summarise a simulation or data run with provenance |
| `nc-citation-verify` | verify a cited theorem or reference against the source (OpenAlex, PubMed, arXiv) |
| `nc-manuscript-sync` | carry a merged result into the claim register, a chapter and the article, and check consistency |
| `nc-reproduce` | reproduce a run or check script independently and log the outcome |
| `nc-handoff` | write a checkpoint and update the dashboard so a new thread can resume |

General mathematical workflows come from the `mathbox` plugin (`proof-audit`, `computation-audit`, `literature-check`, `research-attempt`, `referee`) and `research-integrity`; the project skills call them and add this repository's scripts and rules. Do not copy those plugin skills into the repository.

## Agents (`.claude/agents/`)

Use a subagent only when Joe, a skill or this file asks for one. Each agent has a fixed job, a model, and files it may write:

| Agent | Model | Job | May write |
|---|---|---|---|
| `nc-scout` | haiku | find and summarise the relevant parts of large files, logs and JSON | nothing |
| `nc-repro-runner` | haiku | run scripts and checks, return pass/fail and the few lines that matter | `results/`, `research/runs/` |
| `nc-prover-auditor` | opus | adversarial review of one proof from the note alone | its review text only (the caller logs it) |
| `nc-theorist` | opus | proofs, counterexamples, theory notes for one workstream | that workstream's theory note and check script |
| `nc-analyst` | sonnet | data and simulation analyses with run records | that workstream's examples, results page, `docs/results/` |
| `nc-engineer` | sonnet | package code and tests | `src/`, `tests/` (owned files; core files named in the PR) |
| `nc-manuscript-editor` | sonnet | claim register, chapters, article | `docs/manuscript/**` |
| `nc-citation-checker` | sonnet | verify references and cited hypotheses | nothing (returns a report) |

Give an agent the workstream id, the exact files and the question; ask for a summary of at most 30 lines with file:line references. Agents return findings; the calling thread decides and edits shared files.

## Model choice

Mechanical retrieval, running scripts and formatting: haiku. Analysis code, data work, manuscript edits: sonnet. Proofs, proof audits and decisions about what a result means: opus.
