# Tools: what is installed, what helps this project, what to add

Audit of 3 December 2026. Plugins and connectors are set on Joe's claude.ai account, not in this repository, so this file recommends; it changes nothing. Nothing listed under "Candidates" has been installed.

## Installed plugins (23) and their fit

| Plugin | Skills | Fit for this project | Recommendation |
|---|---|---|---|
| mathbox | 11 | Proof audit, computation audit, literature check, referee, research state | **Keep.** The project skills call it rather than copy it |
| research-integrity | 1 | Claim status labels and evidence discipline | **Keep** |
| pdf-viewer | 4 | Reading papers | Keep |
| claude-md-management, skill-creator | 2 | Maintaining `CLAUDE.md` and the project skills | Keep |
| citation-needed | 1 | General fact-checking of prose | Optional; overlaps `mathbox:literature-check` and the OpenAlex connector |
| superpowers | 15 | General software process; its start-up hook injects its whole entry skill and asks for a skill call before every reply | Optional; disable for this project if the token budget matters |
| deep-review, claude-memory, claude-code-setup | 4 | Code review, memory, setup | Optional |
| research-superpowers | 17 | Written for theology, archaeology and digital humanities (DFG, IxTheo); its start-up hook adds an index and a "skill before any response" rule | Disable for this project |
| token-saver | 6 | Chinese-language snapshot tool with its own cache folders; overlaps the checkpoint procedure | Disable |
| zizi-skills, ultrapowers-dev, 10x-Team | 104 | Web, app and team software engineering | Disable |
| smarts-bio, bio-research | 19 | Molecular biology; their connectors fail to connect here | Disable |
| data, productivity, coderabbit | 18 | Business analytics, task tools, code review service; 13 of their connectors fail to connect | Disable |
| claude-security, math-olympiad, effort-optimizer | 8 | Security scanning, competition maths, effort tuning | Disable |

Disabling the "Disable" rows removes roughly 50,000 characters of skill descriptions (about 13,000 tokens, an upper estimate because the listing truncates some descriptions), two start-up hooks and 19 failing-connector notices from every request of every thread. Measure the effect with `research/TOKENS.md` step 3.

## Connectors

Useful here: **OpenAlex** (`resolve_references` checks a bibliography against the index; used by `nc-citation-verify`), **PubMed** and **bioRxiv** (neuroscience literature), **Consensus** (paper search), **Claude Docs** (reports), and **alphaXiv** (used in the 1 December literature review; its sign-in has expired). Not useful here: **ChEMBL** and **Clinical Trials**; their instructions load in every session. Connectors send queries to their services, so queries name published work only, never unpublished results.

## Candidates evaluated (not installed)

| Tool | What it is (current docs) | Data leaves the machine? | Fit | Recommendation |
|---|---|---|---|---|
| **Context Mode** (mksglu/context-mode) | Plugin with six hooks and an MCP server; runs tool output in a sandbox and indexes it in local SQLite so only summaries enter the context; restores state after compaction | Indexed content stays local (`~/.context-mode/`). A URL-fetch tool uses the network, and an "insight" command opens a hosted analytics dashboard whose data flow the README does not describe | Targets the right problem, but its hooks re-route every tool call in every thread. `scripts/peek.py` and `scripts/run.py` already keep this project's large outputs on disk. License ELv2 (source-available, not OSI). Needs Node ≥ 22.5 on Linux | **Not now.** If the token report shows tool output dominating after the plugin clean-up, trial it in one thread in MCP-only mode, with Joe's approval |
| **Serena** (oraios/serena) | Language-server toolkit for symbol-level code navigation and editing over MCP | Runs locally (uses the client's model); no telemetry statement found | The code base is small (about 10,000 lines in `src/`), and the token cost here is research prose, not code navigation. Application license GPL-3.0 | **Not recommended.** Revisit if the package grows several-fold |
| **Context7** (upstash/context7) | Hosted service that returns current library documentation | Yes: library names and the question go to `mcp.context7.com`; the backend is closed; an API key is recommended | Dependencies are few and stable (NumPy, pynwb, h5py, matplotlib); web search covers them. A question could carry unpublished research context to a third party | **Not recommended.** If ever used: library and API names only, never research content; needs Joe's approval |
| **K-Dense Scientific Agent Skills** | MIT-licensed collection of about 177 skills (SymPy, statsmodels, PyMC, NWB conversion, literature search, many database lookups) | Skills are local text; some call external APIs and some need keys | Installing the collection would add a large skill listing to every session, the opposite of the goal. A few skills are relevant (SymPy, statsmodels, NWB/DANDI handling) | **Optional subset only**, pinned to a release, after reading each `SKILL.md`: at most `sympy` and `statsmodels`. Needs Joe's approval |

Sources: the projects' GitHub READMEs (github.com/mksglu/context-mode, github.com/oraios/serena, github.com/upstash/context7, github.com/K-Dense-AI/scientific-agent-skills) and the Better Stack Context Mode guide, read 3 December 2026. Some README text was summarised rather than read in full (Context Mode and K-Dense catalogues were truncated); install commands were not verified.
