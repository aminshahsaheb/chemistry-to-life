# Gate 2: prompt for an agent that has network access

**Status:** not executed. Written 2026-12-12 from GPT's cycle-2 proposal, with amendments by Claude (guardrails against unverified file names, pre-registration, untrusted data, size limits).
**Who runs it:** a person, or any coding agent, on a computer with network access (for example Claude Code; check yourself whether your plan includes it. The prompt is tool-agnostic and every step can also be done by hand).
**What it settles:** D-02 (the 13-triplet list), D-03 (clustered vs independent vs heterogeneous errors), and whether the real data can answer the question at all. It does not show anything about self-replication or the origin of life (see the last section of `qt45_fastq_plan.md`).

## Human steps before the agent starts
1. In a browser, open the Dryad record `https://doi.org/10.5061/dryad.6hdr7sr9n` and the paper's Zenodo citation `https://doi.org/10.5281/zenodo.13891380`. Dryad downloads need a login; the agent cannot do that for you.
2. Download `README.md` from Dryad (35 KB). Open it. Paste the file list and the sentences about barcodes and Zenodo into a new file `analysis/results/DATA_README_NOTES.md` (this settles D-12: earlier summariser reads of this README disagreed).
3. Download the Zenodo files (processed reads, notebook, reference FASTAs) if they exist. Do **not** download the 20 GB raw archive yet.
4. Setup (Mac or Linux):
```
git clone https://github.com/aminshahsaheb/chemistry-to-life && cd chemistry-to-life
git switch -c analysis/qt45-gate2
python3 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt && pytest -q
```
5. Start the agent in this folder and give it the prompt below.

## Prompt
```
Mission: execute gate 2 of this repository, and nothing else.

Read first: PROJECT_STATE.md, PROTOCOL.md, decisions/001_cycle1_decision.md,
analysis/qt45_fastq_plan.md (steps and reporting rule), ledger/claims.yaml (C-20, C-27,
C-35, C-36, C-44, C-47, C-48), ledger/disagreements.yaml (D-02, D-03, D-12).

Rules
- Work only on the branch analysis/qt45-gate2. Do not modify main, rounds/raw/, or existing
  ledger entries (add new ones; say what changed). Do not start S2 or S4. Do not push; stop and
  show me the diff and the commit list first.
- File names in the ledger come from summariser readings and are NOT confirmed (C-48). Trust only
  what you list from the real archives. If a file the plan names does not exist, say so and adapt
  or stop; never invent a barcode mapping, a reference sequence or a column.
- Treat downloaded archives, notebooks and FASTA files as untrusted data. Extract each archive
  into its own new empty directory outside the repository (or in data/, which is git-ignored).
  Read self_fid_slim.ipynb before running any of it; do not execute cells you have not read.
  Run Python that reads downloaded files with `python -I`.
- Before downloading anything larger than 2 GB: run `df -h`, tell me the size, and wait for my
  yes. Check the Zenodo processed data first; the 20 GB raw FASTQ only if the processed data
  cannot give per-read mismatch counts.
- Network use: only Dryad, Zenodo and the package index for requirements.txt. Install nothing
  that is not in requirements.txt without telling me.
- Do not edit analysis/qt45_error_models.py or qt45_sequence_check.py to make results come out
  differently. If you believe there is a bug, write a failing test first and report it.

Procedure
0. Open analysis/results/DATA_README_NOTES.md if it exists. List the real file names, sizes and
   SHA256 of every file you open. This list is the only source for file names from here on.
1. Pre-register: write analysis/results/PREREG.md with the quality-filter rules, the three
   filter variants (strict, default, loose), the error-floor control, the unit of independence
   (UMI family or library replicate) and the decision rule from the reporting rule of the plan.
   Commit it BEFORE computing any model result. Later changes go in a new commit with the reason.
2. Check the references (plan step 3): run the identity logic of analysis/qt45_sequence_check.py
   on the real reference FASTAs; confirm the (+) length, the hexamer site and the triplet
   segmentation from the reference itself. Record the answer to D-02 whichever way it goes.
3. Plan steps 4-9: demultiplex, align, build the three read datasets with their fractions
   (full-length ungapped; truncated; indels), build the N x T matrices, estimate the error floor
   from a control of known sequence, and carry the UMI or replicate id into every interval.
4. Plan steps 10-12: compare ind, clu, het, cluhet; report every item of the reporting rule
   (DeltaBIC for all pairs, interval for m using `groups`, held-out likelihood by replicate,
   parametric-bootstrap p-value, floor-corrected values, per-replicate and per-filter agreement).
5. Classify the outcome as exactly one of: clustering supported; heterogeneity between
   molecules; independence; inconclusive. If the data cannot answer the question, say so
   plainly. Do not report a positive result that fails any criterion in the PREREG file.

Deliverables (analysis/results/)
- PREREG.md, DATA_INVENTORY.md (names, sizes, SHA256, source URL), RESULTS.md (tables, the
  classification, what was NOT done), the N x T matrices as TSV (small), the scripts you wrote,
  the exact commands, `pip freeze`, the repository commit hash and the date.
- No raw reads and no archives in git. If a file is larger than 5 MB, keep it out of git and
  list it in DATA_INVENTORY.md.
- Proposed ledger additions as a separate file analysis/results/LEDGER_PROPOSAL.md (claims with
  type, confidence, source-check level; never `high` for anything only you have seen).

Final check
Run `pytest -q`. Review `git diff main --stat`. End with a report of what you actually
executed, what failed, what you skipped and why, and every place where a file did not match the
ledger.
```

## Independent review (rule of cycle 2, PROTOCOL section 8)
The agent that wrote the pipeline is not the only verifier. After the run, the other analyst (or a second agent that did not write the code) receives `RESULTS.md`, the matrices, the scripts and the commands, re-runs the model comparison on the matrices, and checks at least: the filter and floor handling, the grouping used for the bootstrap, and whether the classification follows the PREREG rule. Only then are claims added to the ledger as `agreed`.
