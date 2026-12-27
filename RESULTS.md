# Results so far (gate 2: the QT45 reads)

What has been computed, on which kind of data, and what has not been done. State of 2026-12-27 (round 32). This page
is an index; the numbers and their limits are in the files it links, and the ledger ids are in
[`ledger/claims.yaml`](ledger/claims.yaml).

> **No read-level statistic has been computed on real reads, and no model has been fitted to them.** The
> pre-registration ([`analysis/results/PREREG.md`](analysis/results/PREREG.md), draft v0.15) is not frozen.

## 1. Real data

The processed files of the authors' Zenodo archive, read in place. Run by the maintainer.

| what was asked | result | record |
|---|---|---|
| what is in the archive | 7 FASTA files of processed reads and 2 references for the self-synthesis; no molecule id, no replicate id, no base qualities | [`DATA_INVENTORY.md`](analysis/results/DATA_INVENTORY.md) |
| do the authors' own filter and counting give the paper's two numbers | perfect / kept 0.1088 and 0.4341 against 10.9 % and 43.4 % in the paper; both predictions registered before the run | [`TRACK_A_RESULT_run1.md`](analysis/results/TRACK_A_RESULT_run1.md) (C-70, C-74) |
| what the letters outside the 74-nt span are | sample indexes, no per-molecule tag | [`EXTRA_NT_RESULT_run1.md`](analysis/results/EXTRA_NT_RESULT_run1.md) (C-78, C-79) |

## 2. Synthetic data

These test the method. They say nothing about what the real reads contain.

| question | answer | record |
|---|---|---|
| can the alignment classes be implemented from their written definition | three programs give byte-identical output on 200 vectors; this does not show that the definition is right | [`ALIGNMENT_SPEC.md`](analysis/results/ALIGNMENT_SPEC.md) (C-143, C-146) |
| how does D behave against its own null | pilot calibration; D stays a number, not a test | [`D_NULL_CALIBRATION_v05.md`](analysis/results/D_NULL_CALIBRATION_v05.md) |
| scenarios written by the second analyst (OPEN-4) | the strict rule gives R0 below 1 for independent errors | [`OPEN4_RESULT_run1.md`](analysis/results/OPEN4_RESULT_run1.md) (C-185) |
| what does the strict rule leave out | about 42 % (-) and 41 % (+) of reads with two adjacent substitutions | [`SELECTION_BIAS_round30.txt`](analysis/results/SELECTION_BIAS_round30.txt) (C-183) |
| what does keeping ties let in (OPEN-7) | 8.5 to 16 % of reads with a compensating deletion and insertion | [`OPEN7_RESULT_run1.md`](analysis/results/OPEN7_RESULT_run1.md) (C-187 to C-189) |
| do the report tables match an expected table made by the second analyst's own program | 2,642 comparisons, none different; four sets and the matrix tables only | [`round32_claude_table_check/`](rounds/raw/round32_claude_table_check/) (C-191 to C-193) |
| pairs on triplet-block boundaries (OPEN7-B3) | they raise R0 and the frame contrast E; agreement of the two primary sets does not exclude them | [`OPEN7B3_RESULT_run1.md`](analysis/results/OPEN7B3_RESULT_run1.md) (C-194 to C-197) |

## 3. Not done

| item | state |
|---|---|
| registration, read sets and report (steps 0, 2, 3) on the real archive | not run |
| sections 5 to 7 of the PREREG on real reads | not run |
| a rule in numbers for when S0-model and S0-anchor differ | not written ([OPEN-7]) |
| a condition under which E is estimable | the present one lets noise through ([OPEN-8]) |
| a safeguard against compensating pairs | none known |
| review of the whole code path by somebody who did not write it | not done; the anchored sets are not independently checked |
| freeze (`PREREG FROZEN`) | the second analyst does not agree yet |

The item-by-item list is [`FREEZE_CHECKLIST.md`](analysis/results/FREEZE_CHECKLIST.md). Calculations outside gate 2
(error thresholds, loading, toy models) are listed in [`PROJECT_STATE.md`](PROJECT_STATE.md).
