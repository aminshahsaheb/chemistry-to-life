# Results so far (gate 2: the QT45 reads)

What has been computed, on which kind of data, and what has not been done. State of 2027-01-01 (round 37). This page
is an index; the numbers and their limits are in the files it links, and the ledger ids are in
[`ledger/claims.yaml`](ledger/claims.yaml).

> **No read-level statistic has been computed on real reads, and no model has been fitted to them.** The
> pre-registration ([`analysis/results/PREREG.md`](analysis/results/PREREG.md), draft v0.17) is not frozen.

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
| do the tables agree for the anchored sets too | 4,219 comparisons for seven sets on 62 reads and 40,000 random records, none different; not a blind test, and the second analyst's primer search follows the repository's | [`round33_claude_checks/`](rounds/raw/round33_claude_checks/) (C-198 to C-200) |
| does another program reproduce OPEN7-B3 | one arm reproduced; its statistic routines follow the repository's | [`round33_claude_checks/`](rounds/raw/round33_claude_checks/) (C-201) |
| can the contrast R0 - max(R1, R2) replace E | it is less noisy, but compensating pairs raise it too; the calibration first proposed for it would reject a correct method and needs about 1,000 to 3,000 core-hours here | [`round33_claude_checks/`](rounds/raw/round33_claude_checks/) (C-204 to C-208) |
| is the condition R0 above 1 the same test in the two primary sets | no: on substitutions only S0-model gives R0 of 0.66 to 0.75 on average, and it misses planted signals that S0-anchor passes | [`round34_claude_checks/`](rounds/raw/round34_claude_checks/) (C-209, C-210) |
| is Z_C centred when the reads pass through the rules | in S0-anchor yes; in S0-model it is shifted upwards on (-), more with more reads | [`round34_claude_checks/`](rounds/raw/round34_claude_checks/) (C-211) |
| does the revised calibration cover the files and can it be run | no: six of seven files lie above its rates, and it needs about 1,600 core-hours | [`round34_claude_checks/`](rounds/raw/round34_claude_checks/) (C-212, C-213) |
| does a program written from the text of the PREREG give the same R0, R1, R2 and C | yes, on 219,802 synthetic reads made after it was committed; the statistic only | [`round35_claude_checks/`](rounds/raw/round35_claude_checks/) (C-214) |
| is there a null that needs no estimated error rate | a test conditional on the margins of the selected reads holds its size on independent substitutions, with the power of the plug-in; proposed, not reviewed | [`round35_claude_checks/`](rounds/raw/round35_claude_checks/) (C-215, C-216, C-218) |
| what do copies of one molecule do | both nulls reject about 13 % at a nominal 5 %: a result can be stated about reads only | [`round35_claude_checks/`](rounds/raw/round35_claude_checks/) (C-217) |
| do two independently written programs of the conditional test agree | on seven small synthetic files: counts, statistic and Holm decision agree; one p differs because of a sign condition | [`round36_claude_checks/`](rounds/raw/round36_claude_checks/) (C-221 to C-223) |
| how should a file be called positive | the sign condition C above 0 fails at the sizes of the files; a definition without it holds its level; proposed, not reviewed | same folder (C-224 to C-227, C-235) |
| how small a signal would show at the sizes of the files | about 0.15 to 0.29 % of reads with a planted pair, under assumed position rates | same folder (C-230) |
| can something other than triplets pass for a frame signal | yes: errors merely next to each other with unequal position rates (two repairs fail), and hidden read classes | same folder (C-232 to C-234) |
| does 10.9 % against 6.5 % rule out independent errors | no, a counterexample gives both numbers | [`independence_gap.py`](analysis/independence_gap.py) (C-231) |
| does a gap between the error-free share and the product of (1 - rate) show dependence between positions | no: a read factor alone makes 3 to 5 points; the choice of S0-model alone makes -0.4 to -0.7 | [`round37_claude_checks/`](rounds/raw/round37_claude_checks/) (C-238) |
| do warnings on triplet boundaries show that a signal is specific to the frame | no: they see the five adjacency mechanisms in large samples, and are mostly silent under two read classes | same folder (C-239) |

## 3. Not done

| item | state |
|---|---|
| registration, read sets and report (steps 0, 2, 3) on the real archive | not run |
| sections 5 to 7 of the PREREG on real reads | not run |
| a rule in numbers for when S0-model and S0-anchor differ | two proposed, neither adopted ([OPEN-7], D-20) |
| a calibrated test of a frame contrast | none agreed; E takes no part in a decision any more ([OPEN-8]); the conditional test is a proposal with two programs |
| a control against errors that are merely next to each other | none found (C-232, C-233); the sentence of a positive file is weaker instead (decision note 002) |
| a safeguard against compensating pairs | none known; written down as a limit of the method |
| review of the whole code path by somebody who did not write it | not done; D1, D2 as a set of its own, S2, S3 and the statistics have no independent expected values |
| freeze (`PREREG FROZEN`) | the second analyst does not agree yet |

The item-by-item list is [`FREEZE_CHECKLIST.md`](analysis/results/FREEZE_CHECKLIST.md). Calculations outside gate 2
(error thresholds, loading, toy models) are listed in [`PROJECT_STATE.md`](PROJECT_STATE.md).
