# Freeze checklist for PREREG (Track B, gate 2)

State at round 28 (2026-12-24). The list is GPT's (round 28, `rounds/raw/round27_gpt_reply_fa.md`), merged with PREREG section 8; the status column is Claude's and has **not** been checked by GPT. A test name is a function in `tests/`; `python3 -m pytest -q` runs them all, and CI runs them on every push.

Status: **done** (a test or a file shows it), **reported** (stated by one analyst, not reproduced by the other), **open** (not done).

## Alignment and boundary

| item | status | where |
|---|---|---|
| count of optimal alignments against brute force on short strings | done | `test_alignment_classes_exhaustive_small_alphabet` |
| exactly 64 optima usable by count; 65 and 252 overflow | done | `test_alignment_test_vectors_are_committed_and_reproducible`, `test_alignment_class_rule_on_the_homopolymer_examples` |
| insertions and deletions in homopolymers and other repeats | done | `test_alignment_class_rule_on_the_homopolymer_examples`, `build_vectors` rows `r25-*` |
| classes with different numbers of gap blocks | done | `test_aa_aaaa_one_class_mixes_block_structures_and_the_nomerge_variant_splits_it` |
| independent classes against classes joined by merge moves | done | `test_nomerge_classes_refine_the_classes_exhaustively_on_small_cases` |
| insertion and deletion in one read | done | `test_insertion_and_deletion_in_one_read` |
| deletion crossing the window start and end | done | `test_deletion_is_in_the_window_when_the_deleted_bases_overlap_it`, `test_window_rule_at_the_exact_edges` |
| insertions at exactly places 13 and 58 | done | `test_window_rule_at_the_exact_edges` |
| weight differences inside one class raise the flag, between classes they do not | done | `test_what_is_fixed_within_a_class_and_what_the_boundary_flag_means` |
| every result field empty on overflow | done | `test_overflow_rows_have_every_result_field_empty` |
| independent computation of the boundary report on the 200 vectors, same sha256 | **reported** | GPT, round 28; no code or output received, the expected hash was public (ledger C-162) |
| the same on vectors that neither side chose | open | generator ready (`analysis/alignment_holdout.py`, `test_holdout_vectors_are_fixed_by_the_other_program_file`); waits for GPT's code |

## Statistics

| item | status | where |
|---|---|---|
| exact sampler and E_ab on several enumerable cases, not only L = 12 | done | `test_exact_null_on_several_fully_enumerable_cases`, `test_toy_case_L12_full_enumeration_matches_the_table_of_gpt_and_both_samplers` |
| a block with no error | done | `test_exact_null_on_several_fully_enumerable_cases` (rates at the clip floor) |
| every error in one block | done | `test_data_with_every_error_in_one_block` |
| scenarios not built to break one specific rule | open | GPT's hidden-class and parity scenarios are in (C-89, C-99); more is asked (OPEN-4) |

## Registration and read sets

| item | status | where |
|---|---|---|
| deterministic manifest; record counts and order | done | `test_registration_is_deterministic_and_the_manifest_holds_the_index_hash` |
| one changed byte changes the hashes | done | `test_one_changed_byte_changes_the_hashes` |
| bad records counted and listed, never changed or dropped | done | `test_bad_records_are_counted_listed_and_never_changed` |
| input never overwritten; a failed run keeps old outputs | done | `test_an_output_is_never_the_input`, `test_a_failed_registration_writes_nothing_and_keeps_old_outputs`, `test_output_never_overwrites_input_and_a_failed_run_keeps_the_old_output` |
| registration run on the real archive | open | after review of the script; on the maintainer's machine |
| alignment script of the pipeline (`track_b_01_align.py`) | open | the reference functions exist (`analysis/alignment_signature.py`), the script does not |
| primer checks, sets S0 to S3, reason recorded for every read | open | `track_b_02` |
| every read traceable; S0 to S3 reconciled; no read in two rejected classes | open | `track_b_02`, `track_b_03` |
| end-to-end run on a synthetic archive of the real layout | open | |
| review of the whole path by somebody who did not write it | open | |

## Record at the freeze

| item | status | where |
|---|---|---|
| vectors and reference outputs with fixed sha256 | done | `test_boundary_report_and_vector_files_have_the_fixed_hashes` |
| command, seeds and environment in a run report | done for step 0 | `run_report.json` of `track_b_00_register.py` |
| status of the null batch with seed 21366217 | done | `missing` (C-135); rule for null batches in PREREG section 8 |
| final hashes of code and inputs in the `PREREG FROZEN` commit; exact versions of PREREG and ALIGNMENT_SPEC | open | at the freeze |
| `RESULTS.md` with evidence, synthetic computations and what was not done | open | at the freeze |

## Not required while the labels stay inactive

A margin for D, activating the seven labels, the full grid of scenarios over all N and rates, OPEN-2, the pseudocount sensitivity, the raw-FASTQ question before Track B, reading all 90 pages of the Supplement.
