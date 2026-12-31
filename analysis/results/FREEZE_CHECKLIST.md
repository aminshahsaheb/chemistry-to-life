# Freeze checklist for PREREG (Track B, gate 2)

State at round 37 (2027-01-01). The closed list of decision note 002 is section 9 of [`PREREG_CORE_v1_draft.md`](PREREG_CORE_v1_draft.md). The list is GPT's (round 28, `rounds/raw/round27_gpt_reply_fa.md`), merged with PREREG section 8; the status column is Claude's. GPT checked the round-28 column (`rounds/raw/round28_gpt_reply_fa.md`) and found one item marked done too early, and read the round-29 code without running it (`rounds/raw/round29_gpt_reply_fa.md`); the changes of round 30 he read without running the command line (`rounds/raw/round30_gpt_reply_fa.md`); of the changes of round 31 he checked the expected rows with his own program (`rounds/raw/round31_gpt_reply_fa.md`, C-191); in his answer to round 32 (`rounds/raw/round32_gpt_reply_fa.md`) he extended the expected rows to the anchored sets and reproduced one arm of OPEN7-B3; the changes of round 33 he read and did not run (`rounds/raw/round33_gpt_reply_fa.md` and `round33_gpt_correction_fa.md`); the changes of round 34 are not yet checked by him. A test name is a function in `tests/`; `python3 -m pytest -q` runs them all, and CI runs them on every push.

Status: **done** (a test or a file shows it), **reported** (stated by one analyst, not reproduced by the other), **open** (not done).

## Alignment and boundary

| item | status | where |
|---|---|---|
| count of optimal alignments against brute force on short strings | done | `test_alignment_classes_exhaustive_small_alphabet`; for the aligner of the pipeline, against every alignment, `test_aligner_against_enumeration_of_every_alignment` |
| exactly 64 optima usable by count; 65 and 252 overflow | done | `test_alignment_test_vectors_are_committed_and_reproducible`, `test_alignment_class_rule_on_the_homopolymer_examples` |
| insertions and deletions in homopolymers and other repeats | done | `test_alignment_class_rule_on_the_homopolymer_examples`, `build_vectors` rows `r25-*` |
| classes with different numbers of gap blocks | done | `test_aa_aaaa_one_class_mixes_block_structures_and_the_nomerge_variant_splits_it` |
| independent classes against classes joined by merge moves | done | `test_nomerge_classes_refine_the_classes_exhaustively_on_small_cases` |
| insertion and deletion in one read | done | `test_insertion_and_deletion_in_one_read` |
| deletion crossing the window start and end | done | `test_deletion_is_in_the_window_when_the_deleted_bases_overlap_it`, `test_window_rule_at_the_exact_edges` |
| insertions at exactly places 13 and 58 | done | `test_window_rule_at_the_exact_edges` |
| weight differences inside one class raise the flag, between classes they do not | done | `test_what_is_fixed_within_a_class_and_what_the_boundary_flag_means` |
| every result field empty on overflow | done | `test_overflow_rows_have_every_result_field_empty` |
| independent computation of the boundary report on the 200 vectors, same sha256 | done | GPT's program, run by Claude, `rounds/raw/round28_gpt_files/` (ledger C-170); he had read the reference code, so a cross-implementation and not a blind one |
| the same on vectors that neither side chose | done | 400 hold-out vectors seeded from the sha256 of his program, byte-identical; `test_gpt_boundary_program_reproduces_the_holdout_and_public_outputs` |

## Statistics

| item | status | where |
|---|---|---|
| exact sampler and E_ab on several enumerable cases, not only L = 12 | done | `test_exact_null_on_several_fully_enumerable_cases`, `test_toy_case_L12_full_enumeration_matches_the_table_of_gpt_and_both_samplers` |
| a block with no error | done | `test_exact_null_on_several_fully_enumerable_cases` (rates at the clip floor) |
| every error in one block | done | `test_data_with_every_error_in_one_block` |
| scenarios not built to break one specific rule | reported | GPT's hidden-class and parity scenarios (C-89, C-99); his three generators implemented and run (`open4_scenarios.py`, `OPEN4_RESULT_run1.md`, C-185) his OPEN-7 generators (`open7_scenarios.py`, `OPEN7_RESULT_run1.md`, C-187 to C-189) and his boundary pairs (`open7b3_scenarios.py`, `OPEN7B3_RESULT_run1.md`, C-194, C-195); of these runs he has reproduced one arm of OPEN7-B3 (C-201) |

## Registration and read sets

| item | status | where |
|---|---|---|
| deterministic manifest; record counts and order | done | `test_registration_is_deterministic_and_the_manifest_holds_the_index_hash` |
| one changed byte changes the hashes | done | `test_one_changed_byte_changes_the_hashes` |
| bad records counted and listed, never changed or dropped | done | `test_bad_records_are_counted_listed_and_never_changed` |
| nothing is ever overwritten; the three outputs appear together or not at all (fixed in round 29, X-63) | done | `test_an_output_is_never_the_input`, `test_a_failed_registration_writes_nothing_and_keeps_old_outputs`, `test_a_failure_between_the_outputs_leaves_no_result_folder` |
| aligner vectors: input never overwritten, a failed run keeps the old output | done | `test_output_never_overwrites_input_and_a_failed_run_keeps_the_old_output` |
| registration run on the real archive | open | GPT read the script and did not run it; on the maintainer's machine |
| alignment script of the pipeline (`track_b_01_align.py`) | done, not reviewed | `test_aligner_agrees_with_the_reference_functions_on_all_committed_vectors`, `test_the_shortcut_for_one_substitution_equals_the_full_computation`, `test_aligner_limit_and_input` |
| primer checks, sets S0 to S3, reason recorded for every read (`track_b_02_sets.py`) | done on synthetic reads, not reviewed | `test_the_thirty_cases_of_the_second_analyst`, `test_span_edges_of_s2_and_overlapping_repeat`, `test_overflow_is_its_own_reason`, `test_the_three_alignment_rules_at_their_edges` |
| every read traceable; sets reconciled; one status code per record | done for the sets on synthetic reads | `test_registration_and_sets_from_one_end_to_the_other`, `test_status_and_membership_invariants_on_random_records` |
| tables, haplotypes, statistics and report (`track_b_03_report.py`) | done on synthetic reads, not reviewed | `test_tables_reproduce_the_expected_answers_of_the_second_analyst` (not blind, X-66), `test_end_to_end_report_is_reproducible_and_marks_test_runs`, `test_report_refuses_inputs_that_do_not_belong_together` |
| end-to-end run on a synthetic archive of the real layout | done, not reviewed | `test_a_generated_archive_goes_through_steps_0_2_and_3` |
| primary positional sets named | done (draft) | S0-model and S0-anchor side by side, S0-save1 as sensitivity (PREREG section 3, v0.15, D-19) |
| expected rows for all seven positional sets from a program the author did not write | done; not a blind test | GPT's round-32 tables equal the output of `df4c5cb` on 62 synthetic reads, 4219 comparisons (C-198, X-70), and `classify()` on 40,000 random records (C-199); D1, D2, S2, S3 and the statistics are not covered |
| reading rule for the two co-primary sets, with a qualitative difference defined in numbers | **open** | [OPEN-7]; the definitions GPT proposed in rounds 32 and 33 are not adopted: the second asks for R0 above 1, which S0-model does not meet on substitutions only (PREREG sections 3 and 5, D-20, C-205, C-209, C-210) |
| compensating deletion and insertion pairs: a safeguard, or the limit written down | done as a stated limit; no safeguard is known | PREREG section 3, v0.16 (C-202, C-203); `OPEN7B3_RESULT_run1.md` (C-194, C-195) |
| E and its noise (post hoc, C-197) | done: E takes no part in a decision | PREREG section 5, v0.16 |
| test of the frame contrast C against its null, calibrated before use | **open** | [OPEN-8]; GPT's revised plan of round 33 is not adopted: Z_C is shifted in S0-model, its rates lie below those of six files and it needs about 1,600 core-hours (C-204, C-206 to C-213). Round 35: a test conditional on the margins of the selected reads is proposed and not reviewed; it holds its size on independent substitutions and not when molecules are read more than once (C-215 to C-218). Round 36: the second analyst wrote an independent sampler, the two agree (C-221 to C-223); the decision rule is still open (C-224 to C-227) |
| a control, or a weaker sentence, for errors that are merely next to each other | done: weaker sentence | decision note 002; `PREREG_CORE_v1_draft.md` section 7; C-232, C-233, C-240 |
| the conditional test as a pipeline step, counting only moves that change the matrix, with size checks and `NOT ESTIMABLE` | **open** | C-236, C-237; `analysis/track_b_04_conditional.py` does not exist yet |
| review of the whole path by somebody who did not write it | open | GPT's program for R0, R1, R2 and C, written from the text of the PREREG, equals the repository on 219,802 synthetic reads made after it (C-214); the primer search, the read sets, D, E, G and the nulls have no such check |

## Record at the freeze

| item | status | where |
|---|---|---|
| vectors and reference outputs with fixed sha256 | done | `test_boundary_report_and_vector_files_have_the_fixed_hashes` |
| command, seeds, environment and isolated mode in a run report | done for steps 0, 2 and 3 | `run_report.json` of the three scripts |
| status of the null batch with seed 21366217 | done | `missing` (C-135); rule for null batches in PREREG section 8 |
| final hashes of code and inputs in the `PREREG FROZEN` commit; exact versions of PREREG and ALIGNMENT_SPEC | open | at the freeze |
| `RESULTS.md` with evidence, synthetic computations and what was not done | open: written in round 32, to be brought up to date at the freeze | `RESULTS.md` |

## Not required while the labels stay inactive

A margin for D, activating the seven labels, the full grid of scenarios over all N and rates, OPEN-2, the pseudocount sensitivity, the raw-FASTQ question before Track B, reading all 90 pages of the Supplement.
