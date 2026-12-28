# Round 33: what Claude checked in GPT's round-32 reply

GPT's files are in [`../round32_gpt_files/`](../round32_gpt_files/), the output of the fixed code (commit `df4c5cb`)
on the same 62 reads in [`../round33_claude_blind_run/`](../round33_claude_blind_run/). Every script here has its
printed output next to it. Synthetic reads only; no statistic was computed on real reads.

| question | script and output | result |
|---|---|---|
| Does his program give his two tables? | the generator, run by itself on the 62 reads (commands in his note) | byte-identical, 1205 and 451 rows |
| Do the fixed code and his tables agree, row by row? | `compare.py`, `compare_7sets.txt`, `compare_3newsets.txt` | 4219 comparisons (seven sets) and 1577 (three new sets), nothing missing, extra or different |
| Do they agree read by read? | `check_reads.py`, `check_reads.txt` | 1736 booleans, 0 differences |
| Do they agree away from these 62 reads? | `differential.py`, `differential_40000.txt` | 40,000 random records, 280,000 booleans, 0 differences |
| The `gap_tied` rows, which his format does not have | `gap_tied.py`, `gap_tied.txt` | recounted with his functions: 14 rows, 0 differences |
| Are the four earlier sets unchanged since his round-31 table? | `old_rows.py`, `old_rows.txt` | 754 of 754 rows |
| Does his OPEN7-B3 program give his CSV, and the saved results with the registered seeds? | `reproduce_open7b3.py`, `edit_cost.c`, `reproduce_open7b3.txt` | 1400 values of his CSV and 940 values of the saved results, 0 differences |
| Are the medians in his reply those of his CSV? | `summary_from_csv.py`, `summary_from_csv.txt` | yes |
| How much of his code is the repository's? | `shared_code.py`, `shared_code.txt` | see below |
| What would his two proposals cost on this machine? | `feasibility.py`, `feasibility.txt` | calibration as written: about 1,000 to 3,000 core-hours; difference test on real-sized files: about 12 |
| Does `C = R0 - max(R1, R2)` resist compensating pairs? (post hoc) | `c_on_saved_results.py`, `c_on_saved_results.txt` | no: the pairs raise `C` too; and on reads without a pair `R0 > 1` with `C > 0` holds in 38 of 160 data sets |
| Would a correct method pass the proposed acceptance rule? | `pass_probability.py`, `pass_probability.txt` | with 200 outer replicates one cell with probability 0.261, all 16 with about 5e-10 |

**Limits.**

- *Partly shared code.* His statistic functions follow `analysis/within_triplet_test.py` (same names and parameters;
  8 of 12, 11 of 18 and 2 of 5 code lines are lines of the repository function), and his primer search follows
  `candidates()` of `analysis/track_b_02_sets.py`. The alignment programs and the table code are his own. Agreement on
  R0, R1, R2 and on the primer search therefore tests reproducibility, not two independent implementations.
- *Order.* His tables had been displayed to Claude before the fixed code was run; see the README of the blind run.
- *numba.* It is not installed here. `reproduce_open7b3.py` uses a stand-in that leaves his functions in plain Python
  and `edit_cost.c`, a translation of his one compiled function, which it first compares with the original on 1,500
  reads.
- The feasibility figures are timings of one machine (one core), not a property of the method.

**Commands**, from the repository root; `$W` is any empty working folder. The `analysis/` modules that the scripts import
are the same files as at `df4c5cb` (since then only `open7b3_*.py` were added).

```
C=rounds/raw/round33_claude_checks; G=rounds/raw/round32_gpt_files; B=rounds/raw/round33_claude_blind_run/output
READS=rounds/raw/round30_gpt_files/round30_track_b03_synthetic_reads.tsv
R="$PWD"; W=/path/to/empty/folder; mkdir -p "$W/stub"
python3 -I $C/compare.py $G/round32_round30_expected_table_7sets.tsv $B/report/tables.tsv
python3 -I $C/compare.py $G/round32_round30_expected_table_3newsets.tsv $B/report/tables.tsv
python3 -I $C/check_reads.py $G/round32_round30_expected_table_generator.py $READS $B/sets/memberships.tsv
python3 -I $C/differential.py $R $G/round32_round30_expected_table_generator.py 20000 20261228
python3 -I $C/gap_tied.py $G/round32_round30_expected_table_generator.py $READS $B/report/tables.tsv
python3 -I $C/old_rows.py rounds/raw/round31_gpt_files/round30_track_b03_expected_table.tsv \
    $G/round32_round30_expected_table_7sets.tsv
python3 -I $C/summary_from_csv.py $G/round32_open7b3_s005_copy_q20_independent.csv
python3 -I $C/shared_code.py $G/round32_open7b3_independent_check.py analysis/within_triplet_test.py
python3 -I $C/shared_code.py $G/round32_open7b3_independent_check.py analysis/track_b_02_sets.py candidate_positions=candidates
python3 -I $C/shared_code.py $G/round32_round30_expected_table_generator.py analysis/track_b_02_sets.py primer_candidates=candidates
python3 -I $C/shared_code.py rounds/raw/round31_gpt_files/round30_track_b03_expected_table_generator.py \
    analysis/track_b_02_sets.py primer_candidates=candidates
gcc -O3 -shared -fPIC -o $W/edit_cost.so $C/edit_cost.c
printf 'def njit(f=None, **kw):\n    return f if f else (lambda g: g)\n' > $W/stub/numba.py
python3 -I $C/reproduce_open7b3.py $G/round32_open7b3_independent_check.py $W/stub $W/edit_cost.so \
    $G/round32_open7b3_s005_copy_q20_independent.csv analysis/results/open7b3_run1
python3 -I $C/feasibility.py $R $W/edit_cost.so
python3 -I $C/c_on_saved_results.py analysis/results/open7b3_run1
python3 -I $C/pass_probability.py
```
