# GPT's 500,000-read refit-null runs (answer to the round-21 message)

Files written by GPT, saved unchanged (attached by the maintainer on 2026-12-18, without a text answer). All inputs are
synthetic; nothing here was computed on real reads. Ledger: S-26, C-118 to C-121. Checks by Claude are listed in C-118
to C-120 and reproduced by the tests `test_gpt_scale_rows_reproduce_his_table` and
`test_gpt_parity_null_values_reproduce_his_summary`.

| file | what it is | sha256 |
|---|---|---|
| `round21_scale_refit.cpp` | GPT's C++ source: independent-error and parity data generators, exact rejection sampler for the independent case, block-factorised conditional sampler for the parity case (`g++ -O3 -std=c++17 -march=native -pthread`) | `65d649951377eba262df1d2a7603143ecadd91a13b08712b6d398aebc6fa4075` |
| `round21_reproduce_scale_runs.sh` | his commands for every run, with explicit data and null seeds | `bb42f31eb0073444d97bdecf2ae2cf07d95d9c24b872c70ad42e2127d49486bc` |
| `round21_independent_runs_keyed.jsonl` | 30 rows: independent errors, N = 500,000, B = 1000, 10 data sets per rate, with a stable `dataset_id` | `daa7f75e503ec0dc1166c90dae81e95b1e63404dfb97bbd88910828ef5798d0b` |
| `round21_scale_run_results.json` | his summary of all runs (JSON) | `52be92cad7afde4cf224f59136306b1f6807ec4f1ac539a830b6e83d2f2711fb` |
| `round21_scale_run_results.md` | his summary of all runs (text, seeds, limits, what was not done) | `41257fc524879425d006bdad5b80dd1c4a44988d8b135a00d925512121384d08` |
| `round21_parity_N500k_B1000.json` | one parity matrix, N = 500,000, B = 1000 as ten batches of 100 null draws | `1ffa383f23a63c611689c089062849fa65fb553cdf2fd54e5bb21f7a46e856c5` |
| `round21_parity_N500k_null_values_B1000.txt` | the 1000 null values of D of that parity run, one per line (sorted inside each batch of 100) | `bc4b122caa35939ce7f4a3a99d7f8fcc5b90e8a3b0450db0899dbd6b955c4dc1` |

How the parity sampler was cross-checked: `analysis/null_sampler_crosscheck.py` (ledger C-120). To dump a matrix from the
C++ program: `./scale --N 50000 --K 1 --B 1000 --seed 314159 --null-seed 777 --mode parity --threads 2 --null-out null.txt --matrix-out m.bin`.

One batch of null draws that GPT ran and left out of the registered summary (null seed 21366217) is not part of these
files (C-121).
