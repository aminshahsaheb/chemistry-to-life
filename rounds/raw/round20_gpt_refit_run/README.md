# GPT's independent refit-null run (answer to the round-20 message)

Files written by GPT, saved unchanged (attached by the maintainer on 2026-12-17). All inputs are synthetic;
nothing here was computed on real reads. Ledger: S-25, C-114 to C-117, X-48.

| file | what it is | sha256 |
|---|---|---|
| `round20_independent_refit_null.py` | numpy refit null, exact rejection sampler, written without importing the repository | `85c924a21e0fc93a5c0b4f8b9ef0767a108c69c81338b3e7cdfc5f615df966c4` |
| `round20_independent_refit_fast.cpp` | the same in C++ (`g++ -O3 -std=c++17 -march=native`; arguments `--N --K --B --seed --rate`) | `65bcbd09c7518410a25d65b3fb7d83528b1097cfb3fe665037fa1f43dab2f9b7` |
| `round20_independent_40xB1000_N20k_rows.jsonl` | 40 rows: independent errors, N = 20,000, B = 1000, 10 data sets per rate | `52743d60e2030972f6f910ff7accd1e58035912eeed92e6d0f7cf9c95a8b7e89` |
| `round20_independent_40xB1000_N20k_summary.json` | his summary of those rows (JSON) | `c186350083926bd03a372cf27aec25734a6c4dabfb3c3ce69ffea943fc54987b` |
| `round20_independent_40xB1000_N20k_summary.md` | his summary of those rows (text) | `cb3f0c96634d6ade20af8f3a483f541785187e08f61b3277b95b214e3bdcf147` |
| `round20_parity_N50k_B1000.json` | one parity matrix, N = 50,000, B = 1000 | `675a60cb54c3d816caa993083dba38e09fa8f3dedc93421c598a12d6fdcf56cc` |

Known labelling error: in the row with `global_index` 33 the stored `null_seed` (21271546) is the sweep formula's value; the
stored numbers are reproduced exactly by his own stated command (`--seed 20264550 --K 1`), whose null seed is 21264550
(C-115, X-48). No number changes.
