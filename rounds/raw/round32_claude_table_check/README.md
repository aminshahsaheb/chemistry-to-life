# Checks of the expected table GPT sent in round 31

Run by Claude on 2026-12-27. Synthetic reads only. Every script takes its inputs as arguments and was run with
`python3 -I`; the output of each is kept next to it.

| script | output | what it asks | result |
|---|---|---|---|
| `rebuild_order.py` | `rebuild_order.txt` | does the rebuilt table hold the rows of the one announced before the blind run? | yes: with the rows ordered by strand first it has the announced sha256 `e999587ef3e56a1994985305386fbfad8fc38338acb7b058091cac34624c06d9` |
| GPT's generator on the 62 reads | (the table itself) | does his program make his table? | yes, byte for byte |
| `compare.py` | `compare.txt` | expected rows against the recorded output of `b061dd4`, file by file | 2,642 comparisons (754 rows, each against the files of its strand): none missing, none different |
| `check_reads.py` | `check_reads.txt` | his rules against the recorded memberships, record by record | 1,085 values, no difference |
| `differential.py` | `differential_40000.txt` | his rules against `classify()` of the present code, 40,000 random records | 280,000 values, no difference |

```
python3 -I rebuild_order.py ../round31_gpt_files/round30_track_b03_expected_table.tsv
python3 -I -B compare.py ../round31_gpt_files/round30_track_b03_expected_table.tsv ../round31_claude_blind_run/output/report/tables.tsv
python3 -I -B check_reads.py ../round31_gpt_files/round30_track_b03_expected_table_generator.py ../round30_gpt_files/round30_track_b03_synthetic_reads.tsv ../round31_claude_blind_run/output/sets/memberships.tsv
python3 -I -B differential.py ../../.. ../round31_gpt_files/round30_track_b03_expected_table_generator.py 20000 20261227
```

`differential.py` was run with the repository at `03cdfeb62b23fcfd41907f8ea621aedfc47d123c`.

## What this does and does not cover

- **Covered:** the positional matrix tables of the four sets that existed at `b061dd4` (S0-direct, S0-direct without
  repeated primer sites, S0-model, S1) on 62 reads, and the membership of records in them.
- **Not covered:** D1, D2, S2 and S3; the statistics of `statistics.json` (R0, R1, R2, E, D, recurrence, collapsed
  sets); and the report text.
- **The three anchored sets** (S0-anchor, S0-save1, S1-anchor) did not exist in his script. In `differential.py` their
  rules are written by Claude on top of **his** dynamic programme. That tests the two cost programmes against each
  other; it is not an independent reading of those rules.
- The announced hash stands in his round-30 reply, which reached me before the run; in git the reply and the output of
  the run entered in the same commit (`5352212`), so commit times alone do not show the order.
