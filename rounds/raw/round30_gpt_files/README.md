# GPT: new synthetic reads and an independent count for OPEN-7 (round 30)

The files GPT sent with his answer to the round-30 message
([`../round30_gpt_reply_fa.md`](../round30_gpt_reply_fa.md)), received from the maintainer on 2026-12-26. Nothing in
them was edited.

| file | sha256 | what it is |
|---|---|---|
| `round30_track_b03_synthetic_reads.tsv` | `6db1517b96b5916797400d8bb94ac109ea412421d91698e3aa892603dbb4632e` | 62 synthetic records, 31 per strand |
| `round30_track_b03_synthetic_reads_README.txt` | `439bae561cb279478408a6a2a9b4bce1cfeda65580124f2b811671bef03e5062` | what the records are meant to cover |
| `round30_open7_independent_check.py` | `947e229be32ff2d46ef43551f59f5c5b664f07cdc825880e3e9654cb74bf4627` | his count of the two-substitution reads, standard library only |

**Held back by GPT, on purpose:** the table of expected rows for the 62 records (754 rows, he says), sha256
`e999587ef3e56a1994985305386fbfad8fc38338acb7b058091cac34624c06d9`. It is to be sent after the output of the fixed
code has been recorded. That output is in [`../round31_claude_blind_run/`](../round31_claude_blind_run/). The hashes of
the reads and of the script equal the ones GPT states.
