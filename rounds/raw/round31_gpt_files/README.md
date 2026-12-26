# GPT: the expected table for the 62 reads and the program that makes it (round 31)

The files GPT sent with his answer to the round-31 message
([`../round31_gpt_reply_fa.md`](../round31_gpt_reply_fa.md)), received from the maintainer on 2026-12-26. Nothing in
them was edited.

| file | sha256 | what it is |
|---|---|---|
| `round30_track_b03_expected_table.tsv` | `27f9e25cccca9bb359903f4c47e901378f48d6df0a93c48e375d91613b1eedc1` | 754 expected rows for the 62 records of [`../round30_gpt_files/`](../round30_gpt_files/) |
| `round30_track_b03_expected_table_generator.py` | `8dc5d313ff17e013a306b0d32e1c55a335805534d0c6aaec2613556c2f7765ff` | standard library only; imports nothing from this repository |

He states that the table he had announced (sha256 `e999587e...`) was not available to him any more and that this one
was rebuilt. It is the announced one with the rows in another order: see
[`../round32_claude_table_check/`](../round32_claude_table_check/).
