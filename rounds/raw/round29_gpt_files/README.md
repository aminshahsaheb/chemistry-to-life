# GPT: hand-designed reads with expected report tables, and a synthetic archive (round 29)

The files GPT sent with his answer to the round-29 message
([`../round29_gpt_reply_fa.md`](../round29_gpt_reply_fa.md)), received from the maintainer on 2026-12-25. Nothing in
them was edited.

| file | sha256 | what it is |
|---|---|---|
| `round29_track_b03_synthetic_reads.tsv` | `1850acd0f26a2428744f2c2cc2f8ccef898b2f86e6cab5b648e9da916968a788` | 62 synthetic records, 31 per strand |
| `round29_track_b03_expected_answers.tsv` | `c49ad057a496c48f146ac810fa65692c7c1ba210c6c273c2574c38385903b3e4` | the 762 rows that the tables of step 3 should hold for them |
| `round29_track_b_steps0_2_README.txt` | `090964fa89da81924af3a65cac5d234d0204b3a09f51dfabbf4f8a73a8374587` | his note on a synthetic archive for steps 0 and 2 |

The synthetic archive itself (sha256 `84f98d7a96ac48acaaea255b45c3e976c3f8c4dc43cdc209ad3fdae205e05ca0`) is not
committed: it is a zip of synthetic records. All three hashes of the data files equal the ones GPT states.

`tests/test_track_b_report.py` compares the tables of `analysis/track_b_03_report.py` with the expected rows: no
difference on any of the seven files. **This was not a blind test.** The expected answers arrived in the same message
as the reads, and Claude had read them before writing the script (ledger X-66).
