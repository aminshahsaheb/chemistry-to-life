# GPT: boundary report program and expected set memberships (round 28)

The two files GPT sent with his answer to the round-28 message
([`../round28_gpt_reply_fa.md`](../round28_gpt_reply_fa.md)), received from the maintainer on 2026-12-24. Nothing in
them was edited.

| file | sha256 | what it is |
|---|---|---|
| `round28_boundary_report_independent.py` | `f6f94a201577157dc33e1b2ddadeb336643bc335607666fc654f285f0ae04ee2` | GPT's program for section 9 of `ALIGNMENT_SPEC.md`: standard library only, no import from this repository |
| `round28_track_b02_synthetic_cases.tsv` | `19270dda4d00a746fc2f801b881ff293bb7d8208f9c15552bbb79f6543fb947c` | 30 synthetic records with his expected status code and set memberships |

Both hashes equal the ones GPT states in his answer.

`holdout/`: vectors that neither side chose. `python3 -m analysis.alignment_holdout` builds 400 of them from the
sha256 of GPT's program (the generator was committed before the program arrived). `gpt_boundary_output.tsv` and
`gpt_run_record.json` are what his program wrote when Claude ran it with `python3 -I`; the output equals
`holdout_boundary_output.tsv` of the repository byte for byte (400 rows: 11 overflow, 47 boundary-sensitive). On the
200 public vectors it also equals the committed output. `tests/test_numbers.py` repeats both runs in CI.

What this does not show: GPT says he had read `analysis/alignment_signature.py`, so this is a cross-implementation and
not a blind one, and the three programs share one definition.

The thirty cases are compared with `analysis/track_b_02_sets.py` in `tests/test_track_b_sets.py`: all eight columns
agree. Claude had seen his answers while writing that script.
