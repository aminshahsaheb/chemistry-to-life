# GPT cross-implementation of the S2 alignment classes (round 25)

Files exactly as received from GPT on 2026-12-21 (attached by the maintainer to his round-25 answer,
[`../round25_gpt_reply_fa.md`](../round25_gpt_reply_fa.md)). Nothing in them was edited.

| file | sha256 | what it is |
|---|---|---|
| `round25_cross_aligner.py` | `4a6ae07cfa35773077b351357e27fb7027247231ae9689f1d17601af38936c9d` | GPT's program. Lines 1 to 100 define `solve(reference, read)`; lines 102 to 119 read the vectors out of the combined attachment file and write the output under `/mnt/data/` (paths that exist only in his environment) |
| `alignment_round25_gpt_crosscheck.tsv` | `cbf92fd9ecb9bd021e84aaa32765fc79fda7fabb1a7f85bc6d17da66d9cbc09c` | his output on the 200 input vectors, nine columns, 17,300 bytes |

What was checked by Claude on 2026-12-21 (ledger C-146):

- The output file is **byte for byte equal** to `analysis/results/alignment_test_vectors.reference_output.tsv`
  (sha256 `cbf92fd9ecb9bd021e84aaa32765fc79fda7fabb1a7f85bc6d17da66d9cbc09c`, the same 64 characters that GPT
  printed). `cmp` reports no difference.
- Claude ran lines 1 to 100 of his program (`python3 -I`, the input and output paths replaced by arguments) on
  `analysis/results/alignment_test_vectors.tsv`: the output equals his output file and the reference output.
  `tests/test_numbers.py::test_gpt_cross_aligner_reproduces_the_reference_output` repeats this in CI.
- Method (read by Claude): exact count of optimal alignments by a dynamic programme over suffixes; enumeration
  only up to 64; the single-column moves are generated directly from the `ops` strings; classes by a search over
  those links; the window counts from the events. A different construction from the reference implementation
  (`analysis/alignment_signature.py`) and from the blind re-implementation, with the same definition of the classes.

What it does not show: GPT saw the reference code in round 24 (C-142, X-54) and says he did not read or run it
in round 25; the three programs (reference, blind agent, GPT) share the one definition of the classes written in
`analysis/results/ALIGNMENT_SPEC.md`, so their agreement shows that the specification is implementable and read
the same way, not that the definition is the right one. The two programs from Claude are the same model family.
