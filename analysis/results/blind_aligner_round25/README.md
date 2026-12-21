# Blind re-implementation of the S2 alignment classes (round 25)

`aligner.py` was written on 2026-12-20 by a fresh Claude subagent that was given **only**
[`../ALIGNMENT_SPEC.md`](../ALIGNMENT_SPEC.md) and the 200 input vectors
([`../alignment_test_vectors.tsv`](../alignment_test_vectors.tsv)) in an otherwise empty directory. It was told not to
open anything else, in particular not `analysis/alignment_signature.py` or any expected output. The instruction cannot
be enforced technically; the subagent reported that it did not look.

| item | value |
|---|---|
| usage | `python3 -I aligner.py INPUT.tsv OUTPUT.tsv` |
| output on the 200 vectors | byte for byte equal to `../alignment_test_vectors.reference_output.tsv` (sha256 `cbf92fd9ecb9bd021e84aaa32765fc79fda7fabb1a7f85bc6d17da66d9cbc09c`) |
| lines / overflow / classes | 200 / 2 (`hand-012` with 252 optima, `r25-169` with 65) / 351 |
| its own check (`check.py`) | for the 25 shortest vectors (reference plus read length 11 or less) every ops string over `=XID` was enumerated and compared with its list of optimal alignments, classes and representatives: all equal |
| runtime | about 0.5 s |

What this does and does not show (ledger C-143):

- It shows that the specification is sufficient to reproduce the reference implementation on these vectors, and that
  both programs count the optimal alignments, build the shift classes and choose the representatives the same way.
- It does **not** show that the definition of a class is the right one. The specification was written by the same
  author as the reference implementation, the subagent is the same model family, and its own check uses the same
  one-step-shift idea.
- The subagent's written report said that 7 reads have window counts different from 1; the output file has 5.
  The file is what was compared; the sentence in the report is wrong.
- A cross-check by GPT is a cross-implementation after seeing the reference code (C-142), not a blind one, and the
  end-to-end review of the whole pipeline (freeze precondition 5) is still open.

`tests/test_numbers.py::test_blind_aligner_agrees_with_the_reference_implementation` runs both on the vectors in CI.

Note of round 26: the specification text was revised after this program was written (input contract, the window sentence, worked examples; `ALIGNMENT_SPEC.md` status paragraph). `aligner.py` is unchanged, was written from the round-25 text, still gives the identical output on the 200 vectors, and does not implement the input contract. GPT's own program, written later from the revised text, gives the same output too (`rounds/raw/round25_gpt_cross_aligner/`, ledger C-146).
