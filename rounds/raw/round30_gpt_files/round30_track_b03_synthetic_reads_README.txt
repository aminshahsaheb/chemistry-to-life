Round 30 synthetic tests (GPT)

`round30_track_b03_synthetic_reads.tsv` contains 62 FASTA-orientation reads:
31 minus and 31 plus. It is an input-only file. It deliberately covers:
- 0, 1, 2, 3 and 4+ substitutions;
- adjacent substitutions, two substitutions across a triplet boundary, and distances 2, 3 and 4;
- whole-triplet and repeated whole-triplet haplotypes;
- plus-strand hexamer-only changes;
- same-length compensating 1-base and 3-base insertion/deletion pairs;
- examples whose Hamming-minus-optimal-edit-cost is exactly 1 and exactly 2;
- one-base primer mismatch, overlapping repeated RIGHT primer, invalid N inside an otherwise D2 read;
- 73- and 75-base spans, plus repeated haplotypes.

`read` is written in the FASTA-record orientation, not in the reference orientation.
Do not send the hidden expected table or membership key before the fixed implementation is run.
